/// @file
/// @brief 绑定 Cartesian 平直滑移半控制体，并为当前阶段准备几何壁外的反射状态。

#include "SF_slip.h"
#include "SF_boundary.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace SF::Boundary::Slip {
namespace {

using Index = std::array<int,3>;

bool onFaceEdge(const Field& field,const Index& at,int tangent) {
    return Geometry::onAxisBoundary(field,at[0],at[1],at[2],tangent);
}

void validateGrid(const Field& field) {
    const int g=field.NG();
    const auto origin=Geometry::point(field,g,g,g);
    std::array<double,3> spacing{};
    for (int axis=0;axis<3;++axis) {
        Index next{g,g,g};
        if (Geometry::axisSize(field,axis)<2)
            throw std::runtime_error("Linear slipWall requires one or more cells in every mesh direction.");
        ++next[axis];
        spacing[axis]=Geometry::point(field,next[0],next[1],next[2])[axis]-origin[axis];
        if (!std::isfinite(spacing[axis]) || spacing[axis]<=0.)
            throw std::runtime_error("Linear slipWall requires increasing Cartesian coordinates.");
    }
    const double cellVolume=spacing[0]*spacing[1]*spacing[2];
    for(int k=g;k<g+field.NZ();++k) for(int j=g;j<g+field.NY();++j)
        for(int i=g;i<g+field.NX();++i) {
            Index at{i,j,k};
            const auto position=Geometry::point(field,i,j,k);
            for (int axis=0;axis<3;++axis) {
                const double expected=origin[axis]+(at[axis]-g)*spacing[axis];
                if (!std::isfinite(position[axis]) || std::abs(position[axis]-expected)>1e-8*spacing[axis])
                    throw std::runtime_error("Linear slipWall half-cells require a uniform Cartesian patch.");
            }
            if (!std::isfinite(field.Jac(i,j,k)) || std::abs(field.Jac(i,j,k)*cellVolume-1.)>1e-8)
                throw std::runtime_error("Linear slipWall half-cells require consistent Cartesian volume metrics.");
        }
}

template<class T,class Kind>
bool hasLaw(const std::vector<T>& values,const std::string& patch,Kind kind) {
    return std::any_of(values.begin(),values.end(),
        [&](const auto& bc){return bc.name==patch && bc.type==kind;});
}

bool linearSlip(const BCSetting<Vector3>& bc,const FDM::BoundaryConfig& config) {
    return bc.type==SLIP_WALL && !config.reconstructionFor(bc.name).usesTaylor();
}

} // namespace

void bind(Field& field,const FDM::BoundaryConfig& config) {
    if (std::none_of(config.velocity.begin(),config.velocity.end(),
            [&](const auto& bc){return linearSlip(bc,config);})) return;
    if (!field.hasStateModel() || !field.stateModel()->perfectGasGamma()
        || field.NVar()!=5 || field.stateModel()->momentumIndex(0)!=RU
        || field.stateModel()->energyIndex()!=E)
        throw std::runtime_error("Linear slipWall half-cells require the five-component PerfectGas layout.");
    int inactive=-1;
    for (int axis=0;axis<3;++axis) if (!Math::isDirectionActiveIndex(axis)) {
        if (inactive>=0) throw std::runtime_error("Linear slipWall requires a 2D Cartesian patch.");
        inactive=axis;
    }
    if (inactive<0 || Geometry::axisSize(field,inactive)!=2)
        throw std::runtime_error("Linear slipWall currently requires one inactive direction with two planes.");
    validateGrid(field);

    int wallAxis=-1;
    const int g=field.NG();
    for (const auto& bc:config.velocity) {
        if (!linearSlip(bc,config)) continue;
        if (!hasLaw(config.density,bc.name,ZERO_GRADIENT)
            || !hasLaw(config.pressure,bc.name,ZERO_GRADIENT)
            || !hasLaw(config.thermal,bc.name,ThermalBCType::Adiabatic))
            throw std::runtime_error("Linear slipWall "+bc.name+
                " requires zeroGradient density/pressure and an adiabatic thermal declaration.");
        const int axis=Geometry::activeBoundaryAxisForSet(field,bc.name);
        if (axis<0 || axis==inactive || (wallAxis>=0 && wallAxis!=axis))
            throw std::runtime_error("Linear slipWall requires parallel complete exterior faces.");
        wallAxis=axis;
        const int tangent=3-axis-inactive;
        if (Geometry::axisSize(field,axis)<=field.NG() || Geometry::axisSize(field,tangent)<=2)
            throw std::runtime_error("Linear slipWall has insufficient interior support.");
        std::array<int,2> counts{};
        forBoundarySettingPoints(field,bc,[&](int i,int j,int k,int) {
            const Index at{i,j,k};
            if (onFaceEdge(field,at,tangent)) return; // Endpoint trace belongs to the streamwise patch.
            if (!Geometry::onAxisBoundary(field,i,j,k,axis)
                || field.CellFlag(i,j,k)!=FLUID_CELL)
                throw std::runtime_error("Linear slipWall cannot bind an interior or immersed-boundary point.");
            const int sign=at[axis]==g ? -1 : 1;
            for (int layer=1;layer<=field.NG();++layer) {
                auto donor=at;
                donor[axis]-=sign*layer;
                if (field.CellFlag(donor[0],donor[1],donor[2])!=FLUID_CELL)
                    throw std::runtime_error("Linear slipWall reflected stencil intersects immersed geometry.");
            }
            if (field(i,j,k,RU+axis)!=0.)
                throw std::runtime_error("Linear slipWall initial normal momentum must be zero.");
            field.bindSlipWallPoint(i,j,k,sign*(axis+1));
            ++counts[sign>0];
        });
        const int full=2*(Geometry::axisSize(field,tangent)-2);
        for (const int count:counts) if (count!=0 && count!=full)
            throw std::runtime_error("Linear slipWall requires a complete side with streamwise endpoint traces.");
        if (counts[0]+counts[1]==0)
            throw std::runtime_error("Linear slipWall "+bc.name+" contains no half-control-volume rows.");
    }
}

void prepare(Field& field,const FDM::BoundaryConfig& config) {
    if (!field.hasIntegratedSlipWall()) return;
    for (const auto& bc:config.velocity) {
        if (!linearSlip(bc,config)) continue;
        for (const int index:field.getSet(bc.name)) {
            Index at;
            field.getIJK(index,at[0],at[1],at[2]);
            if (!Geometry::isPhysicalPoint(field,at[0],at[1],at[2])) continue;
            const int normal=field.slipWallNormal(at[0],at[1],at[2]);
            if (!normal) continue;
            const int axis=std::abs(normal)-1, sign=normal<0?-1:1;
            if (field(at[0],at[1],at[2],RU+axis)!=0.)
                throw std::runtime_error("Integrated slip-wall normal momentum changed outside its constraint.");
            // Reflect the stage interior around the geometric wall. Even rho/E
            // and tangential momentum keep p,T even. The wall row is owned by RK.
            for (int layer=1;layer<=field.NG();++layer) {
                auto inside=at, outside=at;
                inside[axis]-=sign*layer;
                outside[axis]+=sign*layer;
                for (int component=0;component<5;++component) {
                    const double symmetry=component==RU+axis?-1.:1.;
                    field(outside[0],outside[1],outside[2],component)=
                        symmetry*field(inside[0],inside[1],inside[2],component);
                }
            }
        }
    }
}

} // namespace SF::Boundary::Slip
