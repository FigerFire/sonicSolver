/// @file SF_fixedState.cpp
/// @brief 按实际端面坐标选择分段原始态，检查交线，并向 Euler 流场写入相容的边界状态。

#include "SF_fixedState.h"
#include "SF_boundary.h"
#include "reconstruction/linear/SF_empty.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace SF::Boundary::FixedState {
namespace {

using Index = std::array<int,3>;
using Primitive = FDM::FixedStatePatch::State;
using Conserved = std::array<double,5>;

Conserved closeState(const Field& field, const Primitive& state, const std::string& source) {
    const auto& model=*field.stateModel();
    Conserved q{};
    q[RHO]=state.density;
    for (int d=0;d<3;++d) q[model.momentumIndex(d)]=state.density*state.velocity[d];
    try {
        q[E]=model.totalEnergyFromPressure(q.data(),5,state.pressure);
        // 大动能下，形式上为正的给定压力也可能在存入总能量后不可表示。
        const auto closed=model.closeEuler(q.data(),5);
        if (!(closed.pressure>0.) || !std::isfinite(closed.pressure))
            throw std::domain_error("non-positive or non-finite recovered pressure");
    } catch (const std::exception& e) {
        throw std::domain_error(source+" cannot represent the prescribed Euler state: "+e.what());
    }
    return q;
}

std::size_t segment(const Field& field, const FDM::FixedStatePatch& patch, const Index& at) {
    if (patch.cuts.empty()) return 0;
    const double s=Geometry::point(field,at[0],at[1],at[2])[patch.axis];
    if (!std::isfinite(s)) throw std::invalid_argument(patch.name+": non-finite fixedState coordinate");
    // lower_bound 选取第一个不小于 s 的分界，恰在分界的节点唯一归较小坐标一段。
    return std::lower_bound(patch.cuts.begin(),patch.cuts.end(),s)-patch.cuts.begin();
}

} // namespace

std::vector<Node> bind(const Field& field, const FDM::BoundaryConfig& config,
                       std::set<int>& coupledEdges) {
    if (config.fixedStates.empty()) return {};
    if (!field.hasStateModel() || !field.stateModel()->perfectGasGamma() ||
        field.stateModel()->family()!=Physics::FluidStateModel::Family::SingleFluid ||
        field.NVar()!=5 || field.stateModel()->energyIndex()!=E)
        throw std::invalid_argument("fixedState needs the five-component single-fluid perfectGas layout");

    std::set<int> occupied;
    std::map<int,Index> symmetry;
    collectSideConditions(field,config,{},occupied,symmetry,true);
    for (const auto& bc:config.characteristics) {
        const auto& cells=field.getSet(bc.name);
        occupied.insert(cells.begin(),cells.end());
    }
    std::vector<Node> nodes;
    std::map<int,std::pair<std::size_t,const Primitive*>> owners;
    for (const auto& patch:config.fixedStates) {
        patch.validate();
        const auto source=patch.name+": fixedState ";
        const int axis=Geometry::activeBoundaryAxisForSet(field,patch.name);
        if (Geometry::axisSize(field,axis)<3 || field.periodic.axis==axis ||
            config.reconstructionFor(patch.name).method!=FDM::ExteriorReconstruction::Method::Linear)
            throw std::invalid_argument(source+"needs a nonperiodic Linear face with an interior neighbour");
        if (patch.axis>=0 && (patch.axis==axis || !Math::isDirectionActiveIndex(patch.axis)))
            throw std::invalid_argument(source+"axis must be an active tangential coordinate");

        std::vector<Conserved> values;
        std::vector<bool> supported(patch.states.size(),false);
        for (std::size_t n=0;n<patch.states.size();++n)
            values.push_back(closeState(field,patch.states[n],source+"states["+std::to_string(n)+"]"));
        int side=0;
        std::size_t count=0;
        for (int cell:field.getSet(patch.name)) {
            Index at;
            field.getIJK(cell,at[0],at[1],at[2]);
            if (!Geometry::isPhysicalPoint(field,at[0],at[1],at[2])) continue;
            if (occupied.count(cell) || field.CellFlag(at[0],at[1],at[2])!=FLUID_CELL)
                throw std::invalid_argument(source+"conflicting writer or non-fluid node "+std::to_string(cell));
            const int sign=at[axis]==field.NG() ? -1 : 1;
            if (side && side!=sign) throw std::invalid_argument(source+"expected one complete face");
            side=sign;
            ++count;
            auto donor=at;
            donor[axis]-=sign;
            // 端点本身没有半控制体标签。沿本端面法向走入一格，应正好接续同一条滑移壁。
            const int wall=field.slipWallNormal(donor[0],donor[1],donor[2]);
            const auto edge=symmetry.find(cell);
            if (wall && (edge==symmetry.end() || edge->second[std::abs(wall)-1]!=(wall<0?-1:1)))
                throw std::invalid_argument(source+"missing slipWall endpoint at node "+std::to_string(cell));
            const auto dx=Geometry::subtract(Geometry::point(field,at[0],at[1],at[2]),
                                             Geometry::point(field,donor[0],donor[1],donor[2]));
            if (!(sign*dx[axis]>0.) || !std::isfinite(dx[axis]))
                throw std::invalid_argument(source+"expected increasing Cartesian face normals");
            const auto n=segment(field,patch,at);
            const auto& state=patch.states[n];
            bool interiorLine=true;
            for (int d=0;d<3;++d) if (d!=axis) {
                if (!std::isfinite(dx[d]) || std::abs(dx[d])>1.e-9*std::abs(dx[axis]))
                    throw std::invalid_argument(source+"requires axis-aligned normal grid lines");
                if (Math::isDirectionActiveIndex(d)) {
                    if (Geometry::onAxisBoundary(field,at[0],at[1],at[2],d)) interiorLine=false;
                } else {
                    auto first=at;
                    first[d]=field.NG();
                    if (segment(field,patch,first)!=n)
                        throw std::invalid_argument(source+"different intervals on equivalent empty planes");
                }
            }
            if (interiorLine) supported[n]=true;
            const auto [it,inserted]=owners.emplace(cell,std::make_pair(nodes.size(),&state));
            if (inserted) nodes.push_back({at,values[n]});
            auto& node=nodes[it->second.first];
            const auto& first=*it->second.second;
            if (node.outward[axis] || first.density!=state.density ||
                first.velocity!=state.velocity || first.pressure!=state.pressure)
                throw std::invalid_argument(source+"duplicate normal or incompatible prescribed states at node "+
                                            std::to_string(cell));
            node.outward[axis]=sign;
            if (edge!=symmetry.end()) {
                node.symmetry=edge->second;
                for (int t=0;t<3;++t) if (node.symmetry[t] && (t==axis || state.velocity[t]!=0.))
                    throw std::invalid_argument(source+(wall ? "incompatible slipWall velocity at node " :
                                                                "incompatible symmetry velocity at node ")+std::to_string(cell));
                coupledEdges.insert(cell);
            }
        }
        const auto expected=std::size_t(Geometry::axisSize(field,(axis+1)%3))*Geometry::axisSize(field,(axis+2)%3);
        if (count!=expected) throw std::invalid_argument(source+"requires a complete end face including edges");
        for (std::size_t n=0;n<supported.size();++n) if (!supported[n])
            throw std::invalid_argument(source+"states["+std::to_string(n)+"] has no non-edge face node");
    }
    return nodes;
}

void apply(Field& field, const std::vector<Node>& nodes) {
    if (nodes.empty()) return;
    for (const auto& node:nodes) {
        const auto put=[&](int i,int j,int k) {
            for (int v=0;v<5;++v) field(i,j,k,v)=node.conserved[v];
        };
        const auto [i,j,k]=node.point;
        put(i,j,k);
        for (int d=0;d<3;++d) if (node.outward[d])
            forBoundaryGhostsAlongAxis(field,i,j,k,d,[&](int a,int b,int c,int,int,int){put(a,b,c);});
    }
    for (const auto& node:nodes) if (node.symmetry!=Index{}) {
        for (int d=0;d<3;++d) if (node.outward[d])
            publishSymmetryEdges(field,node.point,d,node.outward[d],node.symmetry);
        // 普通条件整体跳过此交线。若此处还与 empty 相交，沿非活动轴复制已闭合的五个分量。
        const auto [i,j,k]=node.point;
        for (int d=0;d<3;++d) if (!Math::isDirectionActiveIndex(d))
            for (int v=0;v<5;++v) Algebraic::Empty::applyScalar(field,i,j,k,v,d);
    }
    field.invalidateThermodynamicCache();
}

} // namespace SF::Boundary::FixedState
