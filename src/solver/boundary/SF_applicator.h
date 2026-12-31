/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

/// @file SF_applicator.h
/// @brief 将边界配置值应用到 Field 的 boundary 模块适配器。
///
/// 低层边界核仍由 `SF_boundary.*`、`algebraic/` 和 `ILW/` 提供。
/// 本类只保存一份 `FDM::BoundaryConfig`，并按求解步骤统一调用这些边界核，
/// 避免 Solver Algorithm 直接读取 parser 全局边界数组。
///
/// @par 接口约定
/// 待处理的场、求值时刻及 dt 由阶段调用方提供。边界准备可写入节点或 halo，物理时钟由步提交操作维护。

#include "SF_boundary.h"
#include "SF_slip.h"
#include "SF_characteristic.h"
#include "SF_fixedState.h"
#include "SF_planeWall.h"
#include "reconstruction/ILW/SF_boundaryClosure.h"
#include "SF_config.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace SF::Boundary {

/// @brief Applies configured density, velocity, and pressure-derived energy boundaries.
///
/// `Applicator` owns a copy of `BoundaryConfig`. This is deliberate:
/// once a Solver Algorithm is constructed, its boundary behavior is deterministic and
/// independent of later mutations to global parser state.
class Applicator final {
public:
    /// @brief Construct an empty applicator.
    ///
    /// Applying an empty applicator is a no-op, which is useful for tests or
    /// cases with periodic/externally synchronized boundaries.
    Applicator() = default;

    /// @brief Construct from parsed boundary settings.
    /// @param config Boundary settings copied into the applicator.
    explicit Applicator(FDM::BoundaryConfig config)
        : config_(std::move(config)) {}

    /// @brief 已绑定边界定义的只读视图，供守恒空间操作确认特征端面的支撑需求。
    const FDM::BoundaryConfig& definitions() const {return config_;}

    /// @brief 绑定几何、给定状态与投影行。各阶段只借用当前 Q，定值、特征和黏性端面独占各自的写入区域。
    void bindConservativeBoundaries(Field& field,bool viscous,const FDM::ITransportModel* transport,
            const Characteristic::Visibility& visible,const std::vector<System::BoundaryClosureContract>& closures) {
        Slip::bind(field,config_);
        traces_=Characteristic::bind(field,config_,viscous,transport,visible);
        fixedStates_=FixedState::bind(field,config_,traces_.edges);
        if (!fixedStates_.empty()) {
            // empty 从平面读取完整状态。先完成同一平面上的活动端面，避免读取新动量和旧总能量。
            const auto active=[](const auto& bc){return bc.type!=EMPTY;};
            std::stable_partition(config_.density.begin(),config_.density.end(),active);
            std::stable_partition(config_.velocity.begin(),config_.velocity.end(),active);
            std::stable_partition(config_.pressure.begin(),config_.pressure.end(),active);
        }
        walls_.clear();
        for(const auto& closure:closures) if(closure.isPlaneWall()) {
            if(!closure.packedState || !config_.reconstructionFor(*closure.viscousWall->exteriorPatch).usesViscousCompatibility())
                throw std::logic_error(closure.id+": mismatched conservative wall selection");
            walls_.emplace_back(closure,field,visible,&config_,traces_.edges);
        }
        for(const auto& selected:config_.patchReconstruction) {
            if(!selected.second.usesViscousCompatibility())continue;
            if(std::count_if(closures.begin(),closures.end(),[&](const auto& c) {
                    return c.isPlaneWall() && *c.viscousWall->exteriorPatch==selected.first;
                })!=1)
                throw std::logic_error(selected.first+": expected one compiled viscous wall");
        }
    }

    /// @brief 已绑定的显式边界自由度，供求解器借用到求解结束。
    std::vector<FDM::ExplicitBoundaryMode>& explicitModes() { return traces_.modes; }

    // Physical ILW reads tangential neighbours across partition cuts.
    bool readsConservativeHalo() const { return config_.exteriorAccuracy()>0; }

    /// @brief Apply all configured physical boundary conditions.
    ///
    /// Coupled fixed states supply the complete conserved vector first. Ordinary
    /// laws then update density and velocity before converting pressure to energy.
    ///
    /// @param field Field whose real boundary points and ghost cells are updated.
    void apply(Field& field) {
        if (!config_.fixedStates.empty() && fixedStates_.empty())
            throw std::logic_error("fixedState requires a bound Euler end face before boundary preparation");
        if (config_.thermophysical && config_.thermophysical->native
            && config_.thermophysical->selection.equationOfState=="perfectGas" && !field.hasStateModel())
            throw std::runtime_error(config_.thermophysical->source+": native boundary requires attached thermodynamic model before applying laws.");
        if (walls_.empty() && std::any_of(config_.patchReconstruction.begin(),config_.patchReconstruction.end(),
                [](const auto& patch){return patch.second.usesViscousCompatibility();}))
            throw std::logic_error("ViscousCompatibility requires a bound wall before conservative boundary preparation");
        // A corner belongs to multiple law evaluators. Exclude ambiguous
        // physical-node ownership before any ILW pressure/velocity write.
        std::map<int,std::pair<std::string,bool>> wallOwners;
        const auto track=[&](const auto& conditions,auto empty) {
            for (const auto& boundary:conditions) {
                if (boundary.type==empty) continue;
                const auto& sets=field.getAllSets();
                const auto patch=sets.find(boundary.name);
                if (patch==sets.end()) continue;
                const bool ilw=config_.reconstructionFor(boundary.name).usesILW();
                for(int cell:patch->second) {
                    int i,j,k;
                    field.getIJK(cell,i,j,k);
                    if(!Geometry::isPhysicalPoint(field,i,j,k))continue;
                    const auto [owner,inserted]=wallOwners.emplace(cell,std::pair{boundary.name,ilw});
                    if(!inserted && owner->second.first!=boundary.name && (ilw || owner->second.second))
                        throw std::runtime_error("Exterior ILW corner has multiple physical writers: "+
                            owner->second.first+" / "+boundary.name);
                }
            }
        };
        const bool hasILW=config_.reconstruction.usesILW() ||
            std::any_of(config_.patchReconstruction.begin(),config_.patchReconstruction.end(),
                [](const auto& patch){return patch.second.usesILW();});
        if(hasILW) {
            track(config_.density,EMPTY);
            track(config_.velocity,EMPTY);
            track(config_.pressure,EMPTY);
            track(config_.thermal,ThermalBCType::Empty);
            for (const auto& boundary:config_.velocity)
                if (boundary.type!=EMPTY && config_.reconstructionFor(boundary.name).usesILW())
                    forBoundarySettingPoints(field,boundary,[&](int i,int j,int k,int axis) {
                        ILW::BoundaryClosure::requireCartesianWall(field,i,j,k,axis);
                    });
        }
        markSolverBoundaryMask(field);
        if (field.hasStateModel() && readsConservativeHalo()
            && !field.stateModel()->perfectGasGamma()) {
            throw std::runtime_error(
                "FluidStateModel physical-boundary ILW currently requires a "
                "PerfectGas thermodynamic capability.");
        }
        const auto applyByPatch=[&](const auto& conditions,const auto& apply) {
            if (config_.patchReconstruction.empty()) {
                apply(conditions,config_.reconstruction);
                return;
            }
            using Conditions=std::decay_t<decltype(conditions)>;
            for (const auto& condition:conditions) {
                const auto selected=config_.reconstructionFor(condition.name);
                if(!selected.usesViscousCompatibility()) apply(Conditions{condition},selected);
            }
        };
        FixedState::apply(field,fixedStates_);
        if (field.hasStateModel()) applyFluidStateModelDensity(field);
        else applyByPatch(config_.density,[&](const auto& conditions, auto method) {
            SF::Boundary::update<double>(field,conditions,RHO,method);
        });
        // Velocity closures consume the just-published density.
        if(!config_.density.empty()) field.invalidateThermodynamicCache();
        const int momentum=field.hasStateModel()?field.stateModel()->momentumIndex(0):RU;
        applyByPatch(config_.velocity,[&](const auto& conditions, auto method) {
            SF::Boundary::update<Vector3>(field,conditions,momentum,method,traces_.edges);
        });
        applyByPatch(config_.pressure,[&](const auto& conditions, auto method) {
            SF::Boundary::updateEnergyFromPressure(field,conditions,method,traces_.edges);
        });
        applyByPatch(config_.thermal,[&](const auto& conditions, auto method) {
            if (!conditions.empty()) field.invalidateThermodynamicCache();
            SF::Boundary::updateEnergyFromThermalBoundary(field,conditions,
                config_.thermalDynamicViscosity,config_.thermalPrandtl,method,
                !fixedStates_.empty() && field.hasIntegratedSlipWall() ? &traces_.edges : nullptr);
        });
        Slip::prepare(field,config_);
        for(const auto& wall:walls_) wall.apply(field);
        if(!config_.characteristics.empty() && traces_.patches.empty())
            throw std::logic_error("Unbound characteristic patches");
        Characteristic::apply(field,config_,traces_);
    }

private:
    static void setTotalDensityFromComposition(
            Field& field,
            int i, int j, int k,
            int compositionI, int compositionJ, int compositionK,
            double targetDensity) {
        if (!std::isfinite(targetDensity) || targetDensity <= 0.0) {
            throw std::runtime_error(
                "FluidStateModel fixed-density ghost state is non-positive; "
                "the prescribed boundary state is incompatible with its interior reflection.");
        }
        const double referenceDensity = densityAt(
            field, compositionI, compositionJ, compositionK);
        const int count = field.stateModel()->densityVariableCount();
        for (int v = 0; v < count; ++v) {
            const double fraction =
                field(compositionI,compositionJ,compositionK,v)
                / referenceDensity;
            if (!std::isfinite(fraction) || fraction < 0.0) {
                throw std::runtime_error(
                    "FluidStateModel boundary composition contains an invalid partial density.");
            }
            field(i,j,k,v) = targetDensity*fraction;
        }
    }

    void applyFluidStateModelDensity(Field& field) const {
        const int count = field.stateModel()->densityVariableCount();
        for (const auto& bc : config_.density) {
            // A one-density PerfectGas FluidStateModel has the same conservative
            // density variable as the established ILW kernel.  Reuse that
            // kernel so binding thermodynamics does not alter the boundary
            // reconstruction or its stage/order.
            if (count == 1) {
                SF::Boundary::update<double>(
                    field, std::vector<BCSetting<double>>{bc}, RHO,
                    config_.reconstructionFor(bc.name),traces_.edges);
                continue;
            }
            if (bc.type != FIXED_VALUE) {
                const std::vector<BCSetting<double>> one{bc};
                for (int v = 0; v < count; ++v)
                    SF::Boundary::update<double>(field, one, v);
                continue;
            }
            forBoundarySettingPoints(
                field, bc, [&](int i, int j, int k, int axis) {
                    setTotalDensityFromComposition(
                        field, i,j,k, i,j,k, bc.value);
                    auto applyFixed = [&](int gi, int gj, int gk,
                                          int ri, int rj, int rk) {
                        const double reflectedDensity =
                            2.0*bc.value-densityAt(field,ri,rj,rk);
                        setTotalDensityFromComposition(
                            field, gi,gj,gk, ri,rj,rk,
                            reflectedDensity);
                    };
                    forBoundaryGhostsAlongAxis(
                        field, i,j,k, axis, applyFixed);
                });
        }
    }

    /// @brief 根据BC配置声明真实物理边界求解mask。
    /// @param field 将被写入mask的Field。
    void markSolverBoundaryMask(Field& field) const {
        field.clearSolverBoundaryMask();
        for(const auto& bc:config_.characteristics) field.markSolverBoundarySet(bc.name);
        for(const auto& bc:config_.fixedStates) field.markSolverBoundarySet(bc.name);
        auto mark = [&](const auto& bc) {
            if (bc.type == EMPTY) return;
            const auto& sets = field.getAllSets();
            if (sets.find(bc.name) != sets.end()) {
                field.markSolverBoundarySet(bc.name);
            }
        };
        for (const auto& bc : config_.density) {
            mark(bc);
        }
        for (const auto& bc : config_.velocity) {
            mark(bc);
        }
        for (const auto& bc : config_.pressure) {
            mark(bc);
        }
        for (const auto& bc : config_.thermal) {
            if (bc.type == ThermalBCType::Empty) continue;
            const auto& sets = field.getAllSets();
            if (sets.find(bc.name) != sets.end()) {
                field.markSolverBoundarySet(bc.name);
            }
        }
    }

    FDM::BoundaryConfig config_;
    Characteristic::Binding traces_;
    std::vector<FixedState::Node> fixedStates_;
    std::vector<PlaneWall> walls_;
};

} // namespace SF::Boundary
