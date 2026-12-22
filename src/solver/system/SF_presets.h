#pragma once

/// @file SF_presets.h
/// @brief COMPOSE — built-in 物理方程 bundle 贡献入口。
///
/// equation/state 与默认 occurrences/bindings 显式贡献；coupling topology、time recipe
/// 由独立请求决定。

#include "core/config/SF_equationComposition.h"
#include "SF_equationContribution.h"
#include "core/system/SF_equationIR.h"

#include <string>
#include <vector>

namespace SF::System::Compose {

/// @brief 根据已选 STATE 将整面定值速度或定压开口展开为黏性相容闭合贡献。
/// @details 给定速度时求物理边界压力或完整热力学状态。定压开口在速度零梯度下求速度迹及外压。
/// 将读写和局部配方加入声明，运动黏度和压力响应在逐调用编译时核对，不创建时间参与者。
void addPlaneWalls(SystemCompositionBuilder&,const FDM::SolverConfig&,const StateRegistry&);

void addFluidDeclarations(SystemCompositionBuilder& declarations, const EquationCompositionConfig& what,
        const FDM::SolverConfig& solver, bool defaultHow, StateRegistry& state);
void declareThermodynamics(SystemCompositionBuilder& builtin,
        const std::shared_ptr<const ThermophysicalContract>& selected, CaseClassification& classification);

/// @brief 默认恒密度 NS 动量方程与黏性 occurrence，由控制声明共享。
inline constexpr char pressureMomentumEquation[]="momentum";
inline constexpr char pressureMomentumDiffusion[]="momentum.diffusion";

/// @brief rho = rho0 的连续方程 + 动量方程 + div(U)=0 约束。
void addConstantDensityFluid(
    SystemCompositionBuilder& system,
    const EquationCompositionConfig& what, const ThermoDynamicsSelection& thermo,
    bool includeDiffusion, double dynamicViscosity);

/// @brief Eulerian-Eulerian 逐相方程 pack 与共享压力/体积分数约束。
void addEulerianEulerianTemplate(
    SystemCompositionBuilder& system, ResolvedSimulationSystem& resolved,
    const std::vector<std::string>& names,const std::string& referencePhase);

} // namespace SF::System::Compose
