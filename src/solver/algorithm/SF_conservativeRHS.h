#pragma once

/// @file SF_conservativeRHS.h
/// @brief Density-based single/multi patch 共用的 stage RHS 契约。

#include "SF_applicator.h"
#include "SF_config.h"
#include "core/interfaces/SF_solverStepper.h"
#include "core/state/SF_state.h"
#include "solver/equation/compressible/SF_compressible.h"
#include "solver/algorithm/SF_patchWorkspace.h"

#include <vector>

namespace SF::System { struct CompiledNumericalSystem; }

namespace SF::SolverAlgorithm::ConservativeRHS {

/// @brief 步长估计和面通量借用同一 patch 的输运模型，服务对象持有其生命周期。
const FDM::ITransportModel* transportFor(const Field&,const FDM::SolverServices&);

/// @brief 检查 FDWENO、分侧边界或凸限制所需的均匀 Cartesian 度量。
/// @details 凸限制还要求方向面积与体积之比匹配间距，滑移半体积切向按未裁切面积核对。
void validateConvectionGeometry(const State::StateBundle& state,
                                const System::CompiledNumericalSystem& numericalSystem);

void validateTimestepState(
    const State::StateBundle& state,
    const System::CompiledNumericalSystem& numericalSystem);

/// @brief 根据阶段边界和邻区就绪的守恒量装配各块的通量和强残差。
/// @param[in,out] workspaces 与 fields 同序。运行环境完成规范面 COPY 和残差 SUM 后，
/// 普通点的局部值与共享点的汇总值一起发布，供本阶段一次推进或快照读取。
/// @param[in] stageTime 本阶段求值时刻（秒），不提交物理时钟。
/// @throws std::domain_error 启用凸限制时，实际装配的前向 Euler 候选不可行。
void assembleAllPatches(
    const std::vector<Field*>& fields,
    std::vector<PatchWorkspace>& workspaces,
    const System::CompiledNumericalSystem& numericalSystem,
    const std::vector<System::ConservativeSourceKernel>& boundSources,
    SF::Equation::Compressible::System& equations,
    State::StateBundle& state,
    FDM::SolverServices& services,
    double stageTime);

void publishIntegratedState(
    const std::vector<Field*>& fields,
    const State::StateBundle& state,
    FDM::SolverServices& services);

void publishCorrectedConservativeState(
    bool wroteConservativeState,
    FDM::SolverServices& services);

void validateStateClosure(
    const std::vector<Field*>& fields,
    const State::StateBundle& state,
    FDM::SolverServices& services,
    const char* stage,
    bool labelPatches);

} // namespace SF::SolverAlgorithm::ConservativeRHS
