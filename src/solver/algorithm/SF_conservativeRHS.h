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

/// @brief 检查已选择对流内核的几何支持范围。
/// @brief 检查依赖均匀 Cartesian 网格的 FDWENO 或分侧边界支撑所用的坐标、Jacobian 和面余因子。
void validateConvectionGeometry(const State::StateBundle& state,
                                const System::CompiledNumericalSystem& numericalSystem);

void validateTimestepState(
    const State::StateBundle& state,
    const System::CompiledNumericalSystem& numericalSystem);

/// @brief 装配已准备好边界和 halo 的守恒状态。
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
