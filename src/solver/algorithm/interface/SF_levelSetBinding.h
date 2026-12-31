/// @file
/// @brief 把界面输运阶段与已实现的状态视图、状态发布操作接线。

#pragma once
#include "core/interfaces/SF_solverStepper.h"
#include "solver/run/SF_planExecutor.h"
#include "solver/system/SF_stateRealizer.h"
namespace SF::SolverAlgorithm {
void bindLevelSetOperations(Run::OpRegistry&, const System::CompiledSolvePlan&,
                           State::StateBundle&, const FDM::SolverServices&,
                           System::StateRealization&);
}
