/// @file
/// @brief 把 IBM 约束和边界准备所需的运行资源接到计划已选的操作。

#pragma once
#include "core/interfaces/SF_solverStepper.h"
#include "solver/run/SF_planExecutor.h"
#include "solver/system/SF_runtimeRequirements.h"
namespace SF::SolverAlgorithm {
void bindImmersedOperations(Run::OpRegistry&, const System::RuntimeRequirements&,
    const System::CompiledSolvePlan&, const FDM::PressureCorrectionConfig&,double pressureGamma, State::StateBundle&,
    const FDM::SolverServices&, FDM::ImmersedConstraintResult&,
    std::function<void(const std::vector<Field*>&,double,double)> prepareBoundary);
}
