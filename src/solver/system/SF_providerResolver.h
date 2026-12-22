#pragma once

/// @file SF_providerResolver.h
/// @brief Compiled operation capability 与现有 numerical provider 的唯一绑定点。

#include "SF_runtimeRequirements.h"
#include "SF_stateRealization.h"
#include "core/interfaces/SF_buildCapabilities.h"

namespace SF::System {

ExecutionCapabilitySignature compileExecutionCapabilities(
    const ExecutableEquationSystem& equations,
    const CompiledSolvePlan* plan = nullptr);

/// Freeze final leaf ownership during compilation; runtime never calls this.
std::vector<ResolvedOperationBinding> compileOperationBindings(
    const ExecutableEquationSystem& equations,
    const CompiledNumericalSystem& numerics,
    CompiledSolvePlan& plan);

RuntimeReport reportOperationBindings(
    const CompiledSolvePlan& plan,
    const std::vector<ResolvedOperationBinding>& bindings);

} // namespace SF::System
