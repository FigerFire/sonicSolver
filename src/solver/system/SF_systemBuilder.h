#pragma once

/// @file SF_systemBuilder.h
/// @brief 从冻结配置构造 ResolvedSimulationSystem。

#include "core/interfaces/SF_buildCapabilities.h"
#include "SF_resolvedSimulationSystem.h"

namespace SF::System {

ResolvedSimulationSystem build(
    ResolvedSimulationSystem declared,
    ExecutionProgram execution, NumericalSelection which,
    bool parallel, const BuildCapabilities& capabilities, bool singleFluidPatch=false);

} // namespace SF::System
