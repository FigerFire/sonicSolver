#pragma once

/// @file SF_systemBuilder.h
/// @brief 从冻结配置构造 ResolvedSimulationSystem。

#include "core/interfaces/SF_buildCapabilities.h"
#include "SF_resolvedSimulationSystem.h"

namespace SF::System {

/// @brief 从四轴声明生成计划和运行需求，不访问物理场。
/// @param[in] capabilities 由应用层提供的当前二进制编译能力，独立于算例选择。
/// @return 已编译系统。缺少后端时保留计划和阻断原因，执行前必须确认报告可运行。
ResolvedSimulationSystem build(
    ResolvedSimulationSystem declared,
    ExecutionProgram execution, NumericalSelection which,
    bool parallel, const BuildCapabilities& capabilities, bool singleFluidPatch=false);

} // namespace SF::System
