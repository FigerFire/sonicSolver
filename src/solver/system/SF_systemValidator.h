#pragma once

/// @file SF_systemValidator.h
/// @brief ResolvedSimulationSystem 的引用完整性和 backend 能力校验。

#include "SF_resolvedSimulationSystem.h"

namespace SF::System {

/// @brief 核验空间输入已解析的系统、时间配方、执行计划和能力报告是否一致。
/// @details 引用或所有权契约冲突抛出异常。已报告的后端缺失允许说明，运行入口另核验报告。
void validate(const ResolvedSimulationSystem& system);

} // namespace SF::System
