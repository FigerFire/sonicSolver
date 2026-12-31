/// @file SF_systemQuery.h
/// @brief 按方程标识查询输入的 WHAT 选择列表。

#pragma once

#include <string_view>

namespace SF {
struct EquationCompositionConfig;

namespace System {

/// @brief 按 ID 查询 WHAT 选择列表。
bool usesEquation(const EquationCompositionConfig& composition, std::string_view id);

} // namespace System
} // namespace SF
