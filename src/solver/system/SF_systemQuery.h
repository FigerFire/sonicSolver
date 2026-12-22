/// @file
/// @brief 按方程或操作标识查询已声明的系统成员。

#pragma once

#include <string_view>

namespace SF {
struct EquationCompositionConfig;

namespace System {
struct RuntimeReport;

/// @brief 按 ID 查询 WHAT 选择列表。
bool usesEquation(const EquationCompositionConfig& composition, std::string_view id);

/// @brief 按 ID 查询编译报告要求的执行操作。
bool hasOperation(const RuntimeReport& runtime, std::string_view id);

} // namespace System
} // namespace SF
