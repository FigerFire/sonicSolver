#pragma once

/// @file SF_providerResolver.h
/// @brief Compiled operation capability 与现有 numerical provider 的唯一绑定点。

#include "SF_runtimeRequirements.h"

namespace SF::System {

/// @brief 按实际计划检查叶子操作与所选实现，包括重复作用域内预测和校正的完整性。
/// @return 编译得到的操作绑定和未满足原因。只读计划，运行期不重新选择方法。
std::vector<ResolvedOperationBinding> compileOperationBindings(
    const ExecutableEquationSystem& equations,
    const CompiledNumericalSystem& numerics,
    const CompiledSolvePlan& plan);

RuntimeReport reportOperationBindings(
    const CompiledSolvePlan& plan,
    const std::vector<ResolvedOperationBinding>& bindings);

} // namespace SF::System
