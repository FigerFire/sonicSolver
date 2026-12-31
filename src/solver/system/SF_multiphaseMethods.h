/// @file
/// @brief 编译多相平衡方程的数值实现与绑定条件。

#pragma once
#include "SF_methodObjects.h"
namespace SF::System {
/// @brief 仅在方法不匹配时返回空值。已选方法的契约错误直接报错。
std::optional<CompiledEquationCall> compileMultiphaseMethod(const ExecutableEquationSystem& system,
        const EquationCall& call,const NumericalBinding& binding);
}
