/// @file
/// @brief 编译水平集方程和相关数值操作。

#pragma once
#include "SF_methodObjects.h"
namespace SF::System {
/// @brief 仅在方法不匹配时返回空值。已选方法的契约错误直接报错。
std::optional<CompiledEquationCall> compileLevelSetMethod(const ExecutableEquationSystem& system,
        const EquationCall& call,const NumericalBinding& binding);
}
