/// @file
/// @brief 把分相耦合预制展开为有序的方程调用、循环和提交。

#pragma once
#include "SF_couplingPreset.h"
#include "SF_methodObjects.h"
namespace SF::System {
/// @brief 显式 coupling preset -> 通用 EquationCall/Loop/Commit；无 runtime OpIds。
void applyEulerianExecution(ExecutionProgram& program,std::vector<NumericalBinding>& bindings,
    const CouplingPresetRequest& request);
/// @brief 编译逐相数学方法；运行实现共用现有专用 backend。
std::optional<CompiledEquationCall> compileEulerianMethod(const ExecutableEquationSystem& system,
        const EquationCall& call,const NumericalBinding& binding);
}
