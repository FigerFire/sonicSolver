/// @file
/// @brief 针对 HOW 目标分解局部仿射等式，生成系数和状态读取契约。

#pragma once
#include "SF_methodObjects.h"
#include "solver/discretization/SF_formulaOperator.h"
namespace SF::System {
/// @brief 针对HOW目标的局部仿射数值实现；WHAT仍保存原等式。
struct CompiledAffineEquation {
    WorkspaceBoundary boundaryPreparation=WorkspaceBoundary::None;
    FormulaValueKernel coefficient,remainder;
};
/// @brief 以 A*target+R 分解局部残量，冻结结果发布动作。
CompiledEquationCall compileLocalAffine(const ExecutableEquationSystem&,const EquationCall&,const NumericalBinding&);
}

namespace SF::SolverAlgorithm {
/// @brief 为所选方法接线一次已编译调用。
BoundEquation bindAffine(const EquationBindingInput&);
}
