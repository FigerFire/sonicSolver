#pragma once

/// @file SF_methodObjects.h
/// @brief 逐调用编译已选方程方法和内置时间配方。HOW 确定调用顺序与目标。

#include "SF_compiledTimeRecipe.h"
#include "core/system/SF_equationIR.h"
#include "core/system/SF_solveProgram.h"

#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace SF::System {

class TermProviderCatalog;
struct FormulaOperatorBinding;
struct CompiledNumericalSystem;
/// @brief 按 WHICH 编译一次方程调用，返回执行方、空间离散和状态契约。未知方法报错。
/// @param[in] how 编译期间的有序调用表，供方法核对同一区间内的版本依赖。
CompiledEquationCall compileDirectEquation(const ExecutableEquationSystem&,
    const EquationCall&,const NumericalBinding&,const std::vector<EquationCall*>& how);

/// @brief 校核已编译方法的过程与布局约束，不重新匹配动量 AST。
std::string validateCompiledConservativeStage(const ExecutableEquationSystem&,const CompiledSolvePlan&);
void validateDirectProgram(const ExecutableEquationSystem&,const CompiledNumericalSystem&,const CompiledSolvePlan&);

/// @brief Compile the selected immutable recipe once, without touching runtime state.
CompiledTimeRecipe compileTimeRecipe(FDM::TimeRecipe selected);

/// @brief Surround HOW-ordered evaluations with the recipe's explicit stage barriers.
SolvePlanNode compileTemporalFragment(const CompiledEquationCall& body,const CompiledTimeRecipe& recipe,
    const std::vector<CompiledMathRef>& calls,const std::vector<TemporalParticipant>& participants,
    const std::vector<SolvePlanNode>& forTimeStep,
    const std::vector<SolvePlanNode>& prefix,const std::vector<SolvePlanNode>& evaluations);
} // namespace SF::System
