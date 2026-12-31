/// @file SF_executionContract.h
/// @brief 校验调用位置、系数发布、方程覆盖及状态版本之间的数据依赖。

#pragma once
#include "core/system/SF_solveProgram.h"
namespace SF::System {
/// Move contributions to their declared scope before resolving STATE inputs.
void placeDefaultScopes(const ExecutionProgram& program,ExecutionScope& root);
/// Order default siblings using compiled ports and keep the flat occurrence list in tree order.
void orderDefaultCalls(const ExecutionProgram&,const StateRegistry&,CompiledExecutionProgram&);
void validatePlacement(const ExecutionProgram& program,const ExecutionScope& root);
/// @brief 将已选择 provider 的版本能力与唯一发布者冻结为读取契约。
void bindCoefficientContracts(const StateRegistry&,CompiledExecutionProgram&);
/// @brief Runtime 只核对冻结契约，不重选发布者或版本。
void validateCoefficientContracts(const CompiledExecutionProgram&);
/// @brief Compiler 同时核对物理符号身份与发布/消费完整性。
void validateCoefficientContracts(const StateRegistry&,const CompiledExecutionProgram&);
/// @brief 只接受实际调用、显式数学成员与已核验的输入式。共用约束本身不构成消费。
/// @return 指向只读编译程序中调用的指针，寿命不超过该程序。查询的方程必须已注册。
std::vector<const CompiledEquationCall*> equationConsumers(
    const ExecutableEquationSystem&,const CompiledExecutionProgram&,std::string_view equation);
/// @brief 只读查询实际 Plan leaves；保留融合/约束实现关系，不创建第二份计划。
std::vector<const SolvePlanNode*> equationOperations(
    const ExecutableEquationSystem&,const CompiledSolvePlan&,std::string_view equation);
/// @brief 拒绝活动数学无编译去向、悬空约束/融合引用；Unsupported 保留阻断说明。
void validateMathematicalCoverage(const ExecutableEquationSystem&,const CompiledSolvePlan&,bool runnable);
struct CompiledNumericalSystem;
/// @brief 冻结后的普通输运相容性检查。调度、共享端口和目标写入均以实际计划为准。
void validateScalarExecution(const ExecutableEquationSystem&,const CompiledNumericalSystem&,const CompiledSolvePlan&);
void validateDataFlow(const StateRegistry& state,const CompiledExecutionProgram& program);
std::string missingCapability(const CompiledExecutionProgram& program,
    const std::vector<std::string>& context,const CompiledEquationCall& consumer,
    const std::vector<CapabilityBinding>& boundContext={});
}
