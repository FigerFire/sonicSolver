#pragma once
/// @file SF_lowering.h
/// @brief 唯一四轴编译协调入口；普通函数，无场数组、clock 或运行时生命周期。
#include "SF_methodObjects.h"
#include "SF_numericalSelection.h"
#include "SF_resolvedSimulationSystem.h"
namespace SF::System::Lowering {
/// @brief 解析全部显式四轴输入，调用已选实现并冻结调用、资源需求和控制流。
/// @param[in] selected 同一份 WHICH 的调用绑定和跨调用离散选择。先建立工作区生产与消费关系，再排序。
CompiledExecutionProgram compileProgram(const ExecutableEquationSystem&,const StateRegistry&,
    const ExecutionProgram&,const NumericalSelection& selected,
    const CompiledTimeRecipe* = nullptr,bool standaloneStages=false);
/// @brief 生产组合的最终协调；空间 lowering 与 runtime 能力均消费同一编译结果。
/// @param[in,out] system 从已选的 timeRecipe 生成阶段系数，在原有方程上冻结计划、数值绑定和能力报告。
/// @param[in,out] selected 编译期 WHICH 输入。仅在实际扩散项需要时补入已声明的默认方法。
void compileSystem(ResolvedSimulationSystem& system,const ExecutionProgram&,NumericalSelection& selected,bool standaloneStages=false);
/// @brief 校验冻结的 temporal 拓扑，不执行 stage、不选择方法。
std::string validateTemporalPlan(const CompiledSolvePlan&,int stages);
}
