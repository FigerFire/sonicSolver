#pragma once

/// @file SF_numericalCompiler.h
/// @brief 将 executable mathematical terms 绑定到 built-in numerical recipes。

#include "SF_numericalSystem.h"
#include "SF_termProviderCatalog.h"
#include "SF_methodObjects.h"
#include "SF_runtimeRequirements.h"

#include <vector>

namespace SF::System::NumericalCompiler {

/// @brief 根据已选空间项冻结公共边界选择，仅为实际守恒装配绑定近壁通量与物性投影。
/// @param[in,out] system 已编译的操作和响应。写入公共边界选择，更新模板宽度和可选守恒输入。
/// @param[in] parallel,sourceMeshes 分区选择和源网格个数。区分同一网格切分与多源区，几何仍须在绑定时核对。
/// @param[in] runtime 仅按实际操作绑定提取守恒装配及其压力校正所需参数。
/// @param[in] execution 读取实际空间调用的方程契约，核对整域边界方法的数学前提。
void resolveSpatialInputs(const FDM::SolverConfig&,CompiledNumericalSystem& system,
                          bool parallel,std::size_t sourceMeshes,const RuntimeRequirements& runtime,
                          const CompiledExecutionProgram& execution);
const ConservativeExecutionInputs& requireConservativeInputs(const CompiledNumericalSystem&);
/// @brief 编译一个已经定位并解析了 STATE 输入的 HOW 叶节点。保留调用身份及局部效果。
/// @param[in] how 当前调用所在的有序调用表，仅读取同一区间的上下游次序，无指针逃逸。
CompiledEquationCall compileCall(const ExecutableEquationSystem&,const StateRegistry&,
    const ExecutionScope&,const std::vector<NumericalBinding>&,
    const CompiledTimeRecipe*,const std::vector<EquationCall*>& how);

/// @brief 为每次调用绑定其实际消费的算子，并汇总工作区及 halo 需求。
/// @param[in] equations 当前可执行的数学描述。
/// @param[in,out] program 在已有 HOW 调用上记录该次空间 lowering 绑定的实现。
/// @param[in] recipes 所选空间离散配方，未绑定项保持为空。
/// @param[in] catalog 可用于这些项的实现。
/// @param[in] time 由已解析系统唯一时间选择生成的只读阶段系数。
/// @param[in] bindings 方程算子位置的选择，调用处的选择可覆盖相同位置。
/// @return 含方法、算子及资源需求的数值系统。未被消费的显式选择会报错。
CompiledNumericalSystem compile(
    const ExecutableEquationSystem& equations,
    CompiledExecutionProgram& program,
    const FDM::NumericalRecipeSet& recipes,
    const TermProviderCatalog& catalog,
    const CompiledTimeRecipe& time,
    const std::vector<FormulaOperatorBinding>& bindings = {});

const FDM::TermRecipe& requireUniqueRecipe(
    const CompiledNumericalSystem& system, FDM::TermRole role);
const FDM::TermRecipe* findUniqueRecipe(
    const CompiledNumericalSystem& system, FDM::TermRole role);

} // namespace SF::System::NumericalCompiler
