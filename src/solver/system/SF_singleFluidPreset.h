#pragma once

/// @file SF_singleFluidPreset.h
/// @brief 内置守恒方程及默认四轴组合；不拥有数值执行。

#include "core/config/SF_equationComposition.h"
#include "SF_equationContribution.h"

namespace SF::System::Preset {

/// @brief 基础套餐的 typed 默认；用户 presence 与覆盖由控制层处理。
EquationCompositionConfig singleFluidDefaults();
/// @brief 直接构造守恒 NS 数学，返回原贡献容器；不分配 STATE 数组。
SystemContribution singleFluidEquations(bool diffusion);

/// @brief 恒密度 NS 速度方程的数学入口。可选项是已赋 occurrence 的黏性表达式。
Equation velocityMomentum(std::string id,FormulaExpr velocity,FormulaExpr pressure,
    FormulaExpr density,std::optional<FormulaExpr> viscous={});
/// @brief 恒密度连续关系。
Equation velocityContinuity(std::string id,FormulaExpr velocity);

/// @brief Install selected physical balances against explicitly selected solution targets.
///
/// WHAT selects balances; STATE supplies writable metadata and default targets.
/// Default HOW occurrences remain separate from the equation AST and its catalog.
void installSingleFluid(
    SystemCompositionBuilder& system,
    bool diffusion,
    const EquationCompositionConfig& composition, bool defaultHow);

} // namespace SF::System::Preset
