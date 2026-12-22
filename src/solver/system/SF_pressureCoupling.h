#pragma once

/// @file SF_pressureCoupling.h
/// @brief Pressure coupling contributes mathematics, generic HOW and independent WHICH.
/// Single-fluid and Eulerian counts/order live only in their native HOW.

#include "SF_couplingPreset.h"
#include "core/system/SF_solveProgram.h"
#include "core/config/types/SF_pressureConfigTypes.h"

#include <string>
#include <vector>

namespace SF::System {
struct CompiledNumericalSystem;
struct CompiledSolvePlan;

/// @brief 以一次完整的预测、校正和可选松弛作为阶段内的约束求解。
/// @param[in,out] program 保留用户 HOW 与原始调用顺序，写入由现有计划执行器读取的 temporalRoot。
/// @param[in] numerics 已编译的响应、压力算子及唯一时间配方。时钟和物理步快照位于阶段循环外。
void compileProjectionStages(CompiledExecutionProgram& program,const CompiledNumericalSystem& numerics);

/// @brief 恒密度压力的过程/资源能力；消费已编译数学，不遍历动量 AST 或重选离散。
std::string validatePressureProgram(const ExecutableEquationSystem&,
    const CompiledNumericalSystem&,const CompiledSolvePlan&);

/// @brief 已有预测器的表示；不从 equation/occurrence 名称推断存储或算法。
enum class PressurePredictorKind { Velocity, ConservativeMomentum };
/// @brief 方法输入引用同一 WHAT/HOW 对象；只在 composition 时使用，不拥有状态。
struct PressureCouplingInputs {
    EquationCall predictor;
    PressurePredictorKind representation=PressurePredictorKind::Velocity;
    Target predictorTarget;
    std::string predictorOccurrence;
    std::string constraint;
    std::vector<EquationCall> fusedBalances;
    EquationCall fluxPrediction,correction,velocityUpdate,pressureUpdate,fluxUpdate,publication;
    EquationCall relaxation,fluxConsistency,convergence;
};
/// @brief 内置方案的声明默认；显式 C++ 组装可以提供其他 equation/occurrence 引用。
PressureCouplingInputs pressureCouplingInputs(EquationCall predictor,PressurePredictorKind);


/// Single-fluid coupling contributes HOW directly. The
/// EquationMethods, not this tree, supply equation-level numerical leaves.
void applyPressureExecution(ExecutionProgram& program,
                            const CouplingPresetRequest& request,
                            const PressureCouplingInputs& inputs);
/// Independent WHICH contribution; never mutates HOW.
std::vector<NumericalBinding> pressureNumerics(const CouplingPresetRequest& request,
    const PressureCouplingInputs& inputs);

} // namespace SF::System
