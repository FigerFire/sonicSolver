#pragma once

/// @file SF_resolvedSimulationSystem.h
/// @brief 启动阶段完整解析结果：每一阶段只有一个明确 authority。
///
/// WHAT / HOW / STATE / WHICH / RUNTIME 的分层 value objects 分别位于：
///   - SF_equationIR.h            (WHAT: equations / constraints)
///   - SF_stateRegistry.h         (STATE: base variables)
///   - SF_solveProgram.h         (HOW + distinct compiled plan IR)
///   - SF_numericalSelection.h   (source WHICH), SF_numericalSystem.h (compiled numerics)
///   - SF_runtimeRequirements.h  (RUNTIME: capabilities / requirements)
///   - SF_transformation.h       (raw -> executable transformation IR)
///
/// @par 接口约定
/// 从解析结果中查询同一份程序、所需操作和运行资源。枚举操作集合不包含实际执行或推进时钟的副作用。

#include "SF_caseClassification.h"
#include "SF_configTypes.h"
#include "core/system/SF_equationIR.h"
#include "SF_numericalSystem.h"
#include "SF_numericalSelection.h"
#include "SF_physicsTemplate.h"
#include "SF_runtimeRequirements.h"
#include "core/system/SF_solveProgram.h"
#include "SF_stateRealization.h"
#include "SF_transformation.h"

#include <string>
#include <string_view>
#include <vector>

namespace SF::System {

struct ResolvedSimulationSystem {
    /// @brief 整体时间选择。计划及执行只使用由此编译出的 numericalSystem.time.recipe。
    FDM::TimeRecipe timeRecipe;
    /// @brief STATE role/storage summary; requested views are in compiledProgram.stateViews.
    ///        它不是 solver family，也不选择运行时路径。
    CompiledStateRealization realization;
    /// EXPLAIN-ONLY：不参与执行，也不在 Program 中可见。
    CaseClassification classification;
    RawEquationSystem rawSystem;
    ExecutableEquationSystem executableSystem;
    /// @brief 输入中每次调用的数值选择与出处。编译后不再保留含时间配方的整个选项集。
    std::vector<NumericalBinding> configuredBindings;
    CompiledNumericalSystem numericalSystem;
    std::vector<TransformationRecord> transformations;
    CompiledSolvePlan solvePlan;
    RuntimeRequirements runtime;
};

/// @brief §19 编译产物视图：raw system + transformation history + typed program。
///
/// 与 Program 一样持有引用，只作为 builder 输出的分层观察入口，
/// 不复制任何编译结果，也不重新引入第二份 authority。
struct CompilationResult {
    const RawEquationSystem& raw;
    const std::vector<TransformationRecord>& transformations;
    Program program;
};

/// @brief 借用方程、数值系统、计划及运行需求。视图不得比传入的系统存活更久。
inline Program programOf(const ResolvedSimulationSystem& system) {
    return Program{system.executableSystem, system.numericalSystem,
                   system.solvePlan, system.runtime};
}

/// @brief 借用原始系统、变换记录及编译程序，供解释和检查；不复制或重新编译数学描述。
inline CompilationResult compilationOf(const ResolvedSimulationSystem& system) {
    return CompilationResult{system.rawSystem, system.transformations,
                             programOf(system)};
}

bool hasUnknown(const ResolvedSimulationSystem& system, std::string_view id);
bool hasEquation(const ResolvedSimulationSystem& system, std::string_view id);
bool hasConstraint(const ResolvedSimulationSystem& system, std::string_view id);
bool requiresCapability(
    const ResolvedSimulationSystem& system, std::string_view name);
bool requiresProvider(
    const ResolvedSimulationSystem& system, std::string_view id);
bool requiresRuntimeService(
    const ResolvedSimulationSystem& system, std::string_view id);

} // namespace SF::System
