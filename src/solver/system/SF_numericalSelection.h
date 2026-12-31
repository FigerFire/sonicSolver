/// @file
/// @brief 解析每次方程调用实际选用的 WHICH 绑定。

#pragma once
#include "SF_numericalSystem.h"
#include "SF_termProviderCatalog.h"
#include "core/system/SF_numericalBinding.h"
#include "core/system/SF_solveProgram.h"
namespace SF::System {
/// Composed WHICH; immutable input to binding/lowering. No execution topology.
struct NumericalSelection {
    std::vector<NumericalBinding> bindings;
    FDM::TimeRecipe timeRecipe;
    FDM::NumericalRecipeSet recipes;
    /// @brief 未显式声明离散时的既有配置默认；仅实际 spatial consumer 才会选用。
    std::optional<FDM::TermRecipe> defaultDiffusion;
    TimeStepPolicy dt;
    std::shared_ptr<const FDM::ImmiscibleInput> immiscible;
    std::shared_ptr<const FDM::ParticleInput> particles;
    std::shared_ptr<const FDM::ElectricInput> electric;
    std::shared_ptr<const FDM::AxialMagneticsInput> axialMagnetics;
    CompiledPhaseTransport phaseTransport;
    std::optional<PressureNumericalConfig> pressureOperator;
    std::optional<PhaseNumericalConfig> phaseOperator;
    std::vector<SourceTermProviderDescriptor> termProviders;
    std::vector<FormulaOperatorBinding> operatorBindings;
};
/// @brief 一个 occurrence 的有效 WHICH；来源独立于实际数值匹配。
struct ResolvedBinding { NumericalBinding value;std::vector<Provenance> origins; };
/// @brief 检查 WHICH 的作用域；整体块只匹配实际步骤。
bool appliesToCall(const NumericalBinding&,const EquationCall&,bool block);
ResolvedBinding resolveNumerics(const EquationCall&,const std::vector<NumericalBinding>&,bool block=false,const ExecutableEquationSystem* system=nullptr);
/// Builtin numerical defaults are composed before compilation begins.
NumericalSelection selectNumerics(const FDM::SolverConfig&, std::vector<NumericalBinding>,
    std::vector<SourceTermProviderDescriptor>);
}

