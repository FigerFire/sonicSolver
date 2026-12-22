#pragma once
#include "core/system/SF_numericalBinding.h"

/// @file SF_termProviderCatalog.h
/// @brief Deterministic numerical-provider selection for compiled equation terms.
///
/// @par 接口约定
/// 目录保存能绑定到实际数学或项的实现。编译期的能力检查不会替用户更换方法，资源绑定与执行是后续步骤。

#include "SF_runtimeRequirements.h"
#include "core/system/SF_sourceProvider.h"

#include <functional>
#include <optional>

namespace SF::System {



/// @brief Resolve occurrence > formula default > global operator default.
const FormulaOperatorBinding* selectFormulaBinding(
    const Equation& formula, const FormulaExpr& expression,
    std::string_view occurrence,
    const std::vector<FormulaOperatorBinding>& bindings);

struct TermProviderDescriptor {
    std::string id;
    std::function<bool(const TermMatchContext&)> match;
    std::optional<FDM::TermRecipe> sourceRecipe;
    std::function<CompiledAcceleration()> compilePrimitiveSource;
    PrimitiveMomentumSpatialTerm primitiveSpatial = nullptr;
    std::string owner = "solver.discretization";
    std::function<ConservativeSourceKernel()> compileConservativeSource;
    std::function<StageConservativeSource(const TermMatchContext&)> compileStageSource;
    /// @brief 数值实现支持的数学身份；matcher继续校验布局/系数/具体结构。
    std::vector<Math::Op> operations;
    std::function<FieldSource(const TermMatchContext&)> compileFieldSource;
    Discretization::CellEquation::GradientKernel gradient=nullptr;
};

struct ResolvedTermProvider {
    std::string id;
    BindingStatus status = BindingStatus::Unsupported;
    std::string reason;
    std::optional<FDM::TermRecipe> recipe;
    CompiledAcceleration primitiveSource;
    ConservativeSourceKernel conservativeSource;
    StageConservativeSource stageSource;
    PrimitiveMomentumSpatialTerm primitiveSpatial = nullptr;
    std::string owner;
    bool compiledDataAvailable = false;
    FieldSource fieldSource;
    Discretization::CellEquation::GradientKernel gradient=nullptr;
};

/// @brief Open registrations; zero/one/multiple matches have explicit outcomes.
class TermProviderCatalog {
public:
    void add(TermProviderDescriptor descriptor);
    void addSource(SourceTermProviderDescriptor descriptor);
    ResolvedTermProvider resolve(const TermMatchContext& context,
        const std::vector<FormulaOperatorBinding>& bindings = {}) const;
    static TermProviderCatalog builtIn();
private:
    std::vector<TermProviderDescriptor> descriptors_;
};

} // namespace SF::System
