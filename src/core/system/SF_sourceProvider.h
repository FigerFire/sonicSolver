#pragma once

/// @file SF_sourceProvider.h
/// @brief Model-owned, solver-independent source term registration value.

#include "core/interfaces/SF_termKernel.h"
#include "core/system/SF_formula.h"
#include "core/config/SF_configTypes.h"

#include <functional>
#include <optional>
#include <string>

namespace SF::System {
class StateRegistry;

struct TermMatchContext {
    const Equation& formula;
    const FormulaExpr& expression;
    std::string_view occurrence;
    std::string_view output;
    std::string_view equationMethod;
    const FDM::TermRecipe* selectedRecipe = nullptr;
    const StateRegistry* state=nullptr;
    const std::vector<StateUse>* inputs=nullptr;
    /// @brief 行角色、模型贡献的实际项及后端输出都吻合时才接受这个核。
    bool matchesSource(SourceBalance balance,std::string_view term,std::string_view target) const {
        return formula.sourceBalance==balance && output==target && expression.occurrence()==term
            && expression.operation()==Math::Op::Source && expression.arguments().size()==1
            && expression.arguments().front().kind()==FormulaExpr::Kind::Symbol
            && expression.arguments().front().name()==term;
    }
};

/// @brief A model supplies a matcher, recipe, and value-owning kernel factories.
struct SourceTermProviderDescriptor {
    std::string id;
    std::function<bool(const TermMatchContext&)> match;
    std::optional<FDM::TermRecipe> sourceRecipe;
    std::function<CompiledAcceleration()> compilePrimitiveSource;
    std::string owner;
    std::function<ConservativeSourceKernel()> compileConservativeSource;
};

} // namespace SF::System
