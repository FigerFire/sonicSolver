#pragma once

/// @file SF_systemContribution.h
/// @brief Model 对方程/约束/闭合/执行策略的中立值贡献。
///
/// @par 接口约定
/// 贡献先写入组合描述，供随后解析数学、状态和方法引用。登记源项或边界闭合不会立即执行该数学操作。

#include "core/system/SF_equationIR.h"
#include "core/system/SF_solveProgram.h"
#include "core/system/SF_transformationTypes.h"

#include <optional>
#include <utility>

namespace SF::System {

/// @brief 对一个指定方程的 RHS 追加项，或替换一个既有 occurrence。
struct EquationTermContribution {
    std::string equation;
    FormulaExpr expression;
    std::string replaceOccurrence;
    /// @brief 替换只能占用所声明的原算子位置。
    std::optional<Math::Op> replacedOperator;
};

struct ContributionProviderRequirement {
    std::string id;
    std::string responsibility;
};

/// @brief Model 只产生值；solver/system compiler 负责验证并并入 raw system。
class SystemContribution {
public:
    SystemContribution() = default;
    std::vector<ResidualDefinition> residuals;
    void recordContribution(std::string module, std::string name,std::string instance={}) {
        const auto id=instance.empty()?module:module+"@"+instance;
        records.push_back({id,std::move(name),{},std::move(module)});
    }
    void addState(StateSymbol value) { states.push_back(std::move(value)); }
    void requireState(std::string id) { requiredStates.push_back(std::move(id)); }
    /// @brief 注册与用户输入共用的数学 AST。
    void addEquation(Equation value) { registeredEquations.push_back(std::move(value)); }
    void appendTerm(std::string equation,FormulaExpr term) {
        terms.push_back({std::move(equation),std::move(term),{},std::nullopt});
    }
    /// @brief 指定原算子，替代项可将原 occurrence 绑定在自己的内层算子上。
    void replaceTerm(std::string equation,std::string occurrence,Math::Op replaced,FormulaExpr term) {
        if(occurrence.empty())throw std::runtime_error("Replacement needs an operator occurrence: "+equation);
        terms.push_back({std::move(equation),std::move(term),std::move(occurrence),replaced});
    }
    void addConstraint(ConstraintDescriptor value) { constraints.push_back(std::move(value)); }
    void addBoundaryClosure(BoundaryClosureContract value) { boundaryClosures.push_back(std::move(value)); }
    void addClosure(std::string value,std::vector<std::string> equations={},std::vector<std::string> states={},std::vector<std::string> outputs={}) {
        closures.push_back({std::move(value),std::move(equations),std::move(states),{},std::move(outputs)});
    }
    void requireProvider(std::string id,std::string responsibility) {
        providerRequirements.push_back({std::move(id),std::move(responsibility)});
    }
    void addDependency(std::string value) { dependencies.push_back(std::move(value)); }
    void requestTransformation(TransformationDescriptor value) {
        transformations.push_back(std::move(value));
    }
    /// @brief Modules contribute scope-local calls and numerical defaults independently.
    void addExecution(ExecutionScope value) { execution.push_back(std::move(value)); }
    void bindNumerics(NumericalBinding value) { numerics.push_back(std::move(value)); }
    /// @brief 模块与用户通过相同 STATE 调用契约声明版本，不改变 HOW 顺序。
    void bindInputs(CallInputs value) { callInputs.push_back(std::move(value)); }
    /// @brief Migration boundary: declarations whose legacy backend still owns local topology.
    std::optional<FDM::ImmersedAlgorithmDescriptor> immersed;
    std::vector<PlacementRequirement> placement;
    std::vector<ExecutionScope> execution;
    std::vector<NumericalBinding> numerics;
    std::vector<CallInputs> callInputs;

    std::vector<ContributionRecord> records;
    std::vector<StateSymbol> states;
    std::vector<std::string> requiredStates;
    std::vector<Equation> registeredEquations;
    std::vector<EquationTermContribution> terms;
    std::vector<ConstraintDescriptor> constraints;
    std::vector<BoundaryClosureContract> boundaryClosures;
    std::vector<ClosureDescriptor> closures;
    std::vector<ContributionProviderRequirement> providerRequirements;
    std::vector<std::string> dependencies;
    std::vector<TransformationDescriptor> transformations;

};

} // namespace SF::System
