/// @file SF_equationContribution.cpp
/// @brief Unified system composition 与显式 modification 语义。

#include "SF_equationContribution.h"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace SF::System {

SystemCompositionBuilder::SystemCompositionBuilder(
        RawEquationSystem& system,
        std::vector<TransformationDescriptor>& transformations,
        Provenance origin)
    : system_(system),
      transformations_(transformations),
      origin_(std::move(origin)) {}

void SystemCompositionBuilder::recordContribution(
        std::string id, std::string name,std::string module) {
    if (id.empty()) throw std::runtime_error("System contribution requires an id.");
    const auto duplicate = std::find_if(
        system_.contributions.begin(),system_.contributions.end(),
        [&](const ContributionRecord& item) { return item.id == id; });
    if (duplicate != system_.contributions.end()) {
        throw std::runtime_error("Duplicate system contribution '"+id+"'.");
    }
    if (module.empty()) module=id;
    system_.contributions.push_back({std::move(id),std::move(name),origin_,std::move(module)});
}

void SystemCompositionBuilder::addState(StateSymbol unknown) {
    if (unknown.id.empty()) throw std::runtime_error("Unknown contribution requires an id.");
    if (hasUnknown(system_,unknown.id)) {
        throw std::runtime_error("Duplicate unknown contribution '"+unknown.id+"': "+system_.state.at(unknown.id).origin.source+" and "+origin_.source);
    }
    if(unknown.origin.source.empty())unknown.origin = origin_;
    system_.state.add(std::move(unknown));
}

void SystemCompositionBuilder::addEquation(Equation equation) {
    if (system_.registry.contains(equation.id))
        throw std::runtime_error("Duplicate equation contribution '"+equation.id+"': "+system_.registry.at(equation.id).origin.source+" and "+origin_.source);
    system_.state.validateSymbols(equation.lhs);system_.state.validateSymbols(equation.rhs);
    if(equation.origin.source.empty())equation.origin=origin_;
    system_.registry.add(std::move(equation));
}

void SystemCompositionBuilder::addConstraint(ConstraintDescriptor constraint) {
    if (hasConstraint(system_,constraint.id)) {
        throw std::runtime_error(
            "Duplicate constraint contribution '"+constraint.id+"'.");
    }
    constraint.origin = origin_;
    system_.constraints.push_back(std::move(constraint));
}

void SystemCompositionBuilder::addClosure(std::string closure,
        std::vector<std::string> equations,std::vector<std::string> states,std::vector<std::string> outputs) {
    if (closure.empty()) throw std::runtime_error("Closure contribution is empty.");
    if (std::any_of(system_.closures.begin(),system_.closures.end(),[&](const auto& item) { return item.description==closure; }))
        throw std::runtime_error("Duplicate closure contribution: "+closure);
    for (const auto& output:outputs) {
        if (output.empty() || std::count(outputs.begin(),outputs.end(),output)!=1)
            throw std::runtime_error("Invalid closure output: "+output+" from "+origin_.source);
        for (const auto& previous:system_.closures)
            if (std::find(previous.outputs.begin(),previous.outputs.end(),output)!=previous.outputs.end())
                throw std::runtime_error("Conflicting closure owner for '"+output+"': "+previous.origin.source+" and "+origin_.source);
    }
    system_.closures.push_back({std::move(closure),std::move(equations),std::move(states),origin_,std::move(outputs)});
}

void SystemCompositionBuilder::addDependency(std::string dependency) {
    if (dependency.empty()) throw std::runtime_error("Dependency contribution is empty.");
    system_.dependencies.push_back(std::move(dependency));
}

bool SystemCompositionBuilder::requestsTransformation(
        std::string_view id) const {
    return std::any_of(
        transformations_.begin(),transformations_.end(),
        [&](const TransformationDescriptor& descriptor) {
            return descriptor.id == id;
        });
}

void SystemCompositionBuilder::requestTransformation(
        TransformationDescriptor descriptor) {
    if (descriptor.id.empty()) {
        throw std::runtime_error("Transformation request requires an id.");
    }
    descriptor.origin = origin_;
    transformations_.push_back(std::move(descriptor));
}

void SystemCompositionBuilder::applyContribution(SystemContribution contribution) {
    const auto parentOrigin=origin_;
    if (!contribution.records.empty()) {
        origin_.source+=" /";
        for (const auto& record:contribution.records) origin_.source+=" "+record.id;
    }
    for (auto& record : contribution.records) {
        recordContribution(std::move(record.id),std::move(record.name),std::move(record.module));
    }
    if (contribution.immersed) {
        if (system_.immersed) throw std::runtime_error("Duplicate resolved immersed port selection.");
        system_.immersed=contribution.immersed;
    }
    residuals.insert(residuals.end(),contribution.residuals.begin(),contribution.residuals.end());
    placement.insert(placement.end(),contribution.placement.begin(),contribution.placement.end());
    for (auto& node:contribution.execution) {
        node.origin=origin_; execution.push_back(std::move(node));
    }
    for (auto& binding:contribution.numerics) {binding.origin=origin_;numerics.push_back(std::move(binding));}
    for (auto& unknown : contribution.states) addState(std::move(unknown));
    for(auto& inputs:contribution.callInputs)bindInputs(std::move(inputs));
    for (auto& id:contribution.requiredStates) requireState(std::move(id));
    for (auto& formula:contribution.registeredEquations) addEquation(std::move(formula));
    for (auto& term:contribution.terms)
        terms_.push_back({std::move(term),origin_});
    for (auto& constraint : contribution.constraints) addConstraint(std::move(constraint));
    for (auto& closure : contribution.boundaryClosures) {
        if (closure.id.empty() || closure.provider.empty() || closure.reads.empty()
            || closure.writes.empty() || closure.order.empty())
            throw std::runtime_error("Incomplete boundary closure contract.");
        if (std::any_of(system_.boundaryClosures.begin(),system_.boundaryClosures.end(),
            [&](const auto& previous) { return previous.id==closure.id; }))
            throw std::runtime_error("Duplicate boundary closure contract: "+closure.id);
        closure.origin=origin_;
        system_.boundaryClosures.push_back(std::move(closure));
    }
    for (auto& closure : contribution.closures)
        addClosure(std::move(closure.description),std::move(closure.equations),std::move(closure.states),std::move(closure.outputs));
    for (auto& dependency : contribution.dependencies) addDependency(std::move(dependency));
    for (auto& descriptor : contribution.transformations) {
        requestTransformation(std::move(descriptor));
    }
    origin_=parentOrigin;
}

void SystemCompositionBuilder::finalizeMathematics() {
    for (const auto& pending:terms_) {
        const auto& term=pending.first;
        const auto& origin=pending.second;
        if(!system_.registry.contains(term.equation)) {
            if(!term.replaceOccurrence.empty())
                throw std::runtime_error("Missing equation for mathematical replacement: "+term.equation+" / "+term.replaceOccurrence);
            throw std::runtime_error("Source contribution has no registered target equation: "+term.equation+" from "+origin.source);
        }
        auto equation=system_.registry.at(term.equation);
        const auto identity=canonicalFormula(Equation{{},FormulaExpr::constantValue(0),term.expression,{}});
        const bool replacement=!term.replaceOccurrence.empty();
        if(!replacement) {
            equation.rhs=FormulaExpr::add(std::move(equation.rhs),term.expression);
        } else {
            int count=0;
            const auto replace=[&](const auto& self,const FormulaExpr& expression)->FormulaExpr {
                if(expression.occurrence()==term.replaceOccurrence) {
                    ++count;
                    if(term.replacedOperator && expression.operation()!=*term.replacedOperator)
                        throw std::runtime_error("Mathematical replacement expects "+std::string(Math::name(*term.replacedOperator))+
                            " at "+equation.id+" / "+term.replaceOccurrence);
                    Math::requireCompatible(expression.signature(),term.expression.signature(),
                        "model occurrence replacement "+equation.id+" / "+term.replaceOccurrence);
                    return term.expression;
                }
                auto children=expression.arguments();
                for(auto& child:children)child=self(self,child);
                return children.empty()?expression:expression.withArguments(std::move(children));
            };
            equation.rhs=replace(replace,equation.rhs);
            if(count!=1)throw std::runtime_error("Mathematical replacement requires exactly one occurrence: "+equation.id+" / "+term.replaceOccurrence);
        }
        system_.registry.replace(std::move(equation));
        system_.modifications.push_back({replacement?ModificationKind::Replace:ModificationKind::Extend,
            "equation",term.equation,identity,origin});
    }
    terms_.clear();
}
} // namespace SF::System
