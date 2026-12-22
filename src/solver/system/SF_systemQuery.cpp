/// @file SF_systemQuery.cpp
/// @brief 查询组合选择、方程系统和已编译运行需求。

#include "SF_systemQuery.h"
#include "SF_resolvedSimulationSystem.h"
#include "core/config/SF_equationComposition.h"

#include <algorithm>

namespace SF::System {

bool usesEquation(
        const EquationCompositionConfig& composition,
        std::string_view name) {
    return std::find(composition.equations.begin(),composition.equations.end(),name)
        != composition.equations.end();
}

bool hasOperation(const RuntimeReport& runtime, std::string_view id) {
    return std::find(
        runtime.requiredOperations.begin(),runtime.requiredOperations.end(),id)
        != runtime.requiredOperations.end();
}

bool hasUnknown(const ResolvedSimulationSystem& system, std::string_view id) {
    return hasUnknown(system.executableSystem,id);
}

bool hasUnknown(const RawEquationSystem& system, std::string_view id) {
    return system.state.contains(id);
}

bool hasUnknown(const ExecutableEquationSystem& system, std::string_view id) {
    return system.state.contains(id);
}

bool hasEquation(const ResolvedSimulationSystem& system, std::string_view id) {
    return hasEquation(system.executableSystem,id);
}

bool hasEquation(const RawEquationSystem& system, std::string_view id) {
    return system.registry.contains(id);
}

bool hasEquation(const ExecutableEquationSystem& system, std::string_view id) {
    return system.registry.contains(id);
}

bool hasConstraint(const ResolvedSimulationSystem& system, std::string_view id) {
    return hasConstraint(system.executableSystem,id);
}

bool hasConstraint(const RawEquationSystem& system, std::string_view id) {
    return std::any_of(system.constraints.begin(),system.constraints.end(),
        [&](const ConstraintDescriptor& value) { return value.id == id; });
}

bool hasConstraint(
        const ExecutableEquationSystem& system, std::string_view id) {
    return std::any_of(system.constraints.begin(),system.constraints.end(),
        [&](const ConstraintDescriptor& value) { return value.id == id; });
}

bool requiresCapability(
        const RuntimeRequirements& requirements, std::string_view name) {
    return std::any_of(
        requirements.requirements.begin(), requirements.requirements.end(),
        [&](const ExecutionRequirement& value) {
            return value.name == name && value.required;
        });
}

bool requiresProvider(
        const RuntimeRequirements& requirements, std::string_view id) {
    return std::any_of(
        requirements.providerRequirements.begin(),
        requirements.providerRequirements.end(),
        [&](const ProviderRequirement& value) { return value.id == id; });
}

bool requiresRuntimeService(
        const RuntimeRequirements& requirements, std::string_view id) {
    return std::any_of(
        requirements.runtimeServiceRequirements.begin(),
        requirements.runtimeServiceRequirements.end(),
        [&](const RuntimeServiceRequirement& value) { return value.id == id; });
}

bool requiresCapability(
        const ResolvedSimulationSystem& system, std::string_view name) {
    return requiresCapability(system.runtime, name);
}

bool requiresProvider(
        const ResolvedSimulationSystem& system, std::string_view id) {
    return requiresProvider(system.runtime, id);
}

bool requiresRuntimeService(
        const ResolvedSimulationSystem& system, std::string_view id) {
    return requiresRuntimeService(system.runtime, id);
}

} // namespace SF::System
