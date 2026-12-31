/// @file SF_runtimeConfig.cpp
/// @brief 构造 mesh 与 IBM 所需的不可变 runtime configuration。
///
/// Data flow:
///   parsed case/model configuration
///       -> ghost-layer and boundary-set requirements
///       -> mesh/IBM initialization configuration
///
/// 本文件不建立 MPI communicator、不执行数值算法，也不写运行报告。

#include "app/application/model/SF_runtimeConfig.h"

#include "SF_multiphase.h"
#include "solver/system/SF_resolvedSimulationSystem.h"
#include <stdexcept>

#include <algorithm>
#include <vector>

namespace SF::Application::Runtime {
namespace {

void appendSetName(std::vector<std::string>& names, const std::string& name) {
    if (name.empty()) return;
    if (std::find(names.begin(), names.end(), name) == names.end()) {
        names.push_back(name);
    }
}

template <typename T>
void appendSetNames(
        std::vector<std::string>& names,
        const std::vector<BCSetting<T>>& settings) {
    for (const auto& setting : settings) appendSetName(names, setting.name);
}

void appendMultiPhaseSetNames(
        std::vector<std::string>& names,
        const Physics::Multiphase::MultiPhaseConfig& config) {
    for (const auto& assignment : config.setPhases) {
        appendSetName(names, assignment.setName);
    }
    for (const auto& plane : config.phiPlaneInitializers) {
        appendSetName(names, plane.setName);
    }
    for (const auto& sphere : config.phiSphereInitializers) {
        appendSetName(names, sphere.setName);
    }
    for (const auto& condition : config.phiInitialConditions) {
        appendSetName(names, condition.setName);
    }
    for (const auto& condition : config.phiBoundaryConditions) {
        appendSetName(names, condition.setName);
    }
    appendSetNames(names, config.alpha.initialConditions);
    appendSetNames(names, config.alpha.boundaryConditions);
    appendSetNames(names, config.temperature.initialConditions);
    appendSetNames(names, config.temperature.boundaryConditions);
}

} // namespace

MeshRuntimeConfig makeMeshRuntimeConfig(
        const CaseConfig& caseConfig,
        const FDM::BoundaryConfig& exterior,
        FDM::HaloWidths halo) {
    const auto& solverConfig=caseConfig.solver;
    MeshRuntimeConfig config;
    solverConfig.validateThermophysicalProjection();
    config.initialConditions = solverConfig.initial;
    config.idealGasGamma = solverConfig.numerics.idealGasGamma;
    config.idealGasConstant = solverConfig.numerics.idealGasConstant;
    config.convectionScheme = solverConfig.numerics.recipes.convection
        ? FDM::toString(solverConfig.numerics.recipes.convection->id())
        : "unbound";
    config.halo=halo;
    config.parallelEnabled = caseConfig.parallel.enabled;
    config.parallelProcessCount = caseConfig.parallel.processCount;
    config.automaticPartition = caseConfig.parallel.automaticPartition;
    config.partitionSplit = caseConfig.parallel.partitionSplit;
    config.haloTolerance = caseConfig.parallel.haloTolerance;

    const auto addCoupledPatch=[&](const auto& patch) {
        appendSetName(config.configuredSetNames,patch.name);
        appendSetName(config.physicalBoundaryNames,patch.name);
    };
    for (const auto& patch:exterior.characteristics) addCoupledPatch(patch);
    for (const auto& patch:exterior.fixedStates) addCoupledPatch(patch);
    if(const auto& periodic=exterior.periodic) {
        appendSetName(config.configuredSetNames,periodic->lower);
        appendSetName(config.configuredSetNames,periodic->upper);
    }
    appendSetNames(config.configuredSetNames, solverConfig.initial.velocity);
    appendSetNames(config.configuredSetNames, solverConfig.initial.pressure);
    appendSetNames(config.configuredSetNames, solverConfig.initial.density);
    appendSetNames(config.configuredSetNames, solverConfig.initial.temperature);
    appendSetNames(config.configuredSetNames,
                   solverConfig.turbulence.scalars.kInitial);
    appendSetNames(config.configuredSetNames,
                   solverConfig.turbulence.scalars.epsilonInitial);
    appendSetNames(config.configuredSetNames,
                   solverConfig.turbulence.scalars.omegaInitial);
    appendSetNames(config.configuredSetNames, exterior.velocity);
    appendSetNames(config.configuredSetNames,
                   exterior.pressure);
    appendSetNames(config.configuredSetNames, exterior.density);
    for (const auto& setting : exterior.thermal) {
        appendSetName(config.configuredSetNames, setting.name);
    }
    appendSetNames(config.configuredSetNames,
                   solverConfig.turbulence.scalars.kBoundary);
    appendSetNames(config.configuredSetNames,
                   solverConfig.turbulence.scalars.epsilonBoundary);
    appendSetNames(config.configuredSetNames,
                   solverConfig.turbulence.scalars.omegaBoundary);
    appendSetNames(config.physicalBoundaryNames,
                   exterior.density);
    appendSetNames(config.physicalBoundaryNames,
                   exterior.velocity);
    appendSetNames(config.physicalBoundaryNames,
                   exterior.pressure);
    for (const auto& setting : exterior.thermal) {
        appendSetName(config.physicalBoundaryNames, setting.name);
    }
    appendSetNames(config.physicalBoundaryNames,
                   solverConfig.turbulence.scalars.kBoundary);
    appendSetNames(config.physicalBoundaryNames,
                   solverConfig.turbulence.scalars.epsilonBoundary);
    appendSetNames(config.physicalBoundaryNames,
                   solverConfig.turbulence.scalars.omegaBoundary);
    if (caseConfig.multiPhaseEnabled) {
        appendMultiPhaseSetNames(
            config.configuredSetNames, caseConfig.multiPhase);
    }
    return config;
}

IBM::IBMRuntimeConfig makeIBMRuntimeConfig(
        const FDM::SolverConfig& solverConfig,
        const System::ResolvedSimulationSystem& system) {
    IBM::IBMRuntimeConfig config;
    config.enabled = solverConfig.ibm.enabled;
    const auto& numerical=system.numericalSystem;
    if (config.enabled && solverConfig.ibm.method==FDM::IBMMethod::Ghost) {
        config.boundaryReconstruction=numerical.boundaryInputs().ghostReconstruction;
        if(config.boundaryReconstruction.method==FDM::GhostReconstruction::Method::None)
            throw std::runtime_error("Missing compiled Ghost boundary inputs");
        for(const auto& closure:system.executableSystem.boundaryClosures) {
            if(!closure.publishesSamples()) continue;
            if(config.viscousWall || !closure.viscousWall || (closure.packedState &&
                (!numerical.conservative || closure.viscousWall->mu!=numerical.conservative->molecularViscosity)))
                throw std::runtime_error(closure.id+": missing, repeated or incompatible immersed viscous wall law");
            config.viscousWall=closure.viscousWall->method;
        }
        if(config.boundaryReconstruction.usesViscousCompatibility()!=config.viscousWall.has_value())
            throw std::runtime_error("Ghost sampling needs exactly one compiled viscous wall law");
    }
    config.requiredGhostLayers=numerical.halo.storage();
    config.normalAngleDegrees = solverConfig.ibm.normalAngleDegrees;
    config.normalSearchMinLayers = solverConfig.ibm.normalSearchMinLayers;
    config.normalSearchMaxLayers = solverConfig.ibm.normalSearchMaxLayers;
    config.normalSearchTargetCandidates =
        solverConfig.ibm.normalSearchTargetCandidates;
    config.normalSearchKeepSamples = solverConfig.ibm.normalSearchKeepSamples;
    config.method = solverConfig.ibm.method;
    config.wallClosure = solverConfig.ibm.wallClosure;
    config.forcing = solverConfig.ibm.forcing;
    return config;
}

} // namespace SF::Application::Runtime
