#include "app/application/model/SF_runtimeConfig.h"
#include "solver/system/SF_numericalCompiler.h"
#include "solver/system/SF_systemValidator.h"
/// @file SF_multiPatch.cpp
/// @brief 组装 multi-patch state、equation coupling 与 distributed providers。
///
/// Data flow:
///   decomposed mesh + local patch IDs + resolved system
///       -> patch StateBundle / adapters / output views
///       -> existing stepper and flowLoop
///
/// 本文件不实现 halo/COPY/SUM backend，也不改写数值 lifecycle。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.08.04-----------*/

#include "app/application/execution/SF_execution.h"
#include "app/application/execution/SF_flowLoop.h"

#include "SF_resultWriter.h"
#include "SF_MultiBlockMesh.h"
#include "SF_boundaryGeometry.h"
#include "app/application/output/SF_report.h"
#include "core/interfaces/SF_log.h"
#include "SF_compositeIBM.h"
#include "models/physics/equationRuntime/SF_mixtureEquationProvider.h"
#include "solver/algorithm/interface/SF_levelSetOperations.h"
#include "SF_interfaceModel.h"
#include "models/physics/interfaceModel/levelSet/SF_state.h"
#include "models/physics/fluidStateModel/SF_factory.h"
#include "SF_parallelContext.h"
#include "infrastructure/execution/SF_executionRuntime.h"
#include "SF_numericsPolicy.h"
#include "SF_multiphase.h"
#include "app/application/output/SF_fields.h"
#include "SF_pipeline.h"
#include "app/application/adapters/SF_ibmAdapters.h"
#include "solver/algorithm/time/SF_time.h"
#include "core/state/SF_state.h"

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <vector>

namespace SF::Application::Execution {

int executeMulti(
        MultiBlockMesh& mesh,
        ResultWriter& writer,
        Parallel::ParallelContext& parallel,
        IBM::CompositeIB& ibm,
        const FDM::SolverConfig& solverConfig,
        const System::ResolvedSimulationSystem& system,
        const System::CompiledSolvePlan& plan,
        const CaseConfig& caseConfig,
        bool ibmEnabled,
        bool initialOutputOnly) {
    if (&plan!=&system.solvePlan)
        throw std::runtime_error("Multi-patch assembly requires the authoritative compiled plan identity.");
    System::validate(system);
    for(const auto& call:plan.compiledProgram.steps)for(const auto& resource:call.physicalResources)
        if(resource.fields || resource.owner=="model.turbulence")
            throw std::runtime_error("Unsupported multi-patch physical resource assembly: "+resource.id
                +" owner="+resource.owner+" step="+call.source.occurrence);
    using SF::Equation::Coupling::CompositeTransportProvider;
    using SF::Equation::Coupling::MultiPatchMixtureEquationProvider;
    using SF::SolverAlgorithm::MultiPatchInterfaceEquationProvider;
    using SF::Equation::Coupling::registerMixtureState;
    using Output::multiPhaseVTKScalars;
    using Output::interfaceVTKScalars;
    using Report::broadcastSolverConfig;
    using Report::formatRunControl;
    using Report::formatTimeStepStatus;
    using Adapters::MultiPatchIBAdapter;

    // This is capability validation against the resolved system, not a
    // second workflow plan.  It stays next to the multi-patch adapter until
    // those numerical providers are operation-level implementations.
    if (System::requiresProvider(system,"thermodynamics.homogeneous")
        || System::requiredPhaseInputs(System::programOf(system))!=nullptr) {
        broadcast("Fatal execution capability: ",
            "the selected phase/homogeneous resources require an unimplemented multi-local-patch state/flux/pressure binding.");
        return -1;
    }
    if (System::requiresProvider(system,"equation.turbulence-transport")
        || System::requiresProvider(system,"flow.turbulence")) {
        broadcast("Fatal execution capability: ",
            "multi-patch transported turbulence state is not implemented.");
        return -1;
    }
    if (System::requiresProvider(system,"equation.legacy-mixture")
        && caseConfig.multiPhase.alpha.transportEnabled
        && !mesh.haloExchangePlan().interfaces.empty()) {
        broadcast("Fatal execution capability: ",
            "legacy transported alpha has no canonical scalar interface flux.");
        return -1;
    }
    const auto& boundary=system.numericalSystem.boundaryInputs();
    for (auto& block : mesh.blocks()) {
        Boundary::Geometry::configureEmptyDimensions(
            block.field,
            boundary.exteriorBoundary.density,
            boundary.exteriorBoundary.velocity,
            boundary.exteriorBoundary.pressure,
            boundary.exteriorBoundary.thermal,
            solverConfig.turbulence.scalars.kBoundary,
            solverConfig.turbulence.scalars.epsilonBoundary,
            solverConfig.turbulence.scalars.omegaBoundary);
    }

    const bool canonicalFlux = boundary.interfaceFlux
        == FDM::InterfaceFluxPolicy::SharedInterfaceFlux;
    parallel.configureBlocks(
        &mesh.haloExchangePlan(), &mesh.blocks(), canonicalFlux);
    auto& coordinator = parallel.coordinator();
    std::vector<Field*> localFields;
    std::vector<int> localPatchIds;
    const MeshPartition& partition =
        mesh.partition((size_t)parallel.rank());
    for (int patchId : partition.patchIds) {
        if (patchId < 0 || patchId >= (int)mesh.size()) {
            broadcast("Fatal: ",
                      "partition contains invalid structured patch id.");
            return -1;
        }
        localPatchIds.push_back(patchId);
        localFields.push_back(&mesh.block((size_t)patchId).field);
    }

    const bool boundaryIBMRequired =
        std::any_of(system.executableSystem.boundaryClosures.begin(),system.executableSystem.boundaryClosures.end(),
            [](const auto& closure) { return closure.needsImmersedPort(); });
    if (boundaryIBMRequired != ibmEnabled) {
        throw std::runtime_error(
            "Multi-patch IBM resource does not match the compiled boundary provider requirement.");
    }
    if (boundaryIBMRequired
        && !ibm.setupLocalPatches(mesh, localPatchIds, parallel.rank())) {
        return -1;
    }
    State::StateBundle bundle;
    bundle.patches = localFields;
    if (System::requiresProvider(system,"thermodynamics.single-fluid"))
        bundle.stateModel = Physics::FluidStateModel::selectedSingleFluid(system.numericalSystem.thermophysical);
    if (boundaryIBMRequired && !bundle.stateModel)
        throw std::runtime_error("Multi-patch Ghost requires the selected fluid state model before initial reconstruction.");
    parallel.exchangeInitial(mesh.blocks());
    if (boundaryIBMRequired) {
        // Startup Ghost uses the same EOS as the subsequent stage operators.
        for (Field* field : localFields) field->setStateModel(bundle.stateModel);
        ibm.applyLocalPatches(
            mesh, localPatchIds, caseConfig.time.startTime, 0.0);
        parallel.exchangeInitial(mesh.blocks());
    }

    std::vector<Physics::Multiphase::MultiPhaseModel> phaseModels;
    std::vector<std::unique_ptr<Physics::InterfaceModels::Model>>
        interfaceModels;
    std::vector<CompositeTransportProvider> transportModels;
    std::vector<std::vector<double>> phaseRHS;
    std::vector<State::VariableRegistry> variables;
    const bool legacyMultiPhaseActive =
        System::requiresProvider(system,"equation.legacy-mixture");
    const bool interfaceActive =
        System::requiresProvider(system,"equation.level-set");
    const bool multiPhaseActive =
        legacyMultiPhaseActive || interfaceActive;
    if (interfaceActive && !solverConfig.numerics.timeRecipeDeclared) {
        throw std::runtime_error(
            "OneFluidInterface requires an explicit "
            "system/fvSchemes ddtSchemes/default entry.");
    }
    if (legacyMultiPhaseActive) {
        phaseModels.resize(mesh.size());
        transportModels.resize(mesh.size());
        phaseRHS.resize(mesh.size());
        variables.resize(mesh.size());
        for (size_t blockId = 0; blockId < mesh.size(); ++blockId) {
            auto& model = phaseModels[blockId];
            model.configure(caseConfig.multiPhase);
            model.configureBoundaryNumerics(
                boundary.exteriorBoundary.reconstruction);
            model.initialize(mesh.block(blockId).field);
            model.initializeConservedFromPrimitive(
                mesh.block(blockId).field);
            transportModels[blockId].setMultiPhase(&model);
            registerMixtureState(
                model, mesh.block(blockId).field,
                phaseRHS[blockId], variables[blockId]);
        }
    } else if (interfaceActive) {
        interfaceModels.resize(mesh.size());
        variables.resize(mesh.size());
        for (size_t blockId = 0; blockId < mesh.size(); ++blockId) {
            auto& field = mesh.block(blockId).field;
            interfaceModels[blockId] =
                Physics::InterfaceModels::makeInterfaceModel(
                    caseConfig.multiPhase);
            interfaceModels[blockId]->initialize(field);
        }
    }
    if (multiPhaseActive) {
        broadcast("MultiPhase model  : ",
                  caseConfig.multiPhase.type
                  + " (blocks=" + std::to_string(mesh.size())
                  + ", local patches="
                  + std::to_string(localFields.size()) + ")");
    }

    ::SF::Execution::Runtime executionRuntime(&coordinator);
    FDM::FunctionObserver observer([](const FDM::SolverMessage& message) {
        if (message.kind == FDM::SolverMessageKind::TimeStep) {
            broadcast("Step time: ",
                      formatTimeStepStatus(message.time, message.dt));
        } else if (message.kind
                   == FDM::SolverMessageKind::StateClosure) {
            broadcast("State closure: ", message.detail);
        } else if (message.kind == FDM::SolverMessageKind::Setup
                   && message.topic == "Convection contract") {
            broadcast("Convection contract: ", message.detail);
        }
    });

    std::unique_ptr<MultiPatchIBAdapter> ibmAdapter;
    if (boundaryIBMRequired) {
        ibmAdapter = std::make_unique<MultiPatchIBAdapter>(
                &ibm, &mesh, &localPatchIds);
    }
    Boundary::Applicator physicalBoundary(boundary.exteriorBoundary);
    const int conservativeHaloDepth=system.numericalSystem.requiredHaloWidth;
    Boundary::Pipeline boundaryPipeline({
        &physicalBoundary,
        &executionRuntime,
        ibmAdapter.get(),
        ibmAdapter != nullptr,
        conservativeHaloDepth}, system.executableSystem.boundaryClosures);
    std::unique_ptr<MultiPatchMixtureEquationProvider> equations;
    std::unique_ptr<MultiPatchInterfaceEquationProvider>
        interfaceEquations;
    if (legacyMultiPhaseActive) {
        equations = std::make_unique<MultiPatchMixtureEquationProvider>(
            mesh, localPatchIds, executionRuntime, phaseModels, phaseRHS,
            variables, transportModels);
    } else if (interfaceActive) {
        interfaceEquations =
            std::make_unique<MultiPatchInterfaceEquationProvider>(
                mesh, localPatchIds, executionRuntime,
                interfaceModels, variables);
    }

    broadcastSolverConfig(solverConfig,system.numericalSystem);
    broadcast("Run control: ", formatRunControl(caseConfig));
    broadcast("MPI partition ownership: ",
              "rank " + std::to_string(parallel.rank()) + " owns "
              + std::to_string(localFields.size())
              + " internal structured patch(es)");

    if (bundle.stateModel) {
        for (Field* field : bundle.patches) {
            if (field) field->setStateModel(bundle.stateModel);
        }
    }
    std::vector<ResultWriter::FieldPiece> pieces;
    pieces.reserve(mesh.size());
    for (size_t patchId = 0; patchId < mesh.size(); ++patchId) {
        pieces.push_back({
            &mesh.block(patchId).field,
            &mesh.block(patchId).globalPointIds,
            &mesh.block(patchId).topology,
            (int)patchId,
            legacyMultiPhaseActive
                ? multiPhaseVTKScalars(
                    phaseModels[patchId], &variables[patchId])
                : interfaceActive
                    ? interfaceVTKScalars(
                        *interfaceModels[patchId], &variables[patchId])
                    : std::vector<ResultWriter::ScalarField>{}
        });
    }
    auto saveStep = [&](int value) { writer.savePiecesStep(pieces,value,bundle.time); };
    auto saveTime = [&](double value) { writer.savePieces(pieces,value); };
    bundle.time = caseConfig.time.startTime;
    for (size_t blockId = 0; blockId < mesh.size(); ++blockId) {
        auto& geometry = mesh.block(blockId).field;
        bundle.distributed.add(State::conservativeView(
            "conservative", (int)blockId, geometry));
        if (blockId < variables.size()) {
            variables[blockId].registerDistributed(
                bundle.distributed, (int)blockId, geometry);
        }
        if (interfaceActive) {
            auto* levelSet = interfaceModels[blockId]->levelSetState();
            if (levelSet) {
                bundle.distributed.add(SolverAlgorithm::interfaceNormalView(*interfaceModels[blockId],geometry,(int)blockId));
                bundle.distributed.add(State::workspaceView(
                    "levelSetCurvature", (int)blockId, geometry,
                    levelSet->curvatures(), 1));
            }
        }
    }
    executionRuntime.attachState(bundle);
    if (interfaceEquations) interfaceEquations->preparePressureCorrection(localFields);
    if (caseConfig.writeInitial || initialOutputOnly) {
        boundaryPipeline.prepareInitial(bundle);
        if (caseConfig.time.writeByStep) saveStep(0);
        else saveTime(bundle.time);
    }
    if (initialOutputOnly) return 0;

    FDM::IEquationSystemCoupling* equationProvider = nullptr;
    if (equations) equationProvider = equations.get();
    if (interfaceEquations) equationProvider = interfaceEquations.get();
    FDM::SolverServices services;
    services.boundaryPipeline=&boundaryPipeline;services.executionRuntime=&executionRuntime;
    services.observer=&observer;
    services.immersed=ibmAdapter?FDM::ImmersedCouplingPorts{ibmAdapter.get(),nullptr,nullptr}:FDM::ImmersedCouplingPorts{};
    services.equationSystem=equationProvider;
    services.levelSet=dynamic_cast<FDM::ILevelSetOperations*>(equationProvider);
    Time::DriverCallbacks callbacks;callbacks.saveStep=saveStep;callbacks.saveTime=saveTime;
    callbacks.globallyFinished=[&](bool finished) {return coordinator.allRanksAgree(finished);};
    const int status=executeEquations(system,bundle,std::move(services),caseConfig.time,callbacks);
    if (std::getenv("SF_LEVEL_SET_CHECKPOINT_DIR")) {
        const auto& counts=executionRuntime.statistics();
        std::cout<<"[SF D1 runtime] haloRequests="<<counts.haloRequests
            <<" haloExchanges="<<counts.haloExchanges<<" freshHaloReuses="<<counts.freshHaloReuses
            <<" canonicalFaces="<<counts.canonicalFaceAssemblies<<" globalDofSUM="<<counts.globalDofAssemblies<<'\n';
    }
    return status;
}

} // namespace SF::Application::Execution
