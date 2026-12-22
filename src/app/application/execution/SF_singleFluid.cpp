#include "app/application/model/SF_runtimeConfig.h"
#include "core/interfaces/SF_scalarEquationData.h"
#include "solver/system/SF_numericalCompiler.h"
#include "solver/system/SF_stateRealization.h"
#include "solver/system/SF_stateRealizer.h"
#include "app/application/adapters/SF_scalarResources.h"
#include "solver/algorithm/transport/SF_transportBinding.h"
/// @file SF_singleFluid.cpp
/// @brief 构造单场 backing、借用模型/边界资源，在 owner 存活期提供执行服务。
///
/// Data flow:
///   Field + resolved system + case models
///       -> StateBundle / services / equation coupling
///       -> borrowed resources consumed by the common compiled-plan entry
///
/// 本文件不定义 governing equations、RK 系数或 MPI ownership 规则。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.08.04-----------*/

#include "app/application/execution/SF_execution.h"
#include "app/application/execution/SF_flowLoop.h"

#include "SF_resultWriter.h"
#include "SF_IBM.h"
#include "app/application/output/SF_report.h"
#include "core/interfaces/SF_log.h"
#include "models/physics/equationRuntime/SF_mixtureEquationProvider.h"
#include "SF_equationSystem.h"
#include "SF_factory.h"
#include "SF_field.h"
#include "SF_homogeneousPhaseChange.h"
#include "solver/algorithm/interface/SF_levelSetOperations.h"
#include "SF_interfaceModel.h"
#include "models/physics/interfaceModel/levelSet/SF_state.h"
#include "SF_parallelContext.h"
#include "infrastructure/execution/SF_executionRuntime.h"
#include "SF_numericsPolicy.h"
#include "SF_multiphase.h"
#include "app/application/output/SF_fields.h"
#include "SF_pipeline.h"
#include "app/application/adapters/SF_ibmAdapters.h"
#include "solver/algorithm/time/SF_time.h"
#include "SF_turbulence.h"
#include "core/state/SF_state.h"
#include "SF_scalarField.h"

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <vector>

namespace SF::Application::Execution::Detail {

int withSingleFieldResources(
        Field& field,
        ResultWriter& writer,
        Parallel::ParallelContext& parallel,
        IBM::IB& ibm,
        const FDM::SolverConfig& solverConfig,
        const System::ResolvedSimulationSystem& system,
        const System::CompiledSolvePlan& plan,
        const CaseConfig& caseConfig,
        bool ibmEnabled,
        bool initialOutputOnly,
        int localBlockId,
        const std::function<int(State::StateBundle&,FDM::SolverServices,
            const Time::DriverCallbacks&,const std::function<bool()>&)>& consume) {
    if(!consume)throw std::runtime_error("Single-field resource assembly requires a bound consumer.");
    using Report::broadcastSolverConfig;
    using Report::formatRunControl;
    using Report::formatTimeStepStatus;
    using SF::Equation::Coupling::CompositeTransportProvider;
    using SF::Equation::Coupling::HomogeneousPhaseChangeProvider;
    using SF::SolverAlgorithm::InterfaceEquationProvider;
    using SF::Equation::Coupling::MixtureEquationProvider;
    using SF::Equation::Coupling::registerMixtureState;
    using Output::multiPhaseVTKScalars;
    using Output::interfaceVTKScalars;
    using Adapters::IBBoundaryAdapter;


    const bool ghostIBMActive =
        std::any_of(system.executableSystem.boundaryClosures.begin(),system.executableSystem.boundaryClosures.end(),
            [](const auto& closure) { return closure.needsImmersedPort(); });
    if (ghostIBMActive != (ibmEnabled && ibm.usesGhostCells())) {
        throw std::runtime_error(
            "Compiled immersed boundary ports do not match initialized IBM resources.");
    }

    SF::Physics::Multiphase::MultiPhaseModel multiPhaseModel;
    std::unique_ptr<SF::Physics::InterfaceModels::Model> interfaceModel;
    const bool legacyMultiPhaseActive =
        System::requiresProvider(system,"equation.mixture");
    const bool interfaceActive =
        System::requiresProvider(system,"equation.level-set");
    const bool usesHomogeneousThermodynamics =
        System::requiresProvider(system,"thermodynamics.homogeneous");
    const auto* pressureInputs=System::requiredPressureInputs(System::programOf(system));
    const bool constantDensityState=pressureInputs!=nullptr;
    if(pressureInputs && system.runtime.report.status!=System::RuntimeStatus::Runnable)
        throw std::runtime_error("Pressure resource assembly unsupported: "+system.runtime.report.reason);
    const bool multiPhaseActive = legacyMultiPhaseActive || interfaceActive;
    if (interfaceActive && !solverConfig.numerics.timeRecipeDeclared) {
        throw std::runtime_error(
            "OneFluidInterface requires an explicit "
            "system/fvSchemes ddtSchemes/default entry.");
    }
    std::shared_ptr<const SF::Physics::FluidStateModel::HomogeneousMultiphaseStateModel>
        homogeneousEquations;
    std::shared_ptr<const SF::Physics::FluidStateModel::SingleFluidStateModel>
        singleFluidEquations;
    if (usesHomogeneousThermodynamics) {
        homogeneousEquations = SF::Physics::FluidStateModel::makeHomogeneous(
            caseConfig.multiPhase);
        SF::Physics::FluidStateModel::initializeHomogeneousField(
            field, caseConfig.multiPhase, homogeneousEquations);
        SF::broadcast("FluidStateModel       : ",
                      "homogeneousMultiphase (generic thermodynamics, primary="
                      + std::to_string(homogeneousEquations->variableCount())
                      + ")");
    }
    if (System::requiresProvider(system,"thermodynamics.single-fluid")) {
        using Physics::FluidStateModel::InitialState;
        const auto mode = interfaceActive ? InitialState::Existing
            : caseConfig.time.startTime > 0 ? InitialState::Restart : InitialState::ColdStart;
        singleFluidEquations = Physics::FluidStateModel::bindSingleFluid(
            field,system.numericalSystem.thermophysical,solverConfig.initial,mode);
    }
    if (legacyMultiPhaseActive) {
        multiPhaseModel.configure(caseConfig.multiPhase);
        multiPhaseModel.configureBoundaryNumerics(
            system.numericalSystem.boundaryInputs().exteriorBoundary.reconstruction);
        multiPhaseModel.initialize(field);
        multiPhaseModel.initializeConservedFromPrimitive(field);
    } else if (interfaceActive) {
        interfaceModel = SF::Physics::InterfaceModels::makeInterfaceModel(
            caseConfig.multiPhase);
        interfaceModel->initialize(field);
    }
    if (multiPhaseActive) {
        SF::broadcast("MultiPhase model  : ",
                      caseConfig.multiPhase.type);
    }
    ScalarField pressureMultiplier;
    double constantDensityValue=0.0;
    if (constantDensityState) {
        const auto& velocity=system.executableSystem.state.at("U");
        constantDensityValue=*system.executableSystem.state.at("rho").constantValue;
        field.resizeConservedVariables(velocity.components);
        for (const auto& initial:solverConfig.initial.velocity) {
            for (int cell:field.getSet(initial.name)) {
                int i=0,j=0,k=0;
                field.getIJK(cell,i,j,k);
                field(i,j,k,velocity.componentOffset+0)=initial.value.x;
                field(i,j,k,velocity.componentOffset+1)=initial.value.y;
                field(i,j,k,velocity.componentOffset+2)=initial.value.z;
            }
        }
        pressureMultiplier.setupLike(
            field,"pressure",pressureInputs->reference.referencePressure);
        for (const auto& initial:solverConfig.initial.pressure) {
            for (int cell:field.getSet(initial.name)) {
                pressureMultiplier.values().at((size_t)cell)=initial.value;
            }
        }
        SF::broadcast("State realization      : ",
            "U primary, p multiplier, rho=rhoConst");
    }
    SF::State::StateBundle stateBundle;
    stateBundle.patches = {&field};
    stateBundle.stateModel = field.stateModel();
    stateBundle.time = caseConfig.time.startTime;

    std::unique_ptr<SF::Physics::FluidStateModel::HomogeneousPhaseChange>
        homogeneousPhaseChange;
    std::unique_ptr<HomogeneousPhaseChangeProvider>
        homogeneousCoupling;
    if (homogeneousEquations && caseConfig.multiPhase.phaseChange.enabled) {
        homogeneousPhaseChange = std::make_unique<
            SF::Physics::FluidStateModel::HomogeneousPhaseChange>(
                caseConfig.multiPhase, homogeneousEquations);
        homogeneousPhaseChange->initialize(field);
        homogeneousCoupling =
            std::make_unique<HomogeneousPhaseChangeProvider>(
                *homogeneousPhaseChange);
        SF::broadcast("Phase change      : ",
                      caseConfig.multiPhase.phaseChange.model
                      + " -> partialDensity, rhoE source=0");
    }
    const bool viscousImmersedWall=system.executableSystem.immersed
        && system.executableSystem.immersed->wallClosure==FDM::ImmersedWallClosure::StationaryNoSlip;
    if (viscousImmersedWall && ibm.algorithmDescriptor().wallClosure!=system.executableSystem.immersed->wallClosure)
        throw std::runtime_error("Compiled viscous wall selection differs from the bound IBM implementation.");
    std::shared_ptr<SF::Turbulence::Manager> turbulenceManager;
    std::vector<System::ResourceView> boundModelResources;
    std::vector<std::shared_ptr<FDM::ScalarEquationData>> modelBoundaryPorts;
    for (const auto& call:plan.compiledProgram.steps) for (const auto& required:call.physicalResources) {
        if (required.owner!="model.turbulence" && required.owner!="model.scalar") continue;
        if (required.owner=="model.turbulence" && (required.type!=typeid(FDM::ITransportModel) || !required.writable || required.id!=call.source.occurrence))
            throw std::runtime_error("Invalid model transport resource contract: "+required.id);
        if (!turbulenceManager) {
            if (!solverConfig.turbulence.enabled) throw std::runtime_error("Required model transport configuration is inactive.");
            turbulenceManager=std::make_shared<SF::Turbulence::Manager>(solverConfig.turbulence,
                viscousImmersedWall && solverConfig.turbulence.model==FDM::TurbulenceModelKind::kOmegaSST?&ibm:nullptr);
        }
        if(required.owner=="model.turbulence")boundModelResources.push_back(System::ResourceView::bind(required,turbulenceManager,
            static_cast<FDM::ITransportModel&>(*turbulenceManager),required.owner));
    }
    CompositeTransportProvider coupledTransport;
    auto& parallelCoordinator = parallel.coordinator();
    // A pressure-based serial case initializes an MPI-capable backend for
    // HYPRE, but one process still has serial ownership semantics.
    ::SF::Execution::Runtime executionRuntime(
        parallel.active() && parallel.size() > 1
            ? &parallelCoordinator : nullptr);
    IBBoundaryAdapter immersedBoundary(&ibm);

    std::unique_ptr<Boundary::Applicator> physicalBoundary;
    std::unique_ptr<Boundary::Pipeline> boundaryPipeline;
    const int conservativeHaloDepth=pressureInputs?0:system.numericalSystem.requiredHaloWidth;
    if(!pressureInputs) {
        physicalBoundary=std::make_unique<Boundary::Applicator>(
            system.numericalSystem.boundaryInputs().exteriorBoundary);
        boundaryPipeline=std::make_unique<Boundary::Pipeline>(Boundary::Pipeline::Services{
            physicalBoundary.get(),&executionRuntime,ghostIBMActive?&immersedBoundary:nullptr,
            ghostIBMActive && parallel.active(),conservativeHaloDepth}, system.executableSystem.boundaryClosures);
    }
    SF::FDM::FunctionObserver solverObserver([](const SF::FDM::SolverMessage& message) {
        if (message.kind == SF::FDM::SolverMessageKind::TimeStep) {
            SF::broadcast("Step time: ",
                          formatTimeStepStatus(message.time, message.dt));
        } else if (message.kind == SF::FDM::SolverMessageKind::StateClosure) {
            SF::broadcast("State closure: ", message.detail);
        } else if (message.kind == SF::FDM::SolverMessageKind::Setup
                   && message.topic == "Convection contract") {
            SF::broadcast("Convection contract: ", message.detail);
        }
    });

    FDM::ImmersedCouplingPorts immersedPorts;
    if (ghostIBMActive) immersedPorts.boundary = &immersedBoundary;
    std::vector<double> multiPhaseAlphaRHS;
    std::unique_ptr<MixtureEquationProvider>
        legacyMultiphaseCoupling;
    std::unique_ptr<InterfaceEquationProvider> interfaceCoupling;
    if (legacyMultiPhaseActive) {
        coupledTransport.setMultiPhase(&multiPhaseModel);
        registerMixtureState(
            multiPhaseModel, field,
            multiPhaseAlphaRHS, stateBundle.transported);
        legacyMultiphaseCoupling =
            std::make_unique<MixtureEquationProvider>(
                multiPhaseModel, multiPhaseAlphaRHS,
                stateBundle.transported, executionRuntime);
    } else if (interfaceActive) {
        interfaceCoupling = std::make_unique<InterfaceEquationProvider>(
            *interfaceModel, stateBundle.transported, executionRuntime,field);
        coupledTransport.setInterfaceModel(interfaceModel.get());
    }
    const bool turbulenceActive = turbulenceManager && turbulenceManager->initialize(field);
    if (System::requiresProvider(system,"flow.turbulence") && !turbulenceActive)
        throw std::runtime_error("Compiled flow.turbulence owner requires an initialized turbulence implementation.");
    if (turbulenceActive) {
        // Fixed-volume SST publishes viscosity from named velocity in HOW.
        // The packed conservative gradient is not available at startup.
        if(solverConfig.turbulence.fixedVolumeTransport)
            SolverAlgorithm::applyTransportBoundary(field,*turbulenceManager);
        else SolverAlgorithm::initializeTransport(field,*turbulenceManager);
        coupledTransport.setTurbulence(turbulenceManager.get());
        SF::broadcast("Turbulence active : ", turbulenceManager->description());
    } else if (solverConfig.turbulence.enabled) {
        SF::broadcast("Turbulence warning: ", "enabled but no valid turbulence model was created.");
    }
    if(physicalBoundary && System::requiresProvider(system,"flow.conservative")) {
        const auto* diffusion=physicalBoundary->definitions().characteristics.empty() ? nullptr :
            System::NumericalCompiler::findUniqueRecipe(system.numericalSystem,FDM::TermRole::Diffusion);
        Boundary::Characteristic::Visibility visible;
        if(ghostIBMActive) visible=[&ibm](int reader,int target){return ibm.visible(reader,target);};
        physicalBoundary->bindConservativeBoundaries(field,diffusion!=nullptr,
            coupledTransport.active()?&coupledTransport:nullptr,visible,system.executableSystem.boundaryClosures);
    }
    broadcastSolverConfig(solverConfig,system.numericalSystem);
    SF::broadcast("Run control: ", formatRunControl(caseConfig));

    auto turbulenceVTKScalars = [&]() {
        std::vector<SF::ResultWriter::ScalarField> scalars;
        if (!turbulenceManager || !turbulenceManager->active()) return scalars;
        if (!solverConfig.turbulence.enabled
            || solverConfig.turbulence.family == SF::FDM::TurbulenceFamily::None
            || solverConfig.turbulence.family == SF::FDM::TurbulenceFamily::DNS) {
            return scalars;
        }

        const auto& state = turbulenceManager->scalarFields();
        if (solverConfig.turbulence.family == SF::FDM::TurbulenceFamily::RAS) {
            scalars.push_back({"TurbulenceK", [&](int i, int j, int k) {
                return state.K(i, j, k);
            }});
            if (solverConfig.turbulence.model
                == SF::FDM::TurbulenceModelKind::kOmegaSST) {
                scalars.push_back({"TurbulenceOmega", [&](int i, int j, int k) {
                    return state.Omega(i, j, k);
                }});
            } else if (solverConfig.turbulence.model
                       == SF::FDM::TurbulenceModelKind::kEpsilon) {
                scalars.push_back({"TurbulenceEpsilon", [&](int i, int j, int k) {
                    return state.Epsilon(i, j, k);
                }});
            }
        }
        scalars.push_back({"TurbulentViscosity", [&](int i, int j, int k) {
            return state.EddyMu(i, j, k);
        }});
        return scalars;
    };

    auto solverVTKScalars = [&]() {
        std::vector<SF::ResultWriter::ScalarField> scalars = turbulenceVTKScalars();
        if (constantDensityState) {
            scalars.push_back({"Pressure",[&](int i,int j,int k) {
                return pressureMultiplier(i,j,k);
            }});
            scalars.push_back({"Density",[&](int,int,int) {
                return constantDensityValue;
            }});
            SF::ResultWriter::ScalarField velocity;
            velocity.name="Velocity";
            velocity.components=3;
            velocity.componentAt=[&](int i,int j,int k,int component) {
                return field(i,j,k,component);
            };
            scalars.push_back(std::move(velocity));
        }
        if (singleFluidEquations) {
            scalars.push_back({"MomentumX", [&](int i, int j, int k) {
                return field(i,j,k,RU);
            }});
            scalars.push_back({"MomentumY", [&](int i, int j, int k) {
                return field(i,j,k,RV);
            }});
            scalars.push_back({"MomentumZ", [&](int i, int j, int k) {
                return field(i,j,k,RW);
            }});
            scalars.push_back({"TotalEnergyDensity", [&](int i, int j, int k) {
                return field(i,j,k,E);
            }});
            scalars.push_back({"Temperature", [&](int i, int j, int k) {
                return field.thermodynamicState(i,j,k).temperature;
            }});
            scalars.push_back({"SoundSpeed", [&](int i, int j, int k) {
                return field.thermodynamicState(i,j,k).soundSpeed;
            }});
        }
        if(field.hasStateModel() && field.stateModel()->variableTransport()) {
            scalars.push_back({"MolecularViscosity",[&](int i,int j,int k){
                return field.thermodynamicState(i,j,k).dynamicViscosity;
            }});
            scalars.push_back({"ThermalConductivity",[&](int i,int j,int k){
                return field.thermodynamicState(i,j,k).thermalConductivity;
            }});
        }
        std::vector<SF::ResultWriter::ScalarField> phaseScalars;
        if (legacyMultiPhaseActive) {
            phaseScalars = multiPhaseVTKScalars(
                multiPhaseModel, &stateBundle.transported);
        } else if (interfaceActive) {
            phaseScalars = interfaceVTKScalars(
                *interfaceModel, &stateBundle.transported);
        }
        scalars.insert(scalars.end(), phaseScalars.begin(), phaseScalars.end());
        if (homogeneousEquations) {
            const auto& variables = homogeneousEquations->primaryVariables();
            for (int v = 0; v < homogeneousEquations->densityVariableCount(); ++v) {
                scalars.push_back({variables[(size_t)v].name,
                                   [&, v](int i, int j, int k) { return field(i,j,k,v); }});
            }
            scalars.push_back({"Temperature", [&](int i, int j, int k) {
                return field.thermodynamicState(i,j,k).temperature;
            }});
            scalars.push_back({"SoundSpeed", [&](int i, int j, int k) {
                return field.thermodynamicState(i,j,k).soundSpeed;
            }});
            for (int phase = 0; phase < homogeneousEquations->phaseCount(); ++phase) {
                const std::string phaseName = homogeneousEquations->phaseName(phase);
                scalars.push_back({"phaseMass." + phaseName,
                                   [&, phase](int i, int j, int k) {
                    return field.thermodynamicState(i,j,k).phaseMass[(size_t)phase];
                }});
                scalars.push_back({"alpha." + phaseName,
                                   [&, phase](int i, int j, int k) {
                    return field.thermodynamicState(i,j,k).volumeFraction[(size_t)phase];
                }});
            }
        }
        return scalars;
    };

    std::vector<ResultWriter::ScalarField> declaredOutput;
    auto saveStepVTK = [&](int outStep) {
        auto scalars = solverVTKScalars();
        scalars.insert(scalars.end(),declaredOutput.begin(),declaredOutput.end());
        writer.saveStep(field,outStep,stateBundle.time,scalars,parallel.active()?localBlockId:-1);
    };
    auto saveTimeVTK = [&](double outTime) {
        auto scalars = solverVTKScalars();
        scalars.insert(scalars.end(),declaredOutput.begin(),declaredOutput.end());
        if (parallel.active()) writer.save(field, outTime, localBlockId, scalars);
        else               writer.save(field, outTime, scalars);
    };

    if (constantDensityState) {
        stateBundle.distributed.add(State::conservativeView(
            "velocity",localBlockId,field));
        stateBundle.distributed.add(State::scalarView(
            "pressure",localBlockId,field,pressureMultiplier));
    } else {
        stateBundle.distributed.add(State::conservativeView(
            "conservative", localBlockId, field));
    }
    if (!stateBundle.transported.empty()) {
        stateBundle.transported.registerDistributed(
            stateBundle.distributed, localBlockId, field);
    }
    if (interfaceActive) {
        auto* levelSet = interfaceModel->levelSetState();
        if (levelSet) {
            stateBundle.distributed.add(SolverAlgorithm::interfaceNormalView(*interfaceModel,field,localBlockId));
            stateBundle.distributed.add(State::workspaceView(
                "levelSetCurvature", localBlockId, field,
                levelSet->curvatures(), 1));
        }
    }
    if (turbulenceManager) {
        if (!turbulenceActive) throw std::runtime_error("Required model transport backing could not initialize.");
        turbulenceManager->registerDistributed(stateBundle.distributed,localBlockId,field,
            System::fieldPublications(system.executableSystem.state,plan.compiledProgram));
    }
    for(const auto& call:plan.compiledProgram.steps)for(const auto& need:call.physicalResources)if(need.owner=="model.scalar") {
        if(!need.fields || need.type!=typeid(FDM::ScalarEquationData) || need.writable || !turbulenceManager || !turbulenceActive)
            throw std::runtime_error("Unavailable model scalar resource: "+need.id);
        auto port=std::make_shared<FDM::ScalarEquationData>(turbulenceManager->stageScalarData(field,need.fields->target));
        boundModelResources.push_back(System::ResourceView::bind(need,port,*port,need.owner));
        modelBoundaryPorts.push_back(std::move(port));
    }
    auto declaredResources=bindScalarResources(field,stateBundle,system,caseConfig,localBlockId,boundModelResources);
    for (const auto& view:boundModelResources)
        SF::broadcast("Bound physical resource: ",view.requirement().id+" owner="+view.requirement().owner);
    if (!declaredResources.instances.empty()) {
        System::StateRegistry namedOutput;
        for (const auto& symbol:system.executableSystem.state.symbols())
            if (symbol.storageBinding==System::StorageBinding::NamedDistributed) namedOutput.add(symbol);
        declaredOutput=Output::registeredStateFields(namedOutput,stateBundle,field);
    }

    // 初值先由各 rank 独立闭合为物理保守量，再通过 Runtime 声明其 stencil
    // 需求。不能在 application 装配网格后立刻交换，否则 canonical owner
    // 仍持有 Field 的零初始化保守量，MPI-4 等更细分区会显式暴露该顺序错误。
    executionRuntime.attachState(stateBundle);
    if (constantDensityState) {
        executionRuntime.prepare({
            "initialized pressure-state halo",
            {::SF::Execution::readHalo("velocity",1),
             ::SF::Execution::readHalo("pressure",1)}});
    } else {
        executionRuntime.prepare({
            "initialized conservative-state halo",
            {::SF::Execution::readHalo("conservative",conservativeHaloDepth)}});
    }

    if (interfaceCoupling) interfaceCoupling->preparePressureCorrection(field);

    std::function<bool()> afterBind;
    if (caseConfig.writeInitial || initialOutputOnly) {
        const auto saveInitial=[&] {
            if (caseConfig.time.writeByStep) saveStepVTK(0);
            else saveTimeVTK(stateBundle.time);
        };
        const auto& closures=system.executableSystem.boundaryClosures;
        if (constantDensityState && std::any_of(closures.begin(),closures.end(),
                [](const auto& c){return c.usesVelocityPressureWall();})) {
            // 初始输出是物理 U,p 的首个消费者。借用预测器已绑定的端口，不另建投影工作区。
            afterBind=[&,saveInitial] {
                for (const char* id:{"U","p"}) {
                    const auto& key=system.executableSystem.state.at(id).storageKey;
                    const auto views=stateBundle.distributed.select(key,State::HaloSyncStage::None);
                    if (views.size()!=1 || !views.front()->prepareSpatial)
                        throw std::runtime_error("Missing initial spatial boundary port: "+key);
                    views.front()->prepareSpatial(stateBundle.time);
                }
                saveInitial();
                return initialOutputOnly;
            };
        } else {
            if (boundaryPipeline) boundaryPipeline->prepareInitial(stateBundle);
            saveInitial();
            if (initialOutputOnly) return 0;
        }
    }

    FDM::IEquationSystemCoupling* equationProvider = nullptr;
    if (homogeneousCoupling) equationProvider = homogeneousCoupling.get();
    if (legacyMultiphaseCoupling) {
        equationProvider = legacyMultiphaseCoupling.get();
    }
    if (interfaceCoupling) equationProvider = interfaceCoupling.get();
    FDM::SolverServices services;
    services.boundaryPipeline=boundaryPipeline.get();
    services.executionRuntime=&executionRuntime;
    services.observer=&solverObserver;
    services.immersed=immersedPorts;
    services.transportModel=coupledTransport.active()?&coupledTransport:nullptr;
    services.equationSystem=equationProvider;
    services.levelSet=dynamic_cast<FDM::ILevelSetOperations*>(equationProvider);
    services.scalarInstances=declaredResources.instances;
    Time::DriverCallbacks callbacks;
    callbacks.saveStep=saveStepVTK;callbacks.saveTime=saveTimeVTK;
    callbacks.globallyFinished=[&](bool finished) {return parallelCoordinator.allRanksAgree(finished);};
    // All owners above outlive binding, plan execution and output callbacks.
    const int status=consume(stateBundle,std::move(services),callbacks,afterBind);
    if (std::getenv("SF_LEVEL_SET_CHECKPOINT_DIR")) {
        const auto& counts=executionRuntime.statistics();
        std::cout<<"[SF D1 runtime] haloRequests="<<counts.haloRequests
            <<" haloExchanges="<<counts.haloExchanges<<" freshHaloReuses="<<counts.freshHaloReuses
            <<" canonicalFaces="<<counts.canonicalFaceAssemblies<<" globalDofSUM="<<counts.globalDofAssemblies<<'\n';
    }
    return status;
}

} // namespace SF::Application::Execution::Detail
