#include "app/application/model/SF_runtimeConfig.h"
#include "core/interfaces/SF_scalarEquationData.h"
#include "core/system/SF_operationIds.h"
#include "solver/system/SF_runtimeRequirements.h"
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
#include "solver/algorithm/pressure/SF_cartesianBox.h"
#include "app/application/adapters/SF_ibmAdapters.h"
#include "solver/algorithm/time/SF_time.h"
#include "SF_turbulence.h"
#include "core/state/SF_state.h"
#include "SF_scalarField.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace SF::Application::Execution::Detail {
namespace {

constexpr const char* fluxThetaName="PositivityFluxThetaLastStage";
constexpr const char* stateThetaName="PositivityStateThetaLastStage";
constexpr const char* centralFractionName="TENO6CentralFractionLastStage";

/// @brief 只在已接受步的同步输出期间锁住选中算法的末阶段只读工作区视图。
void appendLastStageConvection(std::vector<ResultWriter::ScalarField>& arrays,
        const FDM::LastStageConvectionView& view,const State::StateBundle& state,
        const System::CompiledTimeRecipe& recipe,const System::ConservativeExecutionInputs& inputs) {
    const auto& field=state.singlePatch();
    if (view.patch!=&field || view.outputStep!=state.step ||
        view.stageIndex!=recipe.stageCount()-1 || !std::isfinite(view.rhsTime))
        throw std::runtime_error("Missing or stale convection observations at accepted step "+std::to_string(state.step));
    const auto append=[&](const char* name,const auto& source) {
        const auto values=source.lock();
        if (!values || values->size()!=static_cast<std::size_t>(field.TotalSize()))
            throw std::runtime_error(std::string(name)+" requires a live, layout-matched workspace.");
        arrays.push_back({name,[values,&field,name](int i,int j,int k) {
            const double theta=(*values)[field.getIdx(i,j,k)];
            if (!(theta>=0. && theta<=1.))
                throw std::domain_error(std::string(name)+" outside [0,1] at node "+
                    std::to_string(field.getIdx(i,j,k)));
            return theta;
        }});
    };
    if (inputs.positivity) {
        append(fluxThetaName,view.fluxTheta);
        append(stateThetaName,view.stateTheta);
    }
    if (inputs.smoothFlux==FDM::SmoothFlux::Central6) {
        const auto counts=view.selection.lock();
        if (!counts || counts->size()!=static_cast<std::size_t>(field.TotalSize()))
            throw std::runtime_error("TENO6 central fraction requires live, layout-matched face counts.");
        arrays.push_back({centralFractionName,[counts,&field](int i,int j,int k) {
            const auto count=(*counts)[field.getIdx(i,j,k)];
            if (!count.physical || count.physical>6 || count.central>count.physical)
                throw std::domain_error("Invalid TENO6 face counts at node "+std::to_string(field.getIdx(i,j,k)));
            return static_cast<double>(count.central)/count.physical;
        }});
    }
    std::ostringstream stamp;
    stamp<<std::setprecision(17)<<"step="<<state.step<<", stageIndex="<<view.stageIndex
         <<", rhsTime="<<view.rhsTime<<", acceptedTime="<<state.time;
    SF::broadcast("Convection observations ",stamp.str());
}

} // namespace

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
    const bool algebraic=System::requiresOperation(system.runtime,System::OpIds::TurbulenceClosureRefresh);
    std::shared_ptr<SF::Turbulence::Manager> turbulenceManager;
    std::vector<System::ResourceView> boundModelResources;
    std::vector<std::shared_ptr<FDM::ScalarEquationData>> modelBoundaryPorts;
    for (const auto& call:plan.compiledProgram.steps) for (const auto& required:call.physicalResources) {
        if (required.owner!="model.turbulence" && required.owner!="model.scalar") continue;
        if (required.owner=="model.turbulence" && (required.type!=typeid(FDM::ITransportModel) || !required.writable || required.id!=call.source.occurrence))
            throw std::runtime_error("Invalid model transport resource contract: "+required.id);
        if (!turbulenceManager) {
            if (!solverConfig.turbulence.enabled) throw std::runtime_error("Required model transport configuration is inactive.");
            auto model=solverConfig.turbulence;
            if(algebraic) {
                const auto& symbols=system.executableSystem.state;
                model.coefficients.cSmagorinsky=symbols.at("Smagorinsky.Cs").constantValue.value();
                model.coefficients.filterScale=symbols.at("Smagorinsky.filterScale").constantValue.value();
            }
            const auto* wall=viscousImmersedWall && model.model==FDM::TurbulenceModelKind::kOmegaSST?&ibm:nullptr;
            const auto& feedback=system.numericalSystem.eddyTransport;
            turbulenceManager=std::make_shared<SF::Turbulence::Manager>(
                std::move(model),feedback.value_or(FDM::EddyTransport{}),wall);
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
    const int conservativeHaloDepth=pressureInputs?0:system.numericalSystem.halo.storage();
    const int boxDepth=system.numericalSystem.conservative?system.numericalSystem.conservative->boxHaloWidth:0;
    std::optional<std::array<double,3>> cartesianSpacing;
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
    if ((algebraic || System::requiresProvider(system,"flow.turbulence")) && !turbulenceActive)
        throw std::runtime_error("Compiled flow.turbulence owner requires an initialized turbulence implementation.");
    if (turbulenceActive) {
        // Fixed-volume SST publishes viscosity from named velocity in HOW.
        // The packed conservative gradient is not available at startup.
        if(solverConfig.turbulence.fixedVolumeTransport)
            SolverAlgorithm::applyTransportBoundary(field,*turbulenceManager);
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

    const auto& conservative=system.numericalSystem.conservative;
    const bool observeLimiter=conservative && conservative->positivity;
    const bool observeCentral=conservative && conservative->smoothFlux==FDM::SmoothFlux::Central6;
    FDM::LastStageConvectionView convectionView;

    auto solverVTKScalars = [&]() {
        std::vector<SF::ResultWriter::ScalarField> scalars = turbulenceVTKScalars();
        // 初始帧尚未求过右端，不能给出全 1 或沿用旧时刻的系数。
        if ((observeLimiter || observeCentral) && stateBundle.step>0)
            appendLastStageConvection(scalars,convectionView,stateBundle,system.numericalSystem.time.recipe,*conservative);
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
        auto view=State::conservativeView("conservative",localBlockId,field);
        if(boxDepth)view.exchange=State::ExchangeKind::BoxState;
        stateBundle.distributed.add(std::move(view));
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
    if (observeLimiter || observeCentral) {
        // 输出器按名称合并。只检查实际输出的状态和别名，避免把观测覆盖成物理场。
        const auto& symbols=system.executableSystem.state.symbols();
        std::vector<const char*> names;
        if (observeLimiter) names={fluxThetaName,stateThetaName};
        if (observeCentral) names.push_back(centralFractionName);
        for (const auto* name:names) {
            for (const auto& array:declaredOutput)
                if (array.name==name)
                    throw std::runtime_error(std::string("STATE output conflicts with convection observation ")+name);
            if (!caseConfig.modelDescription) continue;
            for (const auto& spec:caseConfig.modelDescription->fields) {
                if (!spec.output || (spec.name!=name && spec.outputName!=name)) continue;
                if (spec.outputDeclared || std::any_of(symbols.begin(),symbols.end(),[&](const auto& symbol) {
                    return symbol.id==spec.symbol || symbol.id.rfind(spec.symbol+".",0)==0;
                })) throw std::runtime_error(std::string("Physical output conflicts with convection observation ")+name);
            }
        }
    }

    // 初值先由各 rank 独立闭合为物理保守量，再通过 Runtime 声明其 stencil
    // 需求。不能在 application 装配网格后立刻交换，否则 canonical owner
    // 仍持有 Field 的零初始化保守量，MPI-4 等更细分区会显式暴露该顺序错误。
    executionRuntime.attachState(stateBundle);
    if(boxDepth) {
        const auto grid=SolverAlgorithm::cartesianBox(field,localBlockId,executionRuntime,false);
        boundaryPipeline->bindNormalExtension(field,grid.offset,grid.size,boxDepth);
        cartesianSpacing=grid.width;
    }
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

    const bool outputInitial=caseConfig.writeInitial || initialOutputOnly;
    const bool initializePair=System::requiresOperation(system.runtime,System::OpIds::TurbulenceAdvance)
        || (turbulenceActive && turbulenceManager->hasStageViscosityPublication() && !constantDensityState);
    // 物理边界可能改写 rho 和 U。RAS 第一次取扩散系数与是否请求初帧无关。
    // 同一状态在步首由 Pipeline 核对版本后复用，不重做物理闭合。
    if(boundaryPipeline && (initializePair || outputInitial))boundaryPipeline->prepareInitial(stateBundle);
    if(initializePair) {
        SolverAlgorithm::applyTransportBoundary(field,*turbulenceManager);
        std::vector<::SF::Execution::FieldAccess> changed;
        for(const auto& key:turbulenceManager->distributedWriteFields())
            if(key!="mu_t")changed.push_back(::SF::Execution::writeOwned(key));
        executionRuntime.finalize({"initial transported scalar boundaries",changed});
        SolverAlgorithm::refreshTransportClosure(stateBundle,*turbulenceManager,executionRuntime,system.numericalSystem.eddyHaloWidth);
    }

    std::function<bool()> afterBind;
    if(outputInitial) {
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
            if(algebraic) SolverAlgorithm::refreshTransportClosure(stateBundle,*turbulenceManager,executionRuntime,system.numericalSystem.eddyHaloWidth);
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
    services.cartesianSpacing=cartesianSpacing;
    services.executionRuntime=&executionRuntime;
    services.observer=&solverObserver;
    if (observeLimiter || observeCentral) services.lastStageConvection=&convectionView;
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
