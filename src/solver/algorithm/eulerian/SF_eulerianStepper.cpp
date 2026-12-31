/// @file SF_eulerianStepper.cpp
/// @brief 双欧拉运行时状态与数值回调绑定，顺序只来自编译后的执行计划。

#include "solver/algorithm/eulerian/SF_eulerianStepper.h"
#include "core/system/SF_operationIds.h"
#include "solver/algorithm/time/SF_time.h"
#include "solver/system/SF_eulerianAssembly.h"
#include "solver/system/SF_eulerianTurbulence.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace SF::EulerianEulerian {

namespace {
State::VariableDescriptor distributedScalar(
        const std::string& name, int depth,
        State::UpdatePolicy policy = State::UpdatePolicy::LocalImplicit,
        State::FieldLocation location = State::FieldLocation::Cell) {
    State::VariableDescriptor descriptor;
    descriptor.name = name;
    descriptor.location = location;
    descriptor.updatePolicy = policy;
    descriptor.halo.depth = depth;
    descriptor.halo.stages = State::HaloSyncStage::BeforeRHS
        | State::HaloSyncStage::AfterUpdate
        | State::HaloSyncStage::BeforeOutput;
    return descriptor;
}
}

EulerianStepper::EulerianStepper(
        Physics::PhaseSystems::PhaseSystem& system,
        Turbulence::EquationSystem& turbulence,
        Physics::PhaseSystems::PhaseSourceRegistry& sources,
        Physics::PhaseSystems::PhaseBoundaryApplicator& boundary,
        const System::ExecutableEquationSystem& equations,
        const System::CompiledNumericalSystem& numerics,
        const System::CompiledSolvePlan& solvePlan,
        const System::RuntimeRequirements& requirements)
    : system_(system), executable_(equations), numerics_(numerics),
      solve_(solvePlan),
      runtime_(requirements),inputs_([&]() -> const System::PhaseNumericalConfig& {
          const auto* inputs=System::requiredPhaseInputs({equations,numerics,solvePlan,requirements});
          if(!inputs)throw std::runtime_error("Eulerian operations have no compiled phase resource contract.");
          return *inputs;
      }()),turbulence_(turbulence),boundary_(boundary),sourceRegistry_(sources),
      equations_(system_,inputs_,workspace_) {
    if (numerics_.phaseTransport.convection
        != FDM::PhaseConvectionScheme::Upwind) {
        throw std::runtime_error(
            "EulerianStepper has no provider for the compiled phase "
            "convection scheme.");
    }
    // Eulerian runtime 的 domain 是 phase state + shared-pressure constraint；
    // 判据来自 executable system，而不是 density/pressure 标签。
    if (!System::hasConstraint(equations,"C_SHARED_PRESSURE")) {
        throw std::runtime_error(
            "EulerianStepper requires the shared-pressure constraint "
            "formulation in its executable equation system.");
    }
    std::vector<std::string> phaseNames;
    for (const auto& phase:system_.phases()) phaseNames.push_back(phase.name);
    System::validateEulerianAssemblyBindings(solve_.compiledProgram,phaseNames,system_.referencePhaseIndex());
    workspace_.setupLike(system_);
    System::validateEulerianTurbulenceBindings(solve_.compiledProgram,phaseNames,turbulence_.config());
    equations_.attachTurbulence(&turbulence_);
}

void EulerianStepper::registerState(State::StateBundle& state,int localBlockId) {
    Field& geometry=state.singlePatch();
    if(state_ || &geometry!=&system_.geometry() || localBlockId<0)
        throw std::invalid_argument("Eulerian state registration needs one unbound PhaseSystem patch and its block ID.");
    state_=&state;
    localBlockId_=localBlockId;
    const int depth = geometry.NG();
    state.registerAuxiliary(
        distributedScalar("pressure", depth,
                          State::UpdatePolicy::PressureCorrection),
        localBlockId, geometry, system_.sharedPressure());
    for (size_t phase = 0; phase < system_.phases().size(); ++phase) {
        auto& phaseState = system_.phases()[phase];
        auto& primary = phaseState.primary;
        auto& primitive = phaseState.primitive;
        const std::string prefix = "phase" + std::to_string(phase) + ".";
        auto addLocalScalar = [&](const std::string& suffix,
                                  ScalarField& value) {
            state.distributed.add(State::scalarView(
                prefix + suffix, localBlockId, geometry, value, 0,
                State::HaloSyncStage::None, State::ExchangeKind::None));
        };
        auto addLocalVector = [&](const std::string& suffix,
                                  Physics::PhaseSystems::PhaseVectorField& value) {
            state.distributed.add(State::scalarComponentsView(
                prefix + suffix, localBlockId, geometry,
                {&value[0], &value[1], &value[2]}, 0,
                State::HaloSyncStage::None, State::ExchangeKind::None));
        };
        state.registerAuxiliary(
            distributedScalar(prefix + "mass", depth),
            localBlockId, geometry, primary.phaseMass);
        state.distributed.add(State::scalarComponentsView(
            prefix + "momentum", localBlockId, geometry,
            {&primary.momentum[0], &primary.momentum[1],
             &primary.momentum[2]}, depth,
            State::HaloSyncStage::BeforeRHS
                | State::HaloSyncStage::AfterUpdate
                | State::HaloSyncStage::BeforeOutput));
        state.registerAuxiliary(
            distributedScalar(prefix + "enthalpy", depth),
            localBlockId, geometry, primary.phaseEnthalpy);
        addLocalScalar("alpha", primitive.alpha);
        addLocalScalar("density", primitive.density);
        addLocalVector("velocity", primitive.velocity);
        addLocalScalar("temperature", primitive.temperature);
        addLocalScalar("primitiveEnthalpy", primitive.enthalpy);

        auto& diagonal = workspace_.momentumDiagonal.at(phase);
        state.registerAuxiliary(
            distributedScalar(prefix + "momentumDiagonal", depth,
                              State::UpdatePolicy::DerivedOnly),
            localBlockId, geometry, diagonal);
        addLocalVector("predictedVelocity",
                       workspace_.predictedVelocity.at(phase));
        addLocalVector("previousVelocity",
                       workspace_.previousVelocity.at(phase));
        addLocalScalar("previousMass",
                       workspace_.previousPhaseMass.at(phase));
        addLocalVector("previousMomentum",
                       workspace_.previousMomentum.at(phase));
        addLocalScalar("previousEnthalpy",
                       workspace_.previousPhaseEnthalpy.at(phase));
        state.distributed.add(State::workspaceView(
            prefix + "volumeFaceFlux", localBlockId, geometry,
            workspace_.faceFlux.at(phase).volume, 3, depth,
            State::HaloSyncStage::None,
            State::ExchangeKind::CanonicalFaceFlux,
            State::FieldLocation::Face));
        state.distributed.add(State::workspaceView(
            prefix + "massFaceFlux", localBlockId, geometry,
            workspace_.faceFlux.at(phase).mass, 3, depth,
            State::HaloSyncStage::None,
            State::ExchangeKind::CanonicalFaceFlux,
            State::FieldLocation::Face));

    }
    for (auto& turbulence:turbulence_.states()) {
        const auto prefix="phase"+std::to_string(turbulence.phaseIndex)+".";
        const auto addTurbulence=[&](const std::string& suffix,ScalarField& value) {
            if (!value.empty()) state.registerAuxiliary(distributedScalar(prefix+suffix,depth),localBlockId,geometry,value);
        };
        addTurbulence("k",turbulence.kineticEnergy.variable);
        addTurbulence("epsilon",turbulence.dissipation.variable);
        addTurbulence("omega",turbulence.specificDissipation.variable);
        addTurbulence("mu_t",turbulence.eddyViscosity);
    }
    state.registerAuxiliary(
        distributedScalar("pressureCorrection", depth,
                          State::UpdatePolicy::PressureCorrection),
        localBlockId, geometry, workspace_.pressureCorrection);
    state.registerAuxiliary(
        distributedScalar("previousPressure", depth,
                          State::UpdatePolicy::DerivedOnly),
        localBlockId, geometry, workspace_.previousPressure);
}

void EulerianStepper::applyBoundaryAndSynchronize() {
    boundary_.applySharedPressure(
        system_.geometry(), system_.sharedPressure(),
        inputs_.pressureBoundary);
    for (size_t phase = 0; phase < system_.phases().size(); ++phase) {
        boundary_.apply(system_.geometry(), system_.phaseProperties(phase),
                        system_.phases()[phase]);
    }
    synchronizePrimaryState();
    equations_.applyTurbulenceBoundary();
    synchronizeTurbulenceState();
}

void EulerianStepper::synchronizeTurbulenceState() {
    if (!services_.executionRuntime || !turbulence_.active()) return;
    const int depth = system_.geometry().NG();
    std::vector<Execution::FieldAccess> writes;
    std::vector<Execution::FieldAccess> reads;
    for (size_t phase = 0; phase < turbulence_.states().size(); ++phase) {
        const auto& state = turbulence_.states()[phase];
        const std::string prefix = "phase" + std::to_string(state.phaseIndex) + ".";
        const std::vector<std::pair<std::string, const ScalarField*>> fields{
            {prefix + "k", &state.kineticEnergy.variable},
            {prefix + "epsilon", &state.dissipation.variable},
            {prefix + "omega", &state.specificDissipation.variable},
            {prefix + "mu_t", &state.eddyViscosity}};
        for (const auto& item : fields) {
            if (item.second->empty()) continue;
            writes.push_back(Execution::writeOwned(item.first));
            reads.push_back(Execution::readHalo(item.first,depth));
        }
    }
    if (!writes.empty()) {
        services_.executionRuntime->finalize({"Eulerian turbulence update",writes});
        services_.executionRuntime->prepare({"Eulerian turbulence stencil",reads});
    }
}

void EulerianStepper::synchronizePrimaryState() {
    if (services_.executionRuntime) {
        const int depth = system_.geometry().NG();
        std::vector<Execution::FieldAccess> writes{
            Execution::writeOwned("pressure")};
        std::vector<Execution::FieldAccess> reads{
            Execution::readHalo("pressure",depth)};
        for (size_t phase=0; phase<system_.phases().size(); ++phase) {
            const std::string prefix="phase"+std::to_string(phase)+".";
            for (const auto* suffix : {"mass","momentum","enthalpy"}) {
                writes.push_back(Execution::writeOwned(prefix+suffix));
                reads.push_back(Execution::readHalo(prefix+suffix,depth));
            }
        }
        services_.executionRuntime->finalize({"Eulerian primary-state update",writes});
        services_.executionRuntime->prepare({"Eulerian primary-state stencil",reads});
    }
    system_.recoverPrimitiveState();
}

void EulerianStepper::synchronizePressureCorrection() {
    if (!services_.executionRuntime) return;
    const int depth=system_.geometry().NG();
    services_.executionRuntime->finalize({
        "Eulerian pressure-correction update",
        {Execution::writeOwned("pressureCorrection")}});
    services_.executionRuntime->prepare({
        "Eulerian pressure-correction stencil",
        {Execution::readHalo("pressureCorrection",depth)}});
}

void EulerianStepper::synchronizeMomentumDiagonal() {
    if (!services_.executionRuntime) return;
    const int depth=system_.geometry().NG();
    std::vector<Execution::FieldAccess> writes;
    std::vector<Execution::FieldAccess> reads;
    for (size_t phase=0; phase<workspace_.momentumDiagonal.size(); ++phase) {
        const std::string name="phase"+std::to_string(phase)
            +".momentumDiagonal";
        writes.push_back(Execution::writeOwned(name));
        reads.push_back(Execution::readHalo(name,depth));
    }
    services_.executionRuntime->finalize({"Eulerian momentum-diagonal update",writes});
    services_.executionRuntime->prepare({"Eulerian momentum interpolation stencil",reads});
}

void EulerianStepper::assembleCanonicalPhaseFlux() {
    if (!services_.executionRuntime) return;
    if (!state_) {
        throw std::runtime_error(
            "Eulerian canonical face synchronization requires bound state.");
    }
    for (size_t phase=0; phase<workspace_.faceFlux.size(); ++phase) {
        const std::string prefix="phase"+std::to_string(phase)+".";
        for (const std::string& name : {
                 prefix+"volumeFaceFlux", prefix+"massFaceFlux"}) {
            const auto registered = state_->distributed.select(
                name, State::HaloSyncStage::None);
            if (registered.empty()) {
                throw std::runtime_error(
                    "Eulerian canonical face workspace '"+name
                    +"' was not bound before timestep execution.");
            }
            std::vector<State::DistributedFieldView> borrowed;
            borrowed.reserve(registered.size());
            for (const auto* view : registered) borrowed.push_back(*view);
            // Face workspaces remain solver-owned.  The runtime only borrows
            // their registered views to apply the canonical owner -> COPY
            // synchronization; no second face-flux storage is created.
            services_.executionRuntime->synchronizeTransient(borrowed);
        }
    }
}

double EulerianStepper::stableTimeStep(double cfl) {
    if (!prepared_)throw std::logic_error("Eulerian time-step estimate requires bound rows.");
    double transportLimit = equations_.stableTimeStep(cfl);
    // 相间项可依赖试算区间。先统一所有规范行的输运上限，再用同一时间区间估算源项限制。
    if (services_.executionRuntime->distributed())
        transportLimit=services_.executionRuntime->globalMinimum(transportLimit);
    const double probeDt = std::min(transportLimit, numerics_.dt.maxDeltaT);
    if (!std::isfinite(probeDt) || probeDt <= 0.0) {
        throw std::runtime_error(
            "Eulerian stable-time-step probe is invalid.");
    }
    applyBoundaryAndSynchronize();
    system_.computeInterphase(probeDt, workspace_.previousVelocity);
    sourceRegistry_.assemble(system_, probeDt);
    turbulence_.prepare(system_);
    synchronizeTurbulenceState();
    return std::min(
        std::min(
            transportLimit,
            equations_.sourceTimeStep(
                numerics_.phaseTransport.sourceCfl)),
        turbulence_.sourceTimeStep(
            system_, numerics_.phaseTransport.sourceCfl));
}

void EulerianStepper::bindServices(FDM::SolverServices services) {
    if (servicesBound_) {
        throw std::runtime_error(
            "EulerianStepper services are already bound for this lifecycle.");
    }
    services_ = services;
    servicesBound_ = true;
}

void EulerianStepper::bindSolvePlan(
        const System::CompiledSolvePlan& plan) {
    if (solveStagesBound_) {
        throw std::runtime_error(
            "EulerianStepper solve plan is already bound.");
    }
    if (&plan != &solve_) {
        throw std::runtime_error(
            "EulerianStepper received a plan other than its resolved plan.");
    }
    const bool planSolvesTurbulence = System::requiresOperation(runtime_,System::OpIds::EeTurbulenceSolve);
    if (planSolvesTurbulence != turbulence_.hasTransportEquations()) {
        throw std::runtime_error(
            "Compiled Plan turbulence operations do not match the resolved "
            "Eulerian turbulence equations.");
    }
    solveStagesBound_ = true;
}

void EulerianStepper::bindState(State::StateBundle& state) {
    if (&state!=state_ || &state.singlePatch()!=&system_.geometry() || !services_.executionRuntime)
        throw std::runtime_error("Eulerian execution requires its registered phase state, patch and runtime.");
    services_.executionRuntime->attachState(state);
    equations_.bindRows(*services_.executionRuntime,localBlockId_);
}

void EulerianStepper::prepare(FDM::SolverState& state) {
    if (!servicesBound_ || !solveStagesBound_) {
        throw std::runtime_error(
            "EulerianStepper requires services and a solve plan before state preparation.");
    }
    if (!state.bundle) {
        throw std::runtime_error(
            "EulerianStepper::prepare requires a StateBundle.");
    }
    if (prepared_) throw std::logic_error("EulerianStepper is already prepared.");
    bindState(*state.bundle);
    realizedState_ = System::realizeState(executable_.state,runtime_,*state.bundle,solve_.compiledProgram.stateViews);
    for (const auto& view:solve_.compiledProgram.stateViews) {
        if (view.owner!=System::StateViewOwner::NumericalProvider || view.kind==System::StateViewKind::Physical) continue;
        auto fields=state.bundle->distributed.select(view.storage,State::HaloSyncStage::None);
        if (fields.size()!=1) throw std::runtime_error("Eulerian provider view lacks existing backing: "+view.storage);
        realizedState_.bindView(view.symbol,view.kind,*fields.front());
    }
    registerOperations();
    operations_.retain(runtime_.report.requiredOperations);
    Run::PlanExecutor::sealBindings(solve_,operations_);
    prepared_=true;
}

FDM::StepResult EulerianStepper::advance(FDM::SolverState& state) {
    if (!prepared_) throw std::logic_error("EulerianStepper requires prepare before advance.");
    if (state.bundle!=state_ || &state_->singlePatch()!=&system_.geometry())
        throw std::runtime_error("EulerianStepper cannot switch state or patch after binding.");
    nextEvent_=state.nextEvent;
    pendingDt_=0.;
    lastSummary_={};
    const Run::PlanTraceContext trace{state_->step,state_->time,&pendingDt_};
    Run::PlanExecutor::execute(solve_,operations_,&trace);
    return {true,state_->dt,state_->time,state_->step,false,false,{}};
}

void EulerianStepper::registerOperations() {
    operations_.bind(System::OpIds::EeDtCompute,"flow.eulerian-pressure",[this] {
        pendingDt_=std::min({
            nextEvent_.time-state_->time,
            numerics_.dt.maxDeltaT,
            stableTimeStep(numerics_.dt.cfl)});
        pendingDt_=services_.executionRuntime->globalMinimum(pendingDt_);
        pendingDt_=Time::stepToEvent(state_->time,nextEvent_,pendingDt_,numerics_.dt.stepAlignment);
        if(!std::isfinite(pendingDt_)||pendingDt_<=0.0
            ||pendingDt_>nextEvent_.time-state_->time) {
            throw std::runtime_error(
                "Eulerian EulerianStepper produced an invalid time step.");
        }
    });
    operations_.bind(System::OpIds::EeStepBegin,"flow.eulerian-pressure",[this] {
        if (!std::isfinite(pendingDt_) || pendingDt_ <= 0.0) {
            throw std::runtime_error(
                "Eulerian Plan began a step before computing a valid dt.");
        }
        if (pendingPressureCorrection_) {
            throw std::runtime_error(
                "Eulerian Plan retained an unpublished pressure correction.");
        }
        equations_.beginTurbulenceStep(state_->step);
        equations_.resetTurbulenceDiagnostics();
        applyBoundaryAndSynchronize(); system_.validateState("pre-interphase");
    });
    operations_.bind(System::OpIds::EeInterphaseCompute,"flow.eulerian-pressure",[this] { system_.computeInterphase(pendingDt_,workspace_.previousVelocity); });
    operations_.bind(System::OpIds::EeSourcesAssemble,"flow.eulerian-pressure",[this] { sourceRegistry_.assemble(system_,pendingDt_); });
    if (turbulence_.active()) {
        operations_.bind(System::OpIds::EeTurbulencePrepare,"flow.eulerian-turbulence",[this] {
            turbulence_.prepare(system_);
            equations_.publishTurbulenceCoefficients(state_->step,lastSummary_.outerCorrectors);
            synchronizeTurbulenceState();
        });
    }
    operations_.bind(System::OpIds::EeSourcesValidate,"flow.eulerian-pressure",[this] {
        equations_.validateSourceStep(pendingDt_);
    });
    operations_.bind(System::OpIds::EeMomentumDiagonal,"flow.eulerian-pressure",[this] { equations_.initializeMomentumDiagonal(pendingDt_); });
    operations_.bind(System::OpIds::EeMomentumFlux,"flow.eulerian-pressure",[this] { equations_.buildMomentumInterpolatedFlux(); });
    operations_.bind(System::OpIds::EeFaceFluxCanonical,"flow.eulerian-pressure",[this] { assembleCanonicalPhaseFlux(); });
    operations_.bind(System::OpIds::EeContinuityAssemble,"flow.eulerian-pressure",[this] { equations_.assembleContinuity(pendingDt_,lastSummary_); });
    operations_.bind(System::OpIds::EeBoundaryPrepare,"flow.eulerian-pressure",[this] { applyBoundaryAndSynchronize(); });
    operations_.bind(System::OpIds::EeMomentumSolve,"flow.eulerian-pressure",[this] { equations_.solveMomentumPredictors(pendingDt_); });
    operations_.bind(System::OpIds::EeInterphaseCorrect,"flow.eulerian-pressure",[this] { equations_.applySemiImplicitInterphase(pendingDt_); });
    operations_.bind(System::OpIds::EeBoundaryAfterMomentum,"flow.eulerian-pressure",[this] { applyBoundaryAndSynchronize(); });
    operations_.bind(System::OpIds::EeDiagonalSync,"flow.eulerian-pressure",[this] { synchronizeMomentumDiagonal(); });
    operations_.bind(System::OpIds::EeMomentumFluxAfter,"flow.eulerian-pressure",[this] { equations_.buildMomentumInterpolatedFlux(); });
    operations_.bind(System::OpIds::EeFaceFluxCanonicalAfter,"flow.eulerian-pressure",[this] { assembleCanonicalPhaseFlux(); });
    operations_.bind(System::OpIds::EePressureSolve,"flow.eulerian-pressure",[this] {
        if (pendingPressureCorrection_) {
            throw std::runtime_error(
                "Pressure solve started before the previous result was published.");
        }
        pendingPressureCorrection_=equations_.solvePressureCorrection();
    });
    operations_.bind(System::OpIds::EePressurePublish,"flow.eulerian-pressure",[this] {
        if (!pendingPressureCorrection_) {
            throw std::runtime_error(
                "Pressure publish has no pending linear-solve result.");
        }
        equations_.setPressureCorrection(
            pendingPressureCorrection_->solution);
        lastSummary_.pressureIterations+=
            pendingPressureCorrection_->iterations;
        lastSummary_.pressureResidual=
            pendingPressureCorrection_->relativeResidual;
        ++lastSummary_.pressureCorrections;
        pendingPressureCorrection_.reset();
    });
    operations_.bind(System::OpIds::EePressureSync,"flow.eulerian-pressure",[this] { synchronizePressureCorrection(); });
    operations_.bind(System::OpIds::EePhaseCorrect,"flow.eulerian-pressure",[this] { equations_.correctAllPhases(); });
    operations_.bind(System::OpIds::EeFaceFluxCorrect,"flow.eulerian-pressure",[this] { equations_.correctCanonicalFaceFlux(); });
    operations_.bind(System::OpIds::EeBoundaryAfterPressure,"flow.eulerian-pressure",[this] { applyBoundaryAndSynchronize(); });
    operations_.bind(System::OpIds::EeFaceFluxCanonicalPressure,"flow.eulerian-pressure",[this] { assembleCanonicalPhaseFlux(); });
    operations_.bind(System::OpIds::EeEnergySolve,"flow.eulerian-pressure",[this] { equations_.solvePhaseEnergy(pendingDt_); });
    if (turbulence_.hasTransportEquations()) {
        operations_.bind(System::OpIds::EeTurbulenceSolve,"flow.eulerian-turbulence",[this] {
            equations_.solveTurbulence(pendingDt_,state_->step,lastSummary_.outerCorrectors);
        });
        operations_.bind(System::OpIds::EeTurbulenceBoundary,"flow.eulerian-turbulence",[this] { equations_.applyTurbulenceBoundary(); });
        operations_.bind(System::OpIds::EeTurbulenceValidate,"flow.eulerian-turbulence",[this] { turbulence_.validate(system_,"linear solve"); });
        operations_.bind(System::OpIds::EeTurbulenceRefresh,"flow.eulerian-turbulence",[this] { equations_.refreshTurbulenceClosure(); });
    }
    operations_.bind(System::OpIds::EeBoundaryFinal,"flow.eulerian-pressure",[this] { applyBoundaryAndSynchronize(); });
    operations_.bind(System::OpIds::EeOuterValidate,"flow.eulerian-pressure",[this] { system_.validateState("PIMPLE outer corrector"); ++lastSummary_.outerCorrectors; });
    operations_.bind(System::OpIds::EeStepCommit,"flow.eulerian-pressure",[this] { commitPhaseFields(); });
    operations_.bind(System::OpIds::TimeCommit,"flow.eulerian-pressure",[this] {
        if (pendingPressureCorrection_)
            throw std::runtime_error("Eulerian timestep cannot commit with an unpublished pressure correction.");
        state_->dt=pendingDt_;
        state_->time+=pendingDt_;
        ++state_->step;
    });
}

void EulerianStepper::commitPhaseFields() {
    equations_.commitTimeLevel(state_->step);
    lastSummary_.pressureStructureRebuilds =
        equations_.pressureReuseStatistics().structureRebuilds;
    lastSummary_.pressureLinearSolves =
        equations_.pressureReuseStatistics().solves;
    const auto turbulenceReuse =
        equations_.turbulenceReuseStatistics();
    lastSummary_.turbulenceIterations =
        equations_.turbulenceIterations();
    lastSummary_.turbulenceResidual =
        equations_.turbulenceResidual();
    lastSummary_.turbulenceStructureRebuilds =
        turbulenceReuse.structureRebuilds;
    lastSummary_.turbulenceLinearSolves = turbulenceReuse.solves;
    // 与代数行使用同一规范持有者，否则共享点的体积分会在全局归约时重复。
    for (int cell : equations_.ownedCells()) {
        int i = 0, j = 0, k = 0;
        system_.geometry().getIJK(cell, i, j, k);
        const auto& geometry = system_.config().eulerianEulerian;
        double emptyThickness = 1.0;
        bool representativePlane = true;
        const std::array<int,3> coordinates{i,j,k};
        for (int axis = 0; axis < 3; ++axis) {
            if (Math::isDirectionActiveIndex(axis)) continue;
            if (coordinates[(size_t)axis] != system_.geometry().NG()) {
                representativePlane = false;
                break;
            }
            const int last = system_.geometry().NG()
                + (axis == 0 ? system_.geometry().NX()
                   : axis == 1 ? system_.geometry().NY()
                               : system_.geometry().NZ()) - 1;
            const auto coordinate = [&](int index) {
                return axis == 0 ? system_.geometry().X(index,j,k)
                    : axis == 1 ? system_.geometry().Y(i,index,k)
                                : system_.geometry().Z(i,j,index);
            };
            emptyThickness = std::abs(
                coordinate(last)-coordinate(system_.geometry().NG()));
            if (!std::isfinite(emptyThickness)
                || emptyThickness <= 0.0) {
                throw std::runtime_error(
                    "Eulerian diagnostics found invalid empty thickness.");
            }
        }
        if (!representativePlane) continue;
        const double volume = 1.0 / Ops::inverseCellVolume(
            system_.geometry(), i, j, k,
            geometry.axisymmetric, geometry.radialCoordinate)
            / emptyThickness;
        double sum = 0.0;
        for (const auto& phase : system_.phases()) {
            sum += phase.primitive.alpha.values()[(size_t)cell];
            lastSummary_.totalPhaseMass += volume
                * phase.primary.phaseMass.values()[(size_t)cell];
            lastSummary_.totalPhaseEnthalpy += volume
                * phase.primary.phaseEnthalpy.values()[(size_t)cell];
        }
        lastSummary_.totalWallHeat += volume * (
            system_.sources().wallBoilingConvectiveHeat
                .values()[(size_t)cell]
            + system_.sources().wallBoilingQuenchingHeat
                .values()[(size_t)cell]
            + system_.sources().wallBoilingEvaporativeHeat
                .values()[(size_t)cell]);
        lastSummary_.maxAlphaSumError = std::max(
            lastSummary_.maxAlphaSumError, std::abs(sum - 1.0));
    }
}

} // namespace SF::EulerianEulerian
