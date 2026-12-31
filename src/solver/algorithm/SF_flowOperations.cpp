#include "core/system/SF_operationIds.h"
#include "solver/algorithm/time/SF_time.h"
/// @file SF_flowOperations.cpp
/// @brief 原 flow/RK/pressure workspace 的稳定 owner；只绑定冻结的单操作内核。
///
/// Data flow:
///   StateBundle + numerical providers -> OpRegistry
///       -> CompiledSolvePlan -> PlanExecutor -> committed state/time
///
/// 本文件不拥有 RK stage loop；stage 数学由 Time::Explicit 实现。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#include "solver/algorithm/SF_flowOperations.h"
#include "solver/algorithm/SF_equationBinding.h"
#include "solver/discretization/structured/SF_boundarySupport.h"
#include "solver/algorithm/SF_pressureProviderBinding.h"
#include "solver/algorithm/SF_conservativeRHS.h"
#include "solver/algorithm/time/SF_explicit.h"
#include "solver/algorithm/SF_highOrderTrace.h"
#include "solver/run/SF_planExecutor.h"
#include "solver/system/SF_methodObjects.h"
#include "solver/system/SF_stateRealization.h"
#include "core/system/SF_formula.h"
#include "core/system/SF_scheduleIds.h"
#include "solver/system/SF_numericalCompiler.h"
#include "SF_numericsPolicy.h"
#include "SF_physicalState.h"
#include "SF_rusanovEOS.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

namespace SF::SolverAlgorithm {
FlowOperations::FlowOperations(const System::Program& inputs,
        State::StateBundle& state, const FDM::SolverServices& services,
        System::StateRealization& realized, const Time::StepEvent& nextEvent)
    : executable_(inputs.equations)
    , numerics_(inputs.numerics)
    , solve_(inputs.solve)
    , runtime_(inputs.runtime)
    , services_(services), state_(&state), realizedState_(realized)
    , nextEvent_(nextEvent) {
    if(!std::isfinite(numerics_.dt.cfl) || numerics_.dt.cfl<=0 || !std::isfinite(numerics_.dt.maxDeltaT) || numerics_.dt.maxDeltaT<=0)
        throw std::runtime_error("Flow execution requires a finite positive compiled dt policy");
    if (System::requiredPackedComponents(executable_.state,solve_.compiledProgram,"conservative")>0) {
        equations_=std::make_unique<SF::Equation::Compressible::System>();
    }
    if(services_.boundaryPipeline)
        if(auto* modes=services_.boundaryPipeline->explicitModes())
            for(auto& mode:*modes) boundaryStages_.push_back({&mode});
    if (!equations_ && (System::requiresOperation(runtime_,System::OpIds::FlowStepPrepare)
        || System::requiresOperation(runtime_,"flow.stage.rhs")
        || System::requiresOperation(runtime_,System::OpIds::ExplicitStageExecute)))
        throw std::runtime_error("Requested conservative operations require declared packed conservative STATE backing.");

}

void FlowOperations::prepare(std::shared_ptr<FaceFluxExecution> faces) {
    if (prepared_) throw std::logic_error("Flow operation resources are already bound.");
    const auto& closures=executable_.boundaryClosures;
    const bool needsBoundary=std::any_of(closures.begin(),closures.end(),
        [](const auto& closure) { return closure.needsImmersedPort(); });
    if (needsBoundary!=services_.immersed.hasBoundaryReconstruction())
        throw std::runtime_error("The compiled packed boundary and bound reconstruction port do not match.");
    for (const auto& closure:closures) {
        if (!closure.packedState) continue;
        const auto& required=*closure.packedState;
        const auto fields=state_->distributed.select(required.storage,State::HaloSyncStage::None);
        for (const auto* patch:state_->patches)
            if (std::none_of(fields.begin(),fields.end(),[&](const auto* view) {
                return view->geometry==patch && view->components==required.components && view->read
                    && (closure.publishesSamples() || view->write);
            })) throw std::runtime_error(closure.id+": missing required packed boundary access to "+required.storage);
    }
    faces_=std::move(faces);
    if (System::requiresOperation(runtime_,System::OpIds::PressurePrepare)) {
        auto providers=bindPressureProvider({executable_,numerics_,solve_,runtime_},faces_.get());
        pressureOperators_=std::move(providers.constant);
        conservativePressureCorrector_=std::move(providers.conservative);
    }
    bindState();
    if (conservativePressureCorrector_) {
        if (state_->patches.size()!=1)
            throw std::runtime_error("Conservative pressure provider requires one patch.");
        conservativePressureCorrector_->bindStateViews(realizedState_,*state_->patches.front());
    }
    if (pressureOperators_) {
        if (!services_.executionRuntime)
            throw std::runtime_error("Pressure operations require a bound execution runtime.");
        pressureOperators_->bind(realizedState_,*services_.executionRuntime);
    }
    prepared_=true;
}

void FlowOperations::bindTemporalStateViews() {
    std::size_t index=0;
    for (const auto& demand:solve_.compiledProgram.stateViews) {
        if (demand.kind!=System::StateViewKind::OldTime
            && demand.kind!=System::StateViewKind::Stage) continue;
        if (demand.producer) continue; // Generic producer binding owns derived Stage views.
        if (std::none_of(solve_.compiledProgram.steps.begin(),solve_.compiledProgram.steps.end(),[&](const auto& call) {
            return call.temporalRhs=="flow.stage.rhs" && call.temporalResidual && call.target.symbol==demand.symbol;
        })) continue;
        for (std::size_t patch=0;patch<state_->patches.size();++patch) {
            if (index==temporalViews_.size())
                temporalViews_.push_back(std::make_unique<State::DistributedFieldView>());
            auto& view=*temporalViews_[index++];
            Field* geometry=state_->patches[patch];
            view.name=demand.storage;view.blockId=(int)patch;view.geometry=geometry;
            view.components=demand.components;view.haloDepth=geometry->NG();
            view.exchange=State::ExchangeKind::None;
            // This view is owned by this implementation; an owning capture would form a cycle.
            view.read=[this,geometry,patch,demand,symbolPointer=&executable_.state.at(demand.symbol)](int cell,int component) {
                if (component<0 || component>=demand.components)
                    throw std::out_of_range("Temporal STATE view component is out of range.");
                const auto& symbol=*symbolPointer;
                if (symbol.storageBinding==System::StorageBinding::NamedDistributed) {
                    auto* registry=services_.equationSystem ? services_.equationSystem->variables(*geometry) : &state_->transported;
                    if (!registry) throw std::runtime_error("Temporal scalar has no active registry.");
                    const auto& variables=registry->variables();
                    const auto found=std::find_if(variables.begin(),variables.end(),[&](const auto& value) {return value.descriptor.name==symbol.storageKey;});
                    if (found==variables.end()) throw std::runtime_error("Temporal scalar missing registered storage: "+symbol.storageKey);
                    if (demand.kind==System::StateViewKind::OldTime)
                        return explicitWorkspace_.patches.at(patch).registered.at(found-variables.begin()).q0.at((size_t)cell);
                    if (!explicitWorkspace_.active || explicitWorkspace_.nextStage!=demand.stage)
                        throw std::runtime_error("Scalar Stage STATE view is outside its active stage lifetime.");
                    return found->value->values().at((size_t)cell);
                }
                if (demand.kind==System::StateViewKind::OldTime)
                    return explicitWorkspace_.patches.at(patch).q0.at(
                        (size_t)cell*geometry->NVar()+demand.componentOffset+component);
                if (!explicitWorkspace_.active || explicitWorkspace_.nextStage!=demand.stage)
                    throw std::runtime_error("Stage STATE view is outside its active stage lifetime.");
                int i=0,j=0,k=0;geometry->getIJK(cell,i,j,k);
                return (*geometry)(i,j,k,demand.componentOffset+component);
            };
            view.write=[](int,int,double) {
                throw std::runtime_error("Temporal STATE view is published by the time provider.");
            };
            realizedState_.bindView(demand.symbol,demand.kind,view,demand.stage);
        }
    }
}

void FlowOperations::bindState() {
    // The constructor already borrows the state. prepare() binds the solve plan and workspace once.
    auto& state=*state_;
    state.validatePatches();
    const bool integratedSlip=std::any_of(state.patches.begin(),state.patches.end(),
        [](const Field* field){return field->hasIntegratedSlipWall();});
    if (integratedSlip && (state.patches.size()!=1 || !equations_
        || services_.transportModel || services_.equationSystem || !state.transported.empty()
        || services_.immersed.hasVariationalConstraint()
        || (services_.executionRuntime && services_.executionRuntime->distributed())))
        throw std::runtime_error("Linear slipWall half-cells require an uncoupled serial conservative patch.");

    if (evaluatesConservativeRhs()) {
        ConservativeRHS::validateTimestepState(
            state,numerics_);
        ConservativeRHS::validateConvectionGeometry(state,numerics_);
        if (numerics_.conservative && numerics_.conservative->positivity &&
            (services_.equationSystem || services_.immersed.hasBoundaryReconstruction() ||
             services_.immersed.hasVariationalConstraint() ||
             (services_.executionRuntime && services_.executionRuntime->distributed())))
            throw std::invalid_argument("convexFlux requires an unmodified single-patch Euler residual without external RHS additions or remote endpoints.");
    }
    if (!pressureOperators_) {
        ensureWorkspaces(state.patches);
        if (equations_) {
            const auto& inputs = System::NumericalCompiler::requireConservativeInputs(numerics_);
            const auto& ghost = numerics_.boundaryInputs().ghostReconstruction;
            const auto& immersed = services_.immersed;
            const bool inspectImmersed = immersed.hasBoundaryReconstruction()
                || immersed.hasVariationalConstraint()
                || inputs.ibmBoundary != FDM::IBMNearWallFlux::None;
            const bool fixedGhostPatch = immersed.hasBoundaryReconstruction()
                && state.patches.size() == 1
                && !(services_.executionRuntime && services_.executionRuntime->distributed());
            auto* stencil=immersed.boundary ? immersed.boundary->stencilBoundary() : nullptr;
            if (ghost.usesViscousCompatibility()!=bool(stencil)
                || (stencil && (!fixedGhostPatch || services_.transportModel || services_.equationSystem
                    || !state.transported.empty() || immersed.hasVariationalConstraint())))
                throw std::runtime_error("ViscousCompatibility needs a single fixed patch with matching stencil, constant transport and no extra transported fields.");
            for (std::size_t patch = 0; patch < workspaces_.size(); ++patch) {
                auto& plan = workspaces_[patch].facePlan;
                if (stencil) {
                    const auto& conv=System::NumericalCompiler::requireUniqueRecipe(numerics_,FDM::TermRole::Convection);
                    const auto& diff=System::NumericalCompiler::requireUniqueRecipe(numerics_,FDM::TermRole::Diffusion);
                    plan=Flux::buildBoundarySupport(*state.patches[patch],*stencil,inputs.molecularViscosity,
                        Flux::faceSupport(conv.convection(),diff.diffusion()));
                } else if (fixedGhostPatch) {
                    const auto& recipe = System::NumericalCompiler::requireUniqueRecipe(
                        numerics_, FDM::TermRole::Convection);
                    plan = Flux::buildFacePlan(*state.patches[patch], recipe,
                        inputs.ibmBoundary, ghost.accuracy(), inputs.nearWallFlux);
                } else {
                    plan = {inputs.ibmBoundary, ghost.accuracy(),
                            inputs.nearWallFlux,
                            inspectImmersed ? Flux::FaceClassification::Inspect
                                            : Flux::FaceClassification::Unimmersed,
                            {}};
                }
                if(inputs.boxHaloWidth) {
                    if(!services_.cartesianSpacing || workspaces_.size()!=1)
                        throw std::runtime_error("Transverse face support requires the bound Cartesian spacing of one local patch.");
                    plan.cartesianSpacing=services_.cartesianSpacing;
                }
            }
        }
    }
    if (evaluatesConservativeRhs()) emitConvectionContract();
}

bool FlowOperations::evaluatesConservativeRhs() const {
    return System::requiresOperation(runtime_,System::OpIds::ExplicitStageExecute) || System::requiresOperation(runtime_,"flow.stage.rhs");
}

void FlowOperations::ensureWorkspaces(const std::vector<Field*>& fields) {
    if (fields.empty()) {
        throw std::runtime_error("FlowOperations requires non-empty patches.");
    }
    workspaces_.resize(fields.size());
    for (size_t index = 0; index < fields.size(); ++index) {
        if (!fields[index]) {
            throw std::runtime_error("FlowOperations received null patch.");
        }
        workspaces_[index].ensureFor(*fields[index]);
    }
}

unsigned long long FlowOperations::conservativeGeneration() const {
    const auto fields=state_->distributed.select("conservative",State::HaloSyncStage::None);
    if (fields.size()!=1 || fields.front()->geometry!=&state_->singlePatch())
        throw std::runtime_error("A synchronous conservative stage needs one registered packed field.");
    return state_->distributed.generation("conservative",fields.front()->blockId);
}

void FlowOperations::prepareBoundaryState(
        const std::vector<Field*>& fields, double time, double dt) {
    if (!services_.boundaryPipeline)
        throw std::runtime_error("Conservative spatial evaluation requires a bound boundary pipeline.");
    services_.boundaryPipeline->prepare(fields,time,dt);
}

void FlowOperations::prepareStepBoundary() {
    if (!services_.boundaryPipeline)
        throw std::runtime_error("Conservative step entry requires a bound boundary pipeline.");
    services_.boundaryPipeline->prepareStepStart(*state_);
}

void FlowOperations::emitConvectionContract() {
    if (!services_.observer || !state_ || !state_->stateModel) return;
    const auto gamma = state_->stateModel->perfectGasGamma();
    std::ostringstream detail;
    const auto& convection = System::NumericalCompiler::requireUniqueRecipe(
        numerics_,FDM::TermRole::Convection);
    detail << "reconstruction="
           << FDM::toString(convection.convection())
           << ", method=" << (convection.fdWeno() ? "FDWENO" : "StateWENO")
           << (convection.fdWeno() ? ", fluxSplit=" : ", numericalFlux=") << FDM::toString(convection.flux())
           << ", recipe=" << FDM::toString(convection.id())
           << ", thermodynamics=PerfectGas(gamma=" << *gamma << ")"
           << ", execution=" << (convection.fdWeno() ? "split nodal flux, reconstruct in one face basis" : "reconstructed-face flux");
    if (convection.waveSpeed()!=FDM::WaveSpeed::None)
        detail << ", waveSpeed=" << FDM::toString(convection.waveSpeed());
    if (numerics_.conservative && numerics_.conservative->smoothFlux==FDM::SmoothFlux::Central6)
        detail << ", smoothFlux=central6 on full physical TENO6 stencils";
    if (numerics_.conservative && numerics_.conservative->positivity)
        detail << ", positivity=convexFlux, reserve=" << numerics_.conservative->positivity->reserve
               << ", characteristic increments around the face mean"
               << ", dt upper bound=CFL/sum(directional peak rates including boundary)";
    services_.observer->onSolverMessage({
        FDM::SolverMessageKind::Setup,
        "Convection contract", detail.str(),
        state_->step, state_->time, state_->dt});
}

void FlowOperations::validateStateClosure(Field& field, const char* stage) {
    const Numerics::PhysicalStateSummary summary =
        Numerics::validatePhysicalState(field, stage);
    if (!services_.observer) return;
    services_.observer->onSolverMessage({FDM::SolverMessageKind::StateClosure,
        "State closure", Numerics::formatPhysicalStateSummary(stage, summary),
        state_->step, state_->time, state_->dt});
}

void FlowOperations::validateDensityStateClosure(
        const std::vector<Field*>& fields, const char* stage) {
    ConservativeRHS::validateStateClosure(
        fields, *state_, services_, stage, false);
}

void FlowOperations::bindPressureOps(
        Run::OpRegistry& operations,
        Field& field,
        const Time::StepEvent& nextEvent,
        PressureBased::CorrectionSummary& pressureSummary) {
    if (!conservativePressureCorrector_) {
        throw std::runtime_error(
            "Generic PISO plan has no pressure operator provider.");
    }
    if (state_->patches.size() != 1 || state_->patches.front() != &field) {
        throw std::runtime_error(
            "Generic PISO capability currently requires exactly one patch.");
    }
    if (!state_->transported.empty() || services_.transportModel
        || services_.equationSystem || services_.immersed.boundary
        || services_.immersed.constraint || services_.immersed.system) {
        throw std::runtime_error(
            "Generic PISO capability supports laminar single-fluid state "
            "without transported, phase, turbulence, or IBM services.");
    }

    operations.bind(System::OpIds::PressurePrepare,"flow.conservative",[owner=shared_from_this(),this,&field,&nextEvent] {
        resetStep();
        if (!std::isfinite(nextEvent.time) || nextEvent.time <= state_->time) {
            throw std::runtime_error(
                "Generic PISO requires a finite positive time-step limit.");
        }
        prepareStepBoundary();
        ensureWorkspaces({&field});
        state_->validateThermodynamicBinding();
        state_->dt=Time::stepToEvent(state_->time,nextEvent,
            std::min(proposeTimeStep(),numerics_.dt.maxDeltaT),numerics_.dt.stepAlignment);
    });
    operations.bind(System::OpIds::MomentumAssemble,"flow.conservative",[owner=shared_from_this(),this,&field] {
        prepareBoundaryState({&field},state_->time,state_->dt);
        ConservativeRHS::assembleAllPatches(
            {&field},workspaces_,numerics_,boundSources_,*equations_,*state_,services_,state_->time);
    });
    operations.bind(System::OpIds::MomentumSolve,"flow.conservative",[owner=shared_from_this(),this,&field] {
        Time::Explicit::forwardEuler(
            field,workspaces_.front().residual,state_->dt);
        ConservativeRHS::publishIntegratedState({&field},*state_,services_);
        validateStateClosure(field,"Euler final");
    });
    operations.bind(System::OpIds::PressureBoundaryPrepare,"flow.conservative",[owner=shared_from_this(),this,&field] {
        prepareBoundaryState(
            {&field},state_->time+state_->dt,state_->dt);
        conservativePressureCorrector_->setExecutionRuntime(
            services_.executionRuntime);
        conservativePressureCorrector_->setInterfaceJumpProvider({});
    });
    operations.bind(System::OpIds::PressureAssemble,"flow.conservative",[owner=shared_from_this(),this,&field] {
        conservativePressureCorrector_->assemble({&field},state_->dt);
    });
    operations.bind(System::OpIds::PressureSolve,"flow.conservative",[owner=shared_from_this(),this] {
        conservativePressureCorrector_->solve();
    });
    operations.bind(System::OpIds::PressureUpdatePrepare,"flow.conservative",[owner=shared_from_this(),this] {
        conservativePressureCorrector_->preparePressureUpdate();
    });
    operations.bind(System::OpIds::VelocityCorrect,"flow.conservative",[owner=shared_from_this(),this] {
        conservativePressureCorrector_->correctVelocity();
    });
    operations.bind(System::OpIds::FluxCorrect,"flow.conservative",[owner=shared_from_this(),this] {
        conservativePressureCorrector_->correctFlux();
    });
    operations.bind(System::OpIds::PressureCorrectionCommit,"flow.conservative",[owner=shared_from_this(),this,&pressureSummary] {
        pressureSummary = conservativePressureCorrector_->commitPressureUpdate();
    });
    operations.bind(System::OpIds::PressureStepCommit,"flow.conservative",[owner=shared_from_this(),this,&field,&pressureSummary] {
        validateStateClosure(field,"flow correction");
        if (services_.observer) {
            std::ostringstream detail;
            detail << "iterations=" << pressureSummary.iterations
                   << ", residual=" << pressureSummary.finalResidual
                   << ", maxDiv(before)="
                   << pressureSummary.maxDivergenceBefore
                   << ", maxDiv(after)="
                   << pressureSummary.maxDivergenceAfter
                   << ", interfaceFaces=" << pressureSummary.interfaceFaces
                   << ", maxJump(target/correction)="
                   << pressureSummary.maxTargetPressureJump << "/"
                   << pressureSummary.maxCorrectionPressureJump
                   << ", HYPRE(rebuilds/solves)="
                   << pressureSummary.structureRebuilds << "/"
                   << pressureSummary.linearSolves;
            services_.observer->onSolverMessage({
                FDM::SolverMessageKind::StateClosure,
                "Flow correction",detail.str(),
                state_->step,state_->time,state_->dt});
        }
        prepareBoundaryState(
            {&field},state_->time+state_->dt,state_->dt);
    });
}

void FlowOperations::bindConstantPressureOps(
        Run::OpRegistry& operations) {
    if (!pressureOperators_ || state_->patches.size()!=1) {
        throw std::runtime_error(
            "Constant-density pressure operations require one local patch.");
    }
    operations.bind(System::OpIds::PressurePrepare,"flow.pressure-operators",[owner=shared_from_this(),this] {
        resetStep();
        pressureOperators_->prepare(state_->dt);
    });
    if(numerics_.projectedStages()) {
        operations.bind(System::OpIds::ProjectionStageBegin,"flow.pressure-operators",
                        [owner=shared_from_this(),this](const Run::ExecutionContext& context) {
            pressureOperators_->beginProjectionStage(context);
        });
        operations.bind(System::OpIds::ProjectionStageEnd,"flow.pressure-operators",
                        [owner=shared_from_this(),this](const Run::ExecutionContext& context) {
            pressureOperators_->endProjectionStage(context);
        });
    }
    operations.bind(System::OpIds::PressureStepBegin,"flow.pressure-operators",[owner=shared_from_this(),this] {
        pressureOperators_->beginFixedTimeStep();
    });
    operations.bind(System::OpIds::PressureIterationBegin,"flow.pressure-operators",[owner=shared_from_this(),this] {
        pressureOperators_->beginIteration();
    });
    operations.bind(System::OpIds::PressureBoundaryPrepare,"flow.pressure-operators",[owner=shared_from_this(),this] {
        pressureOperators_->preparePressureBoundary();
    });
    operations.bind(System::OpIds::PressureAssemble,"flow.pressure-operators",[owner=shared_from_this(),this] {
        pressureOperators_->assemblePressure();
    });
    operations.bind(System::OpIds::PressureSolve,"flow.pressure-operators",[owner=shared_from_this(),this] {
        pressureOperators_->solvePressure();
    });
    operations.bind(System::OpIds::PressureUpdatePrepare,"flow.pressure-operators",[owner=shared_from_this(),this] {
        pressureOperators_->preparePressureUpdate();
        state_->distributed.markModified("pressure");
    });
    operations.bind(System::OpIds::VelocityCorrect,"flow.pressure-operators",[owner=shared_from_this(),this] {
        pressureOperators_->correctVelocity();
        state_->distributed.markModified("velocity");
    });
    operations.bind(System::OpIds::FluxCorrect,"flow.rhie-chow",[owner=shared_from_this(),this](const Run::ExecutionContext& context) {
        const double time=state_->time+(context.stageIndex<0?1.:numerics_.time.recipe.outputAbscissa(context.stageIndex))*state_->dt;
        pressureOperators_->traceState("flux-before",state_->step,time,context.stageIndex);
        pressureOperators_->correctFlux();
        pressureOperators_->traceState("flux-after",state_->step,time,context.stageIndex);
    });
    operations.bind(System::OpIds::PressureCorrectionCommit,"flow.pressure-operators",[owner=shared_from_this(),this](const Run::ExecutionContext& context) {
        const auto summary=pressureOperators_->commitCorrection();
        if (services_.observer && !pressureOperators_->fixedTimeActive()) {
            std::ostringstream detail;
            if(context.stageIndex>=0) detail<<"stage="<<context.stageIndex+1<<"/"<<context.stageCount<<", ";
            detail << "iterations=" << summary.iterations
                   << ", relativeResidual=" << summary.relativeResidual
                   << ", maxDiv(before/after)="
                   << summary.maxDivergenceBefore << "/"
                   << summary.maxDivergenceAfter;
            services_.observer->onSolverMessage({
                FDM::SolverMessageKind::StateClosure,
                "Pressure continuity",detail.str(),
                state_->step,state_->time,state_->dt});
        }
    });
    operations.bind(System::OpIds::PressureRelaxationApply,"flow.pressure-operators",[owner=shared_from_this(),this] {
        pressureOperators_->applyRelaxation();
        state_->distributed.markModified("pressure");
        state_->distributed.markModified("velocity");
    });
    operations.bind(System::OpIds::PressureFluxConsistencyRestore,"flow.pressure-operators",[owner=shared_from_this(),this] {
        pressureOperators_->restoreFluxConsistency();
    });
    operations.bind(System::OpIds::PressureConvergenceEvaluate,"flow.pressure-operators",
                    [owner=shared_from_this(),this](const Run::ExecutionContext& context) {
        pressureOperators_->evaluateConvergence();
        if (services_.observer) {
            const auto summary=pressureOperators_->commitCorrection();
            std::ostringstream continuity;
            if(context.stageIndex>=0) continuity<<"stage="<<context.stageIndex+1<<"/"<<context.stageCount<<", ";
            continuity << "iterations=" << summary.iterations
                       << ", relativeResidual=" << summary.relativeResidual
                       << ", maxDiv(before/after)="
                       << summary.maxDivergenceBefore << "/"
                       << summary.maxDivergenceAfter;
            services_.observer->onSolverMessage({
                FDM::SolverMessageKind::StateClosure,
                "Pressure continuity",continuity.str(),
                state_->step,state_->time,state_->dt});
            std::ostringstream detail;
            if(context.stageIndex>=0) detail<<"stage="<<context.stageIndex+1<<"/"<<context.stageCount<<", ";
            detail << "maxDelta=" << pressureOperators_->iterationDelta()
                   << ", velocityDelta="
                   << pressureOperators_->velocityIterationDelta()
                   << ", pressureDelta="
                   << pressureOperators_->pressureIterationDelta()
                   << ", maxDiv=" << pressureOperators_->continuityDefect()
                   << ", candidateDiv="
                   << pressureOperators_->candidateContinuityDefect()
                   << ", fluxDelta="
                   << pressureOperators_->fluxIterationDelta();
            services_.observer->onSolverMessage({
                FDM::SolverMessageKind::StateClosure,
                "Fixed-time iteration",detail.str(),
                state_->step,state_->time,state_->dt});
        }
    });
    for(const auto& residual:solve_.compiledProgram.residuals)if(residual.producerOperation==System::OpIds::PressureConvergenceEvaluate)
        operations.bindResidual(residual.id,residual.provider,[owner=shared_from_this(),this](const auto&) {
            return std::vector<double>{pressureOperators_->iterationDelta(),pressureOperators_->continuityDefect()};
        },[owner=shared_from_this(),this](const auto& context) {
            return context.stageIndex<0 || pressureOperators_->convergenceReady();
        });
    operations.bind(System::OpIds::PressureIterationEnd,"flow.pressure-operators",[owner=shared_from_this(),this] {
        pressureOperators_->endIteration();
    });
    operations.bind(System::OpIds::PressureStepCommit,"flow.pressure-operators",[owner=shared_from_this(),this] {
        pressureOperators_->commitStep();
        pressureOperators_->traceState("accepted",state_->step,state_->time+state_->dt);
    });
}

void FlowOperations::bindExplicitOps(Run::OpRegistry& operations) {
    operations.bind(System::OpIds::FlowStepPrepare,"flow.conservative",[owner=shared_from_this(),this] {
        const auto& fields=state_->patches;
        resetStep();
        if (!std::isfinite(nextEvent_.time) || nextEvent_.time <= state_->time) {
            throw std::runtime_error(
                "SolverAlgorithm::FlowOperations requires a finite positive time-step limit.");
        }
        HighOrderTrace::beginPhysicalStep(state_->step);
        if (HighOrderTrace::activeFor(state_->step)) {
            HighOrderTrace::conservative("initial Q", fields);
            HighOrderTrace::gamma(*state_->stateModel);
        }
        prepareStepBoundary();
        if (!solve_.compiledProgram.temporalParticipants.empty())
            boundaryGeneration_=conservativeGeneration();
        if (HighOrderTrace::activeFor(state_->step)) {
            HighOrderTrace::conservative("boundary-prepared Q", fields, true);
        }
    });
    if (!System::requiresOperation(runtime_,System::OpIds::ExplicitStageExecute)) return;
    operations.bind(System::OpIds::FlowDtCompute,"flow.conservative",[owner=shared_from_this(),this] {
        const auto& fields=state_->patches;
        state_->dt=Time::stepToEvent(state_->time,nextEvent_,
            std::min(proposeTimeStep(),numerics_.dt.maxDeltaT),numerics_.dt.stepAlignment);
        if (HighOrderTrace::activeFor(state_->step)) {
            for (std::size_t patch = 0; patch < fields.size(); ++patch) {
                if (!fields[patch]) continue;
                const double legacyDt = deltaT(
                    *fields[patch], numerics_.dt.cfl,
                    *state_->stateModel->perfectGasGamma());
                const double equationDt = Numerics::RusanovEOS::deltaT(
                    *fields[patch], *state_->stateModel, numerics_.dt.cfl);
                std::cout << std::setprecision(17)
                          << "[SF TRACE] dt patch=" << patch
                          << " legacy=" << legacyDt
                          << " stateModelRusanov=" << equationDt
                          << " active=" << state_->dt << '\n';
            }
        }
    });
    operations.bind(System::OpIds::FlowStepBegin,"flow.conservative",[owner=shared_from_this(),this] {
        beginExplicitStep();
    });
    operations.bind(System::OpIds::ExplicitStageExecute,"flow.conservative",
        [owner=shared_from_this(),this](
                const Run::ExecutionContext& context) {
            executeExplicitStage(context.stageIndex);
        });
}

double FlowOperations::proposeTimeStep() const {
    double dt=std::numeric_limits<double>::max();
    for(const auto& stage:boundaryStages_) dt=std::min(dt,stage.mode->maxDeltaT);
    double cv=0;
    double diffusionRate=2.;
    if(const auto* diffusion=System::NumericalCompiler::findUniqueRecipe(numerics_,FDM::TermRole::Diffusion)) {
        // Sum the absolute stride weights divided by the squared stride.
        if(diffusion->diffusion()==FDM::ViscousScheme::Central6)
            diffusionRate=2.*(1.5+.6/4.+.1/9.);
        const auto& inputs=System::NumericalCompiler::requireConservativeInputs(numerics_);
        cv=inputs.gasConstant/(inputs.caloricGamma-1.0);
        if(!std::isfinite(cv) || cv<=0)throw std::runtime_error("Viscous CFL requires positive finite Cv");
    }
    if (numerics_.conservative && numerics_.conservative->positivity) {
        const auto rate=Flux::eulerDirectionalRates(state_->singlePatch(),*state_->stateModel);
        dt=std::min(dt,numerics_.dt.cfl/(rate[0]+rate[1]+rate[2]));
    } else {
        for (const auto* field:state_->patches)
            if (field) dt=std::min(dt,Numerics::RusanovEOS::deltaT(*field,*state_->stateModel,numerics_.dt.cfl,cv,
                ConservativeRHS::transportFor(*field,services_),diffusionRate));
    }
    if (services_.immersed.hasBoundaryReconstruction()) {
        const auto& choice=numerics_.boundaryInputs().ghostReconstruction;
        if (choice.motion.moving()) {
            const auto pose=choice.motion.at(state_->time);
            // Bound rigid speed over the Cartesian block, including covered nodes.
            double speed=0.,inverseWidth=0.;
            for(const auto* f:state_->patches)
                for(int k=f->NG();k<f->NG()+f->NZ();++k)
                for(int j=f->NG();j<f->NG()+f->NY();++j)
                for(int i=f->NG();i<f->NG()+f->NX();++i) {
                    const Math::Vector3 x{f->X(i,j,k),f->Y(i,j,k),f->Z(i,j,k)};
                    speed=std::max(speed,Math::norm(pose.translation)+Math::norm(Math::cross(pose.omega,x-pose.center)));
                    inverseWidth=std::max({inverseWidth,
                        std::hypot(f->XiX(i,j,k),f->XiY(i,j,k),f->XiZ(i,j,k)),
                        std::hypot(f->EtX(i,j,k),f->EtY(i,j,k),f->EtZ(i,j,k)),
                        std::hypot(f->ZeX(i,j,k),f->ZeY(i,j,k),f->ZeZ(i,j,k))});
                }
            const double rate=speed*inverseWidth;
            if (!(rate>0.) || !std::isfinite(rate)) throw std::runtime_error("Invalid motion CFL rate");
            dt=std::min(dt,choice.motionCFL/rate);
        }
    }
    return services_.executionRuntime?services_.executionRuntime->globalMinimum(dt):dt;
}
void FlowOperations::beginExplicitStep() {
        for(auto& stage:boundaryStages_) stage.initial=stage.mode->value;
        if (services_.equationSystem) {
            services_.equationSystem->beginStep(state_->patches, state_->dt);
        }
        for (Field* field:state_->patches) {
            auto* registry=services_.equationSystem ? services_.equationSystem->variables(*field) : &state_->transported;
            if (!registry) continue;
            for (const auto& variable:registry->variables()) {
                const auto policy=variable.descriptor.updatePolicy;
                if (policy!=State::UpdatePolicy::Explicit && policy!=State::UpdatePolicy::BoundedExplicit
                    && policy!=State::UpdatePolicy::HamiltonJacobi) continue;
                if (std::none_of(solve_.compiledProgram.steps.begin(),solve_.compiledProgram.steps.end(),[&](const auto& call) {
                    return call.temporalResidual && call.source.target.symbol==variable.descriptor.name;
                })) throw std::runtime_error("Registered scalar has no compiled temporal HOW occurrence: "+variable.descriptor.name);
            }
        }
        ensureWorkspaces(state_->patches);
        Time::Explicit::begin(
            explicitWorkspace_,state_->patches,*state_,numerics_.time.recipe,
            services_.equationSystem);
        if(solve_.compiledProgram.temporalParticipants.empty())bindTemporalStateViews();
}
void FlowOperations::executeExplicitStage(int stage) {
            Time::Explicit::executeStage(
                explicitWorkspace_,stage,state_->patches,workspaces_,*state_,
                services_.equationSystem,
                [owner=shared_from_this(),this](const std::vector<Field*>& patches,
                       std::vector<PatchWorkspace>& workspaces,
                       double stageTime) {
                    prepareBoundaryState(patches,stageTime,state_->dt);
                    ConservativeRHS::assembleAllPatches(
                        patches,workspaces,numerics_,boundSources_,*equations_,*state_,services_,stageTime);
                },
                [owner=shared_from_this(),this,stage](const std::vector<Field*>& patches,
                                                      const char* checkpoint) {
                    if (HighOrderTrace::activeFor(state_->step))
                        HighOrderTrace::conservative(checkpoint,patches);
                    ConservativeRHS::publishIntegratedState(
                        patches,*state_,services_);
                    HighOrderTrace::levelSetStage(patches,*state_,services_.equationSystem,
                                                  stage,numerics_.time.recipe);
                },
                [owner=shared_from_this(),this](const std::vector<Field*>& patches,const char* stage) {
                    validateDensityStateClosure(patches,stage);
                });
    // prepare may repeat at one stage. Only advance consumes the final boundary RHS once.
    for(auto& boundary:boundaryStages_) {
        auto& mode=*boundary.mode;
        if(stage<numerics_.time.recipe.historyCount())boundary.rates.at(stage)=mode.rate;
        mode.value=explicitValue(numerics_.time.recipe,stage,state_->dt,boundary.initial,
                                 mode.value,mode.rate,[&](int n){return boundary.rates.at(n);});
        if(!std::isfinite(mode.value)) throw std::domain_error("Non-finite explicit boundary mode");
    }
    if (services_.lastStageConvection && !explicitWorkspace_.active) {
        // 末次 RHS 所用候选与保留系数属于这一步。应用须等到对应步被接受后读取。
        const auto& inputs=System::NumericalCompiler::requireConservativeInputs(numerics_);
        const auto& field=state_->singlePatch();
        const auto& workspace=workspaces_.at(0);
        const auto count=static_cast<std::size_t>(field.TotalSize());
        // 固定块的向量对象受 FlowOperations 的寿命约束。借用向量本身而非可重分配的数据指针。
        const auto owner=shared_from_this();
        FDM::LastStageConvectionView view;
        view.patch=&field;
        view.outputStep=state_->step+1;
        view.stageIndex=stage;
        view.rhsTime=state_->time+numerics_.time.recipe.stage(stage).abscissa*state_->dt;
        if (inputs.positivity) {
            const auto& factors=workspace.positivity;
            if (factors.fluxTheta.size()!=count || factors.stateTheta.size()!=count)
                throw std::runtime_error("Final explicit stage has no complete nodal positivity factors.");
            using ReadOnlyFactors=std::shared_ptr<const std::vector<double>>;
            view.fluxTheta=ReadOnlyFactors(owner,&factors.fluxTheta);
            view.stateTheta=ReadOnlyFactors(owner,&factors.stateTheta);
        }
        if (inputs.smoothFlux==FDM::SmoothFlux::Central6) {
            if (workspace.selection.size()!=count)
                throw std::runtime_error("Final explicit stage has no complete nodal flux selection counts.");
            view.selection=std::shared_ptr<const std::vector<FDM::FaceSelectionCount>>(owner,&workspace.selection);
        }
        *services_.lastStageConvection=std::move(view);
    }
}
void FlowOperations::bindFieldSources() {
    if(pressureOperators_)return;
    boundSources_.clear();
    for(const auto& term:numerics_.operators) {
        if(term.operation!=Math::Op::Source || (term.equationMethod!="ConservativeResidual"
            && term.equationMethod!="ConservativePressureMomentum"))continue;
        if(term.conservativeSource) {
            boundSources_.push_back(term.conservativeSource);
            continue;
        }
        if(solve_.compiledProgram.temporalParticipants.empty())
            throw std::runtime_error("Stage source requires a shared stage: "+term.callOccurrence);
        if(term.stageSource.evaluate) {
            std::vector<System::StageConservativeSource::Reader> reads;
            for(const auto& symbol:term.stageSource.reads)
                reads.push_back(realizedState_.stageReader(symbol,numerics_.time.recipe.stageCount()));
            boundSources_.emplace_back([kernel=term.stageSource.evaluate,reads=std::move(reads)]
                (Field& field,Residual& residual){kernel(field,residual,reads);});
            continue;
        }
        if(!term.fieldSource.bind || (term.output!="rhoU" && term.output!="rhoE"))
            throw std::runtime_error("Unbound conservative source: "+term.callOccurrence+"/"+term.occurrence);
        std::vector<System::FieldSource::Reader> reads;
        for(const auto& use:term.fieldSource.inputs)reads.push_back(realizedState_.reader(use,numerics_.time.recipe.stageCount()));
        const auto& target=executable_.state.at(term.output);
        const int offset=target.componentOffset,count=target.components;
        boundSources_.emplace_back([value=term.fieldSource.bind(std::move(reads)),offset,count](Field& field,Residual& residual) {
            Math::forFluidInterior(field,[&](int i,int j,int k) {
                const int cell=field.getIdx(i,j,k);
                for(int c=0;c<count;++c)residual.source(i,j,k,offset+c)+=value(cell,c);
            });
        });
    }
}
Time::TemporalCallbacks FlowOperations::temporalParticipant() {
    if (state_->patches.size()!=1 || (services_.executionRuntime && services_.executionRuntime->distributed())
        || services_.immersed.hasVariationalConstraint() || services_.equationSystem
        || (services_.transportModel && !services_.transportModel->hasStageViscosityPublication()))
        throw std::runtime_error("Unsupported shared flow stage group: serial single patch without constraint or auxiliary flow treatment required.");
    if (services_.immersed.hasBoundaryReconstruction()
        && (numerics_.time.recipe.id()!=FDM::TimeRecipeId::ClassicalRK4 || !services_.boundaryPipeline
            || services_.transportModel
            || !std::all_of(executable_.boundaryClosures.begin(),executable_.boundaryClosures.end(),
                [](const auto& closure) { return closure.packedState && closure.packedState->stationaryStageReady; })))
        throw std::runtime_error("Immersed stage boundary requires the compiled stationary packed closure pipeline and RK4 without turbulence coupling.");
    bindTemporalStateViews();
    auto owner=shared_from_this();Time::TemporalCallbacks result;result.identity="flow.conservative";
    result.stepSize=[owner]{return owner->proposeTimeStep();};
    result.snapshot=[owner]{owner->beginExplicitStep();};
    result.prepare=[owner](const auto& c) {
        const double time=owner->state_->time+owner->numerics_.time.recipe.stage(c.stageIndex).abscissa*owner->state_->dt;
        // The step entrance already prepared stage zero at t^n. The admitted
        // boundary pipeline has no dt-dependent immersed closure.
        if (c.stageIndex!=0 || owner->boundaryGeneration_!=owner->conservativeGeneration())
            owner->prepareBoundaryState(owner->state_->patches,time,owner->state_->dt);
        owner->boundaryGeneration_=owner->conservativeGeneration();
    };
    result.rhs=[owner](const auto& c) {
        Time::Explicit::evaluateRHS(owner->explicitWorkspace_,c.stageIndex,owner->state_->patches,owner->workspaces_,*owner->state_,
            [owner](const auto& patches,auto& workspace,double time) {
                // A published intervening Q write invalidates the prepared stencil.
                if (owner->boundaryGeneration_!=owner->conservativeGeneration())
                    owner->prepareBoundaryState(patches,time,owner->state_->dt);
                ConservativeRHS::assembleAllPatches(patches,workspace,owner->numerics_,owner->boundSources_,*owner->equations_,
                    *owner->state_,owner->services_,time);
            });
        const auto& recipe=System::NumericalCompiler::requireUniqueRecipe(owner->numerics_,FDM::TermRole::Convection);
        auto& workspace=owner->workspaces_.front();
        workspace.massFlux->publish(owner->state_->singlePatch(),workspace.faceFlux,
            {owner->state_->step,c.stageIndex,owner->state_->time+owner->numerics_.time.recipe.stage(c.stageIndex).abscissa*owner->state_->dt},FDM::toString(recipe.id()));
    };
    result.advance=[owner](const auto& c){owner->executeExplicitStage(c.stageIndex);
        for(auto& workspace:owner->workspaces_)workspace.massFlux->invalidate();};
    result.validatePublish=[owner] {
        if (owner->explicitWorkspace_.active) throw std::runtime_error("Flow publication before complete stages.");
        owner->validateDensityStateClosure(owner->state_->patches,"common stage final");
    };
    result.publish=[owner] {
        auto& state=*owner->state_;
        const double time=state.time+state.dt;
        auto* boundary=owner->services_.immersed.boundary;
        if (boundary && boundary->commitGeometry(state.singlePatch(),time)) {
            const auto& inputs=System::NumericalCompiler::requireConservativeInputs(owner->numerics_);
            const auto& recipe=System::NumericalCompiler::requireUniqueRecipe(owner->numerics_,FDM::TermRole::Convection);
            owner->workspaces_.front().facePlan=Flux::buildFacePlan(state.singlePatch(),recipe,
                inputs.ibmBoundary,owner->numerics_.boundaryInputs().ghostReconstruction.accuracy(),inputs.nearWallFlux);
        }
        owner->prepareBoundaryState(state.patches,time,state.dt);
    };
    return result;
}

StageMassFluxView FlowOperations::stageMassFlux(StageFluxIdentity stamp) const {
    if(workspaces_.size()!=1)throw std::runtime_error("Shared canonical mass flux requires one participating patch.");
    const auto& recipe=System::NumericalCompiler::requireUniqueRecipe(numerics_,FDM::TermRole::Convection);
    return {workspaces_.front().massFlux,state_->singlePatch(),stamp,FDM::toString(recipe.id())};
}

void FlowOperations::resetStep() {
    // 在下次重用或调整工作区之前撤销上一物理步的观测。
    if (services_.lastStageConvection) *services_.lastStageConvection={};
    if (evaluatesConservativeRhs())
        ConservativeRHS::validateTimestepState(*state_,numerics_);
    pressureSummary_={};
    immersedCorrection_={};
}

void FlowOperations::bindOperations(Run::OpRegistry& operations) {
    if (evaluatesConservativeRhs())
        bindExplicitOps(operations);
    if (System::requiresOperation(runtime_,System::OpIds::PressurePrepare)) {
        if (pressureOperators_)
            bindConstantPressureOps(operations);
        else if (conservativePressureCorrector_)
            bindPressureOps(operations,state_->singlePatch(),nextEvent_,pressureSummary_);
        else throw std::runtime_error("Requested pressure operations have no bound pressure workspace.");
    }
    auto finalizeFlow=[owner=shared_from_this(),this] {
        ConservativeRHS::publishCorrectedConservativeState(immersedCorrection_.performed,services_);
        if (immersedCorrection_.performed) {
            validateDensityStateClosure(state_->patches,"flow correction");
            if (services_.observer)
                services_.observer->onSolverMessage({FDM::SolverMessageKind::StateClosure,
                    "Flow correction",immersedCorrection_.detail,state_->step,state_->time,state_->dt});
        }
    };
    if (System::requiresOperation(runtime_,System::OpIds::FlowFinalizeBegin))
        operations.bind(System::OpIds::FlowFinalizeBegin,"flow.conservative",finalizeFlow);
    if (solve_.compiledProgram.temporalParticipants.empty() && System::requiresOperation(runtime_,System::OpIds::FlowStepCommit))
        operations.bind(System::OpIds::FlowStepCommit,"flow.conservative",[owner=shared_from_this(),this,finalizeFlow] {
            if (!System::requiresOperation(runtime_,System::OpIds::FlowFinalizeBegin)) finalizeFlow();
            if (services_.equationSystem) services_.equationSystem->commitStep(state_->patches,state_->dt);
            prepareBoundaryState(state_->patches,state_->time+state_->dt,state_->dt);
        });
    auto assigned=runtime_.report.requiredOperations;
    // StageGroup owns temporal callbacks. Keep only requested, non-temporal
    // operations here; a provider label never acquires an entire operation set.
    for (const auto& p:solve_.compiledProgram.temporalParticipants)
        assigned.erase(std::remove_if(assigned.begin(),assigned.end(),[&](const auto& op) {
            return op==p.snapshot || op==p.prepareStage || op==p.rhs || op==p.advance || op==p.publish;
        }),assigned.end());
    operations.retain(assigned);
}
} // namespace SF::SolverAlgorithm
