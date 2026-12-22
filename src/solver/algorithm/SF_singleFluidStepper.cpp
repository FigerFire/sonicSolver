/// @file
/// @brief 接入借用的状态、操作表及已编译计划，通过执行器推进单流体计算。

#include "SF_singleFluidStepper.h"
#include "SF_singleFluidBinding.h"
#include "core/system/SF_operationIds.h"
#include <sstream>
#include <stdexcept>
#include <utility>
namespace SF::SolverAlgorithm {
SingleFluidStepper::SingleFluidStepper(System::Program program) : program_(program) {}

void SingleFluidStepper::bindServices(FDM::SolverServices services) {
    if (servicesBound_) throw std::runtime_error("SingleFluidStepper services are already bound for this lifecycle.");
    services_=services;servicesBound_=true;
}
void SingleFluidStepper::bindSolvePlan(const System::CompiledSolvePlan& plan) {
    if (solvePlanBound_ || &plan!=&program_.solve) throw std::runtime_error("SingleFluidStepper requires its unbound resolved plan.");
    solvePlanBound_=true;
}
void SingleFluidStepper::prepare(FDM::SolverState& state) {
    if (!servicesBound_ || !solvePlanBound_ || !state.bundle)
        throw std::runtime_error("SingleFluidStepper requires services, solve plan and StateBundle before preparation.");
    if (prepared_) throw std::runtime_error("SingleFluidStepper runtime operations are already bound.");
    state.bundle->validatePatches();state_=state.bundle;
    boundPatchIdentities_=state_->patches;
    maximumTimeStep_=state.maximumTimeStep;
    if (services_.executionRuntime) services_.executionRuntime->attachState(*state_);
    realizedState_=System::realizeState(program_.state,program_.runtime,*state_,program_.solve.compiledProgram.stateViews);
    bindSingleFluidOperations(operations_,program_,*state_,services_,realizedState_,maximumTimeStep_);
    for (const auto& binding:program_.runtime.operationBindings) {
        if (binding.operation!=System::OpIds::TimeCommit) continue;
        if (binding.status!=System::BindingStatus::Resolved)
            throw std::runtime_error("Physical clock commit has no frozen provider binding.");
        operations_.bind(binding.operation,binding.provider,[this] {
            state_->time+=state_->dt;++state_->step;emitTimeStep();
        });
    }
    Run::PlanExecutor::sealBindings(program_.solve,operations_);
    prepared_=true;
}
void SingleFluidStepper::emitTimeStep() {
    if (!services_.observer) return;

    std::ostringstream detail;
    detail << "step=" << state_->step
           << ", time=" << state_->time
           << ", dt=" << state_->dt;

    FDM::SolverMessage message;
    message.kind = FDM::SolverMessageKind::TimeStep;
    message.topic = "Time step";
    message.detail = detail.str();
    message.step = state_->step;
    message.time = state_->time;
    message.dt = state_->dt;
    services_.observer->onSolverMessage(message);
}

double SingleFluidStepper::physicalTime() const {
    if (!state_) throw std::runtime_error("SingleFluidStepper has no bound StateBundle.");
    return state_->time;
}
double SingleFluidStepper::timeStep() const {
    if (!state_) throw std::runtime_error("SingleFluidStepper has no bound StateBundle.");
    return state_->dt;
}
FDM::StepResult SingleFluidStepper::advance(FDM::SolverState& state) {
    FDM::StepResult result;
    if (!prepared_) { result.message="SingleFluidStepper requires prepare before advance.";return result; }
    if (state.bundle!=state_) throw std::runtime_error("SingleFluidStepper cannot switch its authoritative StateBundle after binding.");
    state_->validatePatches();
    if (state_->patches!=boundPatchIdentities_)
        throw std::runtime_error("Participating patch identities changed after immutable runtime binding.");
    maximumTimeStep_=state.maximumTimeStep;
    const Run::PlanTraceContext trace{state_->step,state_->time,&state_->dt};
    Run::PlanExecutor::execute(program_.solve,operations_,&trace);
    result.accepted=true;result.dt=state_->dt;result.time=state_->time;result.step=state_->step;
    return result;
}
}
