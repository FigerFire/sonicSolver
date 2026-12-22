/// @file SF_flowLoop.cpp
/// @brief 统一的单场时间循环驱动器。

#include "app/application/execution/SF_flowLoop.h"

#include "solver/algorithm/SF_singleFluidStepper.h"
#include "solver/system/SF_systemValidator.h"
#include "solver/system/SF_solvePlan.h"
#include "core/system/SF_operationIds.h"
#include <algorithm>

#include <stdexcept>
#include <utility>

// CompiledSolvePlan
//       │
//       ▼
// stepper.bindSolvePlan(plan)
//       │
//       ▼
// stepper.prepare(state)
//       │
//       ▼
// Time::Driver::run(...)
//       │
//       ├── 给 state 设置本步最大 dt
//       │
//       ├── stepper.advance(state)
//       │
//       ├── 检查 step 是否接受
//       │
//       └── 返回 dt / time / detail
//       │
//       ▼
// save / report / finished

namespace SF::Application::Execution {

int executeEquations(const System::ResolvedSimulationSystem& system,State::StateBundle& bundle,
        FDM::SolverServices services,const Time::RunControl& control,
        const Time::DriverCallbacks& callbacks,const std::function<bool()>& afterBind) {
    System::validate(system);
    if (system.runtime.report.status!=System::RuntimeStatus::Runnable)
        throw std::runtime_error("Equation execution unsupported: "+system.runtime.report.reason);
    if (bundle.time!=control.startTime)
        throw std::runtime_error("RunControl startTime must match authoritative StateBundle time.");
    if (callbacks.advance)
        throw std::runtime_error("Application callbacks cannot replace compiled equation advance.");
    SolverAlgorithm::SingleFluidStepper host(System::programOf(system));
    host.bindServices(services);
    FDM::SolverState state;state.bundle=&bundle;
    const auto operations=System::SolvePlanner::requiredOperations(system.solvePlan);
    if(std::find(operations.begin(),operations.end(),System::OpIds::TimeCommit)==operations.end()) {
        // An algebraic HOW has no physical-time evolution. Execute the same plan once.
        host.bindSolvePlan(system.solvePlan);
        host.prepare(state);
        if(afterBind && afterBind()) return 0;
        const auto result=host.advance(state);
        if(!result.accepted)throw std::runtime_error(result.message);
        if(control.writeByStep){if(callbacks.saveStep)callbacks.saveStep(bundle.step);}
        else if(callbacks.saveTime)callbacks.saveTime(bundle.time);
        return 0;
    }
    return flowLoop(host,state,system.solvePlan,control,"EquationSystem",
        callbacks.saveStep,callbacks.saveTime,callbacks.report,callbacks.globallyFinished,
        [](const FDM::StepResult& result) {return result.message;},afterBind);
}

int flowLoop(
        FDM::INavierStokesStepper& stepper,
        FDM::SolverState& state,
        const System::CompiledSolvePlan& plan,
        const Time::RunControl& control,
        const std::string& stepperName,
        std::function<void(int)> saveStep,
        std::function<void(double)> saveTime,
        std::function<void(int, const Time::AdvanceResult&)> report,
        std::function<bool(bool)> globallyFinished,
        std::function<std::string(const FDM::StepResult&)> formatDetail,
        const std::function<bool()>& afterBind) {
    if (!formatDetail) {
        throw std::runtime_error("flowLoop requires a detail formatter.");
    }
    if (plan.root.children.empty()) {
        throw std::runtime_error("flowLoop requires a non-empty compiled solve plan.");
    }

    // 把已经编译好的 mathematical solve plan 给 stepper。
    stepper.bindSolvePlan(plan);
    // Resolve all mathematical unknowns against stable storage before the
    // first timestep so missing state/workspace is an initialization error.
    stepper.prepare(state);
    if(afterBind && afterBind()) return 0;

    Time::Driver(control).run({
        [&](double limit, int currentStep) {
            (void)currentStep;
            state.maximumTimeStep = limit;
            const FDM::StepResult result = stepper.advance(state);
            if (!result.accepted) {
                throw std::runtime_error(
                    stepperName + " stepper rejected a step: "
                    + result.message);
            }
            return Time::AdvanceResult{
                result.dt, result.time, formatDetail(result)};
        },
        std::move(saveStep),
        std::move(saveTime),
        std::move(report),
        std::move(globallyFinished)});

    return 0;
}

} // namespace SF::Application::Execution
