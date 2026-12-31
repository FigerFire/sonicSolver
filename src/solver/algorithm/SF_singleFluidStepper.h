/// @file
/// @brief 接入借用的状态、操作表及已编译计划，通过执行器推进单流体计算。
///
/// @par 接口约定
/// 先绑定服务及计划，再为给定状态做准备。推进通过绑定的操作完成，每次调用的时间和步号以求解状态为准。

#pragma once
/// Public host interprets no model contract and owns no numerical workspace.
#include "core/interfaces/SF_solverStepper.h"
#include "solver/system/SF_runtimeRequirements.h"
#include "solver/system/SF_stateRealizer.h"
#include "solver/run/SF_planExecutor.h"
namespace SF::SolverAlgorithm {
class SingleFluidStepper : public FDM::INavierStokesStepper {
public:
    /// @brief 借用同一系统的方程、数值选择、计划和运行需求。构造后不再查询原始配置。
    explicit SingleFluidStepper(System::Program program);
    // Callback captures require a stable host address for the entire binding lifetime.
    SingleFluidStepper(const SingleFluidStepper&)=delete;
    SingleFluidStepper& operator=(const SingleFluidStepper&)=delete;
    SingleFluidStepper(SingleFluidStepper&&)=delete;
    SingleFluidStepper& operator=(SingleFluidStepper&&)=delete;
    void bindServices(FDM::SolverServices) override;
    void bindSolvePlan(const System::CompiledSolvePlan&) override;
    void prepare(FDM::SolverState&) override;
    FDM::StepResult advance(FDM::SolverState&) override;
    double physicalTime() const;
    double timeStep() const;
private:
    const System::Program program_;
    FDM::SolverServices services_;
    State::StateBundle* state_=nullptr;
    // Identity-only invariant receipt: never used to enumerate or execute physical state.
    std::vector<Field*> boundPatchIdentities_;
    bool servicesBound_=false,solvePlanBound_=false,prepared_=false;
    Time::StepEvent nextEvent_; ///< 地址供已绑定操作借用，推进前更新事件值。
    System::StateRealization realizedState_;
    Run::OpRegistry operations_;
    void emitTimeStep();
};
}
