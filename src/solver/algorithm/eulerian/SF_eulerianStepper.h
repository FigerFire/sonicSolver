#pragma once

/// @file SF_eulerianStepper.h
/// @brief 借用相/模型/边界资源，持有数值 workspace 与冻结计划的操作回调。
///
/// @par 接口约定
/// 先绑定服务及计划，再为给定状态做准备。推进通过绑定的操作完成，每次调用的时间和步号以求解状态为准。

#include "SF_phaseBoundary.h"
#include "solver/algorithm/eulerian/equation/SF_equations.h"
#include "SF_phaseSource.h"
#include "core/interfaces/SF_solverStepper.h"
#include "solver/system/SF_runtimeRequirements.h"
#include "solver/system/SF_stateRealizer.h"
#include "solver/run/SF_planExecutor.h"

#include <optional>

namespace SF::EulerianEulerian {

/// @brief 绑定现有数值内核；不选择 equation 顺序或 coupling loop 次数。
class EulerianStepper final : public FDM::INavierStokesStepper {
public:
    /// @brief 只绑定已冻结的数学、数值选择与运行计划；PIMPLE 算术不变。
    /// @param[in] boundary 分相计算采用的边界配置。
    /// @param[in] equations 已选择的可执行方程描述。
    /// @param[in,out] phaseSystem 持有各相状态的对象，步进器借用其存储。
    /// @param[in] requirements 该计划需绑定的运行资源。
    /// @param[in] solvePlan 编译后的执行顺序，在步进器使用期间保持有效。
    /// @param[in] sources 分相源项配置。
    /// @param[in,out] turbulence 当前分相湍流方程系统。
    /// @param numerics compiled WHICH（dt policy 与 phase numerical recipe）。
    EulerianStepper(Physics::PhaseSystems::PhaseSystem& phaseSystem,
                    Turbulence::EquationSystem& turbulence,
                    Physics::PhaseSystems::PhaseSourceRegistry& sources,
                    Physics::PhaseSystems::PhaseBoundaryApplicator& boundary,
                    const System::ExecutableEquationSystem& equations,
                    const System::CompiledNumericalSystem& numerics,
                    const System::CompiledSolvePlan& solvePlan,
                    const System::RuntimeRequirements& requirements);

    // 注册后的操作回调借用当前对象和工作区地址，生命周期内不得搬迁。
    EulerianStepper(const EulerianStepper&)=delete;
    EulerianStepper& operator=(const EulerianStepper&)=delete;
    EulerianStepper(EulerianStepper&&)=delete;
    EulerianStepper& operator=(EulerianStepper&&)=delete;

    /// @brief 将各相主状态、湍流量和压力工作区注册为同一实际网格块的视图，所有权不转移。
    /// @param[in] localBlockId 由应用层提供的通信计划块号，串行为 0。
    void registerState(State::StateBundle& state,int localBlockId);

    void bindServices(FDM::SolverServices services) override;
    void bindSolvePlan(const System::CompiledSolvePlan& plan) override;
    /// @brief 绑定一次状态、相工作区与操作表，并检查所有计划叶子的实际提供者。
    void prepare(FDM::SolverState& state) override;
    /// @brief 复用已绑定操作，只更新本步上限、候选步长和统计。时钟由计划中的提交操作写入。
    FDM::StepResult advance(FDM::SolverState& state) override;
    /// @brief 绑定后以上一步状态估算时间上限。分区先归约输运上限，再用一致的试算区间评估各相源项。
    /// @param cfl compiled `CompiledNumericalSystem::dt.cfl`。
    double stableTimeStep(double cfl);
    const Turbulence::EquationSystem& turbulence() const {
        return turbulence_;
    }
    const StepSummary& lastSummary() const { return lastSummary_; }

private:
    Physics::PhaseSystems::PhaseSystem& system_;
    const System::ExecutableEquationSystem& executable_;
    const System::CompiledNumericalSystem& numerics_;
    const System::CompiledSolvePlan& solve_;
    const System::RuntimeRequirements& runtime_;
    const System::PhaseNumericalConfig& inputs_;
    Turbulence::EquationSystem& turbulence_;
    PhaseSolverWorkspace workspace_;
    Physics::PhaseSystems::PhaseBoundaryApplicator& boundary_;
    Physics::PhaseSystems::PhaseSourceRegistry& sourceRegistry_;
    PhaseEquationAssembler equations_;
    StepSummary lastSummary_;
    FDM::SolverServices services_;
    State::StateBundle* state_ = nullptr;
    int localBlockId_ = -1;
    bool servicesBound_ = false;
    bool solveStagesBound_ = false;
    bool prepared_ = false;
    Time::StepEvent nextEvent_; ///< 全域稳定上界就绪后才据此选择实际物理步。
    double pendingDt_ = 0.0; ///< 仅本次推进有效，TimeCommit 才发布到 StateBundle [s]。
    /// @brief 在 prepare 中一次绑定并冻结，回调只借用生命周期覆盖整个执行期的成员。
    Run::OpRegistry operations_;
    std::optional<LinearAlgebra::SolveResult> pendingPressureCorrection_;
    System::StateRealization realizedState_;

    void bindState(State::StateBundle& state);
    void registerOperations();
    void commitPhaseFields();
    void applyBoundaryAndSynchronize();
    void synchronizeTurbulenceState();
    void synchronizePrimaryState();
    void synchronizePressureCorrection();
    void synchronizeMomentumDiagonal();
    void assembleCanonicalPhaseFlux();
};

} // namespace SF::EulerianEulerian
