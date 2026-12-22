#pragma once

/// @file SF_equations.h
/// @brief Eulerian 每相方程、Rhie–Chow 面通量和共享压力方程装配。
///
/// @par 接口约定
/// 装配分相连续性与动量预测、压力校正和校正后的面通量分别有调用入口。工作区需与当前相数及 patch 布局相容。

#include "solver/linearAlgebra/SF_linearAlgebra.h"
#include "solver/system/SF_numericalSystem.h"
#include "solver/linearAlgebra/SF_distributedRowMap.h"
#include "solver/algorithm/eulerian/equation/SF_workspace.h"
#include "solver/discretization/eulerian/SF_eulerian.h"
#include "SF_equationSystem.h"
#include "solver/algorithm/eulerian/equation/SF_summary.h"

#include <memory>
#include <optional>
#include <cstdint>

namespace SF::EulerianEulerian {

/// @brief 数值方程装配层；物理闭式仍由 PhaseSystem 提供。
class PhaseEquationAssembler {
public:
    PhaseEquationAssembler(
        Physics::PhaseSystems::PhaseSystem& system,
        const System::PhaseNumericalConfig& config,
        PhaseSolverWorkspace& workspace);

    void setExecutionRuntime(FDM::IExecutionRuntime* runtime) {
        runtime_ = runtime;
    }
    void refreshRowMap();

    void initializeMomentumDiagonal(double dt);
    void buildMomentumInterpolatedFlux();
    void assembleContinuity(double dt, StepSummary& summary);
    void solveMomentumPredictors(double dt);
    void applySemiImplicitInterphase(double dt);
    LinearAlgebra::SolveResult solvePressureCorrection();
    void setPressureCorrection(const std::vector<double>& correction);
    void correctAllPhases();
    void correctCanonicalFaceFlux();
    void solvePhaseEnergy(double dt);
    /// @brief 求解已注册的湍流守恒输运方程块。
    void solveTurbulence(double dt,std::uint64_t step,int outer);
    /// @brief 物理步开始使旧 coefficient epoch 失效；不改变 old-time 数组。
    void beginTurbulenceStep(std::uint64_t step);
    /// @brief 当前 outer 闭合完成后标记只读系数 epoch。
    void publishTurbulenceCoefficients(std::uint64_t step,int outer);
    void refreshTurbulenceClosure();
    /// @brief compiled Commit 唯一提交 flow 与 turbulence 的旧时间层。
    void commitTimeLevel(std::uint64_t step);
    void applyTurbulenceBoundary();
    void attachTurbulence(Turbulence::EquationSystem* turbulence);
    void resetTurbulenceDiagnostics();
    int turbulenceIterations() const { return turbulenceIterations_; }
    double turbulenceResidual() const { return turbulenceResidual_; }
    LinearAlgebra::ReuseStatistics turbulenceReuseStatistics() const;

    /// @brief 由各相速度、声速和网格间距计算 Eulerian CFL 上限。
    double stableTimeStep(double cfl) const;
    /// @brief 返回相质量、相焓和相间强耦合源的时间尺度上限。
    double sourceTimeStep(double sourceCfl) const;
    /// @brief 实际推进前验证源项不会耗尽主状态。
    void validateSourceStep(double dt) const;
    const LinearAlgebra::ReuseStatistics& pressureReuseStatistics() const {
        return pressureSolver_.statistics();
    }

private:
    Physics::PhaseSystems::PhaseSystem& system_;
    const System::PhaseNumericalConfig& config_;
    PhaseSolverWorkspace& workspace_;
    LinearAlgebra::DistributedRowMap rowMap_;
    std::vector<std::unique_ptr<LinearAlgebra::SolverSession>>
        momentumSolvers_;
    std::vector<std::unique_ptr<LinearAlgebra::SolverSession>>
        energySolvers_;
    std::vector<std::unique_ptr<LinearAlgebra::SolverSession>>
        turbulenceSolvers_;
    Turbulence::EquationSystem* turbulence_ = nullptr;
    LinearAlgebra::SolverSession pressureSolver_;
    FDM::IExecutionRuntime* runtime_ = nullptr;
    std::optional<std::uint64_t> turbulenceStep_;
    std::optional<std::pair<std::uint64_t,int>> coefficientEpoch_;
    std::optional<int> solvedTurbulenceOuter_;
    double currentTimeStep_ = 0.0;
    int turbulenceIterations_ = 0;
    double turbulenceResidual_ = 0.0;

};

} // namespace SF::EulerianEulerian
