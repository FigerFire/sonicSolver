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
#include "solver/algorithm/eulerian/equation/SF_transport.h"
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

    /// @brief 在固定网格上一次绑定规范行、整数邻行号、物理参考点和规范面。
    /// @details 所有分区在相状态注册后共同调用。更换拓扑、活动集合或块号需要重新绑定整个执行器。
    void bindRows(FDM::IExecutionRuntime& runtime,int blockId);
    /// @return 由本地持有的活动行，体积分与线性装配共同借用此顺序。
    const std::vector<int>& ownedCells() const { return rowMap_.localCells; }

    void initializeMomentumDiagonal(double dt);
    void buildMomentumInterpolatedFlux();
    void assembleContinuity(double dt, StepSummary& summary);
    /// @brief 每相组装一次输运矩阵，三个分量分别填入源与初猜并写预测速度。
    void solveMomentumPredictors(double dt);
    void applySemiImplicitInterphase(double dt);
    /// @brief 冻结本次装配使用的相响应和密度，求解共享压差。只写线性工作区。
    LinearAlgebra::SolveResult solvePressureCorrection();
    void setPressureCorrection(const std::vector<double>& correction);
    void correctAllPhases();
    /// @brief 压差 COPY 后，用本次装配冻结的线性化系数一次修正每个规范面的两种通量。
    /// @details 相状态已提交到新版本。完成后由调度层执行主状态和面通量各自的 COPY。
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

    /// @brief 对规范持有行取各相速度沿活动网格连线的投影，以 CFL·h/|U·n| 计算本地时间上限。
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
    TransportMatrix transport_; ///< 一份固定布局，所有输运方程顺序借用，求解会话各自独立。
    /// @brief 只更新本次操作需要的共享压力梯度，不跨压力版本保留数值。
    void preparePressureGradient(bool forFaces);
    std::vector<std::unique_ptr<LinearAlgebra::SolverSession>>
        momentumSolvers_;
    std::vector<std::unique_ptr<LinearAlgebra::SolverSession>>
        energySolvers_;
    std::vector<std::unique_ptr<LinearAlgebra::SolverSession>>
        turbulenceSolvers_;
    Turbulence::EquationSystem* turbulence_ = nullptr;
    LinearAlgebra::SolverSession pressureSolver_;
    LinearAlgebra::SparseSystem pressureMatrix_; ///< 绑定行列，逐次校正原位更新数值和右端。
    unsigned long long pressureMatrixRevision_ = 0;
    std::vector<std::size_t> pressureDensityPhases_; ///< 由密度定律决定的非零等温压力导数项。
    struct FaceAddress { int lower; unsigned char axis; bool interpolate; };
    std::vector<unsigned char> faceGradientNeeded_; ///< 两端均为活动点的规范面所需的端点。
    std::vector<FaceAddress> ownedFaces_; ///< 规范面与规范行可由不同的分区持有。
    int localReferenceCell_ = -1; ///< 本地参考点下标，非持有分区为 -1。
    bool pressureResponseReady_ = false;
    std::optional<std::uint64_t> turbulenceStep_;
    std::optional<std::pair<std::uint64_t,int>> coefficientEpoch_;
    std::optional<int> solvedTurbulenceOuter_;
    double currentTimeStep_ = 0.0;
    int turbulenceIterations_ = 0;
    double turbulenceResidual_ = 0.0;

};

} // namespace SF::EulerianEulerian
