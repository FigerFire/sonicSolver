#pragma once

/// @file SF_pressureOperators.h
/// @brief Constant-density pressure-constraint numerical leaves.
///
/// Each method implements one CompiledSolvePlan operation. This class owns no
/// corrector or timestep loop; PlanExecutor alone repeats the operations.
///
/// @par 接口约定
/// 分别准备压力边界、求修正、修正速度和通量、发布结果。入口顺序由外层计划安排，收敛指标针对当前迭代。

#include "solver/system/SF_numericalSystem.h"
#include "core/system/SF_solveProgram.h"
#include "solver/system/SF_stateRealizer.h"
#include "solver/linearAlgebra/SF_globalDofSystem.h"
#include "core/config/types/SF_pressureConfigTypes.h"
#include "core/state/SF_valueTypes.h"

#include "core/interfaces/SF_executionRuntime.h"
#include "solver/algorithm/SF_faceBinding.h"

#include <array>
#include <memory>
#include <vector>

namespace SF::Pressure {

using PressureOperatorConfig = System::PressureNumericalConfig;

struct PressureOperationSummary {
    double maxDivergenceBefore = 0.0;
    double maxDivergenceAfter = 0.0;
    int iterations = 0;
    double relativeResidual = 0.0;
};

class PressureOperators {
public:
    PressureOperators(PressureOperatorConfig config,
                      SolverAlgorithm::FaceFluxExecution& faces);

    void bind(System::StateRealization& state, FDM::IExecutionRuntime& runtime);
    double prepare(double maximumTimeStep);
    /// @brief 按计划的阶段位置取得速度响应，清除前一阶段的面量与收敛样本可读性。
    void beginProjectionStage(const Run::ExecutionContext&);
    /// @brief 要求本次阶段已发布速度、压力与校正通量，再由预测器保存积分所需的增量。
    void endProjectionStage(const Run::ExecutionContext&);
    void beginFixedTimeStep();
    void beginIteration();
    void preparePressureBoundary();
    /// @brief 读取本次预测已发布并完成 COPY 的面响应与当前通量，逐次装配右端 [m³/s]。
    /// @details 固定网格、截断连接、边界类型、编号和参考行在绑定时确定。面响应换代才重算系数。
    void assemblePressure();
    /// @brief 求解装配好的修正系统。写回工作区 δp [Pa] 并同步邻区，不提交物理压力。
    void solvePressure();
    void preparePressureUpdate();
    void correctVelocity();
    void correctFlux();
    PressureOperationSummary commitCorrection();
    void applyRelaxation();
    void restoreFluxConsistency();
    void evaluateConvergence();
    void endIteration();
    void commitStep();
    /// @brief 可选只读验收快照，使用宿主现有 step/time；不改变状态、通量或求解顺序。
    /// @param[in] stageIndex 非负时记录从 1 起的阶段编号、输出时刻及当前有效响应区间。
    void traceState(const char* phase,int step,double time,int stageIndex=-1) const;

    double iterationDelta() const { return iterationDelta_; }
    double velocityIterationDelta() const { return velocityDelta_; }
    double pressureIterationDelta() const { return pressureDelta_; }
    double fluxIterationDelta() const { return fluxDelta_; }
    double continuityDefect() const { return summary_.maxDivergenceAfter; }
    double candidateContinuityDefect() const {
        return candidateContinuityDefect_;
    }
    bool fixedTimeActive() const { return fixedTimeActive_; }
    bool convergenceReady() const { return convergenceReady_; }

private:
    const PressureOperatorConfig config_;
    SolverAlgorithm::FaceFluxExecution& faces_;
    SolverAlgorithm::CellEquationExecution& predictor_;
    const std::vector<double>& hByA_;
    FDM::IExecutionRuntime* runtime_ = nullptr;
    std::unique_ptr<LinearAlgebra::StaticDistributedNumbering> numbering_;
    std::unique_ptr<LinearAlgebra::DistributedLinearSystem> pressureSolver_;
    std::vector<std::int64_t> entityOfCell_;
    std::vector<std::int64_t> backendRow_;
    int localReferenceCell_ = -1; ///< 只在纯 Neumann 参考点的规范持有者上有效。
    bool hasDirichlet_ = false;
    const std::array<bool,6>& physicalSides_;
    void initializeNumbering();
    void checkPressureComponents() const;
    void synchronize(std::vector<double>& values, int components,
                     State::ExchangeKind kind = State::ExchangeKind::State);
    void synchronize(State::DistributedFieldView& view);
    LinearAlgebra::GlobalDofId dof(int cell) const;
    void restoreGauge();
    void requireCollectively(bool valid,const char* reason) const;
    void traceAssembly() const;
    mutable unsigned long long traceAssemblyIndex_ = 0;
    mutable unsigned long long traceStateIndex_ = 0;
    State::DistributedFieldView correctionView_;
    Field* geometry_ = nullptr;
    State::DistributedFieldView* velocity_ = nullptr;
    State::DistributedFieldView* physicalVelocity_ = nullptr;
    void publishVelocity();
    State::DistributedFieldView* pressure_ = nullptr;
    double dt_ = 0.0;
    const std::vector<int>& cells_; ///< 直接借用预测方程的规范持有行，行序也用于压力解的写回。
    const std::vector<unsigned char>& boundaryCell_;
    const std::vector<unsigned char>& pressureDirichlet_;
    const std::vector<double>& iterationVelocity_;
    std::vector<double> iterationPressure_;
    std::vector<double> iterationFlux_;
    std::vector<double> correction_;
    const std::vector<double>& predictedFlux_;
    const std::vector<double>& faceResponse_;
    std::vector<double>& correctedFlux_;
    /// 六个有向邻接位置对应的行内列号。三维每行至多七列，重复的全局列共用位置。
    struct PressureColumns {
        static constexpr std::int8_t fixedFlux = -1; ///< 截断连接或给定速度，响应为零。
        static constexpr std::int8_t diagonalOnly = -2; ///< 定压开口或已消去的参考列。
        std::array<std::int8_t,6> neighbour{};
        std::int8_t diagonal = 0;
        bool reference = false;
    };
    std::vector<PressureColumns> pressureColumns_;
    std::vector<std::size_t> blockedFaces_;
    LinearAlgebra::GlobalDofSystem pressureMatrix_;
    LinearAlgebra::MatrixRevision matrixRevision_;
    bool rhsReady_ = false; ///< 每次装配只交给紧随其后的一次求解，系数同代也须重取净流量。
    void bindPressureRows(std::int64_t referenceEntity);
    void updatePressureCoefficients();
    LinearAlgebra::SolveResult pressureResult_;
    PressureOperationSummary summary_;
    /// 最近已写回物理 U 的预测代次。同一预测的后续内校正不得重新读取失效的 Working。
    unsigned long long correctedPredictor_=0;
    /// 本次压力求解须已用于两项状态更新。同一预测的后续内校正仍需重新发布。
    bool velocityUpdated_ = false;
    bool pressureUpdated_ = false;
    bool fixedTimeActive_ = false;
    bool iterationActive_ = false;
    bool convergenceReady_ = false;
    double iterationDelta_ = 0.0;
    double velocityDelta_ = 0.0;
    double pressureDelta_ = 0.0;
    double fluxDelta_ = 0.0;
    double candidateContinuityDefect_ = 0.0;

    void applyVelocityBoundary();
    void applyPressureBoundary();
    std::array<double,3> gradient(const std::vector<double>& values,
                                  int cell) const;
    /// @param[in,out] balance 若指定，同时以未除以体积的净流量写入修正方程右端，参考行保持零。
    double maxDivergence(const std::vector<double>& flux,
                         LinearAlgebra::GlobalDofSystem* balance = nullptr) const;
    bool solved(int cell) const;
    int adjacent(int cell, int axis, int sign) const;
    std::size_t faceIndex(int axis, int lowerCell) const;
};

} // namespace SF::Pressure
