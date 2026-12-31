#pragma once

/// @file SF_corrector.h
/// @brief 在守恒字段上装配压力修正并发布动量与总能量。
///
/// @par 接口约定
/// 分别准备压力边界、求修正、修正速度和通量、发布结果。入口顺序由外层计划安排，收敛指标针对当前迭代。

#include "SF_config.h"
#include "SF_field.h"
#include "core/interfaces/SF_executionRuntime.h"
#include "core/interfaces/SF_equationCoupling.h"
#include "core/state/SF_distributedField.h"
#include "solver/linearAlgebra/SF_linearAlgebra.h"
#include "solver/system/SF_numericalSystem.h"

#include <functional>
#include <memory>

namespace SF::System { class StateRealization; }

namespace SF::PressureBased {

/// @brief 一次压力修正的统一 HYPRE 收敛信息。
struct CorrectionSummary {
    int iterations = 0;
    int correctedCells = 0;
    double initialResidual = 0.0;
    double finalResidual = 0.0;
    double maxDivergenceBefore = 0.0;
    double maxDivergenceAfter = 0.0;
    int interfaceFaces = 0;
    double maxTargetPressureJump = 0.0;
    double maxCorrectionPressureJump = 0.0;
    std::int64_t structureRebuilds = 0;
    std::int64_t linearSolves = 0;
};

/// @brief 持久压力校正器；跨时间步复用 HYPRE IJ/ParCSR 结构。
class Corrector {
public:
    using InterfaceJumpProvider = std::function<
        const FDM::IInterfaceJumpCondition*(const Field&)>;

    /// @brief 借用编译后的压力边界和数值参数。其所属系统须在本工作区销毁后再释放。
    /// @param[in] idealGasGamma 守恒装配绑定的比热比，仅供使用该物性的路径读取。
    Corrector(const std::vector<BCSetting<double>>& pressureBoundary,
              const System::PressureNumericalConfig& config,
              double idealGasGamma);
    ~Corrector();

    void setExecutionRuntime(FDM::IExecutionRuntime* runtime) {
        runtime_ = runtime;
    }
    void setInterfaceJumpProvider(InterfaceJumpProvider provider) {
        interfaceJumpProvider_ = std::move(provider);
    }

    /// @brief 求解压力修正并同步更新压力、动量和总能量。
    CorrectionSummary correct(Field& field, double dt);
    CorrectionSummary correct(const std::vector<Field*>& fields, double dt);

    /// Aliases the existing correction/prepared-pressure arrays; owns no second Q.
    void bindStateViews(System::StateRealization& state,Field& geometry);

    /// @brief Typed operations used by the structured PISO plan.
    void assemble(const std::vector<Field*>& fields, double dt);
    void solve();
    void preparePressureUpdate();
    void correctVelocity();
    void correctFlux();
    CorrectionSummary commitPressureUpdate();
    const LinearAlgebra::ReuseStatistics& reuseStatistics() const {
        return linearSolver_.statistics();
    }

private:
    const std::vector<BCSetting<double>>& pressureBoundary_;
    const System::PressureNumericalConfig& config_;
    double idealGasGamma_;
    LinearAlgebra::SolverSession linearSolver_;
    FDM::IExecutionRuntime* runtime_ = nullptr;
    InterfaceJumpProvider interfaceJumpProvider_;
    struct Workspace;
    std::unique_ptr<Workspace> workspace_;
    State::DistributedFieldView correctionView_,preparedPressureView_,fluxValidityView_;
};

} // namespace SF::PressureBased
