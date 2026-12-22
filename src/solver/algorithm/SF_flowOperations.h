/// @file
/// @brief 为编译操作提供守恒流场、RK 及压力计算工作区和回调。
///
/// @par 接口约定
/// 流场仍由物理状态持有，阶段快照、面数组或残差属于求解工作区。发布的阶段通量只对相应 patch、stage 和代次有效。

#pragma once
#include "SF_field.h"
#include "solver/algorithm/time/SF_explicit.h"
#include "solver/algorithm/time/SF_stageGroup.h"
#include "solver/discretization/SF_discretization.h"
#include "solver/run/SF_planExecutor.h"
#include "SF_config.h"
#include "core/interfaces/SF_solverStepper.h"
#include "SF_fluidStateModel.h"
#include "solver/equation/compressible/SF_compressible.h"
#include "core/state/SF_state.h"
#include "solver/algorithm/SF_patchWorkspace.h"
#include "solver/algorithm/pressureBased/SF_corrector.h"
#include "solver/algorithm/pressure/SF_pressureOperators.h"
#include "solver/system/SF_runtimeRequirements.h"
#include "solver/system/SF_stateRealizer.h"

#include <functional>
#include <memory>
#include <string_view>
#include <utility>
#include <vector>

namespace SF {
namespace SolverAlgorithm {
/// Owns existing flow/RK/pressure numerical storage, never physical state or loops.
/// Registered operations retain this owner; services and compiled products are borrowed.
class FlowOperations : public std::enable_shared_from_this<FlowOperations> {
public:
    FlowOperations(const System::Program&,
        State::StateBundle&, const FDM::SolverServices&, System::StateRealization&,
        const double& maximumTimeStep);
    void prepare(std::shared_ptr<FaceFluxExecution> faces={});
    void bindOperations(Run::OpRegistry&);
    Time::TemporalCallbacks temporalParticipant();
    /// @brief 同 patch/stage 的只读 canonical flux；owner 仍是本对象的 workspace。
    StageMassFluxView stageMassFlux(StageFluxIdentity stamp) const;
    void bindFieldSources();
    void prepareBoundaryState(const std::vector<Field*>& fields,double time,double dt);
    FDM::ImmersedConstraintResult& correctionResult() { return immersedCorrection_; }

private:
    const System::ExecutableEquationSystem& executable_;
    const System::CompiledNumericalSystem& numerics_;
    std::vector<System::ConservativeSourceKernel> boundSources_;

    const System::CompiledSolvePlan& solve_;
    const System::RuntimeRequirements& runtime_;
    std::unique_ptr<SF::Equation::Compressible::System> equations_;
    std::unique_ptr<PressureBased::Corrector> conservativePressureCorrector_;
    std::unique_ptr<Pressure::PressureOperators> pressureOperators_;
    std::shared_ptr<FaceFluxExecution> faces_;

    FDM::SolverServices services_;
    State::StateBundle* state_ = nullptr;
    std::vector<PatchWorkspace> workspaces_;
    bool solvePlanBound_ = false;
    std::vector<System::OpId> requiredOperations_;
    System::StateRealization& realizedState_;
    const double& maximumTimeStep_;
    /// @brief Stable handles into temporal backend arrays; no duplicated stage storage.
    std::vector<std::unique_ptr<State::DistributedFieldView>> temporalViews_;
    void bindTemporalStateViews();
    unsigned long long boundaryGeneration_ = 0;
    unsigned long long conservativeGeneration() const;
    /// @brief solver-owned 显式 stage 存储（q0/k1..k4）；只按 layout 变化 resize。
    Time::Explicit::Workspace explicitWorkspace_;
    /// @brief 与 Q 共用阶段的边界标量，只保存本步快照和导数。
    struct BoundaryStage {
        FDM::ExplicitBoundaryMode* mode;
        double initial{};
        std::array<double,4> rates{};
    };
    std::vector<BoundaryStage> boundaryStages_;
    /// @brief 本步压力修正 summary；由 pressure 操作写入。
    PressureBased::CorrectionSummary pressureSummary_;
    FDM::ImmersedConstraintResult immersedCorrection_;

    void bindSolvePlan(const System::CompiledSolvePlan&);
    void resetStep();
    void prepareStepBoundary();
    double proposeTimeStep() const;
    void beginExplicitStep();
    void executeExplicitStage(int);
    void bindState();
    void ensureWorkspaces(const std::vector<Field*>& fields);
    bool evaluatesConservativeRhs() const;
    bool requiresOperation(std::string_view operation) const;
    void bindExplicitOps(Run::OpRegistry& operations);
    void bindPressureOps(Run::OpRegistry& operations,
                         Field& field,
                         const double& maximumTimeStep,
                         PressureBased::CorrectionSummary& summary);
    void bindConstantPressureOps(Run::OpRegistry& operations);

    void emitConvectionContract();

    /// @brief Validate the conservative state after a time-integration stage.
    /// @param field Field to inspect.
    /// @param stage Human-readable stage label.
    void validateStateClosure(Field& field, const char* stage);
    void validateDensityStateClosure(const std::vector<Field*>& fields,
                                     const char* stage);
};

} // namespace SolverAlgorithm
} // namespace SF
