#pragma once

/// @file SF_levelSetOperations.h
/// @brief 暴露 OneFluid interface transport、jump 与 source coupling contract。
///
/// Data flow:
///   level-set/interface state + flow field
///       -> interface transport/source/jump contribution
///       -> equation assembly and committed interface state
///
/// 调用者提供 runtime synchronization；本文件不拥有 timestep 或 runner authority。
///
/// @par 接口约定
/// 分开调用步准备、RHS 装配和压力校正准备。重初始化使用自己的伪时间阶段，物理时间继续由宿主提交。

#include "core/interfaces/SF_equationCoupling.h"
#include "core/interfaces/SF_executionRuntime.h"
#include "core/state/SF_state.h"

#include <memory>
#include "solver/algorithm/interface/SF_reinitialization.h"
#include <vector>

namespace SF {
class MultiBlockMesh;
namespace Physics::InterfaceModels { class Model; }
namespace SolverAlgorithm {

/// Non-owning alias; Runtime publishes normal owner values before curvature reads neighbors.
State::DistributedFieldView interfaceNormalView(Physics::InterfaceModels::Model& model,
    Field& field,int patchId);

/// @brief 单 Field 的 OneFluid 界面方程生命周期适配器。
class InterfaceEquationProvider final
    : public FDM::IEquationSystemCoupling, public FDM::ILevelSetOperations {
public:
    InterfaceEquationProvider(
        Physics::InterfaceModels::Model& model,
        State::VariableRegistry& variables,
        FDM::IExecutionRuntime& runtime,Field& field);

    void beginStep(Field& field, double dt) override;
    void prepareRHS(Field& field, double dt) override;
    void assembleRHS(Field& field, Residual& residual, double dt) override;
    void preparePressureCorrection(Field& field) override;
    void validateAdvection(int order,double epsilon,double power,bool csf,bool ghostFluid,double sigma,double width) const override;
    void beginReinitialization(int order,double pseudoDt,double epsilon,double power,double signFactor) override;
    State::DistributedFieldView referenceView() override;
    void reinitializeStage() override;
    void publishGeometry(double physicalDt) override;
    State::VariableRegistry* variables(Field&) override;
    const FDM::ITransportModel* transportModel(
        const Field&) const override;
    const FDM::IInterfaceJumpCondition* interfaceJumpCondition(
        const Field&) const override;

private:
    void prepareInterfaceState(Field& field);

    std::vector<double> rhs_;
    Field* field_=nullptr;
    ReinitOptions pseudoOptions_;
    Reinit::Workspace pseudoWorkspace_;
    Physics::InterfaceModels::Model& model_;
    State::VariableRegistry& variables_;
    FDM::IExecutionRuntime& runtime_;
};

/// @brief 多 patch 界面数值执行；物理量沿原 owner/COPY 同步。
class MultiPatchInterfaceEquationProvider final
    : public FDM::IEquationSystemCoupling, public FDM::ILevelSetOperations {
public:
    MultiPatchInterfaceEquationProvider(
        MultiBlockMesh& mesh,
        const std::vector<int>& localPatchIds,
        FDM::IExecutionRuntime& runtime,
        std::vector<std::unique_ptr<Physics::InterfaceModels::Model>>& models,
        std::vector<State::VariableRegistry>& variables);

    void beginStep(const std::vector<Field*>& fields, double dt) override;
    void prepareRHS(const std::vector<Field*>& fields, double dt) override;
    void assembleRHS(const std::vector<Field*>& fields,
                     const std::vector<Residual*>& residuals, double dt) override;
    void preparePressureCorrection(
        const std::vector<Field*>& fields) override;
    void validateAdvection(int order,double epsilon,double power,bool csf,bool ghostFluid,double sigma,double width) const override;
    void beginReinitialization(int order,double pseudoDt,double epsilon,double power,double signFactor) override;
    State::DistributedFieldView referenceView() override;
    void reinitializeStage() override;
    void publishGeometry(double physicalDt) override;
    State::VariableRegistry* variables(Field& field) override;
    const FDM::ITransportModel* transportModel(
        const Field& field) const override;
    const FDM::IInterfaceJumpCondition* interfaceJumpCondition(
        const Field& field) const override;

private:
    int phiHaloDepth() const;
    void preparePhiHalo(const char* operation);
    void publishCurvature(const char* operation);
    void prepareInterfaceState(const char* operation);
    size_t findPatch(const Field& field) const;

    std::vector<std::vector<double>> rhs_;
    MultiBlockMesh& mesh_;
    const std::vector<int>& localPatchIds_;
    FDM::IExecutionRuntime& runtime_;
    std::vector<std::unique_ptr<Physics::InterfaceModels::Model>>& models_;
    std::vector<State::VariableRegistry>& variables_;
};

} // namespace SF::SolverAlgorithm
} // namespace SF
