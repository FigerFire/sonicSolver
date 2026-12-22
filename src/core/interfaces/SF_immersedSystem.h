#pragma once

/// @file SF_immersedSystem.h
/// @brief 与求解算法解耦的统一浸没系统选择接口。
///
/// 该头文件只描述“选择了什么”和“模块能提供什么”，不包含 Field、MPI、
/// HYPRE 或具体离散格式。几何、传递算子、强制策略和固体模型由各自模块
/// 实现；求解器通过小接口组合它们，而不是为每一种组合建立一个新 solver。
///
/// @par 接口约定
/// 组装约束所需的数据和接受求解结果是两个操作。约束行、乘子或作用力的可用性取决于所绑定的约束实现。

#include "core/config/SF_configTypes.h"

#include <optional>
#include <string>
#include <vector>

namespace SF::FDM {

/// @brief IBM 的离散作用量、耗散和约束项声明。
struct ImmersedVariationalDescriptor {
    bool fluidKineticIncrement = false;
    bool incompressibilityConstraint = false;
    bool immersedNoSlipConstraint = false;
    std::string stationaryFunctional;
};

/// @brief Frozen IBM implementation options and KKT capability.
/// WHAT/STATE/HOW are declared through ordinary SystemContribution objects;
/// this port never owns a second equation/state/schedule inventory.
struct ImmersedAlgorithmDescriptor {
    std::string id;
    std::string referenceName;
    /// @brief Frozen concrete implementation selection; display IDs never dispatch execution.
    IBMForcingAlgorithm algorithm = IBMForcingAlgorithm::PeskinOriginal;
    IBMConstraintSupport support = IBMConstraintSupport::Body;
    IBMRepresentation representation = IBMRepresentation::EulerianMask;
    IBMEnforcement enforcement = IBMEnforcement::GhostCell;
    IBMSolidModel solid = IBMSolidModel::Prescribed;
    IBMRigidMotionMode rigidMotionMode = IBMRigidMotionMode::Motivation;
    IBMSurfaceNormalization surfaceNormalization = IBMSurfaceNormalization::PartitionOfUnity;
    /// @brief 无热方程的机械闭合无温度输入。原绝热简写保留显式零导数语义。
    std::optional<WallTemperature> wallTemperature=WallTemperature{};
    ImmersedWallClosure wallClosure = ImmersedWallClosure::EulerSlip;
    bool monolithic = false;
    ImmersedVariationalDescriptor variational;
};

/// @brief 一个被浸没系统约束的流体速度/能量端口。
///
/// `phaseIndex < 0` 表示单流体；非负值表示 Eulerian--Eulerian 的相索引。
/// 端口只保存语义标识，实际 Field 绑定由 equation/algorithm 层完成。
struct ImmersedFluidPort {
    std::string momentumName = "momentum";
    std::string energyName = "energy";
    int phaseIndex = -1;
    bool constrainVelocity = true;
    bool coupleMechanicalWork = true;
    std::string density = "rho";
    std::string velocity = "U";
    std::string momentumTarget = "rhoU";
    std::string energyTarget = "rhoE";
};

/// @brief 统一 IBM 的正交选择轴。
struct ImmersedMethodSelection {
    /// @brief IBM family；ghost 与 constraint forcing 不共享同一数学阶段。
    IBMMethod method = IBMMethod::Ghost;
    IBMConstraintSupport support = IBMConstraintSupport::Body;
    IBMRepresentation representation = IBMRepresentation::EulerianMask;
    IBMEnforcement enforcement = IBMEnforcement::GhostCell;
    IBMSolidModel solid = IBMSolidModel::Prescribed;
    std::vector<ImmersedFluidPort> fluidPorts;

    /// @brief 是否包含表面约束。
    bool hasSurfaceConstraint() const {
        return support == IBMConstraintSupport::Surface
            || support == IBMConstraintSupport::SurfaceAndBody;
    }

    /// @brief 是否包含体约束。
    bool hasBodyConstraint() const {
        return support == IBMConstraintSupport::Body
            || support == IBMConstraintSupport::SurfaceAndBody;
    }
};

/// @brief 模块实际提供的能力，不等于用户选择的目标组合。
struct ImmersedMethodCapabilities {
    bool surfaceConstraint = false;
    bool bodyConstraint = false;
    bool diffuseTransfer = false;
    bool eulerianMask = false;
    bool sharpJump = false;
    bool prescribedSolid = false;
    bool coupledRigid = false;
    bool selfPropelledRigid = false;
    bool densityBased = false;
    bool pressureBased = false;
    bool multiPhase = false;
    bool distributed = false;
};

/// @brief Read-only aliases to original IBM storage; kernels remain the writer.
enum class ImmersedStorageKind { ForceDensity, LaggedForceDensity, SolidTranslation, SolidRotation };
struct ImmersedStorageView {
    const std::vector<Vector3>* array = nullptr;
    const Vector3* value = nullptr;
};

/// @brief 求解器可见的统一浸没系统生命周期。
///
/// 该接口不暴露“何时通信”或“如何组装矩阵”。Algorithm 仍决定数学顺序，
/// ExecutionRuntime 负责 freshness/halo/GlobalDof 契约，具体 enforcement
/// strategy 负责把约束接入相应 EquationSystem。
class IImmersedSystem {
public:
    virtual ~IImmersedSystem() = default;

    /// @brief 返回解析完成的正交选择。
    virtual const ImmersedMethodSelection& methodSelection() const = 0;

    /// @brief 返回实现能力，供 workflow 在分配状态前进行 fail-fast 校验。
    virtual const ImmersedMethodCapabilities& capabilities() const = 0;

    /// @brief 返回在启动阶段冻结的 IBM 数学描述。
    virtual const ImmersedAlgorithmDescriptor& algorithmDescriptor() const = 0;

    /// @brief 返回受约束的流体端口；空列表表示单流体默认端口。
    virtual const std::vector<ImmersedFluidPort>& fluidPorts() const = 0;
    /// @brief Original storage alias; unavailable implementations return an empty view and fail binding.
    virtual ImmersedStorageView storageView(ImmersedStorageKind) const { return {}; }
};

} // namespace SF::FDM
