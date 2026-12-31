#pragma once

/// @file SF_equationIR.h
/// @brief Composition snapshot of independent WHAT and STATE channels.
/// EquationRegistry owns mathematics; StateRegistry owns base variables.
/// Numerical storage and execution metadata remain separate from mathematical definitions.
///
/// @par 接口约定
/// 此处描述数学关系或其算子。符号和算子携带形状与量纲；得到表达式不等于已选择空间格式或求解顺序。

#include "core/system/SF_formula.h"
#include "core/config/types/SF_termRecipe.h"
#include "core/config/types/SF_boundaryReconstruction.h"
#include "core/interfaces/SF_immersedSystem.h"
#include "core/system/SF_stateRegistry.h"

#include <array>
#include <optional>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

namespace SF::System {

/// @brief 用户和 preset 对已有 composition item 的显式修改语义。
enum class ModificationKind { Add, Extend, Replace, Disable };

struct ContributionRecord {
    std::string id;
    std::string name;
    Provenance origin;
    /// @brief id 是实例身份，module 是贡献实现类别；均不参与 runtime dispatch。
    std::string module;
};

struct SystemModification {
    ModificationKind kind = ModificationKind::Add;
    std::string targetKind;
    std::string targetId;
    std::string detail;
    Provenance origin;
};

struct ConstraintDescriptor {
    std::string id;
    std::string name;
    std::string equation;
    std::string multiplierUnknown;
    Provenance origin;
    /// @brief 实现该约束的已声明数学成员；不拥有调度或数值实现。
    std::vector<std::string> equations;
};

/// @brief 读守恒 backing 的 halo，按闭合类型写回节点或发布分侧模板。
struct PackedBoundaryState {
    std::string storage;
    /// @brief 声明时 0 表示借用完整活动布局，编译后由实际执行的 STATE 给出正分量数。
    int components = 0;
    /// @brief 固定边界不依赖阶段时刻或 dt，能参加分离的 prepare/RHS 阶段。
    bool stationaryStageReady = false;
    std::optional<FDM::ViscousScheme> requiredDiffusion;
};

/// @brief 编译后的黏性相容关系。实际动量调用确定应力、对流系数、黏度和读版本。
struct ViscousWallLaw {
    FDM::ViscousWallRecipe method;
    std::optional<std::string> exteriorPatch; ///< 规则外壁给出整面集合，浸入壁面由几何绑定读点和目标。
    using Velocity=std::array<double,3>;
    /// 全局定值速度 [m/s] 或配合速度零梯度的定值表压 [Pa]。静止 Ghost 为零速度。
    std::variant<Velocity,double> prescribed=Velocity{};
    double advectionDensity=0.; ///< 恒密度平面动量左端 div(U⊗U) 的权重乘密度，kg/m³。
    std::array<double,3> forceDensity{}; ///< 实际速度 RHS 的均匀体力密度 ρ Σ wᵢ gᵢ，全局分量 [Pa/m]。
    double mu=0.; ///< Pa s，与已编译动量项一致。
    std::string response; ///< 需要 U、p 时引用实际面通量预测所借用的动量调用。
    bool pressureOpening() const { return std::holds_alternative<double>(prescribed); }
};

enum class BoundaryStep { Physical, Halo, Reconstruct, Publish, ReplicaHalo };

inline const char* toString(BoundaryStep step) {
    switch (step) {
    case BoundaryStep::Physical: return "physical boundary";
    case BoundaryStep::Halo: return "halo COPY";
    case BoundaryStep::Reconstruct: return "ghost reconstruction";
    case BoundaryStep::Publish: return "ghost publication";
    case BoundaryStep::ReplicaHalo: return "halo COPY for replicas";
    }
    return "unknown boundary operation";
}

/// @brief Boundary closure is a stencil contract, not an artificial equation.
struct BoundaryClosureContract {
    std::string id;
    std::string provider;
    std::vector<std::string> reads;
    std::vector<std::string> writes;
    /// @brief Stage time is the spatial operator's time; final closure uses step-end time.
    bool atEverySpatialEvaluation = true;
    std::vector<BoundaryStep> order;
    Provenance origin;
    std::vector<std::string> capabilities;
    std::vector<CapabilityBinding> boundCapabilities;
    std::optional<PackedBoundaryState> packedState;
    std::optional<ViscousWallLaw> viscousWall;

    /// @brief 发布位置独立于状态布局。分侧样本可以服务守恒量或独立的速度和压力。
    enum class Publication { PhysicalBoundary, ImmersedGhost, ImmersedSamples };
    Publication publication = Publication::PhysicalBoundary;
    bool publishesSamples() const { return publication==Publication::ImmersedSamples; }
    bool needsImmersedPort() const { return publication!=Publication::PhysicalBoundary; }
    bool isPlaneWall() const { return viscousWall && viscousWall->exteriorPatch.has_value(); }
    bool usesVelocityPressureWall() const { return viscousWall && !packedState && !viscousWall->method.thermal; }
};

/// @brief 闭合说明引用现有数学/STATE；不复制公式或持有执行 authority。
struct ClosureDescriptor {
    std::string description;
    std::vector<std::string> equations;
    std::vector<std::string> states;
    Provenance origin;
    /// @brief 显式闭合输出，不能与 states（依赖引用）混淆；每个输出仅一个闭合。
    std::vector<std::string> outputs;
};

/// @brief Composition 完成、algorithmic transformation 开始前的数学系统。
///
/// 该对象不保存 timestep、RK stage、MPI schedule 或 runner identity。
struct RawEquationSystem {
    std::optional<FDM::ImmersedAlgorithmDescriptor> immersed;
    StateRegistry state;
    /// @brief 方程 AST 是唯一数学定义。
    EquationRegistry registry;
    std::vector<ConstraintDescriptor> constraints;
    std::vector<ClosureDescriptor> closures;
    std::vector<std::string> boundaries;
    std::vector<BoundaryClosureContract> boundaryClosures;
    std::vector<std::string> dependencies;
    std::vector<ContributionRecord> contributions;
    std::vector<SystemModification> modifications;
};

struct GeneratedOperatorDescriptor {
    std::string id;
    std::string name;
    std::vector<std::string> reads;
    std::vector<std::string> writes;
    Provenance origin;
};

/// @brief Formulation/Transformation 产生的一个 executable operation。
///
/// 它是 "哪些 derived operation 存在" 的唯一 authority：ordering 不在这里，
/// 执行顺序由 solve-plan fragment 决定。runtime 只能执行这里声明过的
/// operation id；provider resolver 负责确认每个 id 都有实现。
enum class OperationStage {
    Prepare,
    FixedTimeStepBegin,
    IterationBegin,
    MomentumAssemble,
    MomentumSolve,
    PressureBoundaryPrepare,
    PressureAssemble,
    PressureSolve,
    PressureUpdatePrepare,
    VelocityCorrect,
    FluxCorrect,
    CorrectionCommit,
    RelaxationApply,
    FluxConsistencyRestore,
    ConvergenceEvaluate,
    IterationEnd,
    StepCommit
};

/// @brief Operation 需要的数值能力；不指名具体 implementation provider。
enum class OperationCapability {
    ScalarExplicit,
    ParticleExplicit,
    TemporalSynchronization,
    PhysicalTimeCommit,
    StatePublication,
    ConservativeExplicit,
    SingleFluidTurbulenceTransport,
    LevelSetExecution,
    SingleFluidTurbulenceClosure,
    PressureSchedule,
    FixedTimeIteration,
    MomentumPredictor,
    PressureCorrection,
    PressureLinearSolve,
    ElectricLinearSolve,
    MagneticLinearSolve,
    ThermalLinearSolve, ///< 稳态温度约束的线性系统，独立于压力、电势与磁矢势。
    SparseLinearSolve,
    PressureBoundary,
    VelocityCorrection,
    FluxCorrection,
    EulerianPhaseExecution,
    EulerianTurbulenceExecution,
    ImmersedConstraint,
    ParticleDragSolve
};
enum class OperationRecipeRole { Convection, Diffusion };

struct ExecutableOperation {
    /// @brief runtime operation id（provider 必须实现该 id）；值为 `OpId`。
    std::string operation;
    std::string name;
    OperationStage stage = OperationStage::Prepare;
    std::vector<OperationCapability> requirements;
    Provenance origin;
    std::vector<OperationRecipeRole> consumedRecipes;
};

enum class ResourceAccessMode { Read, Write, ReadWrite };
enum class SynchronizationRequirement { None, ReadHalo, WriteOwned };
/// @brief Open execution-provider identifier.  New numerical providers do not
/// require a change to a central enum or to the system compiler.
using OperatorId = std::string;

/// @brief Compiled equation 对 runtime storage/operator 的类型化绑定。
struct CompiledResourceBinding {
    std::string symbol;
    std::string storage;
    int componentOffset = 0;
    int components = 1;
    ResourceAccessMode access = ResourceAccessMode::Read;
    bool boundaryFreshnessRequired = false;
    SynchronizationRequirement synchronization =
        SynchronizationRequirement::None;
};

struct CompiledEquation {
    std::string equationId;
    OperatorId operatorBinding;
    std::vector<CompiledResourceBinding> resources;
    bool assemblesMatrix = false;
    bool assemblesRhs = false;
    Provenance origin;
};

/// @brief Transformation 后、solve planning 前唯一可执行方程 authority。
struct ExecutableEquationSystem {
    std::optional<FDM::ImmersedAlgorithmDescriptor> immersed;
    StateRegistry state;
    EquationRegistry registry;
    std::vector<ConstraintDescriptor> constraints;
    /// @brief Formulation 产生的 executable operations（唯一 authority）。
    std::vector<ExecutableOperation> operations;
    std::vector<ClosureDescriptor> closures;
    std::vector<std::string> boundaries;
    std::vector<BoundaryClosureContract> boundaryClosures;
    std::vector<std::string> dependencies;
    std::vector<GeneratedOperatorDescriptor> correctionOperators;
    std::vector<CompiledEquation> compiledEquations;
};

bool hasUnknown(const RawEquationSystem& system, std::string_view id);
bool hasUnknown(const ExecutableEquationSystem& system, std::string_view id);
bool hasEquation(const RawEquationSystem& system, std::string_view id);
bool hasEquation(const ExecutableEquationSystem& system, std::string_view id);
bool hasConstraint(const RawEquationSystem& system, std::string_view id);
bool hasConstraint(const ExecutableEquationSystem& system, std::string_view id);


/// @brief 按 stage 查找 executable operation；不存在返回 nullptr。
///
/// Ordering 无关：同一 stage 只允许一个 operation id，plan fragment 只引用
/// stage，具体 id 由 formulation 决定。
const ExecutableOperation* findExecutableOperation(
    const ExecutableEquationSystem& system, OperationStage stage);

const char* toString(OperationStage stage);
const char* toString(OperationCapability capability);

const char* toString(VariableLocation location);
const char* toString(OwnershipKind ownership);
const char* toString(OriginKind kind);
const char* toString(ModificationKind kind);
const char* toString(ResourceAccessMode kind);
const char* toString(SynchronizationRequirement kind);

} // namespace SF::System
