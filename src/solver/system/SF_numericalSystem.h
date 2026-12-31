#pragma once

/// @file SF_numericalSystem.h
/// @brief WHICH — 数学 term 到 built-in numerical recipe 的冻结绑定。
///        NumericalCompiler 的冻结输出；不持有 Field、MPI 或执行循环。
///
/// @par 接口约定
/// 算子绑定要定位到具体方程中的出现位置；相同算子名可以在不同位置使用不同的方法。

#include "core/config/SF_configTypes.h"
#include "core/config/types/SF_immiscible.h"
#include "core/config/types/SF_haloWidths.h"
#include "core/config/types/SF_particles.h"
#include "core/config/types/SF_turbulenceConfigTypes.h"
#include "core/config/types/SF_electric.h"
#include "core/config/types/SF_axialMagnetics.h"
#include "core/system/SF_equationIR.h"
#include "core/system/SF_solveProgram.h"
#include "core/interfaces/SF_termKernel.h"
#include "SF_compiledTimeRecipe.h"
#include "SF_electrodeFlux.h"
#include "solver/discretization/SF_cellEquation.h"

#include <cstddef>
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace SF { class Field; }

namespace SF::System {

using PrimitiveMomentumSpatialTerm = Discretization::CellEquation::Kernel;

/// @brief 编译后的时间推进策略：WHICH 的 temporal lowering。
///
/// runtime 只从这里读取 time recipe，不再回到 raw SolverConfig 重读选择。
struct CompiledTimeIntegration {
    CompiledTimeRecipe recipe;
};

/// @brief 编译后的时间步长限制：WHICH 的时间步长限制。
struct TimeStepPolicy {
    double cfl = 0.0;
    double maxDeltaT = std::numeric_limits<double>::max();
    Time::StepAlignment stepAlignment = Time::StepAlignment::Clip;
};

/// @brief Eulerian phase transport 的冻结数值输入；不是 pressure coupling preset。
struct CompiledPhaseTransport {
    FDM::PhaseConvectionScheme convection = FDM::PhaseConvectionScheme::Upwind;
    double sourceCfl = 0.5;
};

/// @brief 相压力内核实际消费的冻结输入；不包含循环、dt、模型或应用设置。
struct PhaseNumericalConfig {
    double momentumRelaxation=1.0,pressureRelaxation=1.0;
    FDM::PressureReference reference;
    FDM::LinearSolverSet linear;
    std::vector<BCSetting<double>> pressureBoundary;
};


/// @brief 压力校正的数值输入。主变量、密度、边界及校正操作由各自的绑定提供。
struct PressureNumericalConfig {
    double velocityRelaxation = 1.0;
    double pressureRelaxation = 1.0;

    FDM::PressureReference reference;
    FDM::LinearSolverConfig pressureLinear;

    static PressureNumericalConfig from(const FDM::PressureCorrectionConfig& config) {
        return {config.coupling.momentumRelaxation,config.coupling.pressureRelaxation,
                config.reference,config.linear.pressure};
    }
};

/// @brief A frozen Equation AST occurrence bound to its spatial provider.
/// The source path is independent of legacy SF::Equation::Term ordinals/roles.
struct CompiledSpatialBinding {
    std::string formulaId;
    /// @brief 实际编译调用，不以 equation ID 合并不同 occurrence 的选择。
    std::string callOccurrence;
    std::string executionEquationId;
    std::string output;
    std::string equationMethod;
    std::string occurrence;
    Math::Op operation;
    std::string operatorName() const {return Math::name(operation);}
    std::string primary;
    std::string secondary;
    enum class Side { Left, Right } side = Side::Left;
    std::optional<FDM::TermRecipe> recipe;
    std::string provider;
    std::string providerOwner;
    bool compiledDataAvailable = false;
    CompiledAcceleration primitiveSource;
    ConservativeSourceKernel conservativeSource;
    StageConservativeSource stageSource;
    FieldSource fieldSource;
    PrimitiveMomentumSpatialTerm primitiveSpatial = nullptr;
    /// @brief Cell 动量的黏性公式。边界和面牵引工作区消费同一份编译结果。
    std::optional<FDM::ViscousForm> viscousForm;
    double coefficient=1.0;
    /// @brief 实际应力系数输入；空值使用已编译常量。
    std::string coefficientState;double constantCoefficient=1;
    Discretization::CellEquation::GradientKernel gradient=nullptr;

    CompiledSpatialBinding(std::string formula, std::string executionEquation,
              std::string target, std::string method, std::string path,
              Math::Op mathOperator, std::string symbol,
              std::string coefficient, Side termSide,
              std::optional<FDM::TermRecipe> boundRecipe,
              std::string providerId, std::string owner,
              bool dataAvailable,
              CompiledAcceleration sourceEvaluator = {},
              ConservativeSourceKernel conservativeEvaluator = {},
              PrimitiveMomentumSpatialTerm spatialEvaluator = nullptr)
        : formulaId(std::move(formula)),
          executionEquationId(std::move(executionEquation)),
          output(std::move(target)),equationMethod(std::move(method)),
          occurrence(std::move(path)),operation(mathOperator),
          primary(std::move(symbol)),secondary(std::move(coefficient)),
          side(termSide),
          recipe(std::move(boundRecipe)),provider(std::move(providerId)),
          providerOwner(std::move(owner)),
          compiledDataAvailable(dataAvailable),
          primitiveSource(std::move(sourceEvaluator)),
          conservativeSource(std::move(conservativeEvaluator)),
          primitiveSpatial(spatialEvaluator) {}
};

enum class RecipeConsumerKind { EquationTerm, ExecutableOperation };

/// @brief Selected recipe 的实际编译消费者，供 validation/explain 使用。
struct CompiledRecipeBinding {
    FDM::TermRecipe recipe;
    RecipeConsumerKind kind;
    std::string consumerId;
};

/// @brief 空间支撑的共同选择。外边界、浸入几何和共享面策略不要求守恒量存储。
/// @details 联立求值的方程、物性和发布点由 BoundaryClosureContract 声明。
struct BoundaryExecutionInputs {
    FDM::BoundaryConfig exteriorBoundary;
    FDM::GhostReconstruction ghostReconstruction;
    FDM::InterfaceFluxPolicy interfaceFlux;
};
/// @brief 仅守恒空间装配需要的近壁通量和物性输入。动态 EOS/物性仍从已绑定模型读取。
struct ConservativeExecutionInputs {
    FDM::IBMNearWallFlux ibmBoundary;
    std::optional<FDM::FluxSplitter> nearWallFlux;
    double molecularViscosity,prandtl,caloricGamma,gasConstant;
    std::string origin;
    /// @brief 仅当守恒量校正实际绑定到压力操作时存在。独立 U,p 的响应由 pressureOperator 绑定。
    std::optional<PressureNumericalConfig> pressureCorrection;
    /// @brief 对已编译的单流体 Euler 面通量施加两侧共用的凸限制。
    std::optional<FDM::ConvexFluxLimiting> positivity;
    FDM::SmoothFlux smoothFlux=FDM::SmoothFlux::ReconstructedStates;
    /// @brief 需要域内棱角 COPY 和完整零梯度正交延拓的层数。0 表示不申请这套边界支撑。
    int boxHaloWidth=0;
};
struct CompiledNumericalSystem {
    std::optional<BoundaryExecutionInputs> boundary;
    std::optional<ConservativeExecutionInputs> conservative;

    /// @return 空间编译后由本系统持有的选择。缺少编译结果时禁止回读 case 默认值。
    const BoundaryExecutionInputs& boundaryInputs() const {
        if(!boundary) throw std::logic_error("Boundary execution inputs were not resolved at composition");
        return *boundary;
    }

    std::shared_ptr<const SF::ThermophysicalContract> thermophysical;
    /// @brief 已编译的阶段系数，执行端通过 const Program 借用。
    CompiledTimeIntegration time;
    TimeStepPolicy dt;
    /// 绑定在同一物理区间内的体积分数、物性与变密度投影的只读输入。
    std::shared_ptr<const FDM::ImmiscibleInput> immiscible;
    /// @brief 仅当动量与总能量实际请求牛顿通量时存在。两式的应力系数在编译时核对。
    std::optional<FDM::EddyTransport> eddyTransport;
    /// @brief 已发布 μ_t 的轴向读取半径。闭合的速度梯度独立请求一层守恒量。
    int eddyHaloWidth=1;
    GasInletLaws gasInlets; ///< 编译期间由逐侧 WHAT 提取，运行时由同一面通量与电荷收支借用。
    /// 可选点相只读参数；每个宿主格上的活跃记录由粒子方程持有。
    std::shared_ptr<const FDM::ParticleInput> particles;
    std::shared_ptr<const FDM::ElectricInput> electric;
    std::shared_ptr<const FDM::AxialMagneticsInput> axialMagnetics;
    CompiledPhaseTransport phaseTransport;
    std::optional<CompiledFaceFlux> facePrediction;
    std::optional<PressureNumericalConfig> pressureOperator;
    std::optional<PhaseNumericalConfig> phaseOperator;
    /// @brief 已选的速度响应、面预测和压力约束需要在每个显式阶段投影。具体调用与作用域由 HOW 编译核对。
    bool projectedStages() const {
        return pressureOperator && facePrediction && time.recipe.stageCount()>1;
    }
    std::vector<CompiledSpatialBinding> operators;
    std::vector<CompiledRecipeBinding> recipeBindings;
    FDM::HaloWidths halo; ///< 汇总所有已编译模板和边界支撑，网格与执行共读。
    std::vector<std::string> workspaceRequirements;
    std::vector<std::string> providerRequirements;
};

} // namespace SF::System
