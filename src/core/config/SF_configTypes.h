#pragma once
#include <algorithm>
#include <map>
/// @file SF_configTypes.h
/// @brief 求解器配置的强类型值对象入口。
///
/// 各模块的配置类型已按 ownership 拆分，本文件只保留 Solver 直接消费的
/// 聚合配置（NumericsConfig / BoundaryConfig / InitialConditionConfig /
/// SourceConfig / SolverConfig），并重新导出各模块类型：
///   IBM        -> core/config/types/SF_ibmConfigTypes.h
///   湍流       -> core/config/types/SF_turbulenceConfigTypes.h
///   线性求解   -> core/config/types/SF_linearSolverConfigTypes.h
///   压力基算法 -> core/config/types/SF_pressureConfigTypes.h
///   时间配方   -> core/config/types/SF_timeRecipe.h
///   term 配方  -> core/config/types/SF_termRecipe.h
///
/// @par 接口约定
/// 配置查询返回已选的边界或算法类型。名称转换供配置和显示使用；实际是否可执行还依赖编译结果及运行资源。

#include "core/state/SF_valueTypes.h"
#include "core/config/SF_equationComposition.h"
#include "core/config/SF_runControl.h"

#include "core/config/types/SF_ibmConfigTypes.h"
#include "core/config/types/SF_turbulenceConfigTypes.h"
#include "core/config/types/SF_pressureConfigTypes.h"
#include "core/config/types/SF_timeRecipe.h"
#include "core/config/types/SF_termRecipe.h"
#include "core/config/types/SF_linearSolverConfigTypes.h"

#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace SF::FDM {

/// @brief 单个求解器实例的空间、时间和输运离散配置。
struct NumericsConfig {
    double startTime = 0.0;
    double cfl = 1.0;
    double maxDeltaT = std::numeric_limits<double>::max();
    Time::StepAlignment stepAlignment = Time::StepAlignment::Clip;
    EquationFormulation formulation =
        EquationFormulation::ConservativeFluxDifference;
    ConvectionScheme convection = ConvectionScheme::WENO5;
    ReconstructionVariable reconstruction =
        ReconstructionVariable::Characteristic;
    FluxSplitter flux = FluxSplitter::StegerWarming;
    InterfaceFluxPolicy interfaceFlux =
        InterfaceFluxPolicy::SharedInterfaceFlux;
    TimeRecipe timeRecipe = builtInTimeRecipe(TimeRecipeId::ClassicalRK4);
    bool timeRecipeDeclared = false;
    NumericalRecipeSet recipes{
        TermRecipe::convectionRecipe(
            TermRecipeId::Weno5Steger,ConvectionScheme::WENO5,
            FluxSplitter::StegerWarming,3),
        std::nullopt};
    bool termRecipesDeclared = false;
    ViscousScheme viscous = ViscousScheme::Central2;
    bool viscousEnabled = false;
    double dynamicViscosity = 0.0;
    double prandtl = 0.72;
    double idealGasGamma = 1.4;
    double idealGasConstant = 287.05;
    /// @brief 未选择时保持原面通量、选步和残差路径。
    std::optional<ConvexFluxLimiting> positivity;
    SmoothFlux smoothFlux=SmoothFlux::ReconstructedStates;
};

/// @brief Solver-owned wall distance selection. Tolerance has mesh length units.
struct WallDistanceConfig {
    bool requested=false,physical=false,immersed=false,sweep=false;
    std::vector<std::string> patches;
    double tolerance=1.e-10;
    int band=3,iterations=64;
};
struct TranslationPair {
    std::string lower,upper;
    int axis=-1;
    double length=0.; // 沿轴正向的物理长度，m
};
/// @brief 一个亚音速端面只接收一组耦合物理约束。速度正方向指向域外。
struct CharacteristicPatch {
    enum class Kind { TotalInlet, StaticOutlet, NonReflectingOutlet };
    Kind kind;
    std::string name;
    double pressure=0., temperature=0., normalVelocity=0.; // Pa, K, m/s
    std::array<double,3> direction{}; // 全局单位向量
    /// @brief 非反射出口的平均静压目标 [Pa] 与松弛时间 [s]。缺省时入射不变量恒定。
    struct MeanPressure { double target, relaxationTime; };
    std::optional<MeanPressure> meanPressure;
};

/// @brief 同一物理端面上同时给定密度、全局速度和绝对压力。端点及其法向外层共用给定态。
struct FixedStatePatch {
    /// @brief 一个坐标区间内的静态原始量，量纲与内场一致。
    struct State {
        double density;                ///< kg/m³
        std::array<double,3> velocity; ///< m/s
        double pressure;               ///< Pa
    };
    std::string name;
    int axis=-1;               ///< 切向物理坐标 x/y/z 对应 0/1/2。整面常值时无切向选择。
    std::vector<double> cuts;  ///< 严格递增的坐标分界，单位同网格。分界点归低坐标一侧。
    std::vector<State> states; ///< 从低到高共有 cuts.size()+1 个状态。

    /// @brief 先检查与网格无关的输入。各段支撑、交线相容性及能量反算在绑定时检查。
    void validate() const {
        const auto source="fixedState "+name+": ";
        if (states.size()!=cuts.size()+1 || (cuts.empty() ? axis!=-1 : axis<0 || axis>2))
            throw std::invalid_argument(source+"provide one state or a transverse axis and one more state than cuts");
        for (std::size_t n=0;n<cuts.size();++n)
            if (!std::isfinite(cuts[n]) || (n && !(cuts[n]>cuts[n-1])))
                throw std::invalid_argument(source+"cuts must be finite and strictly increasing");
        for (const auto& state:states) {
            if (!(state.density>0.) || !(state.pressure>0.) ||
                !std::isfinite(state.density) || !std::isfinite(state.pressure))
                throw std::invalid_argument(source+"each state requires finite positive rho and p");
            for (double u:state.velocity)
                if (!std::isfinite(u)) throw std::invalid_argument(source+"non-finite velocity");
        }
    }
};

struct BoundaryConfig {
    std::vector<CharacteristicPatch> characteristics;
    std::vector<FixedStatePatch> fixedStates;
    std::optional<TranslationPair> periodic;
    WallDistanceConfig wallDistance;
    ExteriorReconstruction reconstruction;
    std::map<std::string,ExteriorReconstruction> patchReconstruction;
    ExteriorReconstruction reconstructionFor(const std::string& patch) const {
        const auto method=patchReconstruction.find(patch);
        return method==patchReconstruction.end()?reconstruction:method->second;
    }
    int exteriorAccuracy() const {
        int order=reconstruction.accuracy();
        for(const auto& entry:patchReconstruction) order=std::max(order,entry.second.accuracy());
        return order;
    }
    std::string reconstructionOrigin = "default exterior boundary: Linear";
    std::vector<BCSetting<Vector3>> velocity;
    std::vector<BCSetting<double>> pressure;
    std::vector<BCSetting<double>> density;
    std::vector<ThermalBCSetting> thermal;
    std::shared_ptr<const SF::ThermophysicalContract> thermophysical;
    double thermalDynamicViscosity = 0.0;
    double thermalPrandtl = 0.72;
};

/// @brief 单流体守恒状态初始化输入。
struct InitialConditionConfig {
    std::vector<BCSetting<Vector3>> velocity;
    std::vector<BCSetting<double>> pressure;
    std::vector<BCSetting<double>> density;
    std::vector<BCSetting<double>> energy;
    std::vector<BCSetting<double>> temperature;
};

/// @brief 显式源项配置。
struct SourceConfig {
    std::vector<SourceKind> enabled;
    std::vector<ZoneVectorSetting> gravity;
    std::vector<RotatingSetting> rotating;
    std::vector<WallHeatSetting> wallHeat;
};

/// @brief Solver Algorithm 消费的完整强类型配置。
struct SolverConfig {
    /// @brief 原生/历史输入归一化一次后冻结；数值常量只读投影由此派生。
    std::shared_ptr<const SF::ThermophysicalContract> thermophysical;
    NumericsConfig numerics;
    PressureCorrectionConfig pressure;
    InitialConditionConfig initial;
    BoundaryConfig boundaries;
    IBMConfig ibm;
    SourceConfig sources;
    TurbulenceConfig turbulence;
    void validateThermophysicalProjection() const {
        if (!thermophysical) return; // Explicit low-level kernel configurations have no case binding.
        const auto& t=*thermophysical;
        t.validate();
        if (numerics.dynamicViscosity!=t.dynamicViscosity || numerics.prandtl!=t.prandtl
            || boundaries.thermalDynamicViscosity!=t.dynamicViscosity
            || boundaries.thermalPrandtl!=t.prandtl
            || turbulence.laminarDynamicViscosity!=t.dynamicViscosity
            || (t.selection.equationOfState=="perfectGas"
                && (numerics.idealGasGamma!=t.gamma || numerics.idealGasConstant!=t.gasConstant)))
            throw std::runtime_error(t.source+": thermophysical projection drift; kernels cannot independently replace frozen parameters.");
    }
};

/// @brief 所有配置块都缺失时的 typed 基线。
///
/// native case 解码从这个值开始，再逐个语义块覆盖；它不读取任何 parser
/// 全局变量。这里显式写出的三个字段是历史上来自 legacy 暂存对象初值的
/// 默认量（CFL 暂存初值为 0，湍流 family/model 暂存初值为 DNS），其余字段
/// 与 typed 默认值一致。
/// @return 未配置任何语义块时的求解器配置。
inline SolverConfig defaultSolverConfig() {
    SolverConfig config;
    config.numerics.cfl = 0.0;
    config.turbulence.family = TurbulenceFamily::DNS;
    config.turbulence.model = TurbulenceModelKind::DNS;
    return config;
}

} // namespace SF::FDM
