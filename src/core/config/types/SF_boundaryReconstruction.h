/// @file SF_boundaryReconstruction.h
/// @brief 分别描述外部边界与 IBM Ghost 的重构选择及其请求精度。
///
/// @par 接口约定
/// 配置查询返回已选的边界或算法类型。名称转换供配置和显示使用；实际是否可执行还依赖编译结果及运行资源。

#pragma once
#include "core/config/types/SF_termRecipe.h"
#include "methods/math/frame/SF_rigidMotion.h"
#include <array>
#include <optional>

namespace SF::FDM {

inline constexpr bool isILWAccuracy(int order) {
    return order == 3 || order == 5 || order == 7 || order == 9;
}

struct ExteriorReconstruction {
    enum class Method { Linear, ConstrainedTaylor, ILW, ViscousCompatibility, DiffusionParity };
    Method method = Method::Linear;
    int order = 0; // Requested accuracy. The ILW kernel derives the Taylor order.

    double projectionCoefficient=0.; ///< 无量纲，默认保持普通边界等权。
    bool usesILW() const { return method == Method::ILW; }
    bool usesDiffusionParity() const { return method == Method::DiffusionParity; }
    bool usesViscousCompatibility() const { return method == Method::ViscousCompatibility; }
    bool usesTaylor() const { return usesILW() || method==Method::ConstrainedTaylor; }
    /// 普通 Taylor 的状态精度。黏性壁面的 order 属于二阶导数，halo 由实际空间算子决定。
    int accuracy() const { return usesTaylor() ? order : 0; }
};

inline const char* toString(ExteriorReconstruction::Method method) {
    switch (method) {
        case ExteriorReconstruction::Method::Linear: return "Linear";
        case ExteriorReconstruction::Method::ConstrainedTaylor: return "ConstrainedTaylor";
        case ExteriorReconstruction::Method::ILW: return "ILW";
        case ExteriorReconstruction::Method::ViscousCompatibility: return "ViscousCompatibility";
        case ExteriorReconstruction::Method::DiffusionParity: return "DiffusionParity";
    }
    return "unknown";
}

/// @brief 静止壁温度条件。梯度沿壁面指向当前流体侧，单位 K/m。定值单位 K。
struct WallTemperature {
    enum class Law { Adiabatic, FixedValue, FixedGradient };
    Law law=Law::Adiabatic;
    double value=0.;
};

/// @brief 共同的内置黏性相容算法。局部求值不持有网格、物理状态和时间循环。
/// 同一组供体的各目标先全部求值，再交给各自的发布端口。
struct ViscousWallRecipe {
    enum class Step { ReadInterior, ProjectWall, WriteWall };
    inline static constexpr std::array steps{Step::ReadInterior,Step::ProjectWall,Step::WriteWall};
    int order=0; ///< 二阶导数的目标阶。定值速度用 order+1 次，定压开口速度用 order+2 次以求三阶导数。
    double coefficient=0.; ///< 无量纲采样距离权重系数。
    std::optional<WallTemperature> thermal; ///< 无能量方程时不要求 T。
    ViscousForm momentum=ViscousForm::DeviatoricStress;
};

inline const char* toString(ViscousWallRecipe::Step step) {
    using Step=ViscousWallRecipe::Step;
    switch(step) {
    case Step::ReadInterior: return "read interior";
    case Step::ProjectWall: return "constrained wall projection";
    case Step::WriteWall: return "publish wall values";
    }
    return "unknown";
}

struct GhostReconstruction {
    enum class Method { None, ConstrainedPolynomial, ViscousCompatibility, EulerILW, SlipReflection };
    Method method = Method::None;
    int order = 0;

    /// @brief sheet 指定无体积的双面开曲线，closed 按闭合截面判内外。
    enum class Surface { Closed, Sheet };
    Surface surface = Surface::Closed;
    int seedLayers=0; ///< 非零时仅提供近壁精确种子，传播由求解器完成。
    Math::RigidMotion motion;
    double motionCFL=0.5;
    bool stepGeometry=false; ///< 显式选择一阶步末迁移，阶段内冻结位姿。

    double projectionCoefficient=12.; ///< 无量纲，仅用于黏性兼容投影。
    bool usesEulerILW() const { return method == Method::EulerILW; }
    bool usesViscousCompatibility() const { return method == Method::ViscousCompatibility; }
    int accuracy() const { return usesEulerILW() || usesViscousCompatibility() ? order : 0; }
    int eulerAccuracy() const { return usesEulerILW() ? order : 0; }
    /// @brief 由几何选择和热定律声明局部配方。独立速度方程的黏性形式在逐调用编译时绑定。
    ViscousWallRecipe viscousWall(std::optional<WallTemperature> thermal) const {
        return {order,projectionCoefficient,thermal,ViscousForm::DeviatoricStress};
    }
};

inline const char* toString(GhostReconstruction::Method method) {
    switch (method) {
        case GhostReconstruction::Method::None: return "none";
        case GhostReconstruction::Method::ConstrainedPolynomial: return "ConstrainedPolynomial";
        case GhostReconstruction::Method::ViscousCompatibility: return "ViscousCompatibility";
        case GhostReconstruction::Method::EulerILW: return "EulerILW";
        case GhostReconstruction::Method::SlipReflection: return "SlipReflection";
    }
    return "unknown";
}

} // namespace SF::FDM
