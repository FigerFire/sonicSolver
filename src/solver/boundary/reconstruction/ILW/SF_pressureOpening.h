#pragma once

/// @file SF_pressureOpening.h
/// @brief 恒密度定压开口的法向相容投影。只读严格内点，分别给出速度迹和压力外层。

#include "core/config/types/SF_boundaryReconstruction.h"
#include <array>
#include <vector>

namespace SF::Boundary::ILW {

/// @brief 规则平面的复用投影行。方向 n 指向流体，供体按离面的距离递增。
class PressureOpening {
    std::vector<double> tangential_,normal_,pressure_,velocityToPressure_;
    double prescribed_;

public:
    using Velocity=std::array<double,3>; ///< 局部切向、内法向、展向速度，m/s。
    struct NormalState {double velocity,pressure;}; ///< 内法向速度 [m/s] 与表压 [Pa]。

    /// @param[in] method 恒黏度且无热方程的局部配方。需要 order+3 个严格法向内点。
    /// @param[in] spacing 均匀法向间距 [m]。
    /// @param[in] mu 动力黏度 [Pa s]，由实际速度方程的黏性项确定。
    /// @param[in] prescribed 整面给定的表压 [Pa]。缺秩、非有限或过大放大率拒绝绑定。
    PressureOpening(const FDM::ViscousWallRecipe& method,double spacing,double mu,double prescribed);
    /// @return 满足 ∂n U=0 和 ∂nn U_n=0 的局部速度端点。与压力更新无关。
    Velocity velocity(const std::vector<Velocity>& donors) const;
    /// @return 利用 ∂nn p=μ ∂nnn U_n 得到的第一层域外压力。只用于物理压力梯度。
    double exteriorPressure(const std::vector<NormalState>& donors) const;
    double pressure() const { return prescribed_; }
};

} // namespace SF::Boundary::ILW
