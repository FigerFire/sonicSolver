#pragma once
/// @file SF_axialMagnetics.h
/// @brief 轴向外电场驱动的截面磁静力输入。磁导率为给定正常数，电导率随各相份额变化。
#include "core/config/types/SF_linearSolverConfigTypes.h"
#include <array>
#include <optional>

namespace SF::FDM {
/// @brief E_z = -∂φ/∂z 在截面上为常量。求轴向磁矢势 A_z，不含运动电场或磁场演化。
struct AxialMagneticsInput {
    double electricFieldZ; ///< V/m，可带符号。
    double permeability; ///< 磁导率 μ [H/m]。
    double liquid,gas; ///< 液气电导率 [S/m]。
    std::optional<double> dispersed; ///< 显式占位时所占份额的等效电导率 [S/m]。
    double initial; ///< 初始磁矢势猜测 [T m]。
    /// -x,+x,-y,+y。给定 A_z [T m]，空项为零法向导数。每个连通区须有定值边。
    std::array<std::optional<double>,4> potential;
    LinearSolverConfig linear; ///< 独立于流动压力的磁静力线性求解配置。
};
} // namespace SF::FDM
