/// @file
/// @brief 压力耦合循环及外迭代收敛信号使用的声明标识符。

#pragma once

namespace SF::System {
inline constexpr const char* kPressureScheduleId = "S_PRESSURE";
inline constexpr const char* kPressureOuterConvergedSignal =
    "pressure.outer.converged";
} // namespace SF::System
