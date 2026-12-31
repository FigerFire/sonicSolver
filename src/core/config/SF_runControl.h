#pragma once

/// @file SF_runControl.h
/// @brief 所有求解工作流共用的运行与输出控制值对象。

#include <limits>

namespace SF::Time {

/// @brief 驱动器给出的下一物理时刻 [s]。终点与写帧使用不同的到达判据。
/// 缺省表示未绑定，物理步选择时拒绝。每次推进前由时间驱动器选定，算法只读。按步输出时下一时刻只受终点约束。
struct StepEvent {
    double time = std::numeric_limits<double>::quiet_NaN();    ///< 本步时刻硬上界，一般为较早的写帧或终点。
    double endTime = std::numeric_limits<double>::quiet_NaN(); ///< 原始终点。写帧与终点近乎重合时仍须对照这个时刻。
};

/// @brief 所有方程给出稳定上界后，怎样对齐下一次输出或终点。独立于时间积分配方。
enum class StepAlignment { Clip, BisectTail };

/// @return 输入与编译结果共用的运行选项名称。
inline const char* toString(StepAlignment value) {
    switch(value) {
    case StepAlignment::Clip: return "clip";
    case StepAlignment::BisectTail: return "bisectTail";
    }
    return "invalid";
}

/// @brief OpenFOAM 风格运行与输出控制的中立配置。
struct RunControl {
    double startTime = 0.0;
    double endTime = 0.0;
    int endStep = 0;
    bool writeByStep = false;
    int writeIntervalSteps = 0;
    double writeIntervalTime = 0.0;
};

} // namespace SF::Time
