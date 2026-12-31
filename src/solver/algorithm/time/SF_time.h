#pragma once

/// @file SF_time.h
/// @brief 所有方程系统共享的 runTime/timeStep/endTime 驱动器。
///
/// @par 接口约定
/// 物理步控制使用 run control 和传入的推进回调。调用方须将返回的步长、时间和终止判据对应到同一次推进。

#include "core/config/SF_runControl.h"

#include <functional>
#include <limits>
#include <string>

namespace SF::Time {

/// @brief 用物理终点的舍入尺度判定是否已到达目标，两个参数均为有限的绝对时刻 [s]。
bool reachedEndpoint(double target,double accepted);

/// @brief 从已接受时刻 [s] 求尚未到达的首个正整数倍 k×period [s]。不逐次累加，也不写时钟。
/// @throws std::runtime_error 周期非正、相邻事件在当前时间尺度上不可区分或下一时刻溢出。
double nextPeriodicEndpoint(double time,double period);

/// @brief 在所有参与者和分区已取共同上界后确定实际区间，不修改状态、时钟或下一步上界。
/// @param[in] time 当前已接受物理时刻 [s]。
/// @param[in] event 由驱动器指定的下一次按时刻输出或终点，绝对时刻 [s] 与到达判据均由它确定。
/// @param[in] proposal 已包括稳定性与 maxDeltaT 的共同上界 [s]，可已受事件时刻限制。
/// @param[in] alignment 只在满步仍到不了事件、剩余不足半个稳定步时选择是否均分。
/// @param[in] endpoint 所有方程声明的最早物理端点 [s]，无此事件时为正无穷。与输出重合时按物理精度判断。
/// @return 不超过各上界且能推进物理时钟的步长 [s]，非法上界或时钟不前进时报错。
double stepToEvent(double time,StepEvent event,double proposal,StepAlignment alignment,
                   double endpoint=std::numeric_limits<double>::infinity());

/// @brief 方程专用 stepper 返回给统一时间驱动器的推进结果。
struct AdvanceResult {
    double dt = 0.0;
    double time = 0.0;
    std::string detail;
};

/// @brief IO、日志和 MPI 终止归约回调。
struct DriverCallbacks {
    std::function<AdvanceResult(StepEvent, int)> advance; ///< 事件与将要执行的物理步号。返回实际接受的步长和时刻。
    std::function<void(int)> saveStep;
    std::function<void(double)> saveTime;
    std::function<void(int, const AdvanceResult&)> report;
    std::function<bool(bool)> globallyFinished;
};

/// @brief 统一处理时间上限、输出对齐、endStep 和跨 rank 终止。
class Driver {
public:
    explicit Driver(RunControl control);
    void run(const DriverCallbacks& callbacks) const;

private:
    RunControl control_;
};

} // namespace SF::Time
