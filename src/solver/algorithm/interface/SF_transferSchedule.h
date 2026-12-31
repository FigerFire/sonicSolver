#pragma once
/// @file SF_transferSchedule.h
/// @brief 解析本物理区间末端的气量交接事件。二维、三维和体积计划使用同一到达时刻。
#include "core/config/types/SF_particles.h"
#include "solver/algorithm/time/SF_time.h"
#include <stdexcept>

namespace SF::SolverAlgorithm {
/// @brief 只读取配置与已确定时钟，不推进时间。定期筛选在交回之后执行，一次性捕获不得与交回重合。
struct TransferSchedule {
    bool capture,release,repeated;
    TransferSchedule(const FDM::ParticleInput::GasTransfer& law,double begin,double end,std::int64_t step) {
        const auto due=[&](const std::optional<double>& time) {
            if(!time)return false;
            // 单次事件与周期、终止条件必须共用同一到达判据。否则累计时钟比目标少
            // 一个末位就会推迟整个物理步，甚至在最后一帧遗漏交回。
            return (begin==0. || !Time::reachedEndpoint(*time,begin)) && Time::reachedEndpoint(*time,end);
        };
        repeated=(law.captureIntervalSteps && step%*law.captureIntervalSteps==0) ||
            (law.capturePeriod && Time::reachedEndpoint(Time::nextPeriodicEndpoint(begin,*law.capturePeriod),end));
        capture=due(law.captureTime) || repeated;
        release=due(law.releaseTime);
    }
    void check(bool selective) const {
        if(capture && !repeated && (release || selective))
            throw std::runtime_error("One-time gas capture and release need distinct physical endpoints; both fall in this interval");
    }
};
} // namespace SF::SolverAlgorithm
