/// @file SF_time.cpp
/// @brief runTime/timeStep/maxDeltaT 的统一时间循环驱动。

#include "solver/algorithm/time/SF_time.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace SF::Time {

namespace {

/// @brief 仅吸收时间累加产生的机器精度尾差，不改变用户给定的物理时间步。
double endTimeRoundoffTolerance(double time, double endTime) {
    return 64.0 * std::numeric_limits<double>::epsilon()
        * std::max({std::abs(time), std::abs(endTime), 1.0});
}

double outputTolerance(double start,double accepted) {
    return 1.0e-11*std::max({std::abs(start),std::abs(accepted),1.0});
}

bool reachedOutput(double outputTime,double start,double accepted) {
    return accepted>=outputTime-outputTolerance(start,accepted);
}

} // namespace

bool reachedEndpoint(double target,double accepted) {
    return target-accepted<=endTimeRoundoffTolerance(accepted,target);
}

double nextPeriodicEndpoint(double time,double period) {
    if(!std::isfinite(time) || !std::isfinite(period) ||
       !(period>2.*endTimeRoundoffTolerance(time,period)))
        throw std::runtime_error("Endpoint period [s] must be positive and distinguishable at the current time");
    // 最近的正整数倍可能略早也可能略晚。把已经到达的一个去掉，避免 t/P 向下舍入重复触发。
    const double k=std::max(1.,std::round(time/period));
    const double nearest=k*period;
    const double next=reachedEndpoint(nearest,time)?(k+1.)*period:nearest;
    if(!std::isfinite(next) || reachedEndpoint(next,time))
        throw std::runtime_error("Cannot resolve the next periodic physical endpoint");
    return next;
}

double stepToEvent(double time,StepEvent event,double proposal,StepAlignment alignment,double endpoint) {
    const double target=std::min(event.time,endpoint);
    const double limit=target-time;
    if(!std::isfinite(time) || !std::isfinite(event.time) || !(endpoint>time)
       || !std::isfinite(limit) || limit<=0.
       || !std::isfinite(event.endTime) || event.endTime<event.time
       || !std::isfinite(proposal) || proposal<=0.)
        throw std::runtime_error("Time step requires finite time and finite positive event and stability bounds.");
    double dt=std::min(limit,proposal);
    if(alignment==StepAlignment::BisectTail) {
        // 满步若已满足驱动器本次的写帧或终点判据，不因舍入多推进一步。
        // 不能用较宽的写帧容差决定终止，也不能以终点精度强求每次写帧。
        const bool atEnd=reachedEndpoint(event.endTime,target);
        const bool atEndpoint=std::isfinite(endpoint) && reachedEndpoint(endpoint,target);
        const bool arrived=atEnd || atEndpoint
            ? (!atEnd || reachedEndpoint(event.endTime,time+dt)) && (!atEndpoint || reachedEndpoint(endpoint,time+dt))
            : reachedOutput(event.time,time,time+dt);
        // 当前稳定上界不变时，把不足半个稳定步的尾段并入前一步再平分。
        // 两个本来就足够长的步不做重排，以免在 D ≈ 2 dt 时引入舍入级扰动。
        if(!arrived && limit-dt<.5*dt)dt=.5*limit;
    } else if(alignment!=StepAlignment::Clip) {
        throw std::runtime_error("Invalid compiled stepAlignment.");
    }
    if(!(time+dt>time) || !std::isfinite(time+dt))
        throw std::runtime_error("Physical step does not advance to a finite representable time.");
    return dt;
}

Driver::Driver(RunControl control) : control_(control) {
    if (!std::isfinite(control_.startTime)
        || !std::isfinite(control_.endTime)
        || control_.endTime < control_.startTime
        || control_.endStep < 0) {
        throw std::runtime_error("Time::Driver received invalid runTime bounds.");
    }
    if (control_.writeByStep) {
        if (control_.writeIntervalSteps <= 0) {
            throw std::runtime_error(
                "timeStep output requires positive writeIntervalSteps.");
        }
    } else if (!std::isfinite(control_.writeIntervalTime)
               || control_.writeIntervalTime <= 0.0) {
        throw std::runtime_error(
            "runTime output requires positive writeIntervalTime.");
    }
}

void Driver::run(const DriverCallbacks& callbacks) const {
    if (!callbacks.advance) {
        throw std::runtime_error("Time::Driver requires an advance callback.");
    }
    double time = control_.startTime;
    int step = 0;
    int nextOutputStep = control_.writeIntervalSteps;
    double nextOutputTime = control_.startTime
                          + control_.writeIntervalTime;
    const auto globallyFinished = [&](bool local) {
        return callbacks.globallyFinished
            ? callbacks.globallyFinished(local) : local;
    };
    while (true) {
        const bool reachedEndTime = reachedEndpoint(control_.endTime,time);
        const bool localFinished = reachedEndTime
            || (control_.endStep > 0 && step >= control_.endStep);
        if (globallyFinished(localFinished)) break;

        ++step;
        // 周期累加可能使最后一次输出略早于终点。保留真正的终点判据，
        // 仍以两者中较早的时刻作硬上界。
        const double target=control_.writeByStep ? control_.endTime : std::min(nextOutputTime,control_.endTime);
        const StepEvent event{target,control_.endTime};
        const double limit=event.time-time;
        if (!std::isfinite(limit) || limit <= 0.0) {
            throw std::runtime_error(
                "Time::Driver produced a non-positive time-step limit.");
        }
        const double start=time;
        const AdvanceResult result = callbacks.advance(event, step);
        const double tolerance=outputTolerance(start,result.time);
        if (!std::isfinite(result.dt) || result.dt <= 0.0
            || result.dt > limit + tolerance
            || !std::isfinite(result.time) || result.time<=time
            || std::abs(result.time - (time + result.dt)) > tolerance) {
            throw std::runtime_error(
                "Time::Driver stepper returned inconsistent dt/time.");
        }
        time = result.time;
        if (callbacks.report) callbacks.report(step, result);
        if (control_.writeByStep && step == nextOutputStep) {
            if (callbacks.saveStep) callbacks.saveStep(step);
            nextOutputStep += control_.writeIntervalSteps;
        } else if (!control_.writeByStep
                   && reachedOutput(nextOutputTime,start,time)) {
            if (callbacks.saveTime) callbacks.saveTime(nextOutputTime);
            nextOutputTime += control_.writeIntervalTime;
        }
    }
}

} // namespace SF::Time
