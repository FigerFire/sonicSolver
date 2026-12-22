#pragma once

/// @file SF_solverStepper.h
/// @brief Stable timestep state, services, result, and stepper port.
///
/// @par 接口约定
/// 先绑定服务及计划，再为给定状态做准备。推进通过绑定的操作完成，每次调用的时间和步号以求解状态为准。

#include "SF_boundaryPipeline.h"
#include "SF_equationCoupling.h"
#include "SF_executionRuntime.h"
#include "SF_observer.h"
#include "SF_transportModel.h"
#include "SF_scalarEquationData.h"
#include "core/state/SF_stateBundle.h"

#include <limits>
#include <string>

namespace SF {
namespace System { struct CompiledSolvePlan; }
namespace FDM {

struct SolverState {
    State::StateBundle* bundle = nullptr;
    double maximumTimeStep = std::numeric_limits<double>::max();
};

struct SolverServices {
    std::vector<ScalarInstanceData> scalarInstances;
    IBoundaryPipeline* boundaryPipeline = nullptr;
    ImmersedCouplingPorts immersed;
    IExecutionRuntime* executionRuntime = nullptr;
    ITransportModel* transportModel = nullptr;
    IEquationSystemCoupling* equationSystem = nullptr;
    ILevelSetOperations* levelSet = nullptr;
    ISolverObserver* observer = nullptr;
};

struct StepResult {
    bool accepted = false;
    double dt = 0.0;
    double time = 0.0;
    int step = 0;
    bool outputDue = false;
    bool finished = false;
    std::string message;
};

class INavierStokesStepper {
public:
    virtual ~INavierStokesStepper() = default;
    /// @brief 在进入步进前接入边界、并行或观测等运行服务。
    virtual void bindServices(SolverServices services) = 0;
    /// @brief 接入后续推进所使用的已编译计划。
    virtual void bindSolvePlan(const System::CompiledSolvePlan& plan) = 0;
    /// @brief 将本次状态和数值资源接线，准备完成后才可推进。
    virtual void prepare(SolverState& state) = 0;
    /// @brief 推进宿主提供的求解状态并返回本步结果；调用方用返回值报告进度。
    virtual StepResult advance(SolverState& state) = 0;
};

} // namespace FDM
} // namespace SF
