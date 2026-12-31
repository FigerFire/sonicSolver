/// @file
/// @brief 将已编译的单流体调用、区间和状态端口绑定到运行操作表。

#pragma once
#include "core/interfaces/SF_solverStepper.h"
#include "solver/run/SF_planExecutor.h"
#include "solver/system/SF_stateRealizer.h"
#include "solver/system/SF_runtimeRequirements.h"
namespace SF::SolverAlgorithm {
/// @brief 将已冻结的编译产物与物理状态视图绑定至操作表。操作持有工作区，调用者保活系统、状态与下一事件。事件在每次推进前更新。
void bindSingleFluidOperations(Run::OpRegistry&,const System::Program&,
    State::StateBundle&,const FDM::SolverServices&,System::StateRealization&,const Time::StepEvent& nextEvent);
}
