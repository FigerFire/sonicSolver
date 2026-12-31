/// @file
/// @brief 把各时间参与者的快照、RHS、推进和发布回调绑定到已有阶段计划。

#pragma once
#include "solver/run/SF_planExecutor.h"
#include "solver/system/SF_stateRealizer.h"
#include "solver/system/SF_numericalSystem.h"
#include "core/state/SF_stateBundle.h"
namespace SF::Time {
/// @brief Stable numerical callbacks; the compiled plan owns phase ordering.
struct TemporalCallbacks {
    std::string identity;
    std::function<void()> snapshot, validatePublish, publish, publishCoefficients;
    std::function<double()> stepSize;
    std::function<void(const Run::ExecutionContext&)> prepare, coefficients, rhs, advance;
};
/// @brief 注册时间参与者的操作。调用本函数仅完成绑定，RHS 及推进在计划执行时发生。
/// 回调集按编译后的参与者顺序交入。绑定保存共享阶段状态并借用 StateBundle、视图、数值系统及下一事件，后者须在执行期间有效。
void bindStageGroup(Run::OpRegistry&,const System::CompiledSolvePlan&,
    const System::CompiledNumericalSystem&,State::StateBundle&,
    System::StateRealization&,const StepEvent& event,std::vector<TemporalCallbacks>);
}
