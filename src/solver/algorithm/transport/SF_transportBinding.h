/// @file SF_transportBinding.h
/// @brief 将输运场边界、初始化和校正操作绑定到运行计划。

#pragma once
#include "core/interfaces/SF_solverStepper.h"
#include "solver/run/SF_planExecutor.h"
#include "solver/system/SF_runtimeRequirements.h"
namespace SF::SolverAlgorithm {
/// @brief 通用标量BC后执行模型专属floor/wall关系。
void applyTransportBoundary(const Field&,FDM::ITransportModel&);
/// @brief 原位更新已声明的 RAS 二元组及闭合。dt [s] 须为正且两个标量数组均已绑定，缺失时拒绝。
void updateOnceStepTransport(const Field&,FDM::ITransportModel&,double dt);
/// @brief 用边界已就绪的守恒量和模型所需标量计算涡黏度 [Pa s]。供 RAS 初始化或代数模型刷新。
/// @details 调用端先完成已声明输运标量的初值及边界。这里不推进标量，也不请求时间步。
/// @param[in,out] state 借用的流体状态。经运行时准备速度邻区，保持流体主变量及时间不变。
/// @param[in,out] model 持有唯一的 mu_t 数组，只在全局自由度持有者上更新。
/// @param[in,out] runtime 已连接上述场的运行服务。发布 mu_t 的新版本并 COPY 共享点与所需轴向邻区。
/// @param[in] depth WHICH 按有效系数的实际读取点给出的轴向层数，不改变闭合梯度的半径。
void refreshTransportClosure(State::StateBundle& state,FDM::ITransportModel& model,FDM::IExecutionRuntime& runtime,int depth);
/// @brief 按运行计划绑定代数刷新或成对输运。绑定时核对服务的字段所有权，操作执行时就地改写原数组。
/// @details 调用者持有状态和服务直至计划执行完毕。仅成对输运读取物理时间步。
void bindTransportOperations(Run::OpRegistry&, const System::RuntimeRequirements&,int eddyHaloWidth,
                             State::StateBundle&, const FDM::SolverServices&);
}
