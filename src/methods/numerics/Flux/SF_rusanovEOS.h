#pragma once

/// @file SF_rusanovEOS.h
/// @brief FluidStateModel/EOS-aware Rusanov 守恒通量基线。

#include "SF_fluidStateModel.h"
#include "SF_field.h"
#include "methods/numerics/structured/SF_structured.h"

#include <vector>
#include "core/interfaces/SF_transportModel.h"

namespace SF::Numerics::RusanovEOS {

/// @brief 计算任意 FluidStateModel 的局部 Lax-Friedrichs 面通量。
std::vector<double> faceFlux(
    const Physics::FluidStateModel::Model& equations,
    const double* left,
    const double* right,
    const std::array<double, 3>& unitNormal);

/// @brief 将 FluidStateModel-aware Rusanov 面通量写入调用者提供的连续缓存。
/// @param[in] equations 为两侧守恒态提供压力、声速和物理通量的状态模型。
/// @param[in] left 面左侧的守恒分量，以状态模型的顺序排列。
/// @param[out] result 每单位面积的有向守恒通量，存入调用者的连续数组。
/// @param[in] right 面右侧的守恒分量，顺序与左侧相同。
/// @param[in] unitNormal 从左到右的物理单位法向。
/// @param resultCount 必须等于 FluidStateModel 的变量数；不进行数值降级。
void faceFlux(
    const Physics::FluidStateModel::Model& equations,
    const double* left,
    const double* right,
    const std::array<double, 3>& unitNormal,
    double* result,
    int resultCount);

/// @brief 一阶重构基线：所有压力和声速均来自 FluidStateModel closure。
void div(Field& field, FluxField& fluxField, Residual& residual,
         const Physics::FluidStateModel::Model& equations);

/// @brief 以声学传播率和显式分子扩散率估算步长。
/// @param[in] viscousCv 比热容 Cv [J/(kg K)]，零表示不计扩散。
/// @param[in] transport 借用当前输运模型，按黏性面内核相同的物性入口取有效黏度。
/// @param[in] diffusionRate Dimensionless diffusive CFL factor per active axis.
double deltaT(const Field& field,
              const Physics::FluidStateModel::Model& equations,
              double cfl, double viscousCv = 0.0,
              const FDM::ITransportModel* transport = nullptr, double diffusionRate = 2.0);

} // namespace SF::Numerics::RusanovEOS
