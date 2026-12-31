#pragma once

/// @file SF_lowOrder.h
/// @brief 使用相邻守恒状态及已绑定的可选流体支撑计算近壁面通量。

#include "SF_face.h"
#include "SF_config.h"

namespace SF::Physics::FluidStateModel { class Model; }

namespace SF::Flux::LowOrderFlux {

/// @brief 根据已选 near-wall 数值方法和可用支撑写入一个有向面。
/// @param[in,out] fluxField 接收该方向该面经过度量投影的守恒通量。
/// @param[in] field 提供几何及当前已准备的节点守恒态。
/// @param[in] i,j,k 面的 lower 端点。
/// @param[in] direction 从 lower 指向相邻 upper 的计算方向。
/// @param[in] method 实际绑定的两态通量方法。
/// @param[in] gamma 理想气体通量核使用的比热比。
/// @param[in] thermodynamics Rusanov 核使用的活动状态模型。
/// @param[in] upstream,downstream 分别允许读取额外偏移 −1、+2 的流体供体；两者均关闭时直接使用相邻两态。
void storeFaceFlux(FluxField& fluxField, Field& field, int i, int j, int k,
                   Math::Dir direction, FDM::FluxSplitter method, double gamma,
                   const Physics::FluidStateModel::Model& thermodynamics,
                   bool upstream, bool downstream);

} // namespace SF::Flux::LowOrderFlux
