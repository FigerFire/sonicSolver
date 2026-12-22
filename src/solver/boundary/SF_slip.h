/// @file
/// @brief 绑定 Cartesian 平直滑移半控制体，并为当前阶段准备几何壁外的反射状态。

#pragma once

#include "core/config/SF_configTypes.h"
#include "core/field/SF_field.h"

namespace SF::Boundary::Slip {

/// @brief Bind half-volume rows for explicit Cartesian Linear slipWall patches.
void bind(Field& field,const FDM::BoundaryConfig& config);

/// @brief Read the current integrated wall state and its reflected stencil donors.
/// @param[in,out] field 在外部 halo 写反射值，保留 RK 积分壁节点。法向动量作奇延拓，密度、切向动量及能量作偶延拓。
/// @param[in] config 选择 Linear 滑移处理的外部 patch。
void prepare(Field& field,const FDM::BoundaryConfig& config);

} // namespace SF::Boundary::Slip
