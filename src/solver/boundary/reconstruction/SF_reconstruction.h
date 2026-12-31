#pragma once

/// @file SF_reconstruction.h
/// @brief 物理边界定律与具体重构方法之间的统一调度接口。

#include "SF_field.h"
#include "core/config/types/SF_boundaryReconstruction.h"
#include "law/SF_law.h"

namespace SF::Boundary::Reconstruction {

/// @brief 对标量变量应用边界定律。
void applyScalar(Field& field, int i, int j, int k,
                 int axis, int variable, double prescribedValue,
                 Law::Kind law, FDM::ExteriorReconstruction selection);

/// @brief 对 Vector3 变量应用边界定律。
void applyVector(Field& field, int i, int j, int k,
                 int axis, int variable, const Vector3& prescribedValue,
                 Law::Kind law, FDM::ExteriorReconstruction selection);

} // namespace SF::Boundary::Reconstruction
