/// @file SF_rotation.h
/// @brief MRF 平动/旋转参考系源项模型实现。
///
/// @par 接口约定
/// 加速度需和相应密度组合成体力，功项还使用速度。调用方将贡献加到对应动量、能量方程或残差。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

#include "SF_sourceAssembly.h"

namespace SF {
namespace Source {
namespace Rotating {

inline Vector3 centrifugalAcceleration(const Vector3& radius,
                                       const Vector3& omegaVector) {
    return -1.0 * cross(omegaVector, cross(omegaVector, radius));
}

inline Vector3 coriolisAcceleration(const Vector3& velocityRelative,
                                    const Vector3& omegaVector) {
    return -2.0 * cross(omegaVector, velocityRelative);
}

inline Vector3 rotatingFrameAcceleration(const Vector3& position,
                                         const Vector3& velocity,
                                         const Vector3& origin,
                                         const Vector3& omegaVector,
                                         const Vector3& frameVelocity) {
    const Vector3 radius=position-origin;
    const Vector3 velocityRelative=velocity-frameVelocity;
    return coriolisAcceleration(velocityRelative,omegaVector)
         + centrifugalAcceleration(radius,omegaVector);
}

inline void addRotatingFrame(Field& field, Residual& residual,
                             int i, int j, int k,
                             const Vector3& origin,
                             const Vector3& omegaVector,
                             const Vector3& frameVelocity = Vector3()) {
    const auto position=MRF::cellPosition(field,i,j,k);
    const auto acceleration=rotatingFrameAcceleration(position,MRF::cellVelocity(field,i,j,k),
        origin,omegaVector,frameVelocity);
    MRF::addBodyForceSource(field, residual, i, j, k, acceleration,
                            MRF::cellVelocity(field, i, j, k));
}

} // namespace Rotating
} // namespace Source
} // namespace SF
