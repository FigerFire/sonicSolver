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

/// @brief 以当前单元状态计算旋转源，只装配当前 WHAT 行，不推进状态。
/// @param[in] work true 时只加总能量功率密度 ρU·a，false 时只加动量力密度 ρa。
inline void addRotatingFrame(const Field& field,Residual& residual,int i,int j,int k,
                             const Vector3& origin,const Vector3& omegaVector,
                             const Vector3& frameVelocity,bool work) {
    const auto velocity=MRF::cellVelocity(field,i,j,k);
    const auto acceleration=rotatingFrameAcceleration(MRF::cellPosition(field,i,j,k),velocity,
        origin,omegaVector,frameVelocity);
    const double rho=field.hasStateModel()?field.thermodynamicState(i,j,k).density:field(i,j,k,RHO);
    if(work) {
        const int energy=field.hasStateModel()?field.stateModel()->energyIndex():E;
        residual.source(i,j,k,energy)+=rho*dot(velocity,acceleration);
        return;
    }
    const int momentum=field.hasStateModel()?field.stateModel()->momentumIndex(0):RU;
    residual.source(i,j,k,momentum)+=rho*acceleration.x;
    residual.source(i,j,k,momentum+1)+=rho*acceleration.y;
    residual.source(i,j,k,momentum+2)+=rho*acceleration.z;
}

} // namespace Rotating
} // namespace Source
} // namespace SF
