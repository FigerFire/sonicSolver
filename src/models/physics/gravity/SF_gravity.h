/// @file SF_gravity.h
/// @brief 重力源项物理模型实现。
///
/// @par 接口约定
/// 加速度需和相应密度组合成体力，功项还使用速度。调用方将贡献加到对应动量、能量方程或残差。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

#include "SF_field.h"
#include "core/residual/SF_residual.h"

namespace SF {
namespace Source {
namespace Gravity {

/// @param[in] work true 只向总能量加入 ρU·g，false 只向动量加入 ρg。
inline void addTranslation(Field& field, Residual& residual,
                           int i, int j, int k, const Vector3& value, bool work) {
    const auto state = field.hasStateModel()
        ? field.thermodynamicState(i,j,k)
        : Physics::FluidStateModel::ThermodynamicState{};
    double rho = field.hasStateModel() ? state.density : field(i, j, k, RHO);
    const int momentum = field.hasStateModel()
        ? field.stateModel()->momentumIndex(0) : RU;
    if (work) {
        const int energy=field.hasStateModel()?field.stateModel()->energyIndex():E;
        const double u=field(i,j,k,momentum)/rho;
        const double v=field(i,j,k,momentum+1)/rho;
        const double w=field(i,j,k,momentum+2)/rho;
        residual.source(i,j,k,energy)+=rho*(u*value.x+v*value.y+w*value.z);
        return;
    }
    residual.source(i, j, k, momentum) += rho * value.x;
    residual.source(i, j, k, momentum+1) += rho * value.y;
    residual.source(i, j, k, momentum+2) += rho * value.z;

}

} // namespace Gravity
} // namespace Source
} // namespace SF
