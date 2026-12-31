#pragma once

/// @file SF_residualAssembly.h
/// @brief 已装配结构方向通量的空间残差和显式状态更新。
///
/// @par 接口约定
/// 先把通量写入对应方向的面槽，再用相邻槽的有向差形成残差。评估残差本身不等于完成一个物理时间步。

#include "methods/numerics/structured/SF_iteration.h"
#include "methods/numerics/SF_utility.h"
#include "core/residual/SF_residual.h"

namespace SF::Math {

/// @brief 返回已乘逆体积度量的有向通量差减源项。积分滑移壁的半体积使面差系数加倍，约束法向动量的强残差为零。
inline double localSpatialResidual(const Field& field, const Residual& residual,
                                   int i, int j, int k, int variable) {
    double transformedFluxDivergence = residual.boundaryFlux(i,j,k,variable);
    if (isDirectionActive(XI)) {
        transformedFluxDivergence +=
            residual.x(i, j, k, variable)
            - residual.x(i - 1, j, k, variable);
    }
    if (isDirectionActive(ETA)) {
        transformedFluxDivergence +=
            residual.y(i, j, k, variable)
            - residual.y(i, j - 1, k, variable);
    }
    if (isDirectionActive(ZETA)) {
        transformedFluxDivergence +=
            residual.z(i, j, k, variable)
            - residual.z(i, j, k - 1, variable);
    }
    const int wall=field.slipWallNormal(i,j,k);
    if (wall && variable==RU+std::abs(wall)-1)
        return 0.; // Wall reaction balances the normal momentum equation.
    const double jacobian=field.Jac(i,j,k);
    return (wall?2.*jacobian:jacobian)*transformedFluxDivergence
         - residual.source(i,j,k,variable);
}

/// @brief 在本次装配的活动流体点读取强残差。已发布时共享点取 SUM 结果，普通点取冻结值。
/// @details 未进入冻结流程的独立空间算子直接计算面差。汇总尚未结束或已消费时禁止读取。
inline double spatialResidual(const Field& field, const Residual& residual,
                              int i, int j, int k, int variable) {
    if (!residual.spatialReady())
        return localSpatialResidual(field, residual, i, j, k, variable);
    return residual.hasGlobal(i, j, k)
        ? residual.global(i, j, k, variable)
        : residual.local(i, j, k, variable);
}

/// @brief 在 MPI 无关的数值层冻结本地强残差，供 Runtime 后续积分装配。
inline void stageLocalSpatialResidual(const Field& field, Residual& residual) {
    residual.beginSpatialAssembly();
    forFluidInterior(field, [&](int i, int j, int k) {
        for (int v = 0; v < field.NVar(); ++v) {
            residual.stageLocal(
                i, j, k, v,
                localSpatialResidual(field, residual, i, j, k, v));
        }
    });
}

/// @brief 对活动流体点执行 Q ← Q − dt·R。R 优先取已组装的共享自由度残差，此操作不推进物理时钟。
inline void applyDivergence(Field& field, Residual& residual, double dt) {
    forFluidInterior(field, [&](int i, int j, int k) {
        for (int v = 0; v < field.NVar(); ++v) {
            field(i, j, k, v) -= dt * spatialResidual(field, residual, i, j, k, v);
        }
        if (field.NVar() == 5) {
            Numerics::requirePhysicalState(
                "post-update conservative state", field, i, j, k);
        }
    });
    residual.finishSpatialRead();
}

} // namespace SF::Math
