/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

/// @file SF_ghostCell.h
/// @brief IBM ghost-cell 守恒量刷新。

#include "SF_weightBuilder.h"
#include "SF_slipWall.h"

#include <cmath>
#include <stdexcept>
#include <string>

namespace SF {
namespace IBM {
namespace GhostIBM {

/// @brief 根据 ghost-cell 权重刷新 IBM ghost 单元守恒状态。
class GhostCellIBM {
public:
    /// @brief 按已绑定的 ConstrainedPolynomial、EulerILW 或 SlipReflection 重构当前 Ghost 守恒量。
    /// @param field 结构网格场；IBM_GHOST_CELL中的守恒量会被覆盖。
    /// @param weights WeightBuilder生成的ghost点插值权重。
    /// @param config 本次调用使用的 IBM 壁面重构配置。
    void apply(Field& field,
               const WeightBuilder& weights,
               const IBMRuntimeConfig& config,const Math::RigidPose& pose={}) const {
        using Method = FDM::GhostReconstruction::Method;
        const auto method = config.boundaryReconstruction.method;
        if (method == Method::ConstrainedPolynomial) {
            applyViscousWall(field,weights.viscousPlans(),pose);
            return;
        }
        if (method != Method::EulerILW && method != Method::SlipReflection)
            throw std::runtime_error("Ghost has no bound boundary reconstruction.");
        const auto& model=field.stateModel();
        const auto gamma=model ? model->perfectGasGamma() : std::nullopt;
        if (!gamma || !std::isfinite(*gamma) || *gamma<=1 || field.NVar()!=5)
            throw std::runtime_error("Euler Ghost requires a bound five-component PerfectGas state.");
        const int requestedTaylorOrder = config.requestedTaylorOrder();
        for (const auto& w : weights.weights()) {
            double qGhost[5];
            if (method == Method::EulerILW) {
                if (!SF::IBM::GhostILW::buildGhostStateForCell(
                        field, weights.ilwStorage(), w.ghostI, w.ghostJ, w.ghostK,
                        requestedTaylorOrder, *gamma, qGhost))
                    throw std::runtime_error("IBM Euler ILW evaluation failed at ("
                        + std::to_string(w.ghostI) + "," + std::to_string(w.ghostJ) + ","
                        + std::to_string(w.ghostK) + "), requested Taylor order="
                        + std::to_string(requestedTaylorOrder));
            } else {
                const double qFluid[5] = {
                    interpolate(field, w, RHO), interpolate(field, w, RU),
                    interpolate(field, w, RV), interpolate(field, w, RW),
                    interpolate(field, w, E)
                };
                const double normal[3] = {w.wallNormal.x, w.wallNormal.y, w.wallNormal.z};
                SF::IBM::GhostILW::firstOrderEulerWallGhostState(qFluid, normal, *gamma, qGhost);
            }

            field(w.ghostI, w.ghostJ, w.ghostK, RHO) = qGhost[0];
            field(w.ghostI, w.ghostJ, w.ghostK, RU) = qGhost[1];
            field(w.ghostI, w.ghostJ, w.ghostK, RV) = qGhost[2];
            field(w.ghostI, w.ghostJ, w.ghostK, RW) = qGhost[3];
            field(w.ghostI, w.ghostJ, w.ghostK, E) = qGhost[4];
        }
    }

private:
    static double interpolate(const Field& field, const GhostCellWeight& weight, int var) {
        double value = 0.0;
        for (const auto& donor : weight.donors) {
            value += donor.weight * field(donor.i, donor.j, donor.k, var);
        }
        return value;
    }
};

} // namespace GhostIBM
} // namespace IBM
} // namespace SF
