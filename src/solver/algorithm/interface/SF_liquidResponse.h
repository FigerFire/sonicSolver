#pragma once
/// @file SF_liquidResponse.h
/// @brief 纯载液中的单向球速响应。按附加惯性重标定阻力和浸没重力，并使用液体特征线两端的速度差。
#include "core/config/types/SF_particles.h"
#include "core/config/types/SF_immiscible.h"
#include <cmath>
#include <stdexcept>

namespace SF::SolverAlgorithm {

/// @brief 固定物性的球和未扰动液体所决定的两个常数。持有者是所选维数的点相工作区。
struct LiquidResponse {
    double tau,reduced; ///< Stokes 时间 [s] 与净重力因子 (rhoP-rhoL)/(rhoP+Cv rhoL)。
    /// @param[in] input 已选择 advectedSample 的单向小球，fluid 是载液，h 是支撑的最小边长 [m]。
    LiquidResponse(const FDM::ParticleInput& input,const FDM::ImmiscibleInput::Material& fluid,double h) {
        if(!input.sphere || input.representativeCount || !input.addedMassCoefficient ||
           input.response!=FDM::ParticleInput::Response::OldSample)
            throw std::invalid_argument("Undisturbed liquid acceleration requires a one-way sphere, added mass and oldSample");
        const auto& sphere=*input.sphere;
        const double effective=sphere.density+*input.addedMassCoefficient*fluid.rho;
        tau=effective*sphere.diameter*sphere.diameter/(18.*fluid.mu);
        reduced=(sphere.density-fluid.rho)/effective;
        if(!(tau>0. && std::isfinite(tau) && std::isfinite(reduced)) || sphere.diameter>h)
            throw std::invalid_argument("Liquid inertia needs a finite positive response time and an unresolved diameter <= h");
    }

    /// @return 球速新分量 [m/s]。v,u 取球与载液的旧值，next 取液体特征线端点的投影速度。
    /// @param[in] relax 1-dt/tauEff，其中 tauEff 已按旧滑差的阻力系数修正。g 为对应重力分量 [m/s²]。
    /// @details 不用极小 dt 除速度差。等密度且无滑差时精确得到液体终速。
    double advance(double v,double u,double next,double relax,double dt,double g) const {
        return next+relax*(v-u)+reduced*(dt*g-(next-u));
    }
};

} // namespace SF::SolverAlgorithm
