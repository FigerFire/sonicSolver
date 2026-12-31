/// @file
/// @brief 由相邻守恒态及所选流体侧斜率计算有向面通量并写入面数组。

#include "SF_lowOrder.h"

#include "SF_hllc.h"
#include "SF_lxF.h"
#include "SF_roe.h"
#include "SF_rusanovEOS.h"
#include "SF_sw.h"

#include <stdexcept>

namespace SF::Flux::LowOrderFlux {

void storeFaceFlux(FluxField& fluxField, Field& field, int i, int j, int k,
                   Math::Dir direction, FDM::FluxSplitter method, double gamma,
                   const Physics::FluidStateModel::Model& thermodynamics,
                   bool upstream, bool downstream) {
    int di = 0, dj = 0, dk = 0;
    Math::dirOffset(direction, di, dj, dk);
    const FaceGeometry geometry = makeFaceGeometry(field, i, j, k, direction);
    double left[5], right[5], faceFlux[5];
    loadConservative(field, i, j, k, left);
    loadConservative(field, i + di, j + dj, k + dk, right);
    if (upstream || downstream) {
        double before[5], after[5];
        if (upstream) loadConservative(field, i - di, j - dj, k - dk, before);
        if (downstream) loadConservative(field, i + 2*di, j + 2*dj, k + 2*dk, after);
        const auto minmod = [](double a, double b) {
            if (a > 0 && b > 0) return std::min(a,b);
            if (a < 0 && b < 0) return std::max(a,b);
            return 0.0;
        };
        // At the fluid edge both endpoints borrow the same fluid-side slope.
        for (int v=0; v<5; ++v) {
            const double jump = right[v]-left[v];
            const double back = upstream ? left[v]-before[v] : after[v]-right[v];
            const double ahead = downstream ? after[v]-right[v] : back;
            left[v] += 0.5*minmod(back,jump);
            right[v] -= 0.5*minmod(jump,ahead);
        }
    }
    switch (method) {
    case FDM::FluxSplitter::LaxFriedrichs:
        LaxFriedrichsFlux::flux(left, right, geometry.normal, faceFlux, gamma);
        break;
    case FDM::FluxSplitter::Roe:
        RoeFlux::flux(left, right, geometry.normal, faceFlux, gamma);
        break;
    case FDM::FluxSplitter::HLLC:
        HLLCFlux::flux(left, right, geometry.normal, faceFlux, gamma);
        break;
    case FDM::FluxSplitter::StegerWarming:
        StegerWarmingFlux::flux(left, right, geometry.normal, faceFlux, gamma);
        break;
    case FDM::FluxSplitter::Rusanov:
        Numerics::RusanovEOS::faceFlux(thermodynamics, left, right,
            {geometry.normal[0], geometry.normal[1], geometry.normal[2]}, faceFlux, 5);
        break;
    default:
        throw std::runtime_error("Missing first-order IBM flux implementation.");
    }
    storePhysicalFlux(fluxField, field, i, j, k, direction, geometry, faceFlux);
}

} // namespace SF::Flux::LowOrderFlux
