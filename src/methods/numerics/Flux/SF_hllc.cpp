/// @file SF_hllc.cpp
/// @brief 在有向面的法向上解 HLLC 三波近似黎曼问题，保留接触波上的切向速度跳跃。

#include "SF_hllc.h"
#include "methods/numerics/state/SF_eulerState.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace SF::Flux::HLLCFlux {
namespace {

// 失败诊断保留原始两侧之一，便于区分重构态、法向波速和星区计算。
[[noreturn]] void invalidState(const char* side, const double q[5], const char* reason) {
    std::ostringstream message;
    message.precision(std::numeric_limits<double>::max_digits10);
    message << "HLLC " << side << " state: " << reason << ", Q=["
            << q[0] << ", " << q[1] << ", " << q[2] << ", " << q[3] << ", " << q[4] << "]";
    throw std::runtime_error(message.str());
}

struct State {
    Math::Euler::Primitive primitive;  // 物理坐标系中的 ρ、三个速度和 p
    double un;
    double sound;
};

State close(const double q[5], const double n[3], double gamma, const char* side) {
    if (!(q[0] > 0.) || !std::isfinite(q[0]))
        invalidState(side, q, "expected positive finite density");
    const auto w = Math::Euler::primitiveFromConservative(q, gamma);
    if (!(w[4] > 0.) || !std::isfinite(w[4]))
        invalidState(side, q, "expected positive finite ideal-gas pressure");
    const double un = w[1]*n[0] + w[2]*n[1] + w[3]*n[2];
    const double sound = std::sqrt(gamma*w[4]/w[0]);
    if (!std::isfinite(un) || !(sound > 0.) || !std::isfinite(sound))
        invalidState(side, q, "invalid normal velocity or sound speed");
    return {w, un, sound};
}

} // namespace

void flux(const double qL[5], const double qR[5], const double normal[3],
          double fluxOut[5], double gamma) {
    if (!qL || !qR || !normal || !fluxOut || !std::isfinite(gamma) || gamma <= 1.)
        throw std::invalid_argument("HLLC requires two Euler states, a normal, a flux buffer and gamma > 1.");
    const double norm2 = normal[0]*normal[0] + normal[1]*normal[1] + normal[2]*normal[2];
    if (!std::isfinite(norm2) || std::abs(norm2-1.) > 64.*std::numeric_limits<double>::epsilon())
        throw std::invalid_argument("HLLC requires a unit normal from the left state to the right state.");

    const auto left = close(qL, normal, gamma, "left");
    const auto right = close(qR, normal, gamma, "right");
    const double sl = std::min(left.un-left.sound, right.un-right.sound);
    const double sr = std::max(left.un+left.sound, right.un+right.sound);
    if (!std::isfinite(sl) || !std::isfinite(sr) || !(sl < sr))
        throw std::runtime_error("HLLC cannot resolve ordered finite outer waves.");

    double result[5];
    if (sl >= 0. || sr <= 0.) {
        const auto& state = sl >= 0. ? left : right;
        const double* q = sl >= 0. ? qL : qR;
        const double p = state.primitive[4];
        result[0] = q[0]*state.un;
        for (int d=0; d<3; ++d)
            result[d+1] = q[d+1]*state.un + p*normal[d];
        result[4] = (q[4]+p)*state.un;
    } else {
        // 两个正的相对质量通量幅值。把接触速度写成加权和，避免抵消相同的压力。
        const double a = qL[0]*(left.un-sl);
        const double b = qR[0]*(sr-right.un);
        if (!(a > 0.) || !(b > 0.) || !std::isfinite(a+b))
            throw std::runtime_error("HLLC cannot resolve positive relative mass fluxes.");
        const double sm = (a*left.un+b*right.un+(left.primitive[4]-right.primitive[4]))/(a+b);
        if (!(sl < sm && sm < sr))
            throw std::runtime_error("HLLC contact speed must lie strictly between the two outer waves.");

        const bool fromLeft = sm >= 0.;
        const auto& state = fromLeft ? left : right;
        const auto& w = state.primitive;
        const double energy = fromLeft ? qL[4] : qR[4];
        const double sk = fromLeft ? sl : sr;
        const double relativeMass = fromLeft ? -a : b;
        const double jump = sm - state.un;
        const double rhoStar = relativeMass/(sk-sm);
        if (!(rhoStar > 0.) || !std::isfinite(rhoStar))
            throw std::runtime_error("HLLC cannot represent the positive star density.");

        // 双稀疏时跳跃关系给出的法向应力可以为负。它不用于热力学闭合。
        const double pStar = w[4] + relativeMass*jump;
        const double specificStarEnergy = energy/w[0] + jump*(sm + w[4]/relativeMass);
        result[0] = rhoStar*sm;
        for (int d=0; d<3; ++d)
            result[d+1] = result[0]*(w[d+1]+jump*normal[d]) + pStar*normal[d];
        result[4] = result[0]*specificStarEnergy + pStar*sm;
    }
    for (double value : result)
        if (!std::isfinite(value))
            throw std::runtime_error("HLLC produced a non-finite face flux.");
    std::copy_n(result, 5, fluxOut);
}

} // namespace SF::Flux::HLLCFlux
