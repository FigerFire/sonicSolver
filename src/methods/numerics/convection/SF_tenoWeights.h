/// @file SF_tenoWeights.h
/// @brief TENO 子模板的六次幂光滑度权重。通过公共因子消去大比值，保留归一化后的判据。
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace SF::Numerics::TENO {

/// @brief 返回所有缩放后权重之和。调用者以 weight[k] / sum 与自己的截断值比较。
/// @param[in] beta 非负的子模板光滑度，tau 为同量纲的全模板指标，eps 为所选格式的正偏置。
/// @param[out] weight 面局部数组，写入 ((1+tau/(beta[k]+eps))/(1+tau/minimum))^6。
template<std::size_t N>
inline double scaledSixthPowers(const double (&beta)[N],double tau,double eps,
                                double (&weight)[N]) {
    static_assert(N>0);
    if (!(eps>0.) || !std::isfinite(eps) || !(tau>=0.) || !std::isfinite(tau))
        throw std::domain_error("TENO requires a positive offset and a finite nonnegative full-stencil indicator.");
    double smallest=beta[0];
    for (double b:beta) {
        if (!(b>=0.) || !std::isfinite(b))
            throw std::domain_error("TENO requires finite nonnegative substencil indicators.");
        smallest=std::min(smallest,b);
    }
    const double minimum=smallest+eps;
    // 再除以共同尺度，连 (minimum + tau) 也不需要在原量级上相加。
    const double scale=std::max(minimum,tau);
    const double m=minimum/scale,t=tau/scale;
    double sum=0.;
    for (std::size_t k=0;k<N;++k) {
        const double ratio=(m+t*(minimum/(beta[k]+eps)))/(m+t);
        const double cube=ratio*ratio*ratio;
        weight[k]=cube*cube;
        sum+=weight[k];
    }
    return sum;  // 取最小 beta 的那一项严格为 1。
}
} // namespace SF::Numerics::TENO
