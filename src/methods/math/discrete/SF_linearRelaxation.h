#pragma once
/// @file SF_linearRelaxation.h
/// @brief 线性松弛的显式一步和冻结解析时间矩。只用调用者给定的区间，不持有物理状态。

#include <array>
#include <cmath>
#include <stdexcept>

namespace SF::Math {

/// @brief 显式一步 x + dt*(source - x/tau)。相等速率保持平衡，接近完全耗尽时保留余量。
/// @param[in] x,source,loss 步首量、生成速率和同一步首的 x/tau。两项速率与 x 使用相同单位制。
/// @param[in] dt,tau 实际区间与弛豫时间，调用者统一检查 0 < dt <= tau 以及结果的可表示性。
inline double linearLossEuler(double x,double source,double loss,double dt,double tau) {
    if(source==loss || dt<=.5*tau)return std::fma(dt,source-loss,x);
    return std::fma(dt,source,(tau-dt)*loss);
}

/// @brief s 在 [0,r] 上按时间均匀取值。四项分别求值，避免用近 1 的已舍入结果恢复小量。
struct LinearRelaxation {
    double decayLoss;  ///< 1-exp(-r)，步末已松弛的份额。
    double mean;       ///< exp(-s) 的区间平均值。
    double complement; ///< 1-mean，区间平均已松弛的份额。
    double variance;   ///< exp(-s) 的区间方差。
};

/// @brief 对常正松弛时间的指数响应求端点与均匀时间矩。
/// @param[in] ratio 有限正数 r=Δt/τ。调用者负责确定时间区间。
/// @return 四个无量纲系数，按值交给调用者。单独保留互补量，即使其对偶已舍入到 1。
/// @throws std::invalid_argument 比值非正或非有限。
/// @throws std::range_error 正系数下溢到零、非有限或超出数学范围。
inline LinearRelaxation linearRelaxation(double ratio) {
    if(!(ratio>0. && std::isfinite(ratio)))
        throw std::invalid_argument("Linear relaxation requires a finite positive interval / response time");

    const double loss=-std::expm1(-ratio);
    const double mean=loss/ratio;
    double complement,variance;
    if(ratio<=1.) {
        // 1-mean 从 r/2 起，方差从 r²/12 起。先提出首项的幂次，避免减去相近的时间矩。
        static constexpr auto reciprocal=[] {
            std::array<double,21> a{};
            double factorial=1.;
            for(int k=0;k<=20;++k) {
                if(k)factorial*=k;
                a[k]=1./factorial;
            }
            return a;
        }();
        double c=0.;
        for(int k=18;k>=1;--k)c=std::fma(-ratio,c,reciprocal[k+1]);
        complement=ratio*c;

        // Var = exp(-r) Σ_{k>=1} 2k r^(2k)/(2k+2)!。首个可能为次正规数的主项留到最后相乘。
        const double square=ratio*ratio;
        double q=0.;
        for(int k=9;k>=1;--k)q=std::fma(square,q,(2*k)*reciprocal[2*k+2]);
        variance=ratio*(ratio*((1.-loss)*q));
    } else {
        // E[exp(-2s)] = mean*(1-loss/2)。无需形成 2r、r² 或 exp(r)。
        complement=1.-mean;
        variance=mean*(complement-.5*loss);
    }
    if(!(loss>0. && loss<=1. && mean>0. && mean<=1. && complement>0. && complement<=1.
         && variance>0. && variance<=.25))
        throw std::range_error("Linear relaxation requires representable positive decay loss, mean, complement and variance");
    return {loss,mean,complement,variance};
}

} // namespace SF::Math
