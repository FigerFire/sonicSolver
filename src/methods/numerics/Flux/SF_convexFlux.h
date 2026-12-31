/// @file SF_convexFlux.h
/// @brief 理想气体五守恒量的凸可行集，限制左右重构态和两侧共用的反扩散通量。
///
/// 本核只处理一张面。不持有场、几何或通信器。密度为 kg/m³，内能密度为 J/m³。
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace SF::Numerics::ConvexFlux {
namespace Detail {

inline void requireFinite(const double q[5]) {
    for (int v=0;v<5;++v)
        if (!std::isfinite(q[v]))
            throw std::domain_error("convexFlux: non-finite conservative component or flux.");
}

// 与理想气体面求解器采用同一动能求值次序。比例约束对 p 和内能密度等价。
inline double internal(const double q[5]) {
    return q[4]-0.5*(q[1]*q[1]+q[2]*q[2]+q[3]*q[3])*(1./q[0]);
}

struct Bounds {
    double density,energy;

    bool contains(const double q[5]) const {
        if (!(q[0]>0.) || !std::isfinite(q[0]) || q[0]<density) return false;
        const double e=internal(q);
        // 只接受能够以双精度分辨正内能的状态。约束 e >= c E 仍是凸约束。
        return std::isfinite(e) && e>0. && e>=energy
            && e>=64.*std::numeric_limits<double>::epsilon()*q[4];
    }
};

inline Bounds bounds(const double q[5],double reserve) {
    if (!(reserve>0. && reserve<1.))
        throw std::invalid_argument("convexFlux: reserve must be in (0,1).");
    if (!Bounds{0.,0.}.contains(q))
        throw std::domain_error("convexFlux: invalid or unresolved reference density/internal energy.");
    return {reserve*q[0],reserve*internal(q)};
}

inline void interpolate(const double a[5],const double b[5],double theta,double out[5]) {
    // 靠近哪个端点就从哪个端点计算增量，避免大数相消破坏已接受的端点。
    for (int v=0;v<5;++v) {
        if (theta==0.) out[v]=a[v];
        else if (theta==1.) out[v]=b[v];
        else if (std::signbit(a[v])!=std::signbit(b[v]))
            out[v]=std::fma(theta,b[v],(1.-theta)*a[v]); // 异号大数的差本身可能溢出
        else
            out[v]=theta<=0.5 ? std::fma(theta,b[v]-a[v],a[v])
                              : std::fma(1.-theta,a[v]-b[v],b[v]);
    }
}

// 内能密度对 Q 凹，线段上的可行部分为含 0 的区间。保留最后一个可行端点。
template<class Accept>
inline double fraction(const double start[5],double candidate[5],const Accept& accepts) {
    if (accepts(candidate)) return 1.;
    if (!accepts(start))
        throw std::domain_error("convexFlux: low-order split update is inadmissible; check stage wave speeds, dt and boundary states.");
    double lo=0.,hi=1.,trial[5];
    for (int n=0;n<std::numeric_limits<double>::digits;++n) {
        const double mid=0.5*(lo+hi);
        interpolate(start,candidate,mid,trial);
        if (accepts(trial)) lo=mid;
        else hi=mid;
    }
    interpolate(start,candidate,lo,candidate);
    if (!accepts(candidate))
        throw std::domain_error("convexFlux: rounded line search result is inadmissible.");
    return lo;
}

inline bool acceptsFlux(const double q[5],const Bounds& bound,double scale,const double flux[5]) {
    if (scale==0.) return true; // 不推进的物理边界行没有这一侧的更新约束。
    double split[5];
    for (int v=0;v<5;++v) split[v]=q[v]-scale*flux[v];
    return bound.contains(split);
}

} // namespace Detail

/// @brief 检查完整的前向 Euler 候选是否仍有正密度和双精度可分辨的正内能。
/// @details 只检查，不修改候选或通量。局部相对裕度只用于生成各面候选。
inline bool resolvedState(const double q[5]) {
    return Detail::Bounds{0.,0.}.contains(q);
}

/// @brief 以同侧节点为起点，沿重构增量保留最大的可行比例。
/// @param[in] node 已准备的物理守恒态。无效输入报错，不能用限制器修复。
/// @param[in,out] face 五分量重构候选，原位写回可交给面通量核的状态。
/// @return 保留比例。候选已经可行时逐位不动。
inline double limitState(const double node[5],double face[5],double reserve) {
    Detail::requireFinite(face);
    const auto bound=Detail::bounds(node,reserve);
    return Detail::fraction(node,face,[&](const double* q){return bound.contains(q);});
}

/// @brief 对两个入射节点的单面分裂更新施加同一比例，绝不分别修改两侧通量。
/// @param[in] left,right 沿正法向的低、高索引节点守恒量，均为阶段输入。
/// @param[in] scaleL,scaleR 各侧 dt A/(V w_face) [s/m]，通常 w_face=w_d/2。
/// 滑移半体积的法向内面独占 w_d，不推进的端点给 0。
/// @param[in,out] candidate 正法向单位面积通量，写回后由外层乘面积一次。
/// @param[in] lowFlux 仅当高阶候选越界时，在相同法向、相邻节点上求局部 LF 通量。
/// @return 保留的高低阶通量差比例，左右端点共享。
template<class LowFlux>
inline double limitFlux(const double left[5],const double right[5],
                        double scaleL,double scaleR,double candidate[5],
                        double reserve,const LowFlux& lowFlux) {
    if (!std::isfinite(scaleL) || !std::isfinite(scaleR) || scaleL<0. || scaleR<0.)
        throw std::invalid_argument("convexFlux: invalid split time/volume scale.");
    Detail::requireFinite(candidate);
    auto l=Detail::bounds(left,reserve);
    auto r=Detail::bounds(right,reserve);
    const auto accepts=[&](const double f[5]) {
        return Detail::acceptsFlux(left,l,scaleL,f) && Detail::acceptsFlux(right,r,-scaleR,f);
    };
    if (accepts(candidate)) return 1.;
    double low[5];
    lowFlux(low);
    Detail::requireFinite(low);
    // 在接近 CFL 界时，LF 分裂态可比原节点更稀薄。以二者中较小者定义
    // 相对裕度，非正的 LF 分裂态仍然明确拒绝。
    const auto includeLow=[&](const double q[5],double scale,Detail::Bounds& bound) {
        if (scale==0.) return;
        double split[5];
        for (int v=0;v<5;++v) split[v]=q[v]-scale*low[v];
        if (!Detail::Bounds{0.,0.}.contains(split))
            throw std::domain_error("convexFlux: nonpositive LF split state; check stage CFL and boundary data.");
        bound.density=std::min(bound.density,reserve*split[0]);
        bound.energy=std::min(bound.energy,reserve*Detail::internal(split));
    };
    includeLow(left,scaleL,l);
    includeLow(right,-scaleR,r);
    return Detail::fraction(low,candidate,accepts);
}
} // namespace SF::Numerics::ConvexFlux
