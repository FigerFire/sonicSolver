#pragma once
/// @file SF_phaseCompression.h
/// @brief 计算代数压缩的给体少数相请求和输运速率上界。实际发量由库存限制决定。
#include <cmath>

namespace SF::Math {

/// @brief 显式应力在选步时要界定端点载流质量。独立面心压缩最多在每面增加 C |u| / 4 的反向交换。
/// @param[in] flow 较大流入或流出速度和，加已选切向交换界。单位 m/s。
/// @param[in] in,out 非负的法向总流入和总流出速度和，矩形格与 flow 同乘最小格宽除以当地宽度。
/// @param[in] counter 仅在压缩使用独立相率且允许气液逆向输运时为真。compression 是无量纲系数 C。
/// @return 相量变化率乘最小格宽。体积 CFL 仍用 flow，不能把反向相交换当成新的总体积扫量。
inline double phaseSpeedBound(double flow,double in,double out,bool counter,double compression) {
    return counter?flow+.25*compression*(in+out):flow;
}

/// @param[in] g,w 同一插值给出的气液面值。signedNormal 为压缩系数乘气到液的法向分量和流向符号。
/// @param[in] gas 返回气体还是液体的份额。
// 流出相中的少数组分随给体定义。两种写法都只在不大于 1/2 的面均值上做乘加，
// 直接求小的一侧可以分辨几乎完全润湿时的弱相请求。
inline double compressedFraction(double g,double w,bool gas,double signedNormal) {
    // 法向从气体指向液体。气体逆法向压缩，液体的修正量大小相等、方向相反。
    const bool smallGas=g<=w;
    const double b=smallGas?g:w;
    const double k=smallGas?signedNormal:-signedNormal;
    const double target=b*((1.-k)+k*b);
    return gas==smallGas?target:1.-target;
}

/// @brief 在归一的给体线性剖面取面值或条带均值，叠加两相等大反向的压缩量。
/// @param[in] old,other 给体、接收格的气量。endpoint 为真时 profile 为给体少数相的最小端值，否则为气率斜率。
/// @param[in] width 迎风条带占本格的非负比例，面心值取零。center 是相对格心的有向采样坐标。
/// @param[in] counter 仅在压缩项取独立中心插值时允许反向。linear 返回两侧气、液的面心插值对。
/// @return gas 指定的组分在总扫量中的有向份额。独立压缩可给出 [-1/4,5/4]，交给双侧预算限制。
template<class Mean>
inline double compressedProfile(double old,bool gas,double profile,double center,double signedNormal,
                                bool counter,Mean linear,bool endpoint,double other,double width) {
    double g,w;
    if(endpoint) {
        const double z=gas?old:1.-old;
        // 条带均值在格心值和面值之间。width 直接来自真实扫量，不能由舍入过的 center 反推。
        const double low=std::fma(width,z-profile,profile);
        const bool decreasing=gas?other<old:other>old;
        const double small=decreasing?low:2.*z-low;
        const double otherPhase=decreasing?1.-low:(1.-2.*z)+low;
        g=gas?small:otherPhase;
        w=gas?otherPhase:small;
    } else {
        g=std::fma(profile,center,old);
        w=std::fma(-profile,center,1.-old);
    }
    if(!counter)return compressedFraction(g,w,gas,signedNormal);
    const auto [gasFace,liquidFace]=linear();
    return std::fma(gas?-signedNormal:signedNormal,gasFace*liquidFace,gas?g:w);
}

/// @return 成对逆流的代数请求允许超过总扫量的四分之一，其余候选必须位于单向区间。
inline bool admissibleFraction(double x,bool counter) {
    return counter?(x>=-.25 && x<=1.25):(x>=0. && x<=1.);
}

/// @brief 双侧供相检查。present(reverse,gas) 查询沿本面正向载流或逆向供给某一相是否有支撑。
/// @details target 是载流给体少数相的请求。正向多数相始终有格内库存。负请求或超过 1
///          的部分须由反侧提供少数相或多数相。只处理请求方向，后续仍按共用库存限制实际发量。
template<class Present>
inline double supportedFraction(double target,bool gas,Present present) {
    if(target>0. && !present(false,gas))return 0.;
    if(target<0. && !present(true,gas))return 0.;
    if(target>1. && !present(true,!gas))return 1.;
    return target;
}

/// @brief 逐相检查内面的输运方向。把候选与两侧旧组分允许的有向区间求交，尚未分配任何库存。
/// @param[in] target 合法的给体少数相请求。以载流方向为正，另一相的请求等于 1-target。
/// @param[in] donor,receiver 载流给体、接收格的旧气率。gas 指定该面用哪一相表示请求。
/// @return 沿迎风值到候选的线段，在两侧供相条件下能走到的最远份额。只对严格纯相施加单向限制。
inline double supportedFraction(double target,double donor,double receiver,bool gas) {
    return supportedFraction(target,gas,[&](bool reverse,bool phaseGas) {
        return (reverse?receiver:donor)!=(phaseGas?0.:1.);
    });
}

} // namespace SF::Math
