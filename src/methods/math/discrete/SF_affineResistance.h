#pragma once
/// @file SF_affineResistance.h
/// @brief 正仿射系数倒数的零阶积分和两种二次加权积分。无几何、流体或存储依赖。
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace SF::Math {

/// @brief 同一单位区间、同一线性系数的三项积分，单位均为输入系数的倒数。
struct ResistanceMoments {
    double constant,leftTail,rightTail;
};

/// @param[in] a,b 两端有限正值。系数 k(t)=(1-t)a+tb，0<=t<=1。
/// @return 依次为 1/k、(1-t)^2/k 和 (1-t²)/k 的积分。不可表示时抛出异常。
inline ResistanceMoments affineResistance(double a,double b) {
    if(!(a>0. && b>0. && std::isfinite(a) && std::isfinite(b)))
        throw std::invalid_argument("Reciprocal moments need finite strictly positive endpoint values");
    const double large=std::max(a,b),small=std::min(a,b);
    const double x=(large-small)/large;
    double j0=0.,j1=0.,j2=0.;
    // J_k = integral t^k/(1-x*t) dt。由较大值一端开始，级数全正，避免相近系数反复作差。
    if(a==b) {
        j0=1.;j1=.5;j2=1./3.;
    } else if(x<.5) {
        // 0<=x<1/2。计算到 n=55 时三项截断余量都小于 2^-60。
        for(int n=55;n>=0;--n) {
            j0=1./(n+1)+x*j0;
            j1=1./(n+2)+x*j1;
            j2=1./(n+3)+x*j2;
        }
    } else {
        // 直接使用端值，避免高反差下把非零小系数误作 1-x=0。
        j0=(std::log(large)-std::log(small))/x;
        j1=(j0-1.)/x;
        j2=(j1-.5)/x;
    }
    // 反向遍历时 t -> 1-t，二次权函数分别变为 t² 和 2t-t²。
    const double left=a>=b?j0-2.*j1+j2:j2;
    const double right=a>=b?j0-j2:2.*j1-j2;
    const ResistanceMoments result{j0/large,left/large,right/large};
    for(double v:{result.constant,result.leftTail,result.rightTail})
        if(!(std::isfinite(v) && v>0.))throw std::overflow_error("Nonrepresentable positive reciprocal moment");
    return result;
}
} // namespace SF::Math
