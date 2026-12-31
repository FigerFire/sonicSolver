#pragma once
/// @file SF_quadraticSpline.h
/// @brief 单位等距格上的中心二次 B 样条。格心权重、跨面累积权重之差和该累积量对位置的导数共用一个位置。
#include <array>
#include <algorithm>

namespace SF::Math {
/// @brief 支撑为最近格心及其左右邻居。格号只须在同一局部坐标系，面用低端格号标识。
/// @details 以格心距为单位。输入 lower 和 fraction 给出位置 lower + fraction，0 <= fraction < 1。
/// 半格处选正向格为中心，左右表示给出相同的权重及一阶导数。调用者负责活动支撑和单位转换。
struct QuadraticSpline {
    int first; ///< 三个格心中最小的格号。
    std::array<double,3> weights;
    std::array<double,2> derivatives; ///< 从低到高的两个面，正向跨面累积量对无量纲位置的导数。
    QuadraticSpline(int lower,double fraction):first(lower-int(fraction<.5)) {
        const double t=fraction-double(fraction>=.5);
        const double l=.5-t,r=.5+t;
        weights={.5*l*l,.75-t*t,.5*r*r};
        derivatives={l,r};
    }
    /// @return 从本位置到 end 的有向跨面权重。保持小侧的端点尾量，避免两个接近 1 的累积量相减。
    double swept(const QuadraticSpline& end,int face) const {
        if(face<=std::min(first,end.first))
            return (face==first?weights[0]:0.)-(face==end.first?end.weights[0]:0.);
        const auto right=[face](const QuadraticSpline& q) {
            if(face<q.first)return 1.;
            if(face==q.first)return 1.-q.weights[0];
            return face==q.first+1?q.weights[2]:0.;
        };
        return right(end)-right(*this);
    }
};
}
