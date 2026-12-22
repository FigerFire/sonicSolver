/// @file SF_projectionScale.h
/// @brief 依据局部无量纲距离缩放最小二乘的样本行和右端。
#pragma once
#include <cmath>
#include <stdexcept>

namespace SF::Math::Polynomial {
/// @return 行乘子，目标函数中残差平方的权重为其平方。
inline double projectionScale(double alpha,double radiusSquared) {
    const double denominator=1.+alpha*radiusSquared;
    if (alpha<0. || radiusSquared<0. || !std::isfinite(denominator))
        throw std::invalid_argument("Invalid polynomial projection scale");
    return 1./denominator;
}
}
