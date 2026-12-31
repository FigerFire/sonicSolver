#pragma once
/// @file SF_fractionAverage.h
/// @brief 以同序正权和计算无量纲分数的凸组合，保持纯相端点。
#include <cmath>
#include <stdexcept>

namespace SF::Math {

/// @brief 每次点取样的局部累加器。调用者给出非负权重与 [0,1] 内的分数，权和须可表示且为正。
/// @details 分子只舍入一次再与下一项相加。若此前 A<=W，则 RN(w*a+A)<=RN(w+W)。
/// 因而全 1 支撑逐项相等，包括浮点权和偏离 1 时。全 0 支撑也给出精确端点。
class FractionAverage {
    double sum_=0.,weight_=0.;
public:
    /// @brief 累加单个有效格。分数和权重均无量纲，分子与分母必须读同一模板。
    void add(double w,double a) {
        if(!(w>=0. && a>=0. && a<=1.))
            throw std::invalid_argument("Fraction sampling requires nonnegative weights and fractions in [0,1]");
        sum_=std::fma(w,a,sum_);
        weight_+=w;
    }
    /// @return 原模板上按实际权和归一的分数。无正权或权和非有限时无法定义。
    double value() const {
        if(!(weight_>0. && std::isfinite(weight_)))
            throw std::invalid_argument("Fraction sampling needs a finite positive weight sum");
        return sum_/weight_;
    }
};
}
