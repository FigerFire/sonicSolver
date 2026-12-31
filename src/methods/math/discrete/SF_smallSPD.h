#pragma once
/// @file SF_smallSPD.h
/// @brief 以对角均衡和 Cholesky 分解求解定长小型对称正定系统的指定主子块。
#include <array>
#include <cmath>
#include <stdexcept>

namespace SF::Math {

/// @param[in] lower 对称系数阵的下三角，按值传入，副本改作因子。
/// @param[in] rhs 原方程右端。调用者已从几何或约束判定参与求解的行列，未选分量不进入方程。
/// @param[in] active 本次独立变量的掩码，行列共用。空集只对应零维问题。
/// @return 所选主子块的解嵌入原坐标，未选分量的系数定义为零。
/// @throws std::runtime_error 所选系统存在非正主元或非有限解。绝不以数值阈值删除行列。
template<std::size_t N>
std::array<double,N> solveSmallSPD(std::array<std::array<double,N>,N> lower,
                                   std::array<double,N> rhs,const std::array<bool,N>& active) {
    std::array<double,N> scale{},x{};
    const auto root=[](double v) {
        if(!(v>0. && std::isfinite(v)))throw std::runtime_error("Small SPD system needs finite positive pivots");
        return std::sqrt(v);
    };
    for(std::size_t i=0;i<N;++i)if(active[i]) {
        scale[i]=root(lower[i][i]);
        rhs[i]/=scale[i];
        for(std::size_t j=0;j<=i;++j)if(active[j]) {
            double q=i==j?1.:(lower[i][j]/scale[i])/scale[j];
            for(std::size_t k=0;k<j;++k)if(active[k])q=std::fma(-lower[i][k],lower[j][k],q);
            lower[i][j]=i==j?root(q):q/lower[j][j];
            if(j<i)rhs[i]=std::fma(-lower[i][j],rhs[j],rhs[i]);
        }
        rhs[i]/=lower[i][i];
    }
    for(std::size_t i=N;i-- >0;)if(active[i]) {
        double q=rhs[i];
        for(std::size_t j=i+1;j<N;++j)if(active[j])q=std::fma(-lower[j][i],x[j],q);
        x[i]=q/lower[i][i];
    }
    for(std::size_t i=0;i<N;++i)if(active[i]) {
        x[i]/=scale[i];
        if(!std::isfinite(x[i]))throw std::runtime_error("Non-finite solution in small SPD system");
    }
    return x;
}
} // namespace SF::Math
