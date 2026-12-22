#pragma once
/// @file SF_surfaceSeries.h
/// @brief 两切向普通幂级数与总次数截断乘法，几何与边界共用。
#include <array>
#include <stdexcept>
namespace SF::Math::Geometry {
using Series=std::array<std::array<double,7>,7>;
inline Series product(const Series& a,const Series& b,int m) {
    if (m<0 || m>6) throw std::invalid_argument("Invalid series degree");
    Series result{};
    for(int i=0;i<=m;++i) for(int j=0;j<=m-i;++j) if(a[i][j]!=0.)
        for(int k=0;k<=m-i-j;++k) for(int l=0;l<=m-i-j-k;++l)
            result[i+k][j+l]+=a[i][j]*b[k][l];
    return result;
}

} // namespace SF::Math::Geometry
