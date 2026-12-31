#pragma once
/// @file SF_bilinear.h
/// @brief 在单位矩形上取双线性插值与对局部坐标的导数，不处理边界、外推或数据交换。
#include <array>

namespace SF::Math {
/// @brief 以左下角为原点，四个角点依次为 (0,0)、(1,0)、(0,1)、(1,1)。
struct Bilinear {
    double x,y; ///< 调用者提供的局部坐标，均在 [0,1] 内。
    double value(const std::array<double,4>& f) const {
        return (1.-y)*((1.-x)*f[0]+x*f[1])+y*((1.-x)*f[2]+x*f[3]);
    }
    /// @return 与 x,y 同序的偏导数。物理空间导数需除以各自的边长。
    std::array<double,2> gradient(const std::array<double,4>& f) const {
        return {(1.-y)*(f[1]-f[0])+y*(f[3]-f[2]),(1.-x)*(f[2]-f[0])+x*(f[3]-f[1])};
    }
    std::array<double,4> weights() const {return {(1.-x)*(1.-y),x*(1.-y),(1.-x)*y,x*y};}
};
}
