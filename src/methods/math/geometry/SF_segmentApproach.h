#pragma once
/// @file SF_segmentApproach.h
/// @brief 平面或空间中相对位矢的二范数、内积及线段到原点的最近距离。
#include <array>
#include <cmath>

namespace SF::Math {
namespace Approach {
/// @brief 短程相对运动运算。先作坐标差，再求长度或沿切向的投影，避免绝对坐标平方相减。
template<std::size_t D>
using Vector=std::array<double,D>;
template<std::size_t D>
inline Vector<D> difference(const Vector<D>& a,const Vector<D>& b) {
    Vector<D> r;
    for(std::size_t d=0;d<D;++d)r[d]=a[d]-b[d];
    return r;
}
template<std::size_t D>
inline double length(const Vector<D>& a) {
    static_assert(D==2 || D==3);
    if constexpr(D==2)return std::hypot(a[0],a[1]);
    else return std::hypot(a[0],a[1],a[2]);
}
template<std::size_t D>
inline double projection(const Vector<D>& a,const Vector<D>& b) {
    static_assert(D==2 || D==3);
    if constexpr(D==2)return std::fma(a[0],b[0],a[1]*b[1]);
    else return std::fma(a[0],b[0],std::fma(a[1],b[1],a[2]*b[2]));
}
} // namespace Approach

struct SegmentApproach {
    double fraction,distance; ///< 参数位于闭区间 [0,1]，距离与坐标同单位。
};

/// @return 在 a+s(b-a) 上最小化二范数，退化线段按最早的等距点 s=0 定义。
/// @param[in] a,b 同一坐标系的有限端点。两条同步运动的弦可传入相对位矢的首、末值。
template<std::size_t D=2>
inline SegmentApproach segmentApproach(const Approach::Vector<D>& a,const Approach::Vector<D>& b) {
    const auto delta=Approach::difference(b,a);
    const double length=Approach::length(delta);
    if(length==0.)return {0.,Approach::length(a)};
    Approach::Vector<D> unit,near;
    for(std::size_t d=0;d<D;++d)unit[d]=delta[d]/length;
    const double along=-Approach::projection(a,unit);
    if(along<=0.)return {0.,Approach::length(a)};
    if(along>=length)return {1.,Approach::length(b)};
    const double s=along/length;
    for(std::size_t d=0;d<D;++d)near[d]=std::fma(s,delta[d],a[d]);
    return {s,Approach::length(near)};
}
} // namespace SF::Math
