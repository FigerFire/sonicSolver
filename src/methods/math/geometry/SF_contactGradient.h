#pragma once
/// @file SF_contactGradient.h
/// @brief 正交壁面接触角、法向约束和有界标量迹与 Gauss 梯度的联立。仅计算本格，不改格均值。
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace SF::Math::Geometry {

/// @brief 液侧接触角按度给定。90° 严格取零，避免薄片因余弦舍入量被误作截角。
inline double contactCosine(double degrees) {
    return degrees==90.?0.:std::cos(3.14159265358979323846*degrees/180.);
}

/// @brief 在过给定壁面的约束中取与原单位法向最近的单位向量。固定分量后保留切向方向。
/// @param[in] raw 气侧指向液侧的单位向量。正交等宽格的三个坐标按同一尺度归一。
/// @param[in] side 同一条未约束切面实际切过的低端壁为 −1，高端壁为 +1，其余轴为 0。
/// @param[in] angle 各参与壁的液侧静态角，单位度，范围 [0,180]。
/// @return 满足 n·m_wall=cos(theta) 的法向。约束不相容或剩余方位不唯一时抛出异常。
inline std::array<double,3> contactNormal(const std::array<double,3>& raw,
    const std::array<int,3>& side,const std::array<double,3>& angle) {
    std::array<double,3> result{},tangent=raw;
    std::array<int,3> axis{};
    int count=0;
    for(int d=0;d<3;++d)if(side[d]) {
        axis[count++]=d;
        result[d]=side[d]*contactCosine(angle[d]);
        tangent[d]=0.;
    }
    if(!count)return raw;
    if(count==3) {
        if(std::abs(std::hypot(result[0],result[1],result[2])-1.)>32.*std::numeric_limits<double>::epsilon())
            throw std::domain_error("Three prescribed wall cosines do not define a unit PLIC normal");
        return result;
    }
    const double a=angle[axis[0]];
    const auto acute=[](double t){return std::min(t,180.-t);};
    const double deg=3.14159265358979323846/180.;
    double length;
    if(count==1)length=std::sin(deg*acute(a));
    else {
        // 1−cos²a−cos²b=−cos(a+b)cos(a−b)。转到锐角，避免互余角附近用两个大数相减。
        const double x=acute(a),y=acute(angle[axis[1]]);
        const double gap=std::min(x,y)-(90.-std::max(x,y));
        if(gap<0.)throw std::domain_error("Two prescribed wall cosines are incompatible on the same cut");
        length=std::sqrt(std::sin(deg*gap)*std::sin(deg*((90.-std::max(x,y))+std::min(x,y))));
    }
    if(length==0.)return result;
    const double norm=std::hypot(tangent[0],tangent[1],tangent[2]);
    if(!(norm>0.))throw std::domain_error("A prescribed wall angle requires a resolved tangent to orient the PLIC plane");
    for(int d=0;d<3;++d)if(!side[d])result[d]=length*(tangent[d]/norm);
    return result;
}

/// @brief 给定每个轴低端、高端的壁面角余弦，检验各可能活动集的斜率范数是否严格小于 1。
/// @param[in] cosine 非壁面或 90 度置零。一个轴只有一面时，分量斜率绝对值至多为 1/2。
/// @return 真表示梯度模长的标量方程有唯一非负根，可以逐个冻结已达到相迹边界的面。
template<std::size_t N>
inline bool contractiveContact(const std::array<double,N>& cosine) {
    static_assert(N==4 || N==6);
    double norm=0.;
    for(std::size_t d=0;d<N/2;++d) {
        const double a=-.5*cosine[2*d],b=.5*cosine[2*d+1];
        const double bound=std::max({std::abs(a),std::abs(b),std::abs(a+b)});
        norm+=bound*bound;
    }
    return norm<1.;
}

/// @brief 求有界接触角边值与格心梯度的一致解。壁面的增量只来自可用的液相或气相余量。
/// @param[in] base 壁面迹等于格值时的 h0 grad(1-alpha)，无量纲，分量沿正坐标。
/// @param[in] cosine 每一轴低端、高端面的液侧 cos(theta)，满足 contractiveContact。
/// @param[in] inverseWidth 各轴 h0/格宽，均为正。alpha 为本格气相分数，属于 [0,1]。
/// @return 加入壁面迹后的 h0 grad(1-alpha)。仅更改梯度，不产生穿壁通量。
template<std::size_t N>
inline std::array<double,N/2> contactGradient(std::array<double,N/2> base,
    const std::array<double,N>& cosine,const std::array<double,N/2>& inverseWidth,double alpha) {
    static_assert(N==4 || N==6);
    std::array<double,N> slope{},capacity{};
    for(int i=0;i<int(N);++i) {
        slope[i]=(i%2?.5:-.5)*cosine[i];
        capacity[i]=(cosine[i]>0.?alpha:1.-alpha)*inverseWidth[i/2];
    }
    // 当前段 g=b+k r，r=|g|。正根写成 |b|/(sqrt(D+B²)-B)，B=k·b/|b|，
    // D=1-|k|²。直接平方极小相量会丢失可表示的梯度。
    for(;;) {
        double norm;
        if constexpr(N==4)norm=std::hypot(base[0],base[1]);
        else norm=std::hypot(base[0],base[1],base[2]);
        if(norm==0.)return base;
        const double kx=slope[0]+slope[1],ky=slope[2]+slope[3];
        double b=kx*(base[0]/norm)+ky*(base[1]/norm);
        double square=kx*kx+ky*ky;
        if constexpr(N==6) {
            const double kz=slope[4]+slope[5];
            b+=kz*(base[2]/norm);
            square+=kz*kz;
        }
        const double d=1.-square;
        const double disc=std::sqrt(d+b*b);
        const double radius=b>0.?norm*((disc+b)/d):norm/(disc-b);
        // 最近断点之前，当前光滑段就是原约束。若根在断点之外，仅冻结
        // 最先饱和的面，再求下一段的根。一次冻结多个面会误认更远的约束。
        int next=-1;
        double end=radius;
        for(int i=0;i<int(N);++i)if(std::abs(slope[i])*end>capacity[i]) {
            end=capacity[i]/std::abs(slope[i]);
            next=i;
        }
        if(next<0) {
            for(std::size_t j=0;j<N/2;++j)base[j]=std::fma(slope[2*j]+slope[2*j+1],radius,base[j]);
            return base;
        }
        base[next/2]+=std::copysign(capacity[next],slope[next]);
        slope[next]=0.;
    }
}

/// @brief 从已解接触梯度取壁面气相迹，作为法向单调斜率的半格样本。
/// @param[in] alpha 本格气相分数。cosine 为液侧接触角余弦，radius 是 h0 |grad(1-alpha)|。
/// @param[in] width 正交格法向宽度与 h0 之比。返回壁面迹，不更新单元库存。
/// @details 与 contactGradient 相同的分段边值约束。正余弦增加壁面液量，增量至多等于本格气相分数。
inline double contactGasTrace(double alpha,double cosine,double radius,double width) {
    const double change=.5*width*radius*cosine;
    if(change>=alpha)return 0.;
    if(-change>=1.-alpha)return 1.;
    return alpha-change;
}

/// @brief 以液相法向增量表示的壁面迹约束。两个给定的气相起点都必须能支付该增量。
/// @param[in] cell 当前格心气相率。previous 为上一相子段结束时的壁面气相率。
/// @param[in] requested 从格心至壁面的液相增量，可正可负，等于半格宽乘外向壁面法导数。
/// @return 可行区间上最接近 requested 的增量。只求边界梯度，不修改任一格内的库存。
inline double wettingIncrement(double cell,double previous,double requested) {
    const double upper=std::min(cell,previous);
    const double lower=std::max(cell,previous)-1.;
    return requested>upper?upper:requested<lower?lower:requested;
}

} // namespace SF::Math::Geometry
