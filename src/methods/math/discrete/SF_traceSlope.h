#pragma once
/// @file SF_traceSlope.h
/// @brief 沿边界迹用三个连续样点求正坐标向导数。先差分消除任意常量偏移。
namespace SF::Math {
/// @param[in] left,centre,right 从小到大三个样值，导数在中点样本位置取值。
/// @param[in] dl,dr 中点样本到两侧的正距离，允许两侧格宽不同。
inline double traceInteriorSlope(double left,double centre,double right,double dl,double dr) {
    if(dl==dr)return .5*(right-left)/dl;
    return (dr*((centre-left)/dl)+dl*((right-centre)/dr))/(dl+dr);
}

/// @param[in] end,near,far 依次从端点向内取三个样值。
/// @param[in] first,second 端点至第一样本、第一至第二样本的正距离。
/// @param[in] direction 向内取样为递增坐标时 +1，递减坐标时 −1。
/// @return 二次插值在端点的导数，沿正坐标轴，量纲为样值除以长度。
inline double traceEndSlope(double end,double near,double far,double first,double second,int direction) {
    if(first==second)return .5*direction*(3.*(near-end)-(far-near))/first;
    const double a=(near-end)/first,b=(far-near)/second;
    return direction*(a+(first/(first+second))*(a-b));
}
} // namespace SF::Math
