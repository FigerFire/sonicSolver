#pragma once
/// @file SF_primitiveFit.h
/// @brief 显式指定形状的局部圆弧、圆柱侧面、球冠及平面拟合。无需完整闭合曲面。
#include "SF_analyticSurface.h"

namespace SF::Math::Geometry {
struct PrimitiveFit {
    Point center,axis;
    double radius,maxError;
    AnalyticSurface surface;
};
/// @brief 最大点面残差不得超过 tolerance（与顶点同单位）。缺秩或样本不足直接报错。
PrimitiveFit fitPlane(const std::vector<Point>& points,double tolerance);
PrimitiveFit fitSphere(const std::vector<Point>& points,double tolerance);
/// @param[in] axis 已知柱轴方向，不要求给定轴心位置。
PrimitiveFit fitCylinder(const std::vector<Point>& points,Point axis,double tolerance);
/// @brief 圆弧先确定支撑平面，返回圆心、法向、半径和所在圆柱。圆弧范围由调用方确定。
PrimitiveFit fitCircle(const std::vector<Point>& points,double tolerance);
} // namespace SF::Math::Geometry
