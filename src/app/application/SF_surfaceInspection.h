#pragma once
/// @file SF_surfaceInspection.h
/// @brief 只读 STL 分区、局部基元拟合和有限曲面查询，不创建求解状态。
#include "methods/math/geometry/SF_boundaryRepresentation.h"
#include <optional>
#include <string>

namespace SF::Application {
struct SurfaceRequest {
    using Point=Math::Geometry::Point;
    double includedAngle=150.; ///< 内夹角，单位度。
    int degree=0,rings=3; ///< degree=0 仅检查拓扑或拟合显式指定的基元。
    double tolerance=0.,planeTolerance=0.;
    std::optional<double> normalJumpDegrees;
    std::optional<Point> nearest;
    std::optional<std::array<Point,2>> segment,classification;
    std::string primitive;
    int region=0;
    Point axis{};
};
/// @brief 读取单个 STL，返回分区与所选几何量的文本报告，不修改 case 或输入网格。
std::string inspectSurface(const std::string& path,const SurfaceRequest& request);
} // namespace SF::Application
