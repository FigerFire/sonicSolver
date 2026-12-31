/// @file SF_edges.h
/// @brief 由端点和定义参数计算直线或圆弧边上的位置。
///
/// @par 接口约定
/// 块面编号和边的参数方向均由顶点次序决定；相同顶点集合可用于查归属，但不能替代计算法向所需的有向次序。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once
#include <cmath>
#include <stdexcept>
#include "SF_valueTypes.h"
#include "SF_meshGen.h"

namespace SF {

// ============================================================
//  ArcGeometry — 圆弧参数 (供 ArcEdge / 内联函数使用)
// ============================================================
struct ArcGeometry {
    Vector3 center{0,0,0};
    double  radius = 0;
    Vector3 axis{0,0,1};
    double  angle = 0;
    Vector3 startDir{1,0,0};
    Vector3 bitangent{0,1,0};
};

// ============================================================
//  Edge 抽象基类 (OOP 风格, 供 SF_block.cpp 使用)
// ============================================================
class Edge {
public:
    virtual ~Edge() = default;
    virtual Vector3 evaluate(double t) const = 0;   // t∈[0,1]
};

class LineEdge : public Edge {
    Vector3 v0, v1;
public:
    LineEdge(const Vector3& a, const Vector3& b) : v0(a), v1(b) {}
    Vector3 evaluate(double t) const override {
        return { v0.x + t*(v1.x - v0.x),
                 v0.y + t*(v1.y - v0.y),
                 v0.z + t*(v1.z - v0.z) };
    }
};

class ArcEdge : public Edge {
    ArcGeometry geom;
public:
    ArcEdge() = default;
    ArcEdge(const Vector3& v0, const Vector3& v1, const Vector3& mid) {
        buildFromThreePoints(v0, v1, mid);
    }
    ArcEdge(const Vector3& v0, const Vector3& v1, const Vector3& origin, bool useCenter) {
        if (useCenter) buildFromCenter(v0, v1, origin);
    }

    void buildFromThreePoints(const Vector3& v0, const Vector3& v1, const Vector3& mid);
    void buildFromCenter(const Vector3& v0, const Vector3& v1, const Vector3& origin);
    void buildFromAngle(const Vector3& v0, const Vector3& v1, double angle, const Vector3& axis);

    Vector3 evaluate(double t) const override {
        double theta = t * geom.angle;
        double c = std::cos(theta), s = std::sin(theta);
        return { geom.center.x + geom.radius*(c*geom.startDir.x + s*geom.bitangent.x),
                 geom.center.y + geom.radius*(c*geom.startDir.y + s*geom.bitangent.y),
                 geom.center.z + geom.radius*(c*geom.startDir.z + s*geom.bitangent.z) };
    }
};

// ============================================================
//  内联工具函数 (供 SF_meshGen.cpp 的 generateTFIBlock 直接使用)
// ============================================================

/// 过三点 (v0, v1, mid) 计算圆弧几何参数
/// 写入圆心、半径、轴、圆心角（弧度）和两条面内基向量；三点共线时无法确定圆弧。
inline void arcGeometry(const Vector3& v0, const Vector3& v1, const Vector3& mid,
                         Vector3& center, double& radius,
                         Vector3& axis, double& angle,
                         Vector3& startDir, Vector3& bitangent) {
    const Vector3 a = v1 - v0;
    const Vector3 b = mid - v0;
    const double scale = std::max(norm(a), norm(b));
    if (!(scale > 0) || !std::isfinite(scale))
        throw std::runtime_error("Arc requires three distinct finite points");

    // Solve the two bisector conditions in the plane of the points. Scaling
    // by the chord accommodates different units without selecting a coordinate plane.
    const Vector3 u = a / scale;
    const Vector3 v = b / scale;
    const Vector3 w = cross(u, v);
    const double w2 = dot(w, w);
    if (!(w2 > 1e-28))
        throw std::runtime_error("Arc requires three non-collinear points");

    const Vector3 offset =
        (cross(v, w) * dot(u, u) + cross(w, u) * dot(v, v)) * (scale / (2.0 * w2));
    center = v0 + offset;
    radius = norm(offset);
    startDir = offset * (-1.0 / radius);
    axis = w / std::sqrt(w2);
    bitangent = cross(axis, startDir);
    const double full = 2.0 * std::acos(-1.0);
    const auto positiveAngle = [&](const Vector3& direction) {
        const double theta = std::atan2(dot(direction, bitangent), dot(direction, startDir));
        return theta < 0 ? theta + full : theta;
    };
    angle = positiveAngle(v1 - center);
    if (positiveAngle(mid - center) > angle) {
        angle = full - angle;
        axis = axis * -1.0;
        bitangent = bitangent * -1.0;
    }
}

/// 沿弧线求点 P(θ) = center + R*(cosθ*startDir + sinθ*bitangent)
inline Vector3 arcPoint(const Vector3& center, double radius,
                         const Vector3& startDir, const Vector3& bitangent, double theta) {
    double c = std::cos(theta), s = std::sin(theta);
    return { center.x + radius*(c*startDir.x + s*bitangent.x),
             center.y + radius*(c*startDir.y + s*bitangent.y),
             center.z + radius*(c*startDir.z + s*bitangent.z) };
}

/// 便捷函数: 沿三点圆弧求 t∈[0,1] 处的点
inline Vector3 arcEval(const Vector3& v0, const Vector3& v1, const Vector3& mid, double t) {
    Vector3 center, axis, startDir, bitangent; double radius, angle;
    arcGeometry(v0, v1, mid, center, radius, axis, angle, startDir, bitangent);
    return arcPoint(center, radius, startDir, bitangent, t * angle);
}

/// 沿边求点: 直线 或 弧线, t∈[0,1]
inline Vector3 edgeEval(const Vector3& v0, const Vector3& v1, const MeshEdge& e, double t) {
    if (e.type == EdgeType::ARC)
        return arcEval(v0, v1, e.arcP, t);
    // LINE: linear interpolation
    return { v0.x + t*(v1.x - v0.x), v0.y + t*(v1.y - v0.y), v0.z + t*(v1.z - v0.z) };
}

} // namespace SF
