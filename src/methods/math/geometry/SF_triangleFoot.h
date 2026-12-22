#pragma once
/// @file SF_triangleFoot.h
/// @brief 非退化有限三角形的最近点和两个重心坐标，供 BVH 与参数面距离界复用。
#include "SF_surfaceTopology.h"
namespace SF::Math::Geometry {
struct TriangleFoot { Point point; double u,v; };
inline TriangleFoot triangleFoot(const Point& p, const Point& a, const Point& b, const Point& c) {
    Point ab = b - a;
    Point ac = c - a;
    Point ap = p - a;
    double d1 = dot(ab, ap);
    double d2 = dot(ac, ap);
    if (d1 <= 0.0 && d2 <= 0.0) return {a,0.,0.};

    Point bp = p - b;
    double d3 = dot(ab, bp);
    double d4 = dot(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) return {b,1.,0.};

    double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        double v = d1 / (d1 - d3);
        return {a + ab * v,v,0.};
    }

    Point cp = p - c;
    double d5 = dot(ab, cp);
    double d6 = dot(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) return {c,0.,1.};

    double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        double w = d2 / (d2 - d6);
        return {a + ac * w,0.,w};
    }

    double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return {b + (c - b) * w,1.-w,w};
    }

    double denom = 1.0 / (va + vb + vc);
    double v = vb * denom;
    double w = vc * denom;
    return {a + ab * v + ac * w,v,w};
}

} // namespace SF::Math::Geometry
