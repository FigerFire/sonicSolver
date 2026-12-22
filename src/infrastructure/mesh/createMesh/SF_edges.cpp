/// @file SF_edges.cpp
/// @brief 由端点和定义参数计算直线或圆弧边上的位置。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#include "SF_edges.h"
#include <cmath>

namespace SF {

void ArcEdge::buildFromThreePoints(const Vector3& v0, const Vector3& v1, const Vector3& mid) {
    arcGeometry(v0, v1, mid, geom.center, geom.radius, geom.axis, geom.angle,
                geom.startDir, geom.bitangent);
}

void ArcEdge::buildFromCenter(const Vector3& v0, const Vector3& v1, const Vector3& origin) {
    geom.center = origin;
    Vector3 r0 = v0 - origin, r1 = v1 - origin;
    double r0Len = norm(r0), r1Len = norm(r1);
    geom.radius = 0.5 * (r0Len + r1Len);
    geom.startDir = (1.0 / r0Len) * r0;
    geom.axis = normalize(cross(r0, r1));
    geom.bitangent = cross(geom.axis, geom.startDir);

    double cosA = dot(geom.startDir, r1) / r1Len;
    double sinA = dot(cross(geom.startDir, r1), geom.axis);
    geom.angle = std::atan2(sinA, cosA);
    if (std::abs(geom.angle) < 1e-8) geom.angle = 2.0*M_PI;
    if (geom.angle < 0) geom.angle += 2.0*M_PI;
}

void ArcEdge::buildFromAngle(const Vector3& v0, const Vector3& v1, double angle, const Vector3& axis) {
    geom.axis = normalize(axis);
    Vector3 chord = v1 - v0;
    double d = norm(chord);
    double half = 0.5 * angle;
    double R = 0.5 * d / std::sin(half);
    double h = R * std::cos(half);
    Vector3 chordDir = chord * (1.0/d);
    Vector3 perpDir = normalize(cross(geom.axis, chordDir));
    Vector3 M = (v0 + v1) * 0.5;

    geom.center = M + h * perpDir;
    geom.radius = norm(v0 - geom.center);
    geom.startDir = normalize(v0 - geom.center);
    geom.bitangent = cross(geom.axis, geom.startDir);
    geom.angle = angle;
}

} // namespace SF
