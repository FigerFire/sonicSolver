#pragma once
/// @file SF_surfaceTopology.h
/// @brief 以共享边构造面片连通域和带折角的邻接。不同坐标绝不自动焊接。
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>

namespace SF::Math::Geometry {
struct Point {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

inline Point operator+(const Point& a, const Point& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Point operator-(const Point& a, const Point& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Point operator*(const Point& p, double s) { return {p.x * s, p.y * s, p.z * s}; }
inline Point operator*(double s, const Point& p) { return p * s; }
inline Point operator/(const Point& p, double s) { return {p.x / s, p.y / s, p.z / s}; }
inline double dot(const Point& a, const Point& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Point cross(const Point& a, const Point& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double norm2(const Point& p) { return dot(p, p); }
inline double norm(const Point& p) { return std::sqrt(norm2(p)); }
inline Point normalize(const Point& p) {
    double n = norm(p);
    return (n > 1e-14) ? p / n : Point{0.0, 0.0, 0.0};
}

struct Triangle {
    Point normal;
    Point v[3];
};

/// @brief 以输入面序号标识三角形。边的入射次数区分开放、内部和非流形边。
struct SurfaceTopology {
    struct Edge {
        std::vector<int> faces;
        double turn=0.; // 两面法向转角，弧度。仅对双面边有定义。
        bool feature(double angle) const {
            if (!(angle>=0. && angle<=std::acos(-1.))) throw std::invalid_argument("Invalid feature angle");
            return faces.size()!=2 || turn>=angle;
        }
    };
    std::map<std::array<int,2>,Edge> edges;
    std::vector<int> component;
    std::vector<std::array<int,3>> vertices;
    std::vector<Point> points;

    /// @brief 返回不跨特征边的连通分区。angle 为法向转角阈值，单位 rad。
    std::vector<int> regions(double angle) const {
        std::vector<int> parent(vertices.size());
        std::iota(parent.begin(),parent.end(),0);
        const auto find=[&](int i) {
            while (parent[i]!=i) { parent[i]=parent[parent[i]]; i=parent[i]; }
            return i;
        };
        for (const auto& entry:edges) {
            const auto& edge=entry.second;
            if (angle>=0. && edge.feature(angle)) continue;
            for (int face:edge.faces) parent[find(face)]=find(edge.faces.front());
        }
        for (int& v:parent) v=find(v);
        return parent;
    }

    /// @brief 按面环数收集原始顶点，不穿过开边、非流形边、折角或相对种子翻转的面。
    /// @param[in] maxTurn 相邻法向转角上限，弧度。输入面顶点绕序须一致。
    std::vector<Point> neighborhood(int seed,int rings,double maxTurn,
                                    const std::set<std::array<int,2>>& barriers={}) const {
        if (rings<0 || !(maxTurn>0. && maxTurn<=std::acos(-1.)))
            throw std::invalid_argument("Invalid surface neighborhood");
        const auto normal=[&](int face) {
            const auto& v=vertices.at(face);
            return cross(points[v[1]]-points[v[0]],points[v[2]]-points[v[0]]);
        };
        auto n=normal(seed);
        std::set<int> seen{seed},ids;
        std::vector<int> layer{seed};
        for (int ring=0;ring<=rings && !layer.empty();++ring) {
            std::vector<int> next;
            for (int face:layer) {
                const auto& v=vertices[face];
                ids.insert(v.begin(),v.end());
                if (ring==rings) continue;
                for (int k=0;k<3;++k) {
                    int i=v[k],j=v[(k+1)%3];
                    if (i>j) std::swap(i,j);
                    const auto& e=edges.at({i,j});
                    if (e.feature(maxTurn) || barriers.count({i,j})) continue;
                    for (int f:e.faces)
                        if (seen.insert(f).second && dot(n,normal(f))>0.) next.push_back(f);
                }
            }
            layer.swap(next);
        }
        std::vector<Point> result;
        for (int id:ids) result.push_back(points[id]);
        return result;
    }

    /// @brief 从原始坐标建立拓扑，拒绝无穷坐标和退化面。component 包含跨折角连接。
    explicit SurfaceTopology(const std::vector<Triangle>& faces={}) {
        std::map<std::array<double,3>,int> ids;
        std::vector<Point> normals;
        for (const auto& t:faces) {
            const int face=static_cast<int>(vertices.size());
            auto& v=vertices.emplace_back();
            for (int i=0;i<3;++i) {
                const Point p=t.v[i];
                if (!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z))
                    throw std::invalid_argument("Non-finite surface vertex");
                auto id=ids.emplace(std::array<double,3>{p.x,p.y,p.z},static_cast<int>(points.size()));
                if (id.second) points.push_back(p);
                v[i]=id.first->second;
            }
            const auto n=cross(t.v[1]-t.v[0],t.v[2]-t.v[0]);
            const double length=norm(n);
            if (!(length>0.)||!std::isfinite(length)) throw std::invalid_argument("Degenerate surface triangle");
            normals.push_back(n/length);
            for (int i=0;i<3;++i) {
                int a=v[i],b=v[(i+1)%3];
                if (a>b) std::swap(a,b);
                edges[{a,b}].faces.push_back(face);
            }
        }
        for (auto& entry:edges) {
            auto& e=entry.second;
            if (e.faces.size()!=2) continue;
            auto a=normals[e.faces[0]],b=normals[e.faces[1]];
            e.turn=std::atan2(norm(cross(a,b)),dot(a,b));
        }
        component=regions(-1.);
    }
};
} // namespace SF::Math::Geometry
