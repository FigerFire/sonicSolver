#pragma once
/// @file SF_boundaryRegions.h
/// @brief 以特征边分区，构造带方向的共用边、边界环和角点。
#include "SF_surfaceTopology.h"

namespace SF::Math::Geometry {
using EdgeKey=std::array<int,2>;
inline EdgeKey edgeKey(int a,int b) { return {std::min(a,b),std::max(a,b)}; }

struct DirectedEdge {
    int from,to;
    EdgeKey key() const { return edgeKey(from,to); }
    bool reversed() const { return from>to; }
};

struct SurfaceRegion {
    std::vector<int> faces,vertices;
    std::vector<std::vector<DirectedEdge>> loops;
    std::set<int> corners;
    Point origin,normal;
    double planeError=0.; ///< 区域顶点距参考平面的最大偏差，单位同 STL。
};

struct BoundaryRegions {
    std::vector<SurfaceRegion> regions;
    std::vector<int> regionOf;
    std::set<EdgeKey> features;
    double featureTurn;
    bool closed=true;
    /// @brief 按面法向转角分区，单位 rad。额外标记的边必须存在。要求流形、一致绕序和无分叉的区域环。
    explicit BoundaryRegions(const SurfaceTopology& mesh,double turn,
                             const std::set<EdgeKey>& marked={});
};
} // namespace SF::Math::Geometry
