#pragma once

/// @file SF_wallSection.h
/// @brief 挤出几何的二维光滑截面、分侧可见性与固定壁面标架。

#include "solver/boundary/reconstruction/ILW/SF_wallPolynomial.h"

#include <optional>
#include <utility>

namespace SF::IBM::GhostIBM {
using Boundary::ILW::WallPoint;
using Boundary::ILW::WallGraph;

inline WallPoint operator+(WallPoint a,WallPoint b) { return {a.x+b.x,a.y+b.y}; }
inline WallPoint operator-(WallPoint a,WallPoint b) { return {a.x-b.x,a.y-b.y}; }
inline WallPoint operator*(double k,WallPoint v) { return {k*v.x,k*v.y}; }
inline double dot(WallPoint a,WallPoint b) { return a.x*b.x+a.y*b.y; }

struct WallFrame {
    WallPoint origin, tangent, normal;
    WallGraph graph;
    double length;
    WallPoint local(WallPoint p) const {
        return {dot(p-origin,tangent)/length,dot(p-origin,normal)/length};
    }
};

/// @brief 固定截面在建模、节点分类、截交和供体可见性中使用同一条曲线。
class WallSection {
public:
    using Edge=std::array<WallPoint,2>;
    struct Hit { int edge; double parameter; double fraction; };
    /// @param[in] edges 投影后已去重的侧面线段，单位 m。顶点需构成无分叉的链。
    /// @param[in] sheet 开链不划出实体内部；闭链按奇偶规则判内外。
    /// @param[in] degree 光滑曲线插值次数，2..6。直线段保持精确。
    WallSection(const std::vector<Edge>& edges,bool sheet,int degree);

    /// @return 到截面的距离和流体标记。壁面节点本身不作流体供体。
    std::pair<double,bool> classify(WallPoint p) const;
    /// @return 从 a 到 b 的首次截交，包括 b。供体检查可排除起点 a 所在的壁面。
    std::optional<Hit> first(WallPoint a,WallPoint b,bool fromWall=false) const;
    /// @brief 法向指向 reader 所在一侧，长度尺度 L 用于无量纲化图形与供体。
    WallFrame frame(Hit hit,WallPoint reader,double length) const;
    /// @brief 支撑盒中只有一段直壁时，正交投影使同侧不同读点共用一个槽。
    /// @param[in,out] hit 可复用时更新壁面参数，其他情形保持原始截交。
    bool projectOnPlane(Hit& hit,WallPoint target,double radius) const;

private:
    struct Arc {
        WallPoint start,chord,perp,lower,upper;
        WallGraph height{};
        std::array<bool,2> corner{};
        WallPoint point(double t) const;
    };
    bool sheet_;
    int degree_;
    double tolerance_;
    std::vector<Arc> arcs_;
};

} // namespace SF::IBM::GhostIBM
