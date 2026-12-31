#pragma once
/// @file SF_boundaryRepresentation.h
/// @brief 有限三角参数面的公共边、区域及一致查询。所有长度与输入几何同单位。
#include "SF_boundaryRegions.h"
#include "SF_bezierPatch.h"

namespace SF::Math::Geometry {
struct Reconstruction {
    int degree; ///< 非平面区域的几何拟合次数 1..6，与流场阶数独立。
    int rings; ///< 每个种子面的最大拓扑环数。
    double planarTolerance; ///< 允许合并的最大平面偏差。0 仅合并精确共面区域。
    double tolerance; ///< 距离与求交绝对误差目标，须为正。
    double maxNormalJump; ///< 光滑边法向允许的最大转角，rad。
    std::map<EdgeKey,BezierCurve> prescribed; ///< 小顶点号指向大顶点号，次数须匹配。
};

struct SurfaceLocation {
    int face;
    UV uv;
    Point point;
};
struct Crossing {
    double fraction;
    std::vector<SurfaceLocation> incident; ///< 特征边命中保留所有入射面。
};

/// @brief 持有固定控制网。输入三角面、TFI 构造数据可在构造后释放。
class BoundaryRepresentation {
    struct Bounds {Point lo,hi;};
    struct Node { Bounds box; int begin,end,left=-1,right=-1; };
    std::vector<Bounds> bounds_;
    std::vector<int> order_;
    std::vector<Node> nodes_;
    int buildIndex(int begin,int end);
    /// @brief 访问满足保守包围盒谓词的控制网，找到可接受结果时允许提前停止。
    template<class Overlap,class Visit>
    bool search(int id,const Overlap& overlaps,const Visit& visit) const {
        const auto& node=nodes_[id];
        if(!overlaps(node.box)) return false;
        if(node.left>=0) return search(node.left,overlaps,visit) || search(node.right,overlaps,visit);
        for(int i=node.begin;i<node.end;++i)
            if(overlaps(bounds_[order_[i]]) && visit(order_[i])) return true;
        return false;
    }
    // 高阶差分会放大绝对坐标的舍入。每面只存一套相对控制网，外部位置仍为物理坐标。
    std::vector<Point> origins_;
    std::vector<BezierPatch> patches_;
    std::vector<std::array<int,3>> ids_;
    std::map<EdgeKey,BezierCurve> edges_;
    double tolerance_;
    bool closed_=false;
    double maxJump_=0.;
    void connect(const SurfaceTopology&,const BoundaryRegions&,double maxJump,
                 const std::map<EdgeKey,BezierCurve>& prescribed,bool reconcile);
public:
    /// @brief 根据 STL 拓扑预构造每个有限面。分区及共享边只建一次。
    BoundaryRepresentation(const SurfaceTopology&,const BoundaryRegions&,const Reconstruction&);
    /// @brief 每个参数三角形对应 mesh 中同序、同方向三角形。边界必须一致，包含 TFI 的公共对角线。
    BoundaryRepresentation(const SurfaceTopology&,const BoundaryRegions&,std::vector<BezierPatch>,
                           double tolerance,double maxNormalJump);
    const auto& curves() const { return edges_; }
    /// @return 物理坐标控制网副本，供几何导出。查询和局部展开始终使用原始相对坐标。
    std::vector<BezierPatch> patches() const;
    double normalJumpUpperBound() const { return maxJump_; }
    bool closed() const { return closed_; }
    /// @return 参数面上距离给定点最近的位置，距离误差目标为构造时的 tolerance。
    SurfaceLocation nearest(Point p) const;
    /// @brief 控制网盒与半径 r 的查询立方体相交时返回 true，保守筛选近壁种子。
    bool nearBounds(Point p,double r) const;
    /// @brief 闭线段交点。相切、共面、不同曲面过近而不能区分时可抛异常。
    /// @param[in] start 可选的已知起始交点，查询开端线段，排除该点自身。
    std::vector<Crossing> intersections(Point a,Point b,const Crossing* start=nullptr) const;
    bool visible(Point a,Point b) const { return intersections(a,b).empty(); }
    enum class Side { Inside, Outside, OnSurface };
    /// @brief 仅封闭体允许奇偶分类。射线方向由调用方提供，共享边穿越方向不一致或擦切时拒绝判定。
    Side classify(Point p,Point direction) const;
    /// @brief 已确认非贴壁时使用同一曲面的射线奇偶规则。
    Side classifyOffSurface(Point p,Point direction) const;
    /// @brief 查询面与读点选定局部标架，degree 为请求的展开次数。调用者在特征处显式选面。
    SurfaceJet jet(const SurfaceLocation& at,Point reader,double length,int degree) const {
        const auto origin=origins_.at(at.face);
        auto result=patches_.at(at.face).jet(at.uv,reader-origin,length,degree);
        result.frame.origin=result.frame.origin+origin;
        return result;
    }
};
} // namespace SF::Math::Geometry
