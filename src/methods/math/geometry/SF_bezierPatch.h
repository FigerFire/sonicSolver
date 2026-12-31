#pragma once
/// @file SF_bezierPatch.h
/// @brief 共享的有向 Bézier 曲线、三角形 Bernstein 网和超限插值。
#include "SF_surfaceGraph.h"

namespace SF::Math::Geometry {
/// @brief t∈[0,1]，导数针对各段局部参数。反向引用只颠倒控制点顺序。
struct BezierCurve {
    std::vector<Point> controls;
    Point value(double t) const;
    Point derivative(double t) const;
    BezierCurve reversed() const;
    /// @brief 按弦长参数构造自然三次样条，每对相邻采样点返回一段。
    static std::vector<BezierCurve> spline(const std::vector<Point>& points);
    /// @brief 保留原参数区间 [a,b] 并重新映射至 [0,1]。
    BezierCurve restrictTo(double a,double b) const;
};

struct UV { double u=0.,v=0.; };

/// @brief 参数域 u>=0,v>=0,u+v<=1。控制点索引 (i,j) 对应 u^i v^j (1-u-v)^(n-i-j)。
class BezierPatch {
    int n_;
    std::vector<Point> net_;
    std::size_t index(int i,int j) const;
public:
    explicit BezierPatch(int degree);
    int degree() const { return n_; }
    Point& at(int i,int j) { return net_.at(index(i,j)); }
    Point at(int i,int j) const { return net_.at(index(i,j)); }
    const std::vector<Point>& controls() const { return net_; }
    Point value(UV p) const;
    /// @brief 返回 (∂S/∂u,∂S/∂v)，顺序决定法向。
    std::array<Point,2> tangents(UV p) const;
    /// @brief 给出定向边上未归一化的 ∂uS×∂vS，使用 Bernstein 乘积的精确次数。
    BezierCurve edgeNormals(int side,bool reverse) const;
    /// @brief 将参数面隐式换基到以 reader 为正侧的局部高度图，长度单位同输入。
    SurfaceJet jet(UV p,Point reader,double length,int degree) const;
    /// @brief 三条边按 A→B、B→C、C→A 定向。替换边界不改变内部控制点。
    BezierCurve edge(int side) const;
    void setEdge(int side,const BezierCurve& curve);
    /// @brief 三角形边界插值。内部采用顶点线性延拓并叠加各边齐次修正。
    static BezierPatch triangle(const std::array<BezierCurve,3>& loop,double tolerance);
    /// @brief 在三角形等距节点上求次数为 degree 的唯一插值网，采样顺序同 controls()。
    static BezierPatch interpolate(int degree,const std::vector<Point>& samples);
    /// @brief 限制到子三角形，局部顶点分别为 a,b,c。
    BezierPatch subpatch(UV a,UV b,UV c) const;
};

/// @brief 对使用同一参数方向的两条法向多项式，以 Bernstein 凸包验证整条边的夹角上限，单位 rad。
/// @return 保守上界，不能确定或超过给定上限时抛出异常。
double normalJumpBound(const BezierCurve& left,const BezierCurve& right,double limit);

/// @brief 顺序为 v=0、v=1、u=0、u=1。前两条沿 +u，后两条沿 +v。
using BoundaryCurves=std::array<BezierCurve,4>;
/// @return 同一参数方形沿 (1,0) 到 (0,1) 分割的两个有限三角面，均保持方向。
std::array<BezierPatch,2> coons(const BoundaryCurves& sides,double tolerance);
/// @param[in] crossDerivatives 前两条给 ∂S/∂v，后两条给 ∂S/∂u。检查角点位置、一阶与混合导数。
std::array<BezierPatch,2> hermiteCoons(const BoundaryCurves& sides,
                                       const BoundaryCurves& crossDerivatives,double tolerance);
} // namespace SF::Math::Geometry
