#pragma once
/// @file SF_analyticSurface.h
/// @brief 平面、无限圆柱侧面和球的投影、带符号距离、闭线段求交和局部展开。
#include "SF_surfaceGraph.h"

namespace SF::Math::Geometry {
class AnalyticSurface {
    enum class Kind { Plane, Cylinder, Sphere };
    Kind kind_;
    Point center_,axis_;
    double radius_;
    AnalyticSurface(Kind k,Point c,Point axis,double r):kind_(k),center_(c),axis_(unit(axis)),radius_(r) {
        if (!std::isfinite(norm(c)) || !std::isfinite(r) || (k!=Kind::Plane && !(r>0.)))
            throw std::invalid_argument("Invalid analytic surface");
    }
    Point radial(Point d) const { return kind_==Kind::Cylinder ? d-dot(d,axis_)*axis_ : d; }
public:
    /// @brief 平面以给定法向为正侧；圆柱、球以外侧为正侧。长度单位同输入。
    static AnalyticSurface plane(Point p,Point normal) { return {Kind::Plane,p,normal,0.}; }
    static AnalyticSurface cylinder(Point p,Point axis,double r) { return {Kind::Cylinder,p,axis,r}; }
    static AnalyticSurface sphere(Point c,double r) { return {Kind::Sphere,c,{0,0,1},r}; }
    double signedDistance(Point p) const {
        return kind_==Kind::Plane ? dot(p-center_,axis_) : norm(radial(p-center_))-radius_;
    }
    Point nearest(Point p) const {
        return kind_==Kind::Plane ? p-signedDistance(p)*axis_ :
            p-signedDistance(p)*unit(radial(p-center_));
    }
    /// @brief 返回所有孤立交点的线段参数，重叠时拒绝。
    Segment::Series intersections(Point a,Point b) const {
        auto d=b-a;
        if (!(norm(d)>0.)||!std::isfinite(norm(d))) throw std::invalid_argument("Invalid segment");
        Segment::Series poly;
        if (kind_==Kind::Plane) poly={signedDistance(a),dot(d,axis_)};
        else {
            auto r=radial(a-center_);
            d=radial(d);
            poly={norm2(r)-radius_*radius_,2.*dot(r,d),norm2(d)};
        }
        if (std::all_of(poly.begin(),poly.end(),[](double c){return c==0.;}))
            throw std::runtime_error("Segment lies on surface");
        return Segment::roots(poly);
    }
    /// @brief 在 p 的最近点建立朝向 reader 的展开，length 同输入长度单位。
    SurfaceJet jet(Point p,Point reader,double length,int degree) const {
        auto q=nearest(p);
        Point n=kind_==Kind::Plane ? axis_ : unit(radial(q-center_));
        const double side=dot(n,reader-q);
        if (!std::isfinite(side)||side==0.) throw std::runtime_error("Ambiguous reader side");
        Point tangent=kind_==Kind::Cylinder ? axis_ :
            (std::abs(n.x)<.8 ? Point{1,0,0} : Point{0,1,0});
        Frame f(q,side>0.?n:-1.*n,tangent,length);
        requireDegree(degree);
        if (kind_==Kind::Plane) return {f,{},degree};
        // 柱轴为 X。球和圆柱都满足 B² ± 2(R/L)B + Z² [+ X²] = 0。
        return implicitJet(f,degree,(side>0.?2.:-2.)*radius_/length,[&](const Series& b,int d){
            auto r=product(b,b,d);
            r[0][2]+=1.;
            if (kind_==Kind::Sphere) r[2][0]+=1.;
            return r;
        });
    }
};
} // namespace SF::Math::Geometry
