/// @file SF_primitiveFit.cpp
/// @brief 平移缩放后对显式几何基元求解代数最小二乘，以物理距离检查残差。
#include "SF_primitiveFit.h"
namespace SF::Math::Geometry {
namespace {
void check(const std::vector<Point>& p,std::size_t count,double tol) {
    if (!(tol>=0.) || !std::isfinite(tol)) throw std::invalid_argument("Invalid primitive tolerance");
    if (p.size()<count) throw std::invalid_argument("Primitive fit: need "+std::to_string(count)
        +" independent points, got "+std::to_string(p.size()));
    for (auto v:p) if (!std::isfinite(norm(v))) throw std::invalid_argument("Invalid primitive sample");
}
PrimitiveFit verify(const std::vector<Point>& p,PrimitiveFit f,double tol) {
    for (auto v:p) {
        double d=std::abs(f.surface.signedDistance(v));
        if (!(d<=tol)) throw std::runtime_error("Primitive exceeds requested distance tolerance");
        f.maxError=std::max(f.maxError,d);
    }
    return f;
}
PrimitiveFit radialFit(const std::vector<Point>& p,Point axis,bool sphere,double tol) {
    const int dim=sphere?3:2;
    check(p,dim+1,tol);
    axis=unit(axis);
    double scale=0.;
    for (auto v:p) scale=std::max(scale,norm(v-p[0]));
    Frame frame(p[0],axis,std::abs(axis.x)<.8?Point{1,0,0}:Point{0,1,0},scale);
    Polynomial::Rows columns(dim+1);
    std::vector<double> rhs;
    for (auto v:p) {
        auto q=frame.local(v);
        if (!sphere) q.y=0.;
        columns[0].push_back(2.*q.x);
        columns[1].push_back(2.*q.z);
        if (sphere) columns[2].push_back(2.*q.y);
        columns[dim].push_back(1.);
        rhs.push_back(norm2(q));
    }
    auto c=Polynomial::leastSquaresColumns(std::move(columns),std::move(rhs),sphere?"Sphere":"Circle");
    Point local{c[0],sphere?c[2]:0.,c[1]},center=frame.world(local);
    const double r=scale*std::sqrt(c[dim]+norm2(local));
    return verify(p,{center,axis,r,0.,sphere?AnalyticSurface::sphere(center,r):
        AnalyticSurface::cylinder(center,axis,r)},tol);
}
}
PrimitiveFit fitPlane(const std::vector<Point>& p,double tol) {
    check(p,3,tol);
    Point u{},n{};
    for (auto v:p) if (norm2(v-p[0])>norm2(u)) u=v-p[0];
    for (auto v:p) {
        auto w=cross(u,v-p[0]);
        if (norm2(w)>norm2(n)) n=w;
    }
    Frame f(p[0],n,u,norm(u));
    Polynomial::Rows a(3);
    std::vector<double> b;
    for (auto v:p) {
        auto q=f.local(v);
        a[0].push_back(1.); a[1].push_back(q.x); a[2].push_back(q.z);
        b.push_back(q.y);
    }
    auto c=Polynomial::leastSquaresColumns(std::move(a),std::move(b),"Plane");
    auto center=f.world({0.,c[0],0.});
    n=unit(f.y-c[1]*f.x-c[2]*f.z);
    return verify(p,{center,n,0.,0.,AnalyticSurface::plane(center,n)},tol);
}
PrimitiveFit fitSphere(const std::vector<Point>& p,double tol) {return radialFit(p,{0,1,0},true,tol);}
PrimitiveFit fitCylinder(const std::vector<Point>& p,Point axis,double tol) {return radialFit(p,axis,false,tol);}
PrimitiveFit fitCircle(const std::vector<Point>& p,double tol) {
    const auto plane=fitPlane(p,tol);
    auto circle=fitCylinder(p,plane.axis,tol);
    circle.center=plane.surface.nearest(circle.center);
    circle.maxError=0.;
    for (auto v:p) {
        double d=std::hypot(plane.surface.signedDistance(v),circle.surface.signedDistance(v));
        if (!(d<=tol)) throw std::runtime_error("Arc exceeds requested tolerance");
        circle.maxError=std::max(circle.maxError,d);
    }
    return circle;
}
} // namespace SF::Math::Geometry
