/// @file SF_surfaceInspection.cpp
/// @brief 将只读几何请求映射到共享拓扑和有限曲面。独立基元拟合不替换计算几何。
#include "SF_surfaceInspection.h"
#include "models/ibm/geoProcessing/SF_STLGeometry.h"
#include "methods/math/geometry/SF_primitiveFit.h"
#include <iomanip>
#include <sstream>

namespace SF::Application {
std::string inspectSurface(const std::string& path,const SurfaceRequest& r) {
    using namespace Math::Geometry;
    if (!(r.includedAngle>=0. && r.includedAngle<180.))
        throw std::invalid_argument("included angle must be in [0,180) degrees");
    const double rad=std::acos(-1.)/180.;
    IBM::GeoProcessing::STLGeometry stl;
    if (!stl.loadSTLFiles({path},".")) throw std::runtime_error("Could not load "+path);
    const auto& mesh=stl.topology();
    const BoundaryRegions regions(mesh,(180.-r.includedAngle)*rad);
    std::ostringstream out;
    out<<std::setprecision(16);
    const auto point=[&](Point p){out<<" ("<<p.x<<", "<<p.y<<", "<<p.z<<")";};
    out<<"regions "<<regions.regions.size()<<" feature edges "<<regions.features.size()
       <<" included angle "<<r.includedAngle<<" deg\n";
    for (std::size_t id=0;id<regions.regions.size();++id) {
        const auto& s=regions.regions[id];
        out<<"region "<<id<<" faces "<<s.faces.size()<<" vertices "<<s.vertices.size()
           <<" loops "<<s.loops.size()<<" corners "<<s.corners.size()<<" plane deviation "<<s.planeError<<'\n';
    }
    if (!r.primitive.empty()) {
        if (r.region<0 || static_cast<std::size_t>(r.region)>=regions.regions.size())
            throw std::invalid_argument("Unknown fit region");
        std::vector<Point> samples;
        for (auto v:regions.regions[r.region].vertices) samples.push_back(mesh.points[v]);
        const auto fit=[&]()->PrimitiveFit {
            if (r.primitive=="plane") return fitPlane(samples,r.tolerance);
            if (r.primitive=="circle") return fitCircle(samples,r.tolerance);
            if (r.primitive=="cylinder") return fitCylinder(samples,r.axis,r.tolerance);
            if (r.primitive=="sphere") return fitSphere(samples,r.tolerance);
            throw std::invalid_argument("Expected plane, circle, cylinder or sphere");
        }();
        out<<"region "<<r.region<<' '<<r.primitive<<" reference";point(fit.center);
        if (r.primitive!="sphere") {out<<" axis";point(fit.axis);}
        if (r.primitive!="plane") out<<" radius "<<fit.radius;
        out<<" max error "<<fit.maxError<<'\n';
    }
    if (r.degree==0) return out.str();
    Reconstruction opt{r.degree,r.rings,r.planeTolerance,r.tolerance,
        rad*r.normalJumpDegrees.value_or(180.-r.includedAngle),{}};
    BoundaryRepresentation geometry(mesh,regions,opt);
    out<<"geometry degree "<<r.degree<<" shared curve records "<<geometry.curves().size()
       <<" normal jump upper bound "<<geometry.normalJumpUpperBound()/rad<<" deg\n";
    if (r.nearest) {
        auto q=geometry.nearest(*r.nearest);
        out<<"nearest face "<<q.face<<" position";point(q.point);
        out<<" distance "<<norm(q.point-*r.nearest)<<'\n';
    }
    if (r.segment) {
        const auto& [a,b]=*r.segment;
        auto hits=geometry.intersections(a,b);
        out<<"intersections "<<hits.size()<<'\n';
        for (const auto& hit:hits) {
            out<<"fraction "<<hit.fraction<<" position";point(hit.incident.front().point);
            out<<" faces";
            for (auto q:hit.incident) out<<' '<<q.face;
            out<<'\n';
        }
    }
    if (r.classification) {
        using Side=BoundaryRepresentation::Side;
        const auto& [p,d]=*r.classification;
        auto side=geometry.classify(p,d);
        out<<"classification "<<(side==Side::Inside?"inside":side==Side::Outside?"outside":"on surface")<<'\n';
    }
    return out.str();
}
} // namespace SF::Application
