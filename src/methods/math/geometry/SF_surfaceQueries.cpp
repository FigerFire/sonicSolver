/// @file SF_surfaceQueries.cpp
/// @brief 在同一有限 Bernstein 控制网上查询最近点、线段交点和封闭体奇偶分类。
#include "SF_boundaryRepresentation.h"
#include "SF_triangleFoot.h"
#include <limits>
#include <queue>
#include <optional>

namespace SF::Math::Geometry {
namespace {
UV midpoint(UV a,UV b) { return {.5*(a.u+b.u),.5*(a.v+b.v)}; }
struct Domain {
    UV a{0.,0.},b{1.,0.},c{0.,1.};
    UV map(double u,double v) const {
        return {a.u+u*(b.u-a.u)+v*(c.u-a.u),a.v+u*(b.v-a.v)+v*(c.v-a.v)};
    }
};
struct Piece {
    int face;
    Domain uv;
    BezierPatch patch;
    int depth=0;
};
template<class Visit>
void subdivide(const Piece& p,Visit visit) {
    if (p.depth>=40) throw std::runtime_error("Unresolved finite patch query after 40 subdivisions");
    const auto& d=p.uv;
    auto e=midpoint(d.a,d.b),f=midpoint(d.b,d.c),g=midpoint(d.c,d.a);
    constexpr UV A{0,0},B{1,0},C{0,1},E{.5,0},F{.5,.5},G{0,.5};
    auto child=[&](Domain sub,UV a,UV b,UV c) {
        visit(Piece{p.face,sub,p.patch.subpatch(a,b,c),p.depth+1});
    };
    child({d.a,e,g},A,E,G);
    child({e,d.b,f},E,B,F);
    child({g,f,d.c},G,F,C);
    child({e,f,g},E,F,G);
}
/// Bernstein 基非负且和为一。与顶点线性插值的控制点差给出整个参数三角形的误差上界。
struct Chord {
    Point a,b,c;
    double error=0.;
    explicit Chord(const BezierPatch& patch) {
        const int n=patch.degree();
        a=patch.at(0,0); b=patch.at(n,0); c=patch.at(0,n);
        for (int i=0;i<=n;++i) for (int j=0;j<=n-i;++j) {
            auto d=(patch.at(i,j)-a)-(double(i)/n)*(b-a)-(double(j)/n)*(c-a);
            error=std::max(error,norm(d));
        }
    }
};
struct Candidate {
    double lower;
    Piece piece;
    bool operator<(const Candidate& other) const { return lower>other.lower; }
};
// Bound the integrated Jacobian on the segment from a known root to any
// point of a subtriangle. It suffices to exclude a second root, even if the
// seed is just outside the subtriangle or the ray is nearly grazing.
struct AnchorExclusion {
    UV seed;
    double det,columns,curvature=0.;
    bool supporting=true;

    AnchorExclusion(const BezierPatch& patch,UV uv,Point ray):seed(uv) {
        const auto [u,v]=patch.tangents(uv);
        const auto normal=cross(u,v);
        const double signedDet=dot(normal,ray);
        det=std::abs(signedDet)-128.*std::numeric_limits<double>::epsilon()*norm(u)*norm(v);
        columns=norm(u)+norm(v);
        const auto outward=signedDet>0.?normal:-1.*normal;
        const int n=patch.degree();
        for(int i=0;i<n-1;++i) for(int j=0;j<n-1-i;++j) {
            const auto o=patch.at(i,j),a=patch.at(i+1,j),b=patch.at(i,j+1);
            const auto uu=(patch.at(i+2,j)-a)-(a-o);
            const auto uv=(patch.at(i+1,j+1)-b)-(a-o);
            const auto vv=(patch.at(i,j+2)-b)-(b-o);
            curvature=std::max({curvature,norm2(uu),norm2(uv),norm2(vv)});
            // Negative definite control Hessians imply a concave height
            // everywhere. The open ray lies strictly above its tangent plane.
            const double x=dot(outward,uu),y=dot(outward,uv),z=dot(outward,vv);
            supporting &= x<0. && z<0. && x*z>(1.+1.e-12)*y*y;
        }
        curvature*=.25*n*n*(n-1)*(n-1);
    }
    bool excludes(const Domain& domain) const {
        if(!(det>0.)) return false;
        if(supporting) return true;
        double reach=0.;
        for(auto p:{domain.a,domain.b,domain.c})
            reach=std::max(reach,std::abs(p.u-seed.u)+std::abs(p.v-seed.v));
        // Each secant column differs by at most max|S''| |delta uv|_1 / 2.
        const double change=std::sqrt(curvature)*reach;
        return det>change*(columns+change);
    }
};
bool separated(const BezierPatch& patch,Point start,Point end,Point axis,double tol) {
    double low=std::numeric_limits<double>::infinity(),high=-low;
    for (auto v:patch.controls()) {
        auto x=dot(v-start,axis);
        low=std::min(low,x);
        high=std::max(high,x);
    }
    const double d=dot(end-start,axis);
    return low>std::max(0.,d)+tol || high<std::min(0.,d)-tol;
}
}
bool BoundaryRepresentation::nearBounds(Point p,double r) const {
    return search(0,[&](const Bounds& b) {
        return p.x+r>=b.lo.x && p.x-r<=b.hi.x && p.y+r>=b.lo.y && p.y-r<=b.hi.y &&
               p.z+r>=b.lo.z && p.z-r<=b.hi.z;
    },[](int){return true;});
}

SurfaceLocation BoundaryRepresentation::nearest(Point p) const {
    if (!std::isfinite(norm(p))) throw std::invalid_argument("Invalid query location");
    std::priority_queue<Candidate> queue;
    double best=std::numeric_limits<double>::infinity();
    SurfaceLocation hit{};
    auto consider=[&](Piece piece) {
        Chord tri(piece.patch);
        if (!(norm(cross(tri.b-tri.a,tri.c-tri.a))>0.))
            throw std::runtime_error("Degenerate chord in distance query");
        const auto local=p-origins_[piece.face];
        auto q=triangleFoot(local,tri.a,tri.b,tri.c);
        double lower=norm(local-q.point)-tri.error;
        if (lower>=best-tolerance_) return;
        auto uv=piece.uv.map(q.u,q.v);
        auto x=patches_[piece.face].value(uv);
        double distance=norm(local-x);
        if (!std::isfinite(distance)) throw std::runtime_error("Non-finite surface distance");
        if (distance<best) {
            best=distance;
            hit={piece.face,uv,x+origins_[piece.face]};
        }
        if (lower<best-tolerance_) queue.push({lower,std::move(piece)});
    };
    // A point on a nearby patch supplies an upper bound. Keep original face
    // order within the resulting candidate set for deterministic equal hits.
    const auto distance=[&](const Bounds& b) {
        return norm(p-Point{std::clamp(p.x,b.lo.x,b.hi.x),std::clamp(p.y,b.lo.y,b.hi.y),
                            std::clamp(p.z,b.lo.z,b.hi.z)});
    };
    double upper=best;
    search(0,[&](const Bounds& b){return distance(b)<=upper+tolerance_;},[&](int i){
        upper=std::min(upper,norm((p-origins_[i])-patches_[i].at(0,0)));
        return false;
    });
    std::vector<int> faces;
    search(0,[&](const Bounds& b){return distance(b)<=upper+tolerance_;},[&](int i){
        faces.push_back(i);return false;
    });
    std::sort(faces.begin(),faces.end());
    for(int i:faces) consider({i,{},patches_[i]});
    while (!queue.empty() && queue.top().lower<best-tolerance_) {
        auto current=queue.top();
        queue.pop();
        subdivide(current.piece,consider);
    }
    return hit;
}

std::vector<Crossing> BoundaryRepresentation::intersections(Point a,Point b,const Crossing* start) const {
    const auto d=b-a;
    const auto ray=unit(d);
    const double length=norm(d);
    auto x=unit(cross(ray,std::abs(ray.x)<.8?Point{1,0,0}:Point{0,1,0}));
    auto y=cross(ray,x);
    std::vector<Crossing> hits;
    std::optional<AnchorExclusion> anchor;
    auto visit=[&](auto&& self,const Piece& piece)->void {
        const auto& patch=piece.patch;
        if(anchor && anchor->excludes(piece.uv)) return;
        if(start && patch.degree()==2) for(const auto& seed:start->incident) {
            if(seed.face!=piece.face || norm2(seed.point-a)!=0.) continue;
            // Quadratic secants use the exact Jacobian at the parameter midpoint.
            // If all projected column pairs have the same strict orientation,
            // no other parameter in this subtriangle can lie on the anchor ray.
            std::array<std::array<Point,2>,3> col;
            int k=0;
            for(auto uv:{piece.uv.a,piece.uv.b,piece.uv.c})
                col[k++]=patches_[piece.face].tangents(midpoint(uv,seed.uv));
            bool pos=true,neg=true;
            for(auto& u:col) for(auto& v:col) {
                const double det=dot(cross(u[0],v[1]),ray);
                const double guard=128.*std::numeric_limits<double>::epsilon()*norm(u[0])*norm(v[1]);
                pos &= det>guard;
                neg &= det< -guard;
            }
            if(pos || neg) return;
        }
        const auto origin=origins_[piece.face],from=a-origin,to=b-origin;
        if (separated(patch,from,to,ray,tolerance_) || separated(patch,from,to,x,tolerance_)
            || separated(patch,from,to,y,tolerance_)) return;
        Chord tri(patch);
        const auto e=tri.b-tri.a,f=tri.c-tri.a,n=cross(e,f);
        const auto normal=unit(n);
        if (separated(patch,from,to,normal,tolerance_)) return;
        // 在射线投影平面上分离扁长三角形。沿投影边的垂线取凸包界。
        for (auto v:{e,f,f-e}) {
            auto axis=cross(ray,v);
            if (norm(axis)>0. && separated(patch,from,to,unit(axis),tolerance_)) return;
        }
        const double cos=std::abs(dot(normal,ray));
        if (cos<=128.*std::numeric_limits<double>::epsilon() && tri.error<=tolerance_)
            throw std::runtime_error("Coplanar or grazing segment; crossing is not unique");
        if (cos>0. && tri.error<=.125*tolerance_*cos) {
            double t=dot(n,tri.a-from)/dot(n,d);
            const double bound=tri.error/(length*cos);
            if (t< -bound-tolerance_/length || t>1.+bound+tolerance_/length) return;
            auto q=triangleFoot(from+t*d,tri.a,tri.b,tri.c);
            if (norm(q.point-(from+t*d))>tri.error*(1.+1./cos)+tolerance_) return;
            auto uv=piece.uv.map(q.u,q.v);
            const auto& surface=patches_[piece.face];
            // 用原控制网修正线性参数。越界的根不能归属这张有限面。
            for (int k=0;k<6;++k) {
                auto r=from+t*d-surface.value(uv);
                if (norm(r)<=.01*tolerance_) break;
                auto [du,dv]=surface.tangents(uv);
                double det=dot(cross(du,dv),d);
                if (det==0.) throw std::runtime_error("Singular segment/patch intersection");
                UV next{uv.u+dot(r,cross(dv,d))/det,uv.v+dot(r,cross(d,du))/det};
                if (next.u<0. || next.v<0. || next.u+next.v>1.) break;
                uv=next;
                t-=dot(r,cross(du,dv))/det;
            }
            auto point=surface.value(uv);
            if (t< -tolerance_/length || t>1.+tolerance_/length) return;
            if (!(norm(point-(from+t*d))<=tolerance_))
                throw std::runtime_error("Unresolved finite patch contact");
            hits.push_back({std::clamp(t,0.,1.),{{piece.face,uv,point+origin}}});
            return;
        }
        subdivide(piece,[&](const Piece& child){self(self,child);});
    };
    std::vector<int> faces;
    search(0,[&](const Bounds& box) {
        // A single ray parameter must lie in all three coordinate slabs.
        double low=0.,high=1.;
        const auto overlaps=[&](double p,double v,double lo,double hi) {
            if(v==0.) return p>=lo-tolerance_ && p<=hi+tolerance_;
            double l=(lo-tolerance_-p)/v,r=(hi+tolerance_-p)/v;
            if(v<0.) std::swap(l,r);
            low=std::max(low,l); high=std::min(high,r);
            return low<=high;
        };
        return overlaps(a.x,d.x,box.lo.x,box.hi.x) && overlaps(a.y,d.y,box.lo.y,box.hi.y)
            && overlaps(a.z,d.z,box.lo.z,box.hi.z);
    },[&](int i){faces.push_back(i);return false;});
    std::sort(faces.begin(),faces.end());
    for(int i:faces) {
        anchor.reset();
        if(start && patches_[i].degree()>2) for(const auto& seed:start->incident)
            if(seed.face==i && norm2(seed.point-a)==0.) anchor.emplace(patches_[i],seed.uv,ray);
        try {visit(visit,Piece{i,{},patches_[i]});}
        catch(const std::runtime_error& e) {
            throw std::runtime_error(std::string(e.what())+" face="+std::to_string(i)
                +" from="+std::to_string(a.x)+","+std::to_string(a.y)+","+std::to_string(a.z)
                +" to="+std::to_string(b.x)+","+std::to_string(b.y)+","+std::to_string(b.z));
        }
    }
    std::sort(hits.begin(),hits.end(),[](const Crossing& l,const Crossing& r){return l.fraction<r.fraction;});
    std::vector<Crossing> ordered;
    for (auto& h:hits) {
        if (ordered.empty() || (h.fraction-ordered.back().fraction)*length>tolerance_) {
            ordered.push_back(std::move(h));
            continue;
        }
        auto& incident=ordered.back().incident;
        const auto& q=h.incident.front();
        if (std::any_of(incident.begin(),incident.end(),[&](const auto& k){return k.face==q.face;})) continue;
        bool shared=false;
        for (int i:ids_[incident.front().face]) for (int j:ids_[q.face]) shared|=i==j;
        if (!shared) throw std::runtime_error("Separate walls closer than intersection tolerance");
        incident.push_back(q);
    }
    return ordered;
}

BoundaryRepresentation::Side BoundaryRepresentation::classify(Point p,Point direction) const {
    if (!closed_) throw std::runtime_error("Open sheets have no global inside");
    if (norm(nearest(p).point-p)<=tolerance_) return Side::OnSurface;
    return classifyOffSurface(p,direction);
}
BoundaryRepresentation::Side BoundaryRepresentation::classifyOffSurface(Point p,Point direction) const {
    if (!closed_) throw std::runtime_error("Open sheets have no global inside");
    const auto& box=nodes_.front().box;
    const double reach=norm(p-box.lo)+norm(box.hi-box.lo);
    const auto ray=unit(direction);
    auto hits=intersections(p,p+(2.*reach+tolerance_)*ray);
    for (const auto& h:hits) {
        // 面内对角线不改变穿越次数。所有入射面给出相同穿越方向时只计一次。
        int orientation=0;
        for (const auto& q:h.incident) {
            auto [u,v]=patches_[q.face].tangents(q.uv);
            double cosine=dot(unit(cross(u,v)),ray);
            if (std::abs(cosine)<=std::sqrt(std::numeric_limits<double>::epsilon()))
                throw std::runtime_error("Classification ray tangent to surface");
            int sign=cosine>0.?1:-1;
            if (orientation && sign!=orientation)
                throw std::runtime_error("Classification ray grazes crease; specify another direction");
            orientation=sign;
        }
    }
    return hits.size()%2?Side::Inside:Side::Outside;
}
} // namespace SF::Math::Geometry
