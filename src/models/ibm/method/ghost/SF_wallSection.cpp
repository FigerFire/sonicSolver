/// @file SF_wallSection.cpp
/// @brief 以弦坐标重建光滑壁面，隔离线段交点并将切向幂级数换到流体侧标架。

#include "SF_wallSection.h"
#include "methods/math/discrete/SF_segmentRoots.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace SF::IBM::GhostIBM {
namespace {
using Series=std::vector<double>;
constexpr double eps=128.*std::numeric_limits<double>::epsilon();

double norm(WallPoint v) { return std::hypot(v.x,v.y); }
WallPoint rot(WallPoint v) { return {-v.y,v.x}; }

using Math::Segment::root;
using Math::Segment::roots;
using Math::Segment::value;
using Math::Segment::derivative;

Series component(double start,double chord,double perp,const WallGraph& height,int degree) {
    Series p(degree+1);
    for (int i=0;i<=degree;++i) p[i]=perp*height[i];
    p[0]+=start;
    p[1]+=chord;
    return p;
}

WallGraph interpolate(const std::vector<WallPoint>& points,int degree) {
    WallGraph out{};
    if (std::all_of(points.begin(),points.end(),[](auto p){return std::abs(p.y)<=eps*(1.+std::abs(p.x));}))
        return out;
    if (static_cast<int>(points.size())<degree+1)
        throw std::runtime_error("ViscousCompatibility: insufficient smooth surface vertices for requested degree");
    // Include both chord endpoints first. The fitted piece interpolates each STL vertex.
    WallGraph basis{1.};
    for (std::size_t i=0;i<points.size();++i) {
        const auto [x,y]=points[i];
        const double divisor=value(basis,x);
        if (!(std::abs(divisor)>eps) || !std::isfinite(divisor))
            throw std::runtime_error("ViscousCompatibility: singular projected wall coordinates");
        const double factor=(y-value(out,x))/divisor;
        for (std::size_t j=0;j<=i;++j) out[j]+=factor*basis[j];
        for (int j=degree;j>=1;--j) basis[j]=basis[j-1]-x*basis[j];
        basis[0]*=-x;
    }
    for (auto p:points) if (!(std::abs(value(out,p.x)-p.y)<=1.e-10*(1.+std::abs(p.y))))
        throw std::runtime_error("ViscousCompatibility: inaccurate surface interpolation");
    return out;
}

} // namespace

WallPoint WallSection::Arc::point(double t) const {
    return start+t*chord+value(height,t)*perp;
}

WallSection::WallSection(const std::vector<Edge>& edges,bool sheet,int degree)
    : sheet_(sheet),degree_(degree),tolerance_(0.) {
    if (degree<2 || degree>6 || edges.empty())
        throw std::runtime_error("ViscousCompatibility requires nonempty extruded geometry and degree 2..6");
    using Key=std::pair<double,double>;
    std::map<Key,std::vector<int>> adjacency;
    const auto key=[](WallPoint p){return Key{p.x,p.y};};
    for (std::size_t i=0;i<edges.size();++i) for (auto p:edges[i]) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y))
            throw std::runtime_error("Non-finite wall vertex");
        tolerance_=std::max(tolerance_,eps*norm(p));
        auto& neighbours=adjacency[key(p)];
        neighbours.push_back(static_cast<int>(i));
        if (neighbours.size()>2) throw std::runtime_error("Branched wall section is unsupported");
    }
    std::vector<bool> visited(edges.size());
    for (std::size_t i=0;i<edges.size();++i) {
        if (visited[i]) continue;
        int ends=0;
        std::vector<int> stack{static_cast<int>(i)};
        while (!stack.empty()) {
            const int at=stack.back();
            stack.pop_back();
            if (visited[at]) continue;
            visited[at]=true;
            for (auto p:edges[at]) {
                const auto& links=adjacency.at(key(p));
                if (links.size()==1) ++ends;
                for (int other:links) if (!visited[other]) stack.push_back(other);
            }
        }
        if (ends!=(sheet ? 2 : 0))
            throw std::runtime_error("ViscousCompatibility: surface=sheet requires open chains, surface=closed requires closed contours");
    }
    for (std::size_t i=0;i<edges.size();++i) {
        const auto a=edges[i][0],b=edges[i][1],c=b-a,n=rot(c);
        const double d2=dot(c,c);
        if (!(d2>tolerance_*tolerance_)) throw std::runtime_error("Degenerate extruded wall edge");
        std::vector<WallPoint> points{{0.,0.},{1.,0.}};
        int last[2]={static_cast<int>(i),static_cast<int>(i)};
        WallPoint tip[]={a,b};
        std::array<bool,2> corner{};
        // A sharp turn terminates a smooth branch. Never borrow vertices across a corner.
        for (int step=0;step<degree && static_cast<int>(points.size())<=degree;++step) {
            for (int s=0;s<2;++s) {
                if (last[s]<0) continue;
                const auto& links=adjacency.at(key(tip[s]));
                if (links.size()==1) { last[s]=-1; continue; }
                const int next=links[0]==last[s] ? links[1] : links[0];
                const auto& e=edges[next];
                const auto other=key(e[0])==key(tip[s]) ? e[1] : e[0];
                const auto delta=other-tip[s];
                if ((s ? 1. : -1.)*dot(delta,c)<=.5*norm(delta)*norm(c)) {
                    if (step==0) corner[s]=true;
                    last[s]=-1;
                    continue;
                }
                if (static_cast<int>(points.size())<=degree)
                    points.push_back({dot(other-a,c)/d2,dot(other-a,n)/d2});
                tip[s]=other;
                last[s]=next;
            }
        }
        Arc arc{a,c,n,{std::min(a.x,b.x),std::min(a.y,b.y)},
                      {std::max(a.x,b.x),std::max(a.y,b.y)},interpolate(points,degree),corner};
        for (int axis=0;axis<2;++axis) {
            const auto part=[&](WallPoint p){return axis ? p.y : p.x;};
            auto p=component(part(a),part(c),part(n),arc.height,degree);
            for (double t:roots(derivative(p))) {
                const auto q=arc.point(t);
                arc.lower={std::min(q.x,arc.lower.x),std::min(q.y,arc.lower.y)};
                arc.upper={std::max(q.x,arc.upper.x),std::max(q.y,arc.upper.y)};
            }
        }
        arcs_.push_back(arc);
    }
}

bool WallSection::projectOnPlane(Hit& hit,WallPoint target,double radius) const {
    const auto& arc=arcs_.at(hit.edge);
    if (arc.height!=WallGraph{} || (hit.parameter<=eps && arc.corner[0])
        || (hit.parameter>=1.-eps && arc.corner[1])) return false;
    const double t=dot(target-arc.start,arc.chord)/dot(arc.chord,arc.chord);
    if (t<0. || t>1.) return false;
    const auto p=arc.point(t);
    for (const auto& other:arcs_) {
        if (&arc==&other) continue;
        if (p.x+radius>=other.lower.x && p.x-radius<=other.upper.x
            && p.y+radius>=other.lower.y && p.y-radius<=other.upper.y) return false;
    }
    hit.parameter=t;
    return true;
}

std::pair<double,bool> WallSection::classify(WallPoint p) const {
    double distance=std::numeric_limits<double>::infinity();
    bool inside=false;
    for (const auto& a:arcs_) {
        const auto lower=a.lower-p,upper=a.upper-p;
        const bool ray=!sheet_ && upper.x>=0. && lower.y<=0. && upper.y>=0.;
        const bool near=lower.x<distance && upper.x>-distance && lower.y<distance && upper.y>-distance;
        if (!ray && !near) continue;
        const auto delta=a.start-p;
        auto y=component(delta.y,a.chord.y,a.perp.y,a.height,degree_);
        if (ray) {
            auto cuts=roots(derivative(y));
            cuts.push_back(1.);
            double u=0.;
            for (double v:cuts) {
                if ((value(y,u)>0.)!=(value(y,v)>0.) && a.point(root(y,u,v)).x>p.x) inside=!inside;
                u=v;
            }
        }
        if (!near) continue;
        const auto x=component(delta.x,a.chord.x,a.perp.x,a.height,degree_);
        Series stationary(2*degree_,0.);
        for (int i=0;i<=degree_;++i) for (int j=1;j<=degree_;++j)
            stationary[i+j-1]+=j*(x[i]*x[j]+y[i]*y[j]);
        distance=std::min({distance,norm(delta),norm(a.point(1.)-p)});
        for (double t:roots(stationary)) distance=std::min(distance,norm(a.point(t)-p));
    }
    return {distance,!inside && distance>tolerance_};
}

std::optional<WallSection::Hit> WallSection::first(WallPoint a,WallPoint b,bool fromWall) const {
    const auto d=b-a,n=rot(d);
    const double size=norm(d);
    if (size<=tolerance_) return {};
    const double tol=tolerance_/size;
    std::optional<Hit> hit;
    for (std::size_t i=0;i<arcs_.size();++i) {
        const auto& arc=arcs_[i];
        if (std::max(a.x,b.x)<arc.lower.x-tolerance_ || std::min(a.x,b.x)>arc.upper.x+tolerance_
         || std::max(a.y,b.y)<arc.lower.y-tolerance_ || std::min(a.y,b.y)>arc.upper.y+tolerance_) continue;
        auto cross=component(dot(arc.start-a,n),dot(arc.chord,n),dot(arc.perp,n),arc.height,degree_);
        // An identically zero line polynomial has infinitely many roots. A reader on
        // the extension of a sheet must not look through its tip into another fluid.
        const bool overlap=arc.height==WallGraph{} && std::abs(cross[0])<=tolerance_*size
            && std::abs(cross[1])<=tolerance_*size;
        for (double t:overlap ? Series{0.,1.} : roots(cross)) {
            const double f=dot(arc.point(t)-a,d)/dot(d,d);
            if (f>1.+tol || f< -tol || (fromWall && f<=tol)) continue;
            if (!hit || f<hit->fraction) hit=Hit{static_cast<int>(i),t,f};
        }
    }
    return hit;
}

WallFrame WallSection::frame(Hit hit,WallPoint reader,double length) const {
    const auto& arc=arcs_.at(hit.edge);
    const double t=hit.parameter;
    if ((t<=eps && arc.corner[0]) || (t>=1.-eps && arc.corner[1]))
        throw std::runtime_error("ViscousCompatibility: exact corner contact has no unique wall normal");
    auto height=arc.height;
    // Shift the expansion origin from the first vertex to the actual intersection.
    for (int j=0;j<degree_;++j) for (int i=degree_-1;i>=j;--i) height[i]+=t*height[i+1];
    const auto d=arc.chord+height[1]*arc.perp;
    const auto tangent=(1./norm(d))*d;
    auto normal=rot(tangent);
    const auto origin=arc.point(t);
    const double side=dot(normal,reader-origin);
    if (!(std::abs(side)>tolerance_) || !(length>0.))
        throw std::runtime_error("ViscousCompatibility: ambiguous tangent contact or invalid wall frame");
    if (side<0.) normal=-1.*normal;
    // Recover B(X) from X(delta),Y(delta) in the fixed frame. The sign of curvature follows the reader.
    WallGraph x{},y{},graph{};
    x[1]=norm(d)/length;
    for (int j=2;j<=degree_;++j) {
        x[j]=height[j]*dot(arc.perp,tangent)/length;
        y[j]=height[j]*dot(arc.perp,normal)/length;
    }
    auto power=x;
    for (int r=2;r<=degree_;++r) {
        WallGraph next{};
        for (int i=r-1;i<degree_;++i) for (int j=1;j+i<=degree_;++j) next[i+j]+=power[i]*x[j];
        power=next;
        graph[r]=y[r]/power[r];
        for (int k=r;k<=degree_;++k) y[k]-=graph[r]*power[k];
    }
    return {origin,tangent,normal,graph,length};
}

} // namespace SF::IBM::GhostIBM
