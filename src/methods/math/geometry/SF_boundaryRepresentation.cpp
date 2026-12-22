/// @file SF_boundaryRepresentation.cpp
/// @brief 由区域和共享边构造有限曲面，严格覆盖原顶点，检查边界位置与切平面。
#include "SF_boundaryRepresentation.h"

namespace SF::Math::Geometry {
namespace {
using Face=std::array<int,3>;
DirectedEdge direction(const Face& v,int s) { return {v[s],v[(s+1)%3]}; }
int sideOf(const Face& v,EdgeKey key) {
    for (int s=0;s<3;++s) if (direction(v,s).key()==key) return s;
    throw std::logic_error("Missing surface incidence");
}
BezierCurve line(Point a,Point b,int n) {
    BezierCurve c;
    for (int i=0;i<=n;++i) c.controls.push_back(a+(double(i)/n)*(b-a));
    c.controls.back()=b;
    return c;
}
BezierPatch makePatch(const SurfaceTopology& mesh,const BoundaryRegions& regions,int face,
                      const Reconstruction& opt) {
    const auto& r=regions.regions.at(regions.regionOf.at(face));
    const auto& v=mesh.vertices[face];
    const Point anchor=mesh.points[v[0]],a{},b=mesh.points[v[1]]-anchor,c=mesh.points[v[2]]-anchor;
    const int n=opt.degree;
    // 单独三个点无法证明原曲面是平面。需要明确的一次选择或额外的共面样本。
    if (n==1 || (r.vertices.size()>=4 && r.planeError<=opt.planarTolerance)) {
        return BezierPatch::triangle({line(a,b,n),line(b,c,n),line(c,a,n)},opt.tolerance);
    }
    auto samples=mesh.neighborhood(face,opt.rings,regions.featureTurn,regions.features);
    for (auto& sample:samples) sample=sample-anchor;
    const auto origin=a+((b-a)+(c-a))/3.;
    double scale=0.;
    for (Point q:samples) scale=std::max(scale,norm(q-origin));
    HeightPatch fit(Frame(origin,cross(b-a,c-a),b-a,scale),n,false,samples);
    // 两侧沿各自三角形法向抬升会产生不同的切向参数。法向投影到光滑图，
    // 使公共边两侧在统一控制点之前就逼近同一条参数曲线。
    const Point da=fit.normalOffset(a),db=fit.normalOffset(b),dc=fit.normalOffset(c);
    std::vector<Point> values;
    for (int i=0;i<=n;++i) for (int j=0;j<=n-i;++j) {
        double u=double(i)/n,w=double(j)/n;
        const auto shift=fit.normalOffset(a+u*(b-a)+w*(c-a));
        values.push_back(shift-((1.-u-w)*da+u*db+w*dc));
    }
    // 只对去掉顶点偏差的位移做高阶插值，仿射底面直接升次。
    auto out=BezierPatch::interpolate(n,values);
    for (int i=0;i<=n;++i) for (int j=0;j<=n-i;++j)
        out.at(i,j)=a+((double(i)/n)*(b-a)+(double(j)/n)*(c-a)+out.at(i,j));
    out.at(0,0)=a;
    out.at(n,0)=b;
    out.at(0,n)=c;
    return out;
}
}
BoundaryRepresentation::BoundaryRepresentation(const SurfaceTopology& mesh,const BoundaryRegions& regions,
        const Reconstruction& opt):ids_(mesh.vertices),tolerance_(opt.tolerance) {
    requireDegree(opt.degree);
    if (!(opt.planarTolerance>=0. && opt.planarTolerance<=tolerance_) || opt.rings<0)
        throw std::invalid_argument("Invalid plane tolerance or ring count");
    for (int face=0;face<static_cast<int>(ids_.size());++face) {
        try {
            origins_.push_back(mesh.points[ids_[face][0]]);
            patches_.push_back(makePatch(mesh,regions,face,opt));
        } catch (const std::exception& e) {
            throw std::runtime_error("Region "+std::to_string(regions.regionOf.at(face))+
                ", face "+std::to_string(face)+", degree "+std::to_string(opt.degree)+": "+e.what());
        }
    }
    connect(mesh,regions,opt.maxNormalJump,opt.prescribed,true);
}
BoundaryRepresentation::BoundaryRepresentation(const SurfaceTopology& mesh,const BoundaryRegions& regions,
        std::vector<BezierPatch> patches,double tolerance,double maxNormalJump)
    :origins_(patches.size()),patches_(std::move(patches)),ids_(mesh.vertices),tolerance_(tolerance) {
    connect(mesh,regions,maxNormalJump,{},false);
}

std::vector<BezierPatch> BoundaryRepresentation::patches() const {
    auto result=patches_;
    for(std::size_t face=0;face<result.size();++face) {
        auto& net=result[face];
        for(int i=0;i<=net.degree();++i) for(int j=0;j<=net.degree()-i;++j)
            net.at(i,j)=net.at(i,j)+origins_[face];
    }
    return result;
}

void BoundaryRepresentation::connect(const SurfaceTopology& mesh,const BoundaryRegions& regions,
        double limit,const std::map<EdgeKey,BezierCurve>& given,bool reconcile) {
    if (!(tolerance_>0.) || !std::isfinite(tolerance_) || !(limit>=0. && limit<=std::acos(-1.))
        || patches_.size()!=ids_.size() || ids_.size()!=regions.regionOf.size() || patches_.empty())
        throw std::invalid_argument("Invalid finite surface settings or patch count");
    closed_=regions.closed;
    for (const auto& entry:given) if (!mesh.edges.count(entry.first))
        throw std::invalid_argument("Prescribed curve does not belong to this mesh");
    for (const auto& [key,edge]:mesh.edges) {
        const auto& faces=edge.faces;
        // 用对顶点的物理坐标确定唯一边曲线来源，保持面片记录重排不变。
        auto opposite=[&,key=key](int face) {
            const auto v=mesh.points[ids_[face][(sideOf(ids_[face],key)+2)%3]];
            return std::array<double,3>{v.x,v.y,v.z};
        };
        const int owner=faces.size()==2 && opposite(faces[1])<opposite(faces[0])?faces[1]:faces[0];
        const int s=sideOf(ids_[owner],key);
        auto curve=patches_[owner].edge(s);
        if (direction(ids_[owner],s).reversed()) curve=curve.reversed();
        const auto a=mesh.points[key[0]],b=mesh.points[key[1]];
        auto origin=origins_[owner];
        if (given.count(key)) {
            origin={};
            curve=given.at(key);
        } else if (reconcile && regions.features.count(key) && faces.size()==2) {
            origin=a;
            curve=line({},b-a,patches_[owner].degree());
        }
        if (curve.controls.size()<2 || !(norm(curve.controls.front()-(a-origin))<=tolerance_)
                || !(norm(curve.controls.back()-(b-origin))<=tolerance_))
            throw std::invalid_argument("Curve endpoints disagree with mesh");
        auto& world=edges_.emplace(key,curve).first->second;
        for(auto& q:world.controls) q=q+origin;
        world.controls.front()=a;
        world.controls.back()=b;
        for (int face:faces) {
            int side=sideOf(ids_[face],key);
            // 直接从曲线原点换到目标面原点，不经已舍入的全局控制点。
            auto local=curve;
            for(auto& q:local.controls) q=q+(origin-origins_[face]);
            local.controls.front()=a-origins_[face];
            local.controls.back()=b-origins_[face];
            if(direction(ids_[face],side).reversed()) local=local.reversed();
            auto& patch=patches_[face];
            if (!reconcile) {
                auto old=patch.edge(side);
                if (old.controls.size()!=local.controls.size()) throw std::invalid_argument("Unequal boundary degrees");
                for (std::size_t i=0;i<old.controls.size();++i)
                    if (!(norm(old.controls[i]-local.controls[i])<=tolerance_))
                        throw std::runtime_error("Inconsistent prescribed boundary traces");
            }
            patch.setEdge(side,local);
        }
    }
    for (const auto& patch:patches_) for (auto v:patch.controls())
        if (!std::isfinite(norm(v))) throw std::runtime_error("Non-finite control point");
    for (const auto& [key,edge]:mesh.edges) {
        if (regions.features.count(key)) continue;
        auto trace=[&,key=key](int face) {
            const int s=sideOf(ids_[face],key);
            return patches_[face].edgeNormals(s,direction(ids_[face],s).reversed());
        };
        try {
            maxJump_=std::max(maxJump_,normalJumpBound(trace(edge.faces[0]),trace(edge.faces[1]),limit));
        } catch (const std::exception& e) {
            throw std::runtime_error("Smooth edge "+std::to_string(key[0])+"-"+std::to_string(key[1])+
                " (normal jump limit "+std::to_string(limit)+" rad): "+e.what());
        }
    }
    // Bernstein patches lie inside the convex hull of the reconciled control net.
    for(std::size_t i=0;i<patches_.size();++i) {
        const auto& patch=patches_[i];
        auto lo=patch.controls().front(),hi=lo;
        for(auto q:patch.controls()) {
            lo={std::min(lo.x,q.x),std::min(lo.y,q.y),std::min(lo.z,q.z)};
            hi={std::max(hi.x,q.x),std::max(hi.y,q.y),std::max(hi.z,q.z)};
        }
        bounds_.push_back({lo+origins_[i],hi+origins_[i]});
    }
    order_.resize(bounds_.size());
    std::iota(order_.begin(),order_.end(),0);
    buildIndex(0,static_cast<int>(order_.size()));

}

int BoundaryRepresentation::buildIndex(int begin,int end) {
    auto box=bounds_[order_[begin]];
    for(int i=begin+1;i<end;++i) {
        const auto& b=bounds_[order_[i]];
        box.lo={std::min(box.lo.x,b.lo.x),std::min(box.lo.y,b.lo.y),std::min(box.lo.z,b.lo.z)};
        box.hi={std::max(box.hi.x,b.hi.x),std::max(box.hi.y,b.hi.y),std::max(box.hi.z,b.hi.z)};
    }
    const int id=static_cast<int>(nodes_.size());
    nodes_.push_back({box,begin,end});
    if(end-begin>8) {
        const Point span=box.hi-box.lo;
        const int axis=span.x>=span.y && span.x>=span.z?0:span.y>=span.z?1:2;
        const auto key=[&](int i) {
            const Point q=bounds_[i].lo+bounds_[i].hi;
            return std::make_pair(axis==0?q.x:axis==1?q.y:q.z,i);
        };
        const int mid=begin+(end-begin)/2;
        std::nth_element(order_.begin()+begin,order_.begin()+mid,order_.begin()+end,
                         [&](int a,int b){return key(a)<key(b);});
        nodes_[id].left=buildIndex(begin,mid);
        nodes_[id].right=buildIndex(mid,end);
    }
    return id;
}
} // namespace SF::Math::Geometry
