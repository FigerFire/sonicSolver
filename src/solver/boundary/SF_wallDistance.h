#pragma once
/// @file SF_wallDistance.h
/// @brief 在同一正交张量网格上组合普通壁面和浸入壁面，发布唯一的物理节点壁距。
#include "core/config/SF_configTypes.h"
#include "core/field/SF_field.h"
#include "core/mesh/SF_dimension.h"
#include "core/interfaces/SF_log.h"
#include "methods/math/geometry/SF_fastSweeping.h"
#include <set>

namespace SF::Boundary {
/// @brief 输入块须完整覆盖单一区域。所有块共享同一坐标索引，重复节点复制同一计算值。
/// @param[in,out] fields 只写物理节点 wallDistance，若选用 IBM，进入前必须已发布本时刻几何距离或窄带种子。
inline void publishWallDistance(const std::vector<Field*>& fields,const FDM::WallDistanceConfig& c,
                                Math::Geometry::SweepHistory* history=nullptr) {
    if(!c.requested) return;
    if(fields.empty() || (c.immersed && fields.size()!=1))
        throw std::invalid_argument("Immersed distance needs one complete serial patch");
    using Coord=std::array<double,3>;
    using Index=std::array<int,3>;
    std::array<std::vector<double>,3> axes;
    const auto xyz=[](const Field& f,int i,int j,int k) {
        return Coord{f.X(i,j,k),f.Y(i,j,k),f.Z(i,j,k)};
    };
    for(auto* f:fields) {
        int g=f->NG();
        const int n[]={f->NX(),f->NY(),f->NZ()};
        for(int a=0;a<3;++a) for(int l=0;l<n[a];++l) {
            Index p{g,g,g};p[a]+=l;
            double v=xyz(*f,p[0],p[1],p[2])[a];
            if(!std::isfinite(v)) throw std::runtime_error("Invalid grid coordinate");
            axes[a].push_back(v);
        }
    }
    Index n{};
    double h=0.;
    std::size_t count=1,total=0;
    for(auto* f:fields) total+=std::size_t(f->NX())*f->NY()*f->NZ();
    for(int a=0;a<3;++a) {
        auto& v=axes[a];
        std::sort(v.begin(),v.end());
        v.erase(std::unique(v.begin(),v.end()),v.end());
        if(!Math::isDirectionActiveIndex(a)) v.resize(1);
        n[a]=int(v.size());
        if(!n[a] || (Math::isDirectionActiveIndex(a) && n[a]<2) || count>total/n[a])
            throw std::runtime_error("Wall distance requires one complete rectilinear grid");
        count*=n[a];
        for(int l=1;l<n[a];++l) h=std::max(h,v[l]-v[l-1]);
    }
    const auto index=[&](Coord x) {
        Index p{};
        for(int a=0;a<3;++a) if(n[a]>1) {
            const auto& v=axes[a];
            auto it=std::lower_bound(v.begin(),v.end(),x[a]);
            if(it==v.end() || (it!=v.begin() && x[a]-it[-1]<*it-x[a])) --it;
            if(!std::isfinite(x[a]) || std::abs(*it-x[a])>128*std::numeric_limits<double>::epsilon()*
               std::max({h,std::abs(v.front()),std::abs(v.back())}))
                throw std::runtime_error("Non-rectilinear wall distance grid");
            p[a]=int(it-v.begin());
        }
        return p;
    };
    const auto id=[&](Index p){return p[0]+std::size_t(n[0])*(p[1]+std::size_t(n[1])*p[2]);};
    struct Rectangle {Index lo,hi;};
    std::vector<Rectangle> walls;
    const int periodic=fields.front()->periodic.axis;
    for(const auto& name:c.patches) {
        std::set<Index> patch;
        for(auto* f:fields) {
            const auto& sets=f->getAllSets();
            const auto it=sets.find(name);
            if(it==sets.end()) continue;
            for(int cell:it->second) {
                int i,j,k;f->getIJK(cell,i,j,k);
                int g=f->NG();
                if(i<g||j<g||k<g||i>=g+f->NX()||j>=g+f->NY()||k>=g+f->NZ()) continue;
                patch.insert(index(xyz(*f,i,j,k)));
            }
        }
        if(patch.empty()) throw std::runtime_error("Empty wall patch "+name);
        std::set<Index> accounted;
        for(int a=0;a<3;++a) if(n[a]>1) for(int side:{0,n[a]-1}) {
            Index lo=n,hi{};
            std::size_t found=0,expected=1;
            for(auto p:patch) if(p[a]==side) {
                ++found;
                for(int b=0;b<3;++b) {lo[b]=std::min(lo[b],p[b]);hi[b]=std::max(hi[b],p[b]);}
            }
            if(!found) continue;
            for(int b=0;b<3;++b) {
                if(b!=a && n[b]>1 && hi[b]==lo[b]) expected=0;
                expected*=hi[b]-lo[b]+1;
            }
            if(expected!=found) continue;
            if(periodic>=0 && (a==periodic || lo[periodic]!=0 || hi[periodic]!=n[periodic]-1))
                throw std::invalid_argument("Physical walls must span the full periodic axis");
            walls.push_back({lo,hi});
            for(auto p:patch) if(p[a]==side) accounted.insert(p);
        }
        if(accounted.size()!=patch.size()) throw std::runtime_error("Expected rectangular exterior wall faces: "+name);
    }
    const double inf=std::numeric_limits<double>::infinity();
    std::vector<double> d(count,inf);
    std::vector<unsigned char> seen(count);
    auto each=[&](auto visit) {
        for(auto* f:fields) {
            const int g=f->NG();
            for(int k=g;k<g+f->NZ();++k) for(int j=g;j<g+f->NY();++j) for(int i=g;i<g+f->NX();++i)
                visit(*f,i,j,k,index(xyz(*f,i,j,k)));
        }
    };
    each([&](Field& f,int i,int j,int k,Index p){
        double dist=c.immersed?f.wallDistance(i,j,k):inf;
        if(!(dist>=0.)) throw std::runtime_error("Missing immersed wall distance");
        for(auto box:walls) {
            double r2=0.;
            for(int a=0;a<3;++a) {
                double offset=axes[a][p[a]]-axes[a][std::clamp(p[a],box.lo[a],box.hi[a])];
                r2+=offset*offset;
            }
            dist=std::min(dist,std::sqrt(r2));
        }
        auto l=id(p);
        if(c.sweep && dist>c.band*h+c.tolerance) dist=inf;
        if(seen[l] && d[l]!=dist) throw std::runtime_error("Conflicting wall seed on shared node");
        seen[l]=1;d[l]=dist;
    });
    if(std::find(seen.begin(),seen.end(),0)!=seen.end()) throw std::runtime_error("Incomplete wall distance domain");
    if(c.sweep) {
        broadcast("Wall distance seeds: ",std::count_if(d.begin(),d.end(),[](double x){return std::isfinite(x);}));
        broadcast("Eikonal sweep cycles: ",Math::Geometry::fastSweeping(axes,d,c.tolerance,c.iterations,history,periodic));
        if(history) broadcast("Retained distance upper bounds: ",history->retained);
    }
    for(double value:d) if(!std::isfinite(value)) throw std::runtime_error("Invalid wall distance");
    each([&](Field& f,int i,int j,int k,Index p){f.setWallDistance(i,j,k,d[id(p)]);});
    for(auto* f:fields) f->periodic.copy([&](auto a,auto b){
        if(f->isCommunicationHalo(b[0],b[1],b[2]))
            f->setWallDistance(b[0],b[1],b[2],f->wallDistance(a[0],a[1],a[2]));
    });
}
}
