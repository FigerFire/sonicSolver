#pragma once
/// @file SF_fastSweeping.h
/// @brief 二维或三维正交张量网格上的一阶迎风 Eikonal 扫掠。
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
namespace SF::Math::Geometry {
/// @brief 同一固定网格上前一次收敛的离散解与种子标识，只供运动壁更新使用。
struct SweepHistory {
    std::array<std::vector<double>,3> grid;
    std::vector<double> previous;
    std::vector<unsigned char> seeds;
    std::size_t retained=0;
};
/// @param[in] axes 递增物理坐标，长度 1 表示非活动方向。
/// @param[in,out] d x 最快。有限非负值为固定距离，正无穷为未知。单位同 axes。
/// @param[in] periodic 周期轴含重复末节点，-1 表示无周期。此入口仅支持静态周期种子。
/// @return 达到绝对更新容差的轮数。缺种子、无效尺度或未收敛显式报错。
inline int fastSweeping(const std::array<std::vector<double>,3>& axes,std::vector<double>& d,
                        double tol,int limit=64,SweepHistory* history=nullptr,int periodic=-1) {
    std::array<int,3> n{},bit{};
    int directions=1;
    for(int a=0;a<3;++a) {
        n[a]=static_cast<int>(axes[a].size());
        if(n[a]<1) throw std::invalid_argument("Empty sweep axis");
        if(n[a]>1) {bit[a]=directions;directions*=2;}
        for(int i=0;i<n[a];++i)
            if(!std::isfinite(axes[a][i]) || (i && !(axes[a][i]>axes[a][i-1])))
                throw std::invalid_argument("Invalid rectilinear coordinates");
    }
    if(directions<4 || limit<1) throw std::invalid_argument("Need 2D or 3D grid and positive iteration limit");
    if(d.size()!=std::size_t(n[0])*n[1]*n[2] || !(tol>0.) || !std::isfinite(tol))
        throw std::invalid_argument("Invalid distance storage or tolerance");
    const double inf=std::numeric_limits<double>::infinity();
    std::vector<unsigned char> fixed(d.size());
    std::size_t count=0;
    for(std::size_t i=0;i<d.size();++i) {
        if(!(d[i]>=0.)) throw std::invalid_argument("Invalid seed");
        fixed[i]=d[i]!=inf;
        count+=fixed[i];
    }
    if(!count) throw std::invalid_argument("No distance seeds");
    const std::size_t stride[]={1,std::size_t(n[0]),std::size_t(n[0])*n[1]};
    if(periodic < -1 || periodic>2 || (periodic>=0 && (history || n[periodic]<4)))
        throw std::invalid_argument("Periodic sweep needs a stationary axis with at least three unique nodes");
    const auto duplicate=[&](std::size_t i) {
        return periodic>=0 && int(i/stride[periodic]%n[periodic])==n[periodic]-1;
    };
    if(periodic>=0) for(std::size_t i=0;i<d.size();++i) if(duplicate(i)) {
        const auto src=i-stride[periodic]*(n[periodic]-1);
        if(d[i]!=d[src]) throw std::invalid_argument("Periodic seeds disagree");
    }
    if(history && !history->previous.empty()) {
        const auto& old=history->previous;
        if(history->grid!=axes || old.size()!=d.size() || history->seeds.size()!=d.size())
            throw std::invalid_argument("Sweep history belongs to another grid");
        // A removed/increased source can affect only its old upwind dependents.
        // Include newly imposed values above the previous solution as well.
        std::vector<unsigned char> invalid(d.size());
        std::vector<std::size_t> queue;
        for(std::size_t i=0;i<d.size();++i)
            if((history->seeds[i] || fixed[i]) && d[i]>old[i]) {
                invalid[i]=1;queue.push_back(i);
            }
        for(std::size_t q=0;q<queue.size();++q) {
            const auto i=queue[q];
            for(int a=0;a<3;++a) for(int sign:{-1,1}) {
                int pos=int(i/stride[a]%n[a])+sign;
                if(pos<0 || pos>=n[a]) continue;
                auto j=sign>0?i+stride[a]:i-stride[a];
                if(!fixed[j] && !invalid[j] && old[j]>=old[i]) {
                    invalid[j]=1;queue.push_back(j);
                }
            }
        }
        history->retained=0;
        for(std::size_t i=0;i<d.size();++i) if(!fixed[i] && !invalid[i]) {
            d[i]=old[i];++history->retained;
        }
    }
    for(int round=1;round<=limit;++round) {
        double change=0.;
        for(int mask=0;mask<directions;++mask)
        for(int k=0;k<n[2];++k) for(int j=0;j<n[1];++j) for(int i=0;i<n[0];++i) {
            const int p[]={mask&bit[0]?n[0]-1-i:i,mask&bit[1]?n[1]-1-j:j,mask&bit[2]?n[2]-1-k:k};
            const auto id=p[0]+stride[1]*p[1]+stride[2]*p[2];
            if(fixed[id] || duplicate(id)) continue;
            // On a stretched grid the smaller neighbor need not give the
            // larger one-sided slope. Keep both until the local root is found.
            double v[3][2],h[3][2],lo=inf,hi=inf;
            for(int a=0;a<3;++a) for(int b=0;b<2;++b) {
                int q=p[a]+(b?1:-1);
                if(a==periodic && (q<0 || q==n[a]-1)) {
                    const auto jump=stride[a]*(n[a]-2);
                    v[a][b]=d[b?id-jump:id+jump];
                    h[a][b]=axes[a].back()-axes[a][n[a]-2];
                    lo=std::min(lo,v[a][b]);
                    hi=std::min(hi,v[a][b]+h[a][b]);
                    continue;
                }
                if(q<0 || q>=n[a]) {v[a][b]=inf;h[a][b]=1.;continue;}
                v[a][b]=d[b?id+stride[a]:id-stride[a]];
                h[a][b]=std::abs(axes[a][q]-axes[a][p[a]]);
                lo=std::min(lo,v[a][b]);
                hi=std::min(hi,v[a][b]+h[a][b]);
            }
            if(lo>=d[id]) continue;
            if(!std::isfinite(hi)) throw std::runtime_error("Invalid sweep bracket");
            bool symmetric=true;
            for(int a=0;a<3;++a)
                if(v[a][0]!=inf && v[a][1]!=inf && h[a][0]!=h[a][1]) symmetric=false;
            if(symmetric) {
                std::array<std::pair<double,double>,3> m;
                for(int a=0;a<3;++a) {
                    const int b=v[a][1]<v[a][0];
                    m[a]={v[a][b],h[a][b]};
                }
                std::sort(m.begin(),m.end());
                double A=0.,B=0.,C=-1.,u=inf;
                for(auto [value,width]:m) {
                    if(u<=value) break;
                    const double w=1./(width*width),s=value-lo;
                    A+=w;B+=w*s;C+=w*s*s;
                    u=lo+(B+std::sqrt(B*B-A*C))/A;
                    if(!std::isfinite(u)) throw std::runtime_error("Invalid Eikonal root");
                }
                lo=hi=u;
            }
            for(int iter=0;iter<64 && hi-lo>tol*.125;++iter) {
                double mid=lo+(hi-lo)*.5;
                if(mid==lo || mid==hi) break;
                double sum=0.;
                for(int a=0;a<3;++a) {
                    const double grad=std::max({0.,(mid-v[a][0])/h[a][0],(mid-v[a][1])/h[a][1]});
                    sum+=grad*grad;
                }
                if(sum<1.) lo=mid; else hi=mid;
            }
            if(hi-lo>tol) throw std::runtime_error("Eikonal tolerance below local resolution");
            const double u=hi;
            if(u<d[id]) {change=std::max(change,d[id]-u);d[id]=u;}
        }
        if(periodic>=0) for(std::size_t i=0;i<d.size();++i) if(duplicate(i))
            d[i]=d[i-stride[periodic]*(n[periodic]-1)];
        if(change<=tol && std::find(d.begin(),d.end(),inf)==d.end()) {
            if(history) {
                history->grid=axes;history->previous=d;history->seeds=std::move(fixed);
            }
            return round;
        }
    }
    throw std::runtime_error("Eikonal sweeping did not converge");
}
/// @brief 等距网格入口，h 按轴给定，单层轴不参与传播。
inline int fastSweeping(std::array<int,3> n,std::array<double,3> h,std::vector<double>& d,double tol) {
    std::array<std::vector<double>,3> axes;
    for(int a=0;a<3;++a) for(int i=0;i<n[a];++i) axes[a].push_back(i*h[a]);
    return fastSweeping(axes,d,tol);
}
}
