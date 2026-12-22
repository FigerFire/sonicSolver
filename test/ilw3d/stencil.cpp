/// @file stencil.cpp
/// @brief Compare the three Cartesian Central6 divergences at a first fluid point to analytic viscous RHS.
#include "stencilExact.h"

int main() {
    std::cout<<std::setprecision(12)<<std::unitbuf;
    int bad=0;
    for(bool sphere:{false,true}) for(int r=1;r<=5;++r) {
        const auto shape=sphere ? AnalyticSurface::sphere({0,-R,0},R) : AnalyticSurface::plane({},{0,1,0});
        const int radius=r+3;
        double previous=0.;
        for(double h:{.04,.02,.01,.005,.0025}) {
            const Point first{0,.37*h,0};
            const double L=h*radius;
            const auto reference=analytic(first,sphere);
            std::map<Index,WallValues> cache;
            const auto value=[&](Index at,bool ghost){
                const auto p=first+h*Point{double(at[0]),double(at[1]),double(at[2])};
                if(!ghost || shape.signedDistance(p)>0.) return manufactured(p,sphere);
                auto found=cache.find(at);
                if(found!=cache.end()) return found->second;
                const auto hits=shape.intersections(first,p);
                if(hits.size()!=1) throw std::runtime_error("Ambiguous crossing");
                const auto wall=shape.jet(first+hits[0]*(p-first),first,L,r+1);
                const auto anchor=wall.frame.origin;
                const auto scaled=[&](Point x){
                    auto z=(x-anchor)/L;
                    return SpacePoint{z.x,z.y,z.z};
                };
                std::vector<SpacePoint> donors;
                std::vector<WallValues> data;
                for(int i=-radius;i<=radius;++i) for(int j=0;j<radius;++j) for(int k=-radius;k<=radius;++k) {
                    const auto x=first+h*Point{double(i),double(j),double(k)};
                    if(dot(x-anchor,wall.frame.y)<=0.) continue;
                    donors.push_back(scaled(x));
                    data.push_back(manufactured(x,sphere));
                }
                const auto w=jointProjection(r,mu,3.,{wall},{{}},donors,scaled(p));
                return cache[at]=w.evaluate(data);
            };
            auto evaluate=[&](bool ghost){
                Flux total{};
                for(int n=0;n<3;++n) for(int side:{-1,1}) {
                    auto flux=SF::Viscous::central6Face(n,{h,h,h},[&](int offset,int tangent,int shift){
                        Index at{};
                        at[n]=offset+(side<0?-1:0);
                        at[tangent]+=shift;
                        const auto z=value(at,ghost);
                        return ViscousSample{{z.tangent,z.normal,z.span},z.temperature,mu,kappa};
                    });
                    for(int i=0;i<4;++i) total[i]+=side*flux[i]/h;
                }
                return total;
            };
            const auto plain=evaluate(false),closed=evaluate(true);
            double u=0.,e=0.,base=0.;
            for(int i=0;i<4;++i) {
                if(!std::isfinite(closed[i]) || !std::isfinite(plain[i])) throw std::runtime_error("Nonfinite RHS");
                base=std::max(base,std::abs(plain[i]-reference[i]));
                if(i==3) e=std::abs(closed[i]-reference[i]);
                else u=std::max(u,std::abs(closed[i]-reference[i]));
            }
            const double err=std::max(u,e),order=previous ? std::log2(previous/err) : 0.;
            std::cout<<"sphere "<<sphere<<" r "<<r<<" h "<<h<<" slots "<<cache.size()<<" uncut "<<base
                     <<" momentum "<<u<<" energy "<<e<<" max "<<err<<" observed "<<order<<'\n';
            if(cache.empty() || (h==.0025 && !(order>r-.35 && err<previous))) ++bad;
            previous=err;
        }
    }
    return bad?1:0;
}
