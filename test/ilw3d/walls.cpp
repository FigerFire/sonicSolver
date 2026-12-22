/// @file walls.cpp
/// @brief 3D instantaneous no-slip/adiabatic data on a plane and a sphere. SI-like scaled units.
#include "wallExact.h"

int main() {
    std::cout<<std::setprecision(12)<<std::unitbuf;
    int bad=0;
    for(bool sphere:{false,true}) for(int r=1;r<=5;++r) {
        const auto shape=sphere ? AnalyticSurface::sphere({0,-R,0},R) : AnalyticSurface::plane({},{0,1,0});
        const int radius=r+3;
        double previous=0.;
        for(double h:{.04,.02,.01,.005,.0025}) {
            const double L=h*radius;
            const auto wall=shape.jet({},{0,.37*h,0},L,r+1);
            std::vector<SpacePoint> donors;
            std::vector<WallValues> data;
            for(int i=-radius;i<=radius;++i) for(int j=0;j<radius;++j) for(int k=-radius;k<=radius;++k) {
                Point x=h*Point{double(i),j+.37,double(k)};
                donors.push_back({x.x/L,x.y/L,x.z/L});
                data.push_back(exact(x,sphere));
            }
            const auto now=std::chrono::steady_clock::now();
            Point target=h*Point{.31,-1.63,-.43};
            const auto w=jointProjection(r,mu,3.,{wall},{{}},donors,{target.x/L,target.y/L,target.z/L});
            const auto p=w.evaluate(data),q=exact(target,sphere);
            const double u=std::max({std::abs(p.tangent-q.tangent),std::abs(p.normal-q.normal),std::abs(p.span-q.span)});
            const double pressure=std::abs(p.pressure-q.pressure),T=std::abs(p.temperature-q.temperature);
            const double err=std::max({u,pressure,T}),order=previous ? std::log2(previous/err) : 0.;
            std::cout<<"sphere "<<sphere<<" r "<<r<<" h "<<h<<" donors "<<donors.size()
                     <<" U "<<u<<" p "<<pressure<<" T "<<T<<" max "<<err<<" observed "<<order
                     <<" gain "<<w.amplification<<" C "<<w.constraintError<<" repro "<<w.reproductionError
                     <<" seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-now).count()<<'\n';
            if(!std::isfinite(err) || (h==.0025 && !(order>r+1.6))) ++bad;
            previous=err;
        }
    }
    return bad?1:0;
}
