/// @file surface.cpp
/// @brief 检查两切向耦合、壁温、法向梯度与三维局部延拓阶数。
#include "solver/boundary/reconstruction/ILW/SF_wallPolynomial.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
using namespace SF::Boundary::ILW;
using Thermal=SF::FDM::WallTemperature;

double error(WallValues a,WallValues b) {
    return std::max({std::abs(a.tangent-b.tangent),std::abs(a.normal-b.normal),
        std::abs(a.span-b.span),std::abs(a.pressure-b.pressure),std::abs(a.temperature-b.temperature)});
}

int main() {
    std::cout<<std::setprecision(12)<<std::unitbuf;
    constexpr double mu=.12,a=.3,b=-.8;
    for(int r=1;r<=5;++r) {
        const int m=r+1;
        double previous=0.;
        for(auto thermal:{Thermal{},Thermal{Thermal::Law::FixedValue,3.},
                          Thermal{Thermal::Law::FixedGradient,-.41}}) {
            std::vector<SpacePoint> donors;
            const double scale=m+1.;
            for(int i=-m;i<=m;++i) for(int j=0;j<=m;++j) for(int k=-m;k<=m;++k)
                donors.push_back({(i+.13)/scale,(j+.37)/scale,(k-.17)/scale});
            const SpacePoint goal{.41/scale,-1.63/scale,-.25/scale};
            const double h=.05,L=scale*h;
            const auto polynomial=[&](SpacePoint p) {
                const double x=L*p[0],y=L*p[1],z=L*p[2];
                const double T=3.+.24*y*y+(thermal.law==Thermal::Law::FixedValue?0.:.05*z+.13*x)
                    +(thermal.law==Thermal::Law::FixedGradient?thermal.value*y:0.);
                return WallValues{(a*x+.21*z)*y,-.5*(a+b)*y*y,(b*z-.34*x)*y,5.-mu*(a+b)*y,T};
            };
            const auto weights=surfaceProjection(r,L,mu,3.,{},donors,goal,thermal);
            std::vector<WallValues> data;
            for(auto p:donors) data.push_back(polynomial(p));
            const double err=error(weights.evaluate(data),polynomial(goal));
            std::cout<<"3D order "<<r<<" law "<<int(thermal.law)<<" donors "<<donors.size()
                     <<" error "<<err<<" gain "<<weights.amplification<<'\n';
            if(!(err<1.e-9)) throw std::runtime_error("3D wall law");
            if(thermal.law!=Thermal::Law::FixedValue) continue;
            // Scaled coordinates and L are held fixed. The thermal block is independent of mu/L.
            for(double step:{.08,.04,.02,.01,.005}) {
                auto T=[&](SpacePoint p) {
                    const double l=step*scale;
                    return 3.+p[1]*l*std::exp(l*(.4*p[0]-1.7*p[1]+.9*p[2]));
                };
                for(std::size_t j=0;j<data.size();++j) data[j].temperature=T(donors[j]);
                const double diff=std::abs(weights.evaluate(data).temperature-T(goal));
                const double rate=previous?std::log2(previous/diff):0.;
                std::cout<<"thermal order "<<r<<" h "<<step<<" error "<<diff<<" rate "<<rate<<'\n';
                if(step==.005 && !(rate>r+1.5 && std::isfinite(rate))) throw std::runtime_error("3D thermal rate");
                previous=diff;
            }
        }
        // Both normal orientations use coordinates into the reader's fluid.
        for(double gradient:{-.41,.41}) {
            std::vector<WallPoint> donors2;
            std::vector<WallValues> vals;
            for(int i=-m;i<=m;++i) for(int j=0;j<=m;++j) {
                const double x=(i+.13)/(m+1.),y=(j+.37)/(m+1.);
                donors2.push_back({x,y});
                vals.push_back({0.,0.,0.,5.,3.+gradient*.3*y+.1*x+.2*y*y});
            }
            const auto w=wallProjection(r,.3,mu,3.,{},donors2,{.31,-.27},{Thermal::Law::FixedGradient,gradient});
            const double err=std::abs(w.evaluate(vals).temperature-(3.-gradient*.3*.27+.031+.2*.27*.27));
            std::cout<<"2D order "<<r<<" gradient "<<gradient<<" error "<<err<<'\n';
            if(!(err<1.e-10)) throw std::runtime_error("2D gradient");
        }
    }
}
