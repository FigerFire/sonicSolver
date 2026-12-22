/// @file wallKernel.cpp
/// @brief 直接验证生产壁面投影的相容条件、总次再现、曲壁加密和失败行为。
#include "solver/boundary/reconstruction/ILW/SF_wallPolynomial.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace SF::Boundary::ILW;

void require(bool ok,const char* why) { if (!ok) throw std::runtime_error(why); }
double error(WallValues a,WallValues b) {
    return std::max({std::abs(a.tangent-b.tangent),std::abs(a.normal-b.normal),
        std::abs(a.span-b.span),std::abs(a.pressure-b.pressure),std::abs(a.temperature-b.temperature)});
}
template<class F> void reject(const char* expected,F fn) {
    try { fn(); } catch (const std::runtime_error& e) {
        if (std::string(e.what()).find(expected)==std::string::npos) throw;
        std::cout<<"rejected "<<e.what()<<'\n';
        return;
    }
    throw std::runtime_error("Expected rejection");
}
struct Fit {
    std::vector<WallPoint> donors;
    WallProjection weights;
    WallPoint target;
    double L;
    Fit(int order,double h,double K,WallPoint g,double mu=1.,double z=3.) : target(g),L((order+2)*h) {
        const int r=order+2;
        for(int i=-r;i<=r;++i) for(int j=0;j<=r;++j) {
            const double x=(i+.13)*h,y=(j+.37)*h;
            if(y>K*x*x/2) donors.push_back({x/L,y/L});
        }
        weights=wallProjection(order,L,mu,z,{0.,0.,K*L/2},donors,{g.x/L,g.y/L});
    }
    template<class F> WallValues apply(F fn) const {
        std::vector<WallValues> input;
        for(auto p:donors) input.push_back(fn(p.x*L,p.y*L));
        return weights.evaluate(input);
    }
    template<class F> double compare(F fn) const { return error(apply(fn),fn(target.x,target.y)); }
};

int main() {
    std::cout<<std::setprecision(12);
    const auto poiseuille=[](double x,double y){return WallValues{y-y*y,0.,0.,5.-2.*x,3.};};
    const auto stokes=[](double x,double y){return WallValues{x*y,-.5*y*y,0.,5.-y,3.};};
    for (int order=1;order<=5;++order) {
        Fit flat(order,.1,0.,{0.,-.1});
        const auto u=flat.apply(poiseuille), p=flat.apply(stokes);
        std::cout<<"order "<<order<<" uG "<<u.tangent<<" pG "<<p.pressure
                 <<" |CZ| "<<flat.weights.constraintError<<" |WAZ-BZ| "<<flat.weights.reproductionError
                 <<" gain "<<flat.weights.amplification<<'\n';
        require(flat.compare(poiseuille)<2.e-10 && flat.compare(stokes)<2.e-10,"Quadratic compatibility");
        const int m=order+1;
        const auto highest=[&](double x,double y){
            return WallValues{std::pow(x,m-1)*y,std::pow(y,m),std::pow(x,m-1)*y,
                5.+std::pow(x,m-2)*y*(m-1)/3.+(m==2?8.*y/3.:0.),3.+std::pow(y,m)};
        };
        Fit degree(order,.1,0.,{.07,-.19});
        const double high=degree.compare(highest);
        require(high<1.e-9,"Highest flat polynomial degree");
        const double k=-.65;
        const auto curve=[&](double x,double y) {
            const double d=y-k*x*x/2.;
            const double T=3.+x+k*x*y-(order>=2?k*k*x*x*x/6.:0.);
            return WallValues{d,0.,0.,5.-4./3.*k*x,T};
        };
        Fit curved(order,.1,k,{-.043,-.23});
        const double exact=curved.compare(curve);
        std::cout<<"degree "<<m<<" flat "<<high<<" parabolic "<<exact<<'\n';
        require(exact<1.e-9,"Curve graph or T_xy");
        for (double amplitude:{1.,512.}) {
            std::cout<<"amplitude "<<amplitude<<'\n';
            const auto smooth=[&](double x,double y) {
                const double d=y-k*x*x/2., c=amplitude*std::exp(.6*x-1.7*y);
                return WallValues{d+d*d*d*c,.7*d*d*d*c,-.3*d*d*d*c,
                    5.-4./3.*k*x+d*d*c,3.+x+k*x*y-k*k*x*x*x/6.+.8*d*d*c};
            };
            double previous=0.,rate=0.;
            for(double h:{.08,.04,.02,.01,.005,.0025,.00125}) {
                if (amplitude>1. && h>.02) continue;
                double value=0.;
                for (double offset:{-.63,-1.63,-2.63}) {
                    Fit test(order,h,k,{.35*h,offset*h});
                    value=std::max(value,test.compare(smooth));
                    if (order==5 && offset==-2.63) {
                        const auto a=test.apply(smooth),b=smooth(.35*h,offset*h);
                        std::cout<<"components "<<h<<" "<<a.tangent-b.tangent<<" "<<a.normal-b.normal<<" "<<a.span-b.span
                                <<" "<<a.pressure-b.pressure<<" "<<a.temperature-b.temperature<<'\n';
                    }
                }
                require(std::isfinite(value),"Non-finite error");
                if (previous>0.) rate=std::log2(previous/value);
                std::cout<<"curve "<<order<<" h "<<h<<" maxabs "<<value<<" rate "<<rate<<'\n';
                if (amplitude==512. && h==.0025) require(std::isfinite(rate) && rate>order+1.6,"Curved ghost convergence above round-off");
                previous=value;
            }
        }
    }
    reject("invalid order",[]{ Fit flat(0,.1,0.,{0.,-.1}); });
    reject("invalid order",[]{ Fit flat(6,.1,0.,{0.,-.1}); });
    reject("numerical rank",[]{ wallProjection(5,1.,1.,1.,{},std::vector<WallPoint>(60,{.1,.2}),{}); });
    reject("non-positive/non-finite p,T",[]{ Fit flat(3,.1,0.,{0.,-.1});flat.apply([](double,double y){return WallValues{0.,0.,0.,1.,.001+10*y*y*y};}); });
}
