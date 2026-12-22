/// @file manufactured.cpp
/// @brief Compare production Cartesian face differences to analytic variable-property NS terms.
#include "solver/discretization/diffusion/SF_viscousCentral6.h"
#include <iostream>
#include <iomanip>
#include <algorithm>
using namespace SF;
int main(int argc,char**) {
    const double bWave=argc>1?2.:1.;
    const double norm2=1+bWave*bWave;
    std::array<double,5> prev{};
    for(int N:{16,32,64,128}) {
        const double h=2*std::acos(-1.)/N;
        std::array<double,5> err{};
        for(int i=0;i<N;++i)for(int j=0;j<N;++j) {
            double x=(i+bWave*j)*h,c=cos(x),s=sin(x);
            Math::Vector3 r{1,bWave,0},u{s,c,s},v{c,-s,c};
            double mu=2+.1*s;
            auto A=v*norm2+r*((c-bWave*s)/3);
            auto div=A*(.1*c)-(u*norm2+r*((s+bWave*c)/3))*mu;
            double heat=norm2*(-.2*s*c-(3+.2*c)*s);
            double exact[]={div.x,div.y,div.z,dot(v,A)*mu+dot(u,div)+heat,heat};
            double out[5]={};
            for(int n=0;n<2;++n)for(int side:{-1,0})for(int onlyHeat:{0,1}) {
                auto flux=Viscous::central6Face(n,{h,h,0},[&](int a,int t,int b) {
                    double y=x+((side+a)*r[n]+b*r[t])*h;
                    return Viscous::ViscousSample{onlyHeat?Math::Vector3{}:Math::Vector3{sin(y),cos(y),sin(y)},3+sin(y),2+.1*sin(y),3+.2*cos(y)};
                });
                if(onlyHeat)out[4]+=(side?-1:1)*flux[3]/h;
                else for(int m=0;m<4;++m)out[m]+=(side?-1:1)*flux[m]/h;
            }
            for(int m=0;m<5;++m) {
                if(!std::isfinite(out[m]))return 1;
                err[m]=std::max(err[m],std::abs(out[m]-exact[m]));
            }
        }
        std::cout<<std::setprecision(10)<<N;
        for(int m=0;m<5;++m) {
            std::cout<<" "<<err[m]<<" "<<(prev[m]?log2(prev[m]/err[m]):0);
            if(N>=64 && !(prev[m]>32*err[m]))return 2;
        }
        std::cout<<std::endl;
        prev=err;
    }
}
