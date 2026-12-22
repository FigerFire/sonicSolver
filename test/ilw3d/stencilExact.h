#pragma once
/// @file stencilExact.h
/// @brief Exact manufactured velocity, temperature and divergence at any point.
#include "wallExact.h"
using Flux=std::array<double,4>;
using Index=std::array<int,3>;
using SF::Viscous::ViscousSample;

// A separately measurable degree-seven defect leaves the wall, its first
// derivatives and the three momentum compatibility conditions unchanged.
constexpr Point extra{128.,-64.,96.};
constexpr double thermal=128.;
WallValues manufactured(Point x,bool sphere) {
    auto state=exact(x,sphere);
    const double d=x.y+(sphere ? .5*norm2(x)/R:0.),d7=std::pow(d,7);
    state.tangent+=extra.x*d7;
    state.normal+=extra.y*d7;
    state.span+=extra.z*d7;
    state.temperature+=thermal*d7;
    return state;
}

// Independent analytic divergence for constant transport.
Flux analytic(Point x,bool sphere) {
    const double b=sphere ? 1./R:0.,d=x.y+.5*b*norm2(x);
    const Point g=Point{0,1,0}+b*x;
    const auto B=[&](Point k){return 2*norm2(g)+6*b*d+4*d*dot(g,k)+d*d*norm2(k);};
    const double E=std::exp(dot(slope,x));
    const auto gradB=(10*b+4*dot(g,slope)+2*d*norm2(slope))*g+4*d*b*slope;
    const double dx=7*std::pow(d,6),dd=42*std::pow(d,5),lap=dd*norm2(g)+3*b*dx;
    const Point divGrad=dd*dot(extra,g)*g+(b*dx)*extra;
    const auto force=(4./3*mu*E)*(gradB+B(slope)*slope)+mu*(lap*extra+(1./3)*divGrad);
    const auto u=E*(2*d*g+d*d*slope)+std::pow(d,7)*extra;
    const double a[]={g.x,g.y,g.z},k[]={slope.x,slope.y,slope.z},v[]={extra.x,extra.y,extra.z};
    double square=0.;
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        const double H=E*(2*a[i]*a[j]+2*d*b*(i==j)+2*d*(a[i]*k[j]+a[j]*k[i])+d*d*k[i]*k[j])
            +.5*dx*(v[i]*a[j]+v[j]*a[i]);
        square+=H*H;
    }
    const Point temp{-.7,2.1,1.7};
    const double heat=kappa*(std::exp(dot(temp,x))*B(temp)+thermal*lap);
    const double div=E*B(slope)+dx*dot(extra,g);
    return {force.x,force.y,force.z,dot(force,u)+2*mu*(square-div*div/3)+heat};
}

