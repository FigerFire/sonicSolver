#pragma once
/// @file SF_viscousCentral6.h
/// @brief Cartesian conservative Newtonian traction, stress work and Fourier heat flux.
#include "methods/math/SF_newtonian.h"
#include <array>
#include <cmath>
#include <stdexcept>

namespace SF::Viscous {
struct ViscousSample {
    Math::Vector3 velocity;
    double temperature,mu,kappa;
};

/// @brief 绑定支撑和实际通量共用跨过该面的节点对，s 同时给出横向偏移。
template<class Pair>
inline void central6Pairs(const Pair& pair) {
    for(int s=1;s<=3;++s) for(int l=1-s;l<=0;++l) pair(s,l);
}

/// @brief 登记节点对本身和横向速度梯度的偏轴读取。
template<class Add>
inline void central6Support(const Add& add) {
    central6Pairs([&](int stride,int left) {
        for (int offset:{left,left+stride})
            for (int shift:{-stride,0,stride}) add(offset,shift);
    });
}

/// Return flux per unit area between node 0 and +1 along axis n.
/// read(normal offset, transverse axis, transverse offset) borrows the
/// published stage, including radius-three edge halos. Inactive h entries are zero.
template<class Read>
std::array<double,4> central6Face(int n,const std::array<double,3>& h,const Read& read) {
    std::array<double,4> result{};
    Math::Vector3 normal{};
    normal[n]=1.;
    // Each stride-s centered difference contributes s pairs crossing this
    // face. Their divergence telescopes. Richardson weights cancel s² and s⁴.
    constexpr double weight[]={0.,1.5,-.6,.1};
    central6Pairs([&](int s,int l) {
        const auto a=read(l,n,0),b=read(l+s,n,0);
        const double inv=1./(s*h[n]);
        Math::Tensor3 grad{};
        for(int t=0;t<3;++t) {
            if(h[t]==0.)continue;
            Math::Vector3 du;
            if(t==n)du=(b.velocity-a.velocity)*inv;
            else du=((read(l,t,s).velocity-read(l,t,-s).velocity)
                    +(read(l+s,t,s).velocity-read(l+s,t,-s).velocity))/(4.*s*h[t]);
            for(int c=0;c<3;++c)grad[c][t]=du[c];
        }
        const auto stress=Constitutive::Newtonian::stress(.5*(a.mu+b.mu),grad);
        const auto traction=Constitutive::Newtonian::traction(stress,normal);
        const double scale=weight[s]/s;
        for(int c=0;c<3;++c)result[c]+=scale*traction[c];
        result[3]+=scale*(dot((a.velocity+b.velocity)*.5,traction)
            +.5*(a.kappa+b.kappa)*(b.temperature-a.temperature)*inv);
    });
    return result;
}
}
