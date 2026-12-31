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

/// @brief 由一对跨面端点和同跨距的切向速度样本求未加权牵引及能流密度。
/// @param[in] n,h 活动正轴和均匀格距 [m]。空方向格距为 0。
/// @param[in] s,l 端点相距 s 格，左端点与本面左节点相差 l 格。
/// @return 三个牵引分量 [Pa] 及应力功加导热通量 [W/m²]。不含面面积与六阶组合权。
template<class Read>
inline std::array<double,4> central6Pair(int n,const std::array<double,3>& h,int s,int l,const Read& read) {
    Math::Vector3 normal{};
    normal[n]=1.;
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
    return {traction[0],traction[1],traction[2],dot((a.velocity+b.velocity)*.5,traction)
            +.5*(a.kappa+b.kappa)*(b.temperature-a.temperature)*inv};
}

/// @brief 同一对节点跨过 s 张面，每面分配 1/s。权重消去 s² 和 s⁴ 项，累加次序与跨面点对枚举一致。
template<class Pair>
inline std::array<double,4> central6Flux(const Pair& pair) {
    constexpr double weight[]={0.,1.5,-.6,.1};
    std::array<double,4> result{};
    central6Pairs([&](int s,int l) {
        const auto f=pair(s,l);
        const double scale=weight[s]/s;
        for(int c=0;c<4;++c)result[c]+=scale*f[c];
    });
    return result;
}

/// @brief 单面独立取样。分侧闭合和独立求值时同一坐标允许具有不同的虚拟状态。
template<class Read>
inline std::array<double,4> central6Face(int n,const std::array<double,3>& h,const Read& read) {
    return central6Flux([&](int s,int l){return central6Pair(n,h,s,l,read);});
}

/// @brief 一条正向网格线上同一阶段、同一物性版本的六阶样本和点对暂存。
/// @details 外层和分区副本须先发布。不同方向、网格线、阶段或虚拟读点侧不可共享。
///          每次只保留六个法向位置及其切向样本。非持有面可跳过，按绝对格号确认命中。
class Central6Line {
    struct Sample {
        int position=-1;
        ViscousSample value;
    };
    struct Pair {
        int position=-1;
        std::array<double,4> value;
    };
    // 每个端点及两个横轴分别沿 ±1、±2、±3 的移动。标签精确区分六格环绕。
    std::array<std::array<Sample,13>,6> samples_;
    std::array<std::array<Pair,3>,3> pairs_;

public:
    /// @param[in] i 本面左节点含外层的法向下标，至少为 2。
    /// @param[in] read 只读本阶段真实场或相同物理延拓，输入为法向相对偏移、横轴和横移格数。
    /// @return 与独立单面相同的通量密度，暂存只在本对象内有效。
    template<class Read>
    std::array<double,4> face(int i,int n,const std::array<double,3>& h,const Read& read) {
        const auto sample=[&](int offset,int tangent,int shift) -> const ViscousSample& {
            const int position=i+offset;
            const int slot=shift==0 ? 0 : (tangent==(n+1)%3 ? 0 : 6)+(shift<0 ? -shift : shift+3);
            auto& item=samples_[position%6][slot];
            if(item.position!=position) {
                item.value=read(offset,tangent,shift);
                item.position=position;
            }
            return item.value;
        };
        return central6Flux([&](int s,int l) {
            const int position=i+l;
            auto& pair=pairs_[s-1][position%3];
            if(pair.position!=position) {
                pair.value=central6Pair(n,h,s,l,sample);
                pair.position=position;
            }
            return pair.value;
        });
    }
};
}
