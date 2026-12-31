#pragma once
/// @file SF_cosineSection.h
/// @brief 按余弦图形与水平边的交点分段，积分矩形中上方与下方的面积。
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace SF::Math::Geometry {

/// @brief y = mean + amplitude cos(2π(x-origin)/wavelength) 上方在矩形中所占份额。
/// @param[in] x0,x1,y0,y1 两方向的有序格面坐标 [m]。
/// @param[in] mean,amplitude,wavelength,origin 平均高度、有符号振幅、波长、相位原点 [m]。
/// @return 面积分数。每格至多半波且只有一张图形；度量或积分失效时返回 NaN，交调用方集体验收。
inline double cosineUpperFraction(double x0,double x1,double y0,double y1,
                                  double mean,double amplitude,double wavelength,double origin) {
    constexpr double pi=3.14159265358979323846;
    constexpr double bad=std::numeric_limits<double>::quiet_NaN();
    if(!(x1>x0 && y1>y0 && wavelength>0.))return bad;
    if(amplitude==0.)return mean<=y0?1.:mean>=y1?0.:(y1-mean)/(y1-y0);
    if(x1-x0>.5*wavelength)return bad;
    if(mean+std::abs(amplitude)<=y0)return 1.;
    if(mean-std::abs(amplitude)>=y1)return 0.;
    const double t=2.*pi*(std::remainder(x0-origin,wavelength)/wavelength);
    const double end=t+2.*pi*((x1-x0)/wavelength);
    if(!(end>t))return bad;
    // t ∈ [−π,π]，end ≤ 2π。每条水平边在这个角域内的所有根均可显式枚举。
    std::array<double,8> edges{t,end};
    int count=2;
    for(const double y:{y0,y1}) {
        const double a=(y-mean)/amplitude;
        if(std::abs(a)>1.)continue;
        const double phase=std::acos(a);
        for(double root:{-phase,phase,2.*pi-phase})
            if(root>t && root<end)edges[count++]=root;
    }
    std::sort(edges.begin(),edges.begin()+count);
    double above=0.,below=0.;
    for(int k=1;k<count;++k) {
        const double width=edges[k]-edges[k-1];
        if(width==0.)continue; // 两根重合的区间测度严格为零。
        const double middle=.5*(edges[k-1]+edges[k]);
        const double level=amplitude*std::cos(middle);
        if(level<=y0-mean)above+=width*(y1-y0);
        else if(level>=y1-mean)below+=width*(y1-y0);
        else {
            // 积分均值使用 sinc，避免在短区间里直接相减两个正弦值。
            const double avg=level*(std::sin(.5*width)/(.5*width));
            const double gas=(y1-mean)-avg,liquid=avg-(y0-mean);
            if(!(gas>=0. && liquid>=0.))return bad;
            above+=width*gas; below+=width*liquid;
        }
    }
    return above/(above+below);
}
} // namespace SF::Math::Geometry
