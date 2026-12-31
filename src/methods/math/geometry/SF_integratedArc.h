#pragma once
/// @file SF_integratedArc.h
/// @brief 由三列面积均值的相邻割线反演局部等曲率图形。坐标及高度用同一参考长度归一。
#include "SF_heightCurvature.h"
#include <limits>

namespace SF::Math::Geometry {

/// @brief 三列平均高度的局部圆弧反演。用切线的纵向分量 s=H'/hypot(1,H') 避免大半径相减。
/// @param[in] u,v 左中、中右高度均值之差除以相应列心距，H 为沿正轴或负轴积分的气相厚度。
/// @param[in] width 从左到右的正列宽除以 h0。图形坐标原点为中列中心。
/// @param[in] turn 是否保留转角余弦四次权。
/// @return bend = h0 κ，气泡外法向为正。切线不构成单值图形时权重按定义消失。
/// 有正支撑却未解出矩方程时返回 NaN，调用者必须拒绝该步。
inline HeightCurvature integratedArc(double u,double v,const std::array<double,3>& width,bool turn) {
    using Pair=std::array<double,2>;
    const double L=width[0],M=width[1],R=width[2];
    const double a=(2.*L+M)/6.,b=(2.*R+M)/6.;
    const double left=-.5*M-L,right=.5*M+R;
    const double sl=u/std::hypot(1.,u),sr=v/std::hypot(1.,v);
    double p=(b*sl+a*sr)/(a+b),q=(sr-sl)/(a+b);
    // 由两割线在各自三角核的重心估计切向分量。外缘出现竖直切线时该图权重为零。
    // 67.5° 到 90° 间平滑退出，和正交图共享覆盖；不修改实际斜率、面积或迭代结果。
    constexpr double limit=.92387953251128675613;
    const double extent=std::max(std::abs(p+q*left),std::abs(p+q*right));
    if(extent>=1.)return {};
    const double t=extent>limit?(1.-extent)/(1.-limit):1.;
    double support=t*t*(3.-2.*t);
    if(turn) {
        const double dot=1.+u*v;
        if(dot<=0.)return {};
        const double cosine=dot/std::hypot(dot,u-v);
        support*=cosine*cosine*cosine*cosine;
    }
    const double cosine2=1.-p*p;
    if(u==v)return {0.,support,cosine2*cosine2};
    // 单列的两种三角权积分。s0,s1 为外缘的切线分量，f=H'。用半角差计算 Δθ，
    // 在近直线极限避免两次接近的大原函数相减。两个解析导数也有有限极限。
    struct Triangle {double value,dp,dq;};
    const auto moments=[](double x0,double x1,double s0,double s1) {
        const double c0=std::sqrt((1.-s0)*(1.+s0)),c1=std::sqrt((1.-s1)*(1.+s1));
        const double d=s1-s0,sum=c0+c1,D=d*d+sum*sum;
        const double mean=(s0+s1)/sum,theta=2.*std::atan2(d,sum);
        const double angleRate=d==0.?2./sum:theta/d;
        const double z=theta*theta;
        // ψ=(θ-sin θ)/(2 θ³)，小角时用收敛级数至 θ^12，余项小于 0.5^14/(2·17!)。
        const double psi=std::abs(theta)<.5?
            1./12.-z*(1./240.-z*(1./10080.-z*(1./725760.-z*(1./79833600.-z*(1./12454041600.-z/2615348736000.))))):
            (theta-std::sin(theta))/(2.*z*theta);
        const double centralRate=psi*angleRate*angleRate*angleRate;
        const double centre=.25*(1.+mean*mean);
        const auto half=[&](double sign) {
            const double du=centre/c0+sign*(2.*centralRate-1./(D*c0));
            const double dv=centre/c1+sign*(1./(D*c1)-2.*centralRate);
            return Triangle{.5*mean+sign*d*centralRate,du+dv,du*x0+dv*x1};
        };
        return std::array<Triangle,2>{half(1.),half(-1.)}; // r、1-r
    };
    struct Eq {Pair f,dp,dq;};
    const auto residual=[&](double slope,double bend) {
        const double x0=left,x1=-.5*M,x2=.5*M,x3=right;
        const auto at=[&](double xi){return slope+bend*xi;};
        const auto l=moments(x0,x1,at(x0),at(x1));
        const auto m=moments(x1,x2,at(x1),at(x2));
        const auto r=moments(x2,x3,at(x2),at(x3));
        const auto sum=[&](double Triangle::*field) {
            return Pair{(L*(l[0].*field)+M*(m[1].*field))/(.5*(L+M)),
                        (M*(m[0].*field)+R*(r[1].*field))/(.5*(M+R))};
        };
        Eq e{sum(&Triangle::value),sum(&Triangle::dp),sum(&Triangle::dq)};
        e.f[0]-=u;e.f[1]-=v;
        return e;
    };
    const auto norm=[](const Eq& e){return std::hypot(e.f[0],e.f[1]);};
    const auto inDomain=[&](double pp,double qq) {
        return std::abs(pp+qq*left)<1. && std::abs(pp+qq*right)<1.;
    };
    const double tol=64.*std::numeric_limits<double>::epsilon()*(1.+std::hypot(u,v));
    auto system=residual(p,q);
    for(int k=0;k<32;++k) {
        const double error=norm(system);
        if(error<=tol) {
            const double c=1.-p*p;
            return {-q,support,c*c};
        }
        const auto& e=system;
        const double det=e.dp[0]*e.dq[1]-e.dp[1]*e.dq[0];
        if(!(det>0. && std::isfinite(det)))break;
        const double dp=(e.dq[0]*e.f[1]-e.dq[1]*e.f[0])/det;
        const double dq=(e.dp[1]*e.f[0]-e.dp[0]*e.f[1])/det;
        bool accepted=false;
        for(double scale=1.;scale>=0x1p-32;scale*=.5) {
            const double pp=p+scale*dp,qq=q+scale*dq;
            if(!inDomain(pp,qq))continue;
            const auto next=residual(pp,qq);
            if(norm(next)<error) {
                p=pp;q=qq;system=next;accepted=true;break;
            }
        }
        if(!accepted)break;
    }
    return {std::numeric_limits<double>::quiet_NaN(),support,cosine2*cosine2};
}

} // namespace SF::Math::Geometry
