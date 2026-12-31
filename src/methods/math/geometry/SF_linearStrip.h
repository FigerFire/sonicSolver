#pragma once
/// @file SF_linearStrip.h
/// @brief 解析积分单位方格上沿一轴线性变化的标量。截取矩形或沿贴壁距离展开的三角带。
#include "methods/math/discrete/SF_compensatedDot.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace SF::Math::Geometry {

/// @brief 两侧差商的 van Leer 调和斜率，另要求两个端值位于各自的相邻均值之间。
/// @param[in] minus,mean,plus 低侧、中心和高侧给定的均值，入口端给定边界值。
/// @param[in] scaleLeft,scaleRight 本格全宽与对应采样距离的比值，均为正数。
/// @return 按本格宽度归一的斜率。极值处两向要求相反，唯一可行斜率为零。
inline double vanLeerSlope(double minus,double mean,double plus,double scaleLeft,double scaleRight) {
    const double left=mean-minus,right=plus-mean;
    if(left==0. || right==0. || std::signbit(left)!=std::signbit(right))return 0.;
    const double a=std::abs(left),b=std::abs(right);
    const double p=(2.*a)*scaleLeft,q=(2.*b)*scaleRight;
    // 同号判别和调和平均不乘两个微小增量。若两个加倍差商都舍入为零，调和平均也舍入为零。
    const double small=std::min(p,q),large=std::max(p,q);
    const double harmonic=large==0.?0.:small/(1.+small/large);
    // 斜率可行域要求 |m| <= 2 |Δ|，按输入的精确实数差定义。
    // 仅当最近舍入把 |Δ| 向上取整时，前一个浮点数才是合法区间的最大可表示端点。
    const auto bound=[](double u,double v,double difference) {
        const double error=Math::twoSumError(u,-v,difference);
        const bool overstated=error!=0. && std::signbit(error)!=std::signbit(difference);
        const double magnitude=std::abs(difference);
        return 2.*(overstated?std::nextafter(magnitude,0.):magnitude);
    };
    const double limit=std::min(bound(mean,minus,left),bound(plus,mean,right));
    return std::copysign(std::min(harmonic,limit),left);
}

/// @brief 与 vanLeerSlope 使用同一个调和平均和两端邻值约束，直接求给体少数相在两端较小的值。
/// @param[in] minus,mean,plus 低侧、中心和高侧气率，均在 [0,1] 内。gas 表示本格少数相是否为气体。
/// @param[in] scaleLeft,scaleRight 本格全宽与对应样本间距之比。格心到边界的半格取 2。
/// @return z-|m|/2，其中 z 为本格少数相。仅用于非分向线性剖面，方向由规范面两端的气率决定。
inline double vanLeerMinimum(double minus,double mean,double plus,double scaleLeft,double scaleRight,bool gas) {
    const double z=gas?mean:1.-mean;
    if(!((minus<mean && mean<plus) || (plus<mean && mean<minus)))return z;
    const bool lowerLeft=(minus<mean)==gas;
    const double low=lowerLeft?minus:plus,high=lowerLeft?plus:minus;
    const double r=lowerLeft?scaleLeft:scaleRight,s=lowerLeft?scaleRight:scaleLeft;
    const double down=gas?low:1.-low;
    const double a=z-down,da=Math::twoSumError(z,-down,a);
    const double b=gas?high-mean:mean-high;
    const double db=gas?Math::twoSumError(high,-mean,b):Math::twoSumError(mean,-high,b);

    // |m|/2 = min(a,b,H), H=ra·sb/(ra+sb)。低端须同时满足 z-a 和 z-b。
    const double bound=std::max(down,(z-b)-db);
    // 抬升极小差商仅用于形成比值。返回值的尺度仍是原始相率。
    const double scale=std::max(a,b)<0x1p-500?0x1p512:1.;
    const double p=(a*scale)*r,q=(b*scale)*s,den=p+q;
    if(!(den>0.) || !std::isfinite(den))return std::numeric_limits<double>::quiet_NaN();
    // a-H=a[p+(1-r)q]/(p+q)。等距时分子恰为 p，避免 1−q/(p+q) 舍入成零。
    double residual=p;
    if(r!=1.) {
        // 半格壁和非均匀格可能恰好在 H=a 的交界处。保留差分与乘积的低位。
        Math::CompensatedDot sum(0.);
        sum.addProduct(a*scale,r);
        sum.addProduct(da*scale,r);
        sum.addProduct(1.-r,q);
        sum.addProduct(1.-r,std::fma(b*scale,s,-q)+(db*scale)*s);
        residual=sum.value();
    }
    if(residual<=0.)return bound;
    // 离零端较远时按 z-H 计算，避免用三项重组一个几乎不变的格心值。
    const double edge=residual<=.5*den?std::fma(a,residual/den,down):
        z-(p<q?p*(q/den):q*(p/den))/scale;
    return std::max(bound,edge);
}

/// @brief 线性相量在单侧带中的有向积分，面量 q 采用统一参考面积，坐标 center 为条带形心。
/// @details 极小均值以二进制尺度保存到乘完面积之后，避免条带均值先落入次正规区再舍入一次。
inline double linearStripIntegral(double q,double mean,double slope,double center) {
    if(mean<0x1p-130)
        return (q*std::fma(0x1p128*slope,center,0x1p128*mean))*0x1p-128;
    return q*std::fma(slope,center,mean);
}

/// @brief 从单位格两面切掉不重叠的流出带，积分 f(x)=mean+slope*x，x∈[-1/2,1/2]。
/// @param[in] left,right 两个无符号面积比例。三角带总和至多 1/2，矩形总和至多 1。
/// @param[in] triangle 选择局部宽度为两倍平均宽度乘距壁比例 η∈[0,1] 的带。
/// @return 保留域标量积分占全格面积的比例。两端都流出时先求相对中心的一阶矩。
inline double linearRetained(double mean,double slope,double left,double right,bool triangle) {
    const double sum=left+right;
    const double first=(left-right)*(.5-(triangle?2./3.:.5)*sum);
    return std::fma(slope,first,mean*(1.-sum));
}

/// @brief 单侧带上按面积归一的低阶几何矩。x 为沿流动轴、以格心为原点的单位格坐标。
struct StripMoments {
    double center,variance; ///< E[x] 和 E[(x-E[x])²]。
    double height,product; ///< 从无滑移横边量的距离比例 η，及 E[η x]，第一列为 E[η]。
    double covariance,mixed; ///< E[η(x-E[x])] 和 E[η x(x-E[x])]。
    /// @param[in] q 有向面积占整个给体的比例，正号取高侧条带。
    /// @param[in] triangle 选择矩形或沿距壁比例线性变化的宽度。要求 0<|q|≤1，三角带 ≤1/2。
    static StripMoments integrate(double q,bool triangle) {
        const double side=std::copysign(1.,q),c=std::abs(q);
        if(triangle)return {side*(.5-2.*c/3.),2.*c*c/9.,2./3.,side*(1./3.-.5*c),
                            -side*c/18.,c*(c/5.-1./36.)};
        const double x=side*.5*(1.-c),v=c*c/12.;
        return {x,v,.5,.5*x,0.,.5*v};
    }
};

} // namespace SF::Math::Geometry
