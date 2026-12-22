#pragma once
/// @file SF_segmentRoots.h
/// @brief 常数项在前的幂多项式在闭区间 [0,1] 内的孤立实根。恒零重叠由调用者判别。
#include <algorithm>
#include <limits>
#include <cmath>
#include <vector>
namespace SF::Math::Segment {
using Series=std::vector<double>;
inline constexpr double eps=128.*std::numeric_limits<double>::epsilon();
template<class P> double value(const P& p,double x) {
    double y=0.;
    for (auto i=p.rbegin();i!=p.rend();++i) y=y*x+*i;
    return y;
}

inline Series derivative(const Series& p) {
    Series d;
    for (std::size_t i=1;i<p.size();++i) d.push_back(i*p[i]);
    return d;
}

inline double root(const Series& p,double a,double b) {
    const double fa=value(p,a);
    if (fa==0.) return a;
    if (value(p,b)==0.) return b;
    for (int i=0;i<55;++i) {
        const double mid=.5*(a+b);
        const double fm=value(p,mid);
        if (fm==0.) return mid;
        if ((fa<0.)==(fm<0.)) a=mid; else b=mid;
    }
    return .5*(a+b);
}

// Between two successive critical points a polynomial has at most one simple root.
inline Series roots(Series p) {
    while (!p.empty() && p.back()==0.) p.pop_back();
    if (p.size()<2) return {};
    if (p.size()==2) {
        const double t=-p[0]/p[1];
        if (t>=-eps && t<=1.+eps) return {std::clamp(t,0.,1.)};
        return {};
    }
    auto cuts=roots(derivative(p));
    cuts.push_back(1.);
    double scale=0.;
    for (double c:p) scale+=std::abs(c);
    Series out;
    double a=0.;
    if (std::abs(p[0])<=eps*scale) out.push_back(0.);
    for (double b:cuts) {
        const double fa=value(p,a),fb=value(p,b);
        if (std::abs(fb)<=eps*scale) {
            if (out.empty() || b-out.back()>eps) out.push_back(b);
        } else if (std::abs(fa)>eps*scale && (fa<0.)!=(fb<0.)) out.push_back(root(p,a,b));
        a=b;
    }
    return out;
}

} // namespace SF::Math::Segment
