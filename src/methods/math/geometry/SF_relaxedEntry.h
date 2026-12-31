#pragma once
/// @file SF_relaxedEntry.h
/// @brief 两条平面或空间指数松弛轨迹首次进入指定距离的时间。用相对运动导数界排除区间并隔离最早入射根。
#include "methods/math/discrete/SF_linearRelaxation.h"
#include "SF_segmentApproach.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>

namespace SF::Math {
/// @brief V(t)=V(0)+jump*(1-exp(-t/tau))。起点坐标单位 m，速度与速度差 m/s，时间常数 s。
template<std::size_t D=2>
struct RelaxedPath {
    Approach::Vector<D> start,speed,jump;
    double tau;
};

/// @param[in] a,b 同一时刻出发的轨迹，时间常数为有限正值，位置和速度分量必须有限。
/// @param[in] distance 首次入射的正间距 [m]。初始两点须严格分离。
/// @param[in] horizon 搜索时长 [s]，有限正值。仅搜索 (0,horizon]。
/// @return 最早入射根的右端点 [s]，或区间内没有入射。无独立运动状态或时钟。
/// @throws std::invalid_argument 初始不分离或参数无效。
/// @throws std::range_error 导数界、所需时间矩或入射根不能被有限精度区间分辨。
template<std::size_t D=2>
inline std::optional<double> relaxedEntry(const RelaxedPath<D>& a,const RelaxedPath<D>& b,double distance,double horizon) {
    using Vec=Approach::Vector<D>;
    const auto positive=[](double x){return x>0. && std::isfinite(x);};
    if(!positive(horizon) || !positive(distance) || !positive(a.tau) || !positive(b.tau))
        throw std::invalid_argument("Entry requires positive finite horizon, distance and relaxation times");
    const auto x=Approach::difference(a.start,b.start),v=Approach::difference(a.speed,b.speed);
    const auto norm=Approach::length<D>;
    if(!(norm(x)>distance))throw std::invalid_argument("Entry needs strictly separated initial centres");
    struct Point {double t,r,speed,slope;};
    const auto point=[&](double t) {
        // 先相减起点，避免用两个大坐标之差恢复很短的运动。
        Vec u=v,y=x;
        if(t>0.) {
            const auto qa=linearRelaxation(t/a.tau),qb=linearRelaxation(t/b.tau);
            for(std::size_t i=0;i<D;++i) {
                u[i]+=qa.decayLoss*a.jump[i]-qb.decayLoss*b.jump[i];
                const double mean=v[i]+(qa.complement*a.jump[i]-qb.complement*b.jump[i]);
                y[i]=std::fma(t,mean,x[i]);
            }
        }
        const Point p{t,norm(y),norm(u),Approach::projection(y,u)};
        if(!(std::isfinite(p.r) && std::isfinite(p.speed) && std::isfinite(p.slope)))
            throw std::range_error("Non-finite relative motion at entry query");
        return p;
    };
    const auto acceleration=[&](double t) {
        if(a.tau==b.tau) {
            const auto jump=Approach::difference(a.jump,b.jump);
            return norm(jump)*std::exp(-t/a.tau)/a.tau;
        }
        return norm(a.jump)*std::exp(-t/a.tau)/a.tau+norm(b.jump)*std::exp(-t/b.tau)/b.tau;
    };
    // f=|y|²/2，f'=y·u，|f''|<=|u|²+|y| |u'|。先证实无根或单调，再二分。
    // 只对排除检验向外留舍入空间，判定入射时不增加给定半径。
    constexpr double eps=32.*std::numeric_limits<double>::epsilon();
    int intervals=0;
    const auto isolate=[&](const auto& visit,Point left,Point right,int depth)->std::optional<double> {
        if(depth>96 || ++intervals>8192)throw std::range_error("Unresolved relaxed contact near a stationary separation");
        const double dt=right.t-left.t;
        const double acc=acceleration(left.t),speed=left.speed+dt*acc;
        const double travel=dt*speed,radius=left.r+travel;
        const double bound=dt*(speed*speed+radius*acc)+eps*radius*speed;
        if(!std::isfinite(bound))throw std::range_error("Unrepresentable relative acceleration bound");
        if(right.r>distance && (left.r-distance>travel+eps*radius || left.slope>bound || speed==0.))return {};
        if(left.slope < -bound) {
            if(right.r>distance)return {};
            // 此区间严格递减，保留外侧与内侧各一端，直至两时刻为相邻机器数。
            while(std::nextafter(left.t,right.t)<right.t) {
                const double mid=left.t+.5*(right.t-left.t);
                if(!(left.t<mid && mid<right.t))throw std::range_error("No representable entry bisection");
                const auto m=point(mid);
                if(m.r>distance)left=m;
                else right=m;
            }
            return right.t;
        }
        const double mid=left.t+.5*dt;
        if(!(left.t<mid && mid<right.t))throw std::range_error("Unresolved grazing contact");
        const auto m=point(mid);
        if(const auto first=visit(visit,left,m,depth+1))return first;
        return visit(visit,m,right,depth+1);
    };
    return isolate(isolate,point(0.),point(horizon),0);
}
} // namespace SF::Math
