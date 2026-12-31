/// @file SF_planarExchange.cpp
/// @brief 在二维非分向基础扫量上恢复混合格内的切向气液交换。规范面同时受两端给体和原极值区间约束。
#include "SF_geometricTransport.h"
#include "methods/math/discrete/SF_cellLoops.h"
#include "methods/math/discrete/SF_counterSweep.h"
#include <algorithm>
#include <cmath>

namespace SF::SolverAlgorithm {

void GeometricTransport::prepareCirculation(const Array& speed) {
    auto& w=*correction_;
    const int n=grid_.total;
    // 已接受的面速度此前已按面 COPY。暂借下一段将要覆盖的扫量列，存以 h₀ 归一的速度线积分。
    for(int c:grid_.owned)for(int d=0;d<2;++d) {
        const int t=c+grid_.stride[d],f=d*n+c;
        if(grid_.active(t))w.swept[f]=(grid_.spacing(c,t,d)/grid_.h)*speed[f];
    }
    grid_.copy("volume.loopVelocity",w.swept,3,1);
    const auto active=[&](int c){return grid_.active(c);};
    const Math::CellLoops plane{1,grid_.stride[1]};
    bool valid=true;
    for(int c:grid_.owned) {
        w.circulation[c]=plane.mean(c,w.swept.data(),w.swept.data()+n,active);
        valid=valid && std::isfinite(w.circulation[c]);
    }
    grid_.require(valid,"Planar tangential transport needs finite complete velocity loops");
    grid_.copy("volume.integratedVorticity",w.circulation,1,1);
}

double GeometricTransport::exchangeRate(int c) const {
    // 即使子段重新拟合截线，h₀/L 也不超过一。相指标方差上界为 1/4，功配对时至多 1/8。
    const auto& spin=correction_->circulation;
    double rate=0.;
    for(int d=0;d<2;++d)for(int sign:{-1,1}) {
        const int t=c+sign*grid_.stride[d];
        if(grid_.active(t))rate+=(std::abs(spin[c])+std::abs(spin[t]))*(grid_.h/grid_.span(c,d));
    }
    return rate*(grid_.model.pairedExchange()?.125:.25);
}

std::array<double,2> GeometricTransport::exchangeDirection(int c) const {
    const double x=grid_.h/grid_.span(c,0),y=grid_.h/grid_.span(c,1);
    // 单位格法向等于物理法向按格宽缩放后的方向。先恢复物理单位切线 (n_y,−n_x)，
    // 再以其在单位格的长度把环量换成切向速度，确保二者使用同一度量。
    const double u=normal_[grid_.total+c]*y,v=-normal_[c]*x;
    const double length=std::hypot(u,v);
    const double factor=std::hypot(u*x,v*y)/(length*length);
    return {u*factor,v*factor};
}

void GeometricTransport::tangentialSweep(const Array& a,double dt) {
    using Budget=Math::CounterSweep<4>;
    const auto& m=grid_.model;
    auto& w=*correction_;
    const int n=grid_.total;
    // 质量列尚未向下游发布。先存规范面请求，完成两侧分配后再以实际两相扫量恢复净质量。
    for(const auto& face:grid_.faces) {
        const int f=face.slot,l=face.lower,r=face.upper,d=face.axis;
        massFlux[f]=0.;
        if(face.patch || !(a[l]>0. && a[l]<1. && a[r]>0. && a[r]<1.))continue;
        const double weight=Budget::weight(a[l],a[r],m.pairedExchange());
        const double projected=exchangeDirection(l)[d]*w.circulation[l]+exchangeDirection(r)[d]*w.circulation[r];
        massFlux[f]=(dt/grid_.h)*(grid_.span(l,1-d)/grid_.h)*weight*projected;
    }
    grid_.copyFaces({{"volume.baseGas",gas_},{"volume.baseLiquid",liquid_},{"volume.tangentialRequest",massFlux}});
    bool valid=true;
    for(int c:grid_.owned) {
        if(!(a[c]>0. && a[c]<1.)) {
            w.shares[c]=w.shares[n+c]=0.;
            continue;
        }
        Budget gas,liquid;
        int j=0;
        for(int d=0;d<2;++d)for(int side:{-1,1}) {
            const int f=d*n+(side>0?c:c-grid_.stride[d]);
            gas.sides[j]={side*gas_[f],side*massFlux[f]};
            liquid.sides[j]={side*liquid_[f],-side*massFlux[f]};
            ++j;
        }
        const double area=grid_.weight(c);
        double g=gas.allocation(a[c],area),l=liquid.allocation(1.-a[c],area);
        if(!w.accepted.empty()) {
            // 双端 FCT 在末次核准时给出的少数相包络，不随切向增量重新扩大。
            const auto& minor=a[c]<.5?gas:liquid;
            const double lower=w.shares[c],upper=w.shares[n+c],z=std::min(a[c],1.-a[c]);
            g=minor.restrictTo(z,area,a[c]<.5,a[c]<.5?lower:upper,g);
            l=minor.restrictTo(z,area,a[c]>=.5,a[c]<.5?upper:lower,l);
        }
        w.shares[c]=g;
        w.shares[n+c]=l;
        valid=valid && g>=0. && l>=0.;
    }
    grid_.require(valid,"Planar tangential transport needs a payable base flux inside the accepted local phase interval");
    grid_.copyFaceCells({{"volume.tangentialShares",w.shares,2}});
    for(const auto& face:grid_.faces) {
        const int f=face.slot;
        const double q=massFlux[f];
        if(q!=0.) {
            const int donor=q>0.?face.lower:face.upper,other=q>0.?face.upper:face.lower;
            const double factor=std::min(w.shares[donor],w.shares[n+other]);
            gas_[f]=std::fma(factor,q,gas_[f]);
            liquid_[f]=std::fma(-factor,q,liquid_[f]);
            const double request=std::abs(q)*grid_.h*grid_.h;
            exchangeTotals[0]+=request;
            exchangeTotals[1]+=factor*request;
            if((gas_[f]>0. && liquid_[f]<0.) || (gas_[f]<0. && liquid_[f]>0.))
                exchangeTotals[2]+=std::min(std::abs(gas_[f]),std::abs(liquid_[f]))*grid_.h*grid_.h;
            if(factor<1.)++exchangeTotals[3];
        }
        massFlux[f]=m.gas.rho*gas_[f]+m.liquid.rho*liquid_[f];
        // 相向流动没有单个条带重心，按净质量给体的面心取值。外部供体没有内部斜率。
        if(!massMoment.empty())massMoment[f]=face.patch?0.:.5*std::abs(massFlux[f]);
        valid=valid && std::isfinite(massFlux[f]);
    }
    grid_.require(valid,"Planar tangential transport needs finite corrected face masses");
}

} // namespace SF::SolverAlgorithm
