/// @file SF_departureTransport.cpp
/// @brief 同步 PLIC。对两个互不重叠的格内切分取平均，给出有向气量、液量、质量和选配的流向质量矩。
#include "SF_geometricTransport.h"
#include "methods/math/geometry/SF_planarCut.h"
#include <array>
#include <cmath>
#include <limits>
#include <sstream>
#include <iomanip>
#include <stdexcept>

namespace SF::SolverAlgorithm {
namespace {
using Cut=Math::Geometry::PlanarCut;
using Sides=std::array<double,4>;
using Input=FDM::ImmiscibleInput;

// 另一轴先取走两端，该轴只能在余下的横向跨度内取相同面积的矩形。
// widths 依次为西、东、南、北流出面积除以给体面积。
Sides trims(Sides widths,int first) {
    const int d=2*first,t=2-d;
    const double span=1.-(widths[d]+widths[d+1]);
    widths[t]/=span;
    widths[t+1]/=span;
    return widths;
}

struct Portion {
    double fraction;  ///< 旧少数相在出流矩形中的占比，不带速度符号。
    double moment;    ///< 相对给体质量中心的轴向质量矩，含速度符号和面积。
};

// 轴向坐标 ξ 以整个给体边长为单位。局部截面的一阶矩乘 width 后才是 ξ 的矩。
// 先取矩形内少数相的覆盖率，局部质量积分与全格质心都使用同一条旧截线。
Portion integrate(const Cut& cut,const Input& model,int axis,double q,double strip,
                  double lo,double hi,double nx,double ny,double jump,double center,
                  bool gas,bool moment) {
    const int sign=q>0.?1:-1;
    const double span=1.-(lo+hi),width=strip/span;
    const double b=cut.edgeFraction(axis,sign,width,lo,hi);
    if(!moment)return {b,0.};
    const double minor=q*b,major=q-minor;
    const double mass=gas?model.gas.rho*minor+model.liquid.rho*major:
                          model.gas.rho*major+model.liquid.rho*minor;
    const double mid=.5*sign*(1.-width);
    double value=mass*(mid-center);
    if(b>0. && b<1.) {
        const Cut local(nx*(axis==0?width:span),ny*(axis==1?width:span),b);
        const auto first=local.firstMoment();
        value+=q*jump*width*(axis==0?first.x:first.y);
    }
    return {b,value};
}
} // namespace

void GeometricTransport::departureFlux(const Array& a,const Array& speed,double dt,int step,SweepRows* sample,
                                         const PlanarGrid::Displacement* volume,int sub) {
    const auto& model=grid_.model;
    const int n=grid_.total;
    auto& w=*departure_;
    const double scale=dt/grid_.h;
    const auto swept=[&](int c,int d,double u) {
        return grid_.rectilinear()?(scale*u)*(grid_.span(c,1-d)/grid_.h):scale*u;
    };
    // 点体积为格内均匀孔隙。按实际载流扫量的符号取给体，横向裁剪使用同一份可用体积。
    bool valid=true;
    const auto carrier=[&](int c,int d,int f) {
        const double q=swept(c,d,speed[f]);
        if(!volume)return q;
        // 正负两股真实通量可以恰好相抵，分别核验相减前的可表示性。
        const double j=volume->sweep[f]/model.sweepSubcycles;
        valid=valid && (speed[f]==0. || q!=0.) && (volume->sweep[f]==0. || j!=0.);
        return q-j;
    };
    const auto available=[&](int c) {
        const double area=grid_.weight(c);
        return volume?area*(1.-volume->occupancy(c,sub,model.sweepSubcycles)):area;
    };
    // 仅本格出流有给体。反向项只检查入流上限，不向邻格发布第二份通量。
    for(int c:grid_.owned) {
        double outgoing=0.,incoming=0.;
        for(int d=0;d<2;++d)for(int side=0;side<2;++side) {
            const int f=d*n+(side?c:c-grid_.stride[d]);
            const double flow=(side?1.:-1.)*carrier(c,d,f);
            w.out[(2*d+side)*n+c]=flow>0.?flow:0.;
            if(flow>0.)outgoing+=flow;
            else incoming-=flow;
        }
        const double half=.5*available(c);
        valid=valid && outgoing<=half && incoming<=half;
    }
    grid_.require(valid,"unsplitPLIC needs representable total and point sweeps and four-face outgoing and incoming Courant numbers <= 1/2");
    grid_.copyFaceCells({{"volume.departureAreas",w.out,4}});

    // 已复制的四面面积和旧截线足以在规范面计算两个切分的积分，不需要邻区再构造一套气量。
    for(const auto& face:grid_.faces) {
        const int f=face.slot,d=face.axis;
        // 方向取自载流扫量。内面的绝对流出量仍只读规范给体已经发布的分配。
        const double directed=carrier(face.patch?face.interior():face.lower,d,f);
        const bool inward=face.exterior*directed<0.;
        const int donor=face.patch?face.interior():directed>0.?face.lower:face.upper;
        const double q=inward || directed==0.?directed:
                       std::copysign(w.out[(2*d+(directed>0.))*n+donor],directed);
        const double old=inward?face.patch->gasFraction:a[donor];
        const bool gas=old<.5,moment=!massMoment.empty() && !face.patch;
        const double area=available(donor),strip=std::abs(q)/area;
        const int t=2*(1-d);
        const double lo=w.out[t*n+donor]/area,hi=w.out[(t+1)*n+donor]/area;
        const double span=1.-(lo+hi);
        double b=gas?old:1.-old,first=0.;
        if(!inward && q!=0. && old>0. && old<1.) {
            const double orientation=gas?1.:-1.;
            const double nx=orientation*normal_[donor],ny=orientation*normal_[n+donor];
            const Cut cut(nx,ny,b);
            const double jump=orientation*(model.gas.rho-model.liquid.rho);
            double center=0.;
            if(moment) {
                const auto p=cut.firstMoment();
                center=jump*(d==0?p.x:p.y)/model.density(old);
            }
            const auto part=[&](double low,double high) {
                return integrate(cut,model,d,q,strip,low,high,nx,ny,jump,center,gas,moment);
            };
            const auto full=part(0.,0.);
            const auto narrow=(lo==0. && hi==0.)?full:part(lo,hi);
            b=.5*(full.fraction+narrow.fraction);
            first=.5*(full.moment+narrow.moment);
        }
        const double small=q*b;
        gas_[f]=gas?small:q-small;
        liquid_[f]=gas?q-small:small;
        massFlux[f]=model.gas.rho*gas_[f]+model.liquid.rho*liquid_[f];
        if(!massMoment.empty()) {
            // 纯格仍有横向裁剪，两个切分的轴向中心分别位于 ±(1-w)/2 和 ±(1-w/span)/2。
            if(moment && q!=0. && (old==0. || old==1.))
                first=massFlux[f]*std::copysign(.25*((1.-strip)+(1.-strip/span)),q);
            massMoment[f]=first;
        }
        if(face.opening())accountOpening(face,q,gas_[f]);
        const bool zero=volume?directed==0.:speed[f]==0.;
        valid=valid && (zero || strip>0.) && b>=0. && b<=1. && std::isfinite(massFlux[f]) &&
              std::isfinite(first) && std::abs(first)<=std::abs(massFlux[f]);
    }
    const bool paired=model.boundedMomentum() &&
        (model.sweepSubcycles==1 || model.subcycleMomentum());
    if((sample || paired) && !massMoment.empty())
        grid_.copyFaces({{"volume.gasSweep",gas_},{"volume.liquidSweep",liquid_},{"volume.massSweep",massFlux},
                         {"volume.massMoment",massMoment}});
    else grid_.copyFaces({{"volume.gasSweep",gas_},{"volume.liquidSweep",liquid_},{"volume.massSweep",massFlux}});

    if(sample) {sample->keys.clear();sample->samples.clear();}
    // 分别积分两套中心矩形，避免小相在连续作差中丢失。独立用已复制的规范面核对出流闭合。
    const auto none=std::numeric_limits<std::int64_t>::max();
    std::int64_t failure=valid?none:-1;
    std::string detail;
    for(int c:grid_.owned) {
        const bool gas=a[c]<.5;
        const auto& phase=gas?gas_:liquid_;
        const double z=gas?a[c]:1.-a[c],area=available(c);
        double incoming=0.,outgoing=0.;
        Sides widths;
        for(int k=0;k<4;++k) {
            const int d=k/2,f=d*n+(k%2?c:c-grid_.stride[d]);
            widths[k]=w.out[k*n+c]/area;
            const double flow=k%2?phase[f]:-phase[f];
            if(flow>0.)outgoing+=flow;
            else incoming-=flow;
        }
        double x=0.,y=0.;
        if(z>0.) {
            const double sign=gas?1.:-1.;
            const Cut cut(sign*normal_[c],sign*normal_[n+c],z);
            x=cut.retainedArea(trims(widths,0));
            y=cut.retainedArea(trims(widths,1));
        }
        const double retained=.5*(x+y);
        const double defect=(retained-z)+outgoing/area;
        const double end=retained+incoming/area;
        // 闭合量仅作舍入一致性检查，任何物理越界都拒绝，不依据阈值删除相量。
        if(!(retained>=0. && end>=0. && end<=1. &&
             std::abs(defect)<=128.*std::numeric_limits<double>::epsilon()) && grid_.globalCell(c)<failure) {
            failure=grid_.globalCell(c);
            std::ostringstream s;
            s<<std::setprecision(17)<<" alphaOld="<<a[c]<<" area="<<area<<" retained="<<retained
             <<" out="<<outgoing<<" in="<<incoming<<" defect="<<defect<<" minorityEnd="<<end;
            detail=s.str();
        }
        alpha[c]=gas?end:1.-end;
        if(sample && z>0.) {
            sample->keys.push_back(grid_.globalCell(c));
            sample->samples.insert(sample->samples.end(),{a[c],alpha[c],normal_[c],normal_[n+c],x,y,defect});
            for(int k=0;k<4;++k) {
                const int d=k/2,f=d*n+(k%2?c:c-grid_.stride[d]);
                sample->samples.insert(sample->samples.end(),{w.out[k*n+c],gas_[f],liquid_[f],massFlux[f]});
                if(!massMoment.empty())sample->samples.push_back(massMoment[f]);
            }
        }
    }
    const auto first=grid_.runtime.distributed()?grid_.runtime.globalMinimum(failure):failure;
    if(first<0)throw std::runtime_error("unsplitPLIC needs representable swept widths, phase fractions and mass moments");
    if(first!=none)
        throw std::runtime_error("unsplitPLIC partition violation at step "+std::to_string(step)+
                                 " global cell "+std::to_string(first)+(first==failure?detail:""));
    grid_.copy("volume.advected",alpha,1,3);
}

} // namespace SF::SolverAlgorithm
