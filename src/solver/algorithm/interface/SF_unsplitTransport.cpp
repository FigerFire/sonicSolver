/// @file SF_unsplitTransport.cpp
/// @brief 代数或移动截线候选，按四面给体库存或双端局部极值修正二维有向相通量。
#include "SF_geometricTransport.h"
#include "SF_phaseBounds.h"
#include "methods/math/discrete/SF_phaseCompression.h"
#include <cmath>
#include <limits>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace SF::SolverAlgorithm {
namespace {
double minority(double a) {return a<.5?a:1.-a;}

// 每个混合格只有一个冻结的法向速度。按截线中点在相对面之间插值，换算到
// 单位方格坐标。法向已经包含格宽比，须按最大绝对分量归一，与角点截距同尺度。
double chordMotion(const PlanarGrid& grid,const GeometricTransport::Array& speed,int c,
                   double dt,double a,double nx,double ny) {
    const auto chord=Math::Geometry::PlanarCut(nx,ny,a).segment();
    const auto shift=[&](int axis,double mid) {
        const int hi=axis*grid.total+c;
        const double lo=speed[hi-grid.stride[axis]];
        const double velocity=std::fma(mid+.5,speed[hi]-lo,lo);
        return (dt/grid.span(c,axis))*velocity;
    };
    const double x=shift(0,.5*(chord.a.x+chord.b.x));
    const double y=shift(1,.5*(chord.a.y+chord.b.y));
    return (nx*x+ny*y)/std::max(std::abs(nx),std::abs(ny));
}

} // namespace

void GeometricTransport::limitDonors(const Array& a,bool valid) {
    auto& w=*correction_;
    const int n=grid_.total;
    const bool net=grid_.model.netBudget();
    // 迎风流出量随相分数成比例。流出、流入各不超过半格，故只有旧少数相可能透支。
    // 先按规范格汇总四个面的需求，不能把同一库存分别许给两个方向。
    for(int c:grid_.owned) {
        const double area=grid_.weight(c),z=minority(a[c]);
        Math::DonorBudget budget(net);
        double incoming=0.;
        for(int d=0;d<2;++d)for(int sign:{-1,1}) {
            const int f=d*n+(sign>0?c:c-grid_.stride[d]);
            const double flow=sign*w.swept[f];
            if(flow>0.)budget.add(flow,z,w.target[f]);
            else incoming-=flow;
        }
        valid=valid && budget.outgoing<=.5*area && incoming<=.5*area;
        const auto row=budget.allocate(area,z);
        w.factor[c]=row.factor;
        if(net || grid_.model.tangentialExchange() || (a[c]>0. && a[c]<std::numeric_limits<double>::min())) {
            // 在给体处求离散可行集，仍由各自的规范面持有者写回。乘积必须先按面独立舍入，
            // 连续分配时分别进位可能让同一库存多付一个最小单位。
            const auto payable=[&](double factor) {
                double sum=0.;
                for(int d=0;d<2;++d)for(int sign:{-1,1}) {
                    const int f=d*n+(sign>0?c:c-grid_.stride[d]);
                    const double q=sign*w.swept[f];
                    if(q<=0.)continue;
                    const double portion=Math::DonorBudget::corrected(z,w.target[f],factor);
                    // 明确把乘积舍入后再求和，避免把前一面的结果融合进本面乘法。
                    sum+=std::fma(q,portion,0.);
                }
                return w.shares.empty()?sum<=area*z:std::fma(z,area,-sum)>=0.;
            };
            if(!payable(0.))valid=false;
            else w.factor[c]=Math::DonorBudget::representable(row.factor,payable);
        }
        alpha[c]=row.retained;
        valid=valid && row.retained>=0. && row.factor>=0. && row.factor<=1.;
    }
    grid_.require(valid,"unsplitFCT needs valid face targets and selected strip geometry, representable donor inventory and incoming/outgoing Courant numbers <= 1/2");
    grid_.copyFaceCells({{"volume.donorLimiter",w.factor}});
}

void GeometricTransport::limitLocalExtrema(const Array& a) {
    auto& w=*correction_;
    const int n=grid_.total;
    PhaseBounds<2> bounds{grid_.model,a,w.target,w.accepted,w.factor.data(),w.factor.data()+n,
                          w.shares.empty()?nullptr:&w.shares,w.budgets,w.freeLimits};
    bounds.limit(grid_,grid_.faces,[](double gas){return gas<.5;},
        [&](int c){const double area=grid_.weight(c);return std::pair{area,.5*area};},
        [&](int f){return w.swept[f];},
        [&](int c,int d,int side){return grid_.boundary(c,2*d+(side>0));},
        [&](bool valid,const char* why){grid_.require(valid,why);},
        [&](bool extra){
            if(extra)grid_.copyFaceCells({{"volume.gasBounds",w.factor,2},{"volume.gasEnvelope",w.freeLimits,2}});
            else grid_.copyFaceCells({{"volume.gasBounds",w.factor,2}});
        },
        [&]{grid_.copyFaces({{"volume.boundedFraction",w.accepted,State::ExchangeKind::CanonicalFaceCoefficient}});});
}

void GeometricTransport::unsplitFlux(const Array& a,const Array& speed,double dt,int step,SweepRows* sample,
                                      const PlanarGrid::Displacement* volume,int sub) {
    const auto& model=grid_.model;
    const int n=grid_.total;
    auto& w=*correction_;
    bool valid=true;
    const bool moving=!w.motion.empty(),local=!w.accepted.empty();
    const bool slopes=model.fractionSlope(),counter=model.counterflow();
    const bool descending=model.mulesFCT();
    const bool reuseSweep=descending && sub!=0;
    const bool strip=model.fctReconstruction==FDM::ImmiscibleInput::FCTReconstruction::VanLeerStrip;
    // 线性面心两相的乘积至多为 1/4。独立压缩可把一相通量推到与总体积相反的方向。
    const auto admissible=[counter](double x){return Math::admissibleFraction(x,counter);};
    if(moving) {
        // 面的持有者可能不持有给体的另一张面。截距增量在给体计算，发布到规范面端点。
        for(int c:grid_.owned) {
            w.motion[c]=a[c]>0. && a[c]<1.?chordMotion(grid_,speed,c,dt,a[c],normal_[c],normal_[n+c]):0.;
            valid=valid && std::isfinite(w.motion[c]);
        }
        grid_.require(valid,"movingPLIC needs representable projected displacements at mixed-cell chord midpoints");
        grid_.copyFaceCells({{"volume.cutMotion",w.motion}});
    } else fractionNormals(a,model.compressionWall,slopes);
    for(const auto& face:grid_.faces) {
        const int f=face.slot,d=face.axis;
        const int c=face.patch?face.interior():face.lower;
        // 点体积只可经过纯液。先按规范面扣排量，再以真实载流方向选择给体，允许零总流量下反向流动。
        if(!reuseSweep) {
            // 总面速与等份点排量均冻结。各自必须可表示，但二者相等时允许载流扫量严格为零。
            const double total=(dt/grid_.h*speed[f])*(grid_.span(c,1-d)/grid_.h);
            const double point=volume?volume->sweep[f]/model.sweepSubcycles:0.;
            valid=valid && std::isfinite(total) && std::isfinite(point) &&
                (!integral_ || ((speed[f]==0. || total!=0.) && (!volume || volume->sweep[f]==0. || point!=0.)));
            w.swept[f]=volume?total-point:total;
        }
        const double q=w.swept[f];
        const bool inward=face.exterior*q<0.;
        const int donor=face.patch?c:q>=0.?face.lower:face.upper;
        const double old=inward?face.patch->gasFraction:a[donor];
        if(moving) {
            // 真实入流只用给定组成，出流（含压力开口）由内侧截线决定。
            // 直接积分旧少数相，液体为少数相时，法向和截距增量同时反号。
            const double z=minority(old);
            if(inward || q==0. || z==0.)w.target[f]=z;
            else {
                const double s=old<.5?1.:-1.;
                const Math::Geometry::PlanarCut cut(s*normal_[donor],s*normal_[n+donor],z);
                w.target[f]=cut.movingFaceFraction(d,q>0.?1:-1,s*w.motion[donor]);
            }
        } else if(face.patch)w.target[f]=minority(old);
        else {
            const int l=face.lower,r=face.upper;
            const auto linear=[&] {
                return std::pair{grid_.atFace(l,r,d,a[l],a[r]),grid_.atFace(l,r,d,1.-a[l],1.-a[r])};
            };
            const double k=std::copysign(model.compression,q)*normalFace_[f];
            if(slopes) {
                const double sweep=strip?q/grid_.weight(donor):0.;
                const double center=.5*(std::copysign(1.,q)-sweep);
                w.target[f]=Math::compressedProfile(old,old<.5,fractionSlope_[d*n+donor],center,k,counter,linear,
                    model.endpointProfile(),a[q>=0.?r:l],std::abs(sweep));
            } else {
                const auto [gas,liquid]=linear();
                w.target[f]=Math::compressedFraction(gas,liquid,old<.5,k);
            }
        }
        valid=valid && std::isfinite(q) && admissible(w.target[f]);
        if(!face.patch && q!=0. && model.fctPrelimit!=FDM::ImmiscibleInput::FCTPrelimit::None) {
            const int receiver=q>0.?face.upper:face.lower;
            if(model.sweptSupport()) {
                // 使用供相侧本格的面积。即使载流方向为正，也可能有一相因压缩向反侧流动。
                const auto present=[&](bool reverse,bool gas) {
                    const int source=reverse?receiver:donor;
                    const double z=gas?a[source]:1.-a[source];
                    if(z==0. || gas!=(a[source]<.5))return z!=0.;
                    const double sign=gas?1.:-1.;
                    const Math::Geometry::PlanarCut cut(sign*normal_[source],sign*normal_[n+source],z);
                    const int side=(q>0.)!=reverse?1:-1;
                    return cut.minorityInStrip(d,side,std::abs(q)/grid_.weight(source));
                };
                try {w.target[f]=Math::supportedFraction(w.target[f],old<.5,present);}
                catch(const std::invalid_argument&) {valid=false;}
            } else w.target[f]=Math::supportedFraction(w.target[f],old,a[receiver],old<.5);
        }
        if(local)w.accepted[f]=descending?w.target[f]:PhaseBounds<2>::reference(model,minority(old),w.target[f]);
    }
    // 扫量随公共面方向变号，规范给体定义的相份额在交换两端时保持原值。
    const PlanarGrid::FaceField total{"volume.trialArea",w.swept};
    const PlanarGrid::FaceField target{"volume.trialFraction",w.target,State::ExchangeKind::CanonicalFaceCoefficient};
    // 递减首轮的试量就是目标。规范面仍持有原初值，格预算直接读同一批目标副本。
    if(reuseSweep) {
        if(sample && !moving)grid_.copyFaces({target,{"volume.compressionNormal",normalFace_}});
        else grid_.copyFaces({target});
    } else if(local && !descending) {
        const PlanarGrid::FaceField accepted{"volume.boundedFraction",w.accepted,State::ExchangeKind::CanonicalFaceCoefficient};
        if(sample && !moving)grid_.copyFaces({total,target,accepted,{"volume.compressionNormal",normalFace_}});
        else grid_.copyFaces({total,target,accepted});
    } else if(sample && !moving)grid_.copyFaces({total,target,{"volume.compressionNormal",normalFace_}});
    else grid_.copyFaces({total,target});

    if(local) {
        grid_.require(valid,"unsplitFCT needs admissible advection and compression, finite sweeps and valid PLIC strips when using sweptSupport");
        limitLocalExtrema(a);
    } else limitDonors(a,valid);

    // 第二次规范面计算才产生物理通量。速度重构选择一阶矩时，已修正的质量按均匀流出条带分布。
    for(const auto& face:grid_.faces) {
        const int f=face.slot;
        const double q=w.swept[f];
        const int donor=face.patch?face.interior():q>=0.?face.lower:face.upper;
        const double old=face.exterior*q<0.?face.patch->gasFraction:a[donor];
        const bool prescribed=face.patch && (!moving || face.exterior*q<=0.);
        const double portion=local?w.accepted[f]:prescribed?w.target[f]:
            Math::DonorBudget::corrected(minority(old),w.target[f],w.factor[donor]);
        const double small=local || model.netBudget() || !w.shares.empty()?std::fma(q,portion,0.):q*portion;
        gas_[f]=old<.5?small:q-small;
        liquid_[f]=old<.5?q-small:small;
        massFlux[f]=model.gas.rho*gas_[f]+model.liquid.rho*liquid_[f];
        if(face.opening())accountOpening(face,q,gas_[f]);
        if(!massMoment.empty()) {
            // 两相逆向时净质量流向可以和 q 不同。此时动量给体按净质量选，在该侧面心取值。
            if(counter)massMoment[f]=face.patch?0.:.5*std::abs(massFlux[f]);
            else {
                const double area=grid_.weight(donor);
                const double available=volume?area*(1.-volume->occupancy(donor,sub,model.sweepSubcycles)):area;
                const double arm=.5*(std::copysign(1.,q)-q/available);
                massMoment[f]=massFlux[f]*arm;
            }
        }
        valid=valid && admissible(portion) && std::isfinite(massFlux[f]);
    }
    // 重心约束需要给体的所有流出面。旧动量只在物理步末需要合计矩，逐段动量每段都要。
    const bool paired=!w.shares.empty();
    if(paired) {
        grid_.require(valid,"Tangential exchange requires a finite base sweep before opposite phase transport");
        tangentialSweep(a,dt);
    }
    const bool signedFlow=counter || paired;
    const bool sampleMoment=sample && signedFlow && !massMoment.empty();
    if(sampleMoment || (model.boundedMomentum() && (model.sweepSubcycles==1 || model.subcycleMomentum())))
        grid_.copyFaces({{"volume.gasSweep",gas_},{"volume.liquidSweep",liquid_},{"volume.massSweep",massFlux},
                         {"volume.massMoment",massMoment}});
    else grid_.copyFaces({{"volume.gasSweep",gas_},{"volume.liquidSweep",liquid_},{"volume.massSweep",massFlux}});
    if(sample) {sample->keys.clear();sample->samples.clear();}
    // 所有持有者都在同一个就绪点判错。只有实际越界的行才收集面明细，避免把小量失效误作不收敛。
    const auto none=std::numeric_limits<std::int64_t>::max();
    std::int64_t failure=valid?none:-1;
    std::string detail;
    for(int c:grid_.owned) {
        const bool advanceGas=a[c]<.5;
        const auto& phase=advanceGas?gas_:liquid_;
        const double area=grid_.weight(c);
        double incoming=0.,outgoing=0.,other=0.;
        for(int d=0;d<2;++d)for(int sign:{-1,1}) {
            const int f=d*n+(sign>0?c:c-grid_.stride[d]);
            const double flow=sign*phase[f];
            if(flow>0.)outgoing+=flow;
            else incoming-=flow;
            if(signedFlow)other+=std::max(0.,sign*(advanceGas?liquid_[f]:gas_[f]));
        }
        // 给体限制下次正规库存按已发布的离散流出量扣账，不能借来流掩盖透支。
        if(local || paired) {
            // 双侧预算也先扣旧库存。检查留量和最终分数时都使用与可行性核相同的求和顺序。
            alpha[c]=std::fma(minority(a[c]),area,-outgoing);
        } else if(a[c]>0. && a[c]<std::numeric_limits<double>::min())alpha[c]=a[c]*area-outgoing;
        const bool balanced=!model.netBudget() || paired ||
            Math::DonorBudget::reconciled(area*minority(a[c]),alpha[c],outgoing);
        const double fraction=(alpha[c]+incoming)/area;
        const double otherLeft=signedFlow?std::fma(1.-minority(a[c]),area,-other):0.;
        if(!(balanced && alpha[c]>=0. && otherLeft>=0. && fraction>=0. && fraction<=1.) && grid_.globalCell(c)<failure) {
            failure=grid_.globalCell(c);
            std::ostringstream s;
            s<<std::setprecision(17)<<" alphaOld="<<a[c]<<" area="<<area<<" factor="<<w.factor[c]
             <<" retained="<<alpha[c]<<" out="<<outgoing<<" in="<<incoming<<" minorityEnd="<<fraction;
            for(int d=0;d<2;++d)for(int sign:{-1,1}) {
                const int f=d*n+(sign>0?c:c-grid_.stride[d]);
                s<<" [q="<<sign*w.swept[f]<<" target="<<w.target[f]<<" phase="<<sign*phase[f]<<"]";
            }
            if(signedFlow)s<<" otherRetained="<<otherLeft;
            detail=s.str();
        }
        alpha[c]=advanceGas?fraction:1.-fraction;
        // 多轮限制时，始末都纯的格也可能限制邻面的反扩散。采样必须封闭所有有请求的边。
        const auto requested=[&] {
            for(int d=0;d<2;++d)for(int sign:{-1,1}) {
                const int t=c+sign*grid_.stride[d],f=d*n+(sign>0?c:t);
                if(w.swept[f]==0.)continue;
                const double donor=sign*w.swept[f]>0.?a[c]:grid_.active(t)?a[t]:
                    grid_.boundary(c,2*d+int(sign>0))->gasFraction;
                if(w.target[f]!=minority(donor))return true;
            }
            return false;
        };
        if(sample && (model.sampleAllCorrections || (a[c]>0. && a[c]<1.) ||
                      (alpha[c]>0. && alpha[c]<1.) || (local && requested()))) {
            sample->keys.push_back(grid_.globalCell(c));
            sample->samples.insert(sample->samples.end(),{a[c],alpha[c],w.factor[c]});
            if(moving) {
                const bool mixed=a[c]>0. && a[c]<1.;
                sample->samples.insert(sample->samples.end(),{mixed?normal_[c]:0.,mixed?normal_[n+c]:0.,w.motion[c]});
            }
            if(local)sample->samples.push_back(w.factor[n+c]);
            if(!w.freeLimits.empty())
                sample->samples.insert(sample->samples.end(),{w.freeLimits[c],w.freeLimits[n+c]});
            for(int d=0;d<2;++d)for(int sign:{-1,1}) {
                const int t=c+sign*grid_.stride[d],f=d*n+(sign>0?c:t);
                const double other=grid_.active(t)?a[t]:sign*w.swept[f]<0.?
                    grid_.boundary(c,2*d+(sign>0))->gasFraction:a[c];
                const double width=grid_.active(t)?grid_.span(t,d):0.;
                sample->samples.insert(sample->samples.end(),{w.swept[f],other,width});
                if(!moving)sample->samples.push_back(normalFace_[f]);
                sample->samples.insert(sample->samples.end(),{w.target[f],gas_[f],liquid_[f],massFlux[f]});
                if(sampleMoment)sample->samples.push_back(massMoment[f]);
            }
        }
    }
    const auto first=grid_.runtime.distributed()?grid_.runtime.globalMinimum(failure):failure;
    if(first<0)throw std::runtime_error("unsplitFCT needs finite paired mass fluxes and corrected face ratios in the selected advection and compression range");
    if(first!=none)
        throw std::runtime_error("unsplitFCT inventory violation at step "+std::to_string(step)+
                                 " global cell "+std::to_string(first)+(first==failure?detail:""));
    grid_.copy("volume.advected",alpha,1,3);
}

} // namespace SF::SolverAlgorithm
