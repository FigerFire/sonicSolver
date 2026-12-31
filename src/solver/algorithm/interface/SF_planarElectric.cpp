/// @file SF_planarElectric.cpp
/// @brief 串联半格与可选电极接触电阻，消去面电势，求有向电流、体积力及分项电功率。
#include "SF_planarElectric.h"
#include "core/interfaces/SF_log.h"
#include "methods/math/SF_phaseMixture.h"
#include "methods/math/discrete/SF_ohmicFace.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace SF::SolverAlgorithm {
PlanarElectric::PlanarElectric(const PlanarGrid& grid,const FDM::ElectricInput& input,Array* field)
    :grid_(grid),input_(input),
     projection_(grid.mesh,grid.block,grid.runtime,grid.owned,input.linear,
                 LinearAlgebra::GlobalDofSpace::ElectricPotential,input.referenceCell,0.),
     field_(field),potential_(grid.total),conductivity_(grid.total),current_(2*grid.total),heat_(grid.total),force_(2*grid.total),
     predicted_(3*grid.total),conductance_(3*grid.total),sums_(Contact+(input.contactResistance?4:0)) {
    if(input.carrierVelocity==FDM::ElectricInput::Velocity::OppositeFaces)
        pairedVelocity_.resize(2*grid.total);
    if(input.referenceCell>=0)origin_=input.referenceValue;
    else {
        const auto electrode=std::find_if(input.potential.begin(),input.potential.end(),[](const auto& v){return bool(v);});
        if(electrode==input.potential.end())throw std::invalid_argument("A current domain without prescribed voltage needs a reference potential");
        origin_=**electrode;
    }
    for(int c:grid_.owned)potential_[c]=input.initial-origin_;
    if(bool(field)!=bool(input.magneticZGradient))
        throw std::invalid_argument("A spatially imposed magnetic field requires its own bound cell values");
    double largest=std::abs(input.magneticZ);
    if(field) {
        const auto [gx,gy]=*input.magneticZGradient;
        bool valid=true;
        largest=0.;
        for(int c:grid_.owned) {
            const double b=std::fma(gy,grid_.y[c],std::fma(gx,grid_.x[c],input.magneticZ));
            valid=valid && std::isfinite(b);
            for(int id:grid_.fieldCells(c))(*field)[id]=b;
            largest=std::max(largest,std::abs(b));
        }
        grid_.require(valid,"Imposed Bz is not finite at an active cell centre");
        // 这里直接借用登记场，两层的共享点都要就绪。该场不经过端点的双层写回。
        grid_.copy({{"electric.magneticZ",*field}},1,-1);
    }
    if(input.law==FDM::ElectricInput::Law::Inductionless) {
        const double sigma=std::max({input.liquid,input.gas,input.dispersed.value_or(0.)});
        damping_=sigma*largest*largest;
        grid_.require(largest==0. || sigma==0. || (damping_>0. && std::isfinite(damping_)),"Unrepresentable magnetic damping coefficient");
    }
}

int PlanarElectric::boundary(const PlanarGrid::Face& f) const {
    const int side=2*f.axis+(f.exterior>0);
    return grid_.exteriorSide(f.interior(),side)?side:grid_.model.internalWall.value();
}

double PlanarElectric::emf(const Array* velocity,int c,int axis) const {
    // U × B 的两个分量。动生项按半格长度平均，不能用两格电导率分别乘后再取均值。
    if(input_.law!=FDM::ElectricInput::Law::Inductionless)return 0.;
    return (axis?-(*velocity)[c]:(*velocity)[grid_.total+c])*magneticZ(c);
}

const PlanarElectric::Array& PlanarElectric::projectInlet(const Array& alpha,const Array* occupied) {
    if(pendingAlpha_ || input_.law==FDM::ElectricInput::Law::Inductionless)
        throw std::logic_error("Planar inlet projection requires one electrostatic solve per endpoint");
    project(alpha,nullptr,occupied);
    pendingAlpha_=&alpha;
    pendingOccupied_=occupied;
    return flux_;
}

void PlanarElectric::project(const Array& alpha,const Array* velocity,const Array* occupied) {
    const double h=grid_.h;
    const bool rectangular=grid_.rectilinear();
    if(bool(occupied)!=bool(input_.dispersed))throw std::invalid_argument("Electrical conductivity and particle occupancy disagree");
    bool valid=true;
    const bool variable=input_.insulatingPhase();
    bool changed=variable && regions_.builds==0;
    for(int c:grid_.owned) {
        const double a=alpha[c],beta=occupied?(*occupied)[c]:0.;
        const double sigma=occupied?Math::phaseBlend(1.,a,input_.liquid,input_.gas,beta,*input_.dispersed):
                                    Math::phaseBlend(1.,a,input_.liquid,input_.gas);
        // 只有正份额全部来自绝缘材料时才允许严格零。正电导乘积下溢不能改变导电图。
        const bool insulating=variable && (1.-a==beta || input_.liquid==0.) &&
            (a==0. || input_.gas==0.) && (beta==0. || *input_.dispersed==0.);
        valid=valid && std::isfinite(sigma) && a>=0. && beta>=0. && 1.-a>=beta && (insulating?sigma==0.:sigma>0.);
        if(variable && ((conductivity_[c]==0.)!=insulating ||
                        (regions_.tracksWeights && conductivity_[c]!=sigma)))changed=true;
        conductivity_[c]=sigma;
    }
    if(variable) {
        const double state=grid_.runtime.globalMaximum(!valid?2.:changed?1.:0.);
        if(state==2.)throw std::runtime_error("Current continuity needs nonnegative fractions and representable positive conductivity wherever a conducting constituent is present");
        changed=state>0.;
    } else grid_.require(valid,"Charge continuity needs a finite positive conductivity at every active cell, including occupied cells");
    if(!velocity || pairedVelocity_.empty())grid_.copy("electric.sigma",conductivity_,1,1);
    else grid_.copy({{"electric.sigma",conductivity_},{"electric.velocity",pairedVelocity_,2}},1);
    for(const auto& face:grid_.faces) {
        const int f=face.slot,d=face.axis;
        if(face.patch) {
            const int side=boundary(face);
            const auto& potential=input_.potential[side];
            if(const auto& current=input_.normalCurrent[side]) {
                predicted_[f]=face.exterior*(*current);
                conductance_[f]=0.;
                valid=valid && (*current==0. || conductivity_[face.interior()]>0.);
                continue;
            }
            if(!potential || conductivity_[face.interior()]==0.) {
                // 绝缘直接给定 J.n = 0，包括贴壁动生电场存在的情形。
                predicted_[f]=conductance_[f]=0.;
                continue;
            }
            const int c=face.interior();
            const auto term=Math::electrodeOhmicFace(conductivity_[c],grid_.span(c,d),emf(velocity,c,d),
                                                     face.exterior,*potential-origin_,
                                                     input_.contactResistance?(*input_.contactResistance)[side]:0.);
            conductance_[f]=term.response;
            predicted_[f]=term.predicted;
        } else {
            const int l=face.lower,r=face.upper;
            if(conductivity_[l]==0. || conductivity_[r]==0.) {
                // 两个半格串联。任一个为理想绝缘体，含动生电压的整个支路都断开。
                predicted_[f]=conductance_[f]=0.;
                continue;
            }
            if(rectangular) {
                const auto [lo,hi]=std::minmax(conductivity_[l],conductivity_[r]);
                const double dl=.5*grid_.span(l,d),dr=.5*grid_.span(r,d);
                // 乘以较小电导率再求逆，避免显式构造极大比电阻；低电导一侧保留自身半格长度。
                const double scaled=conductivity_[l]<=conductivity_[r]?dl+dr*(lo/hi):dr+dl*(lo/hi);
                conductance_[f]=lo/scaled;
                predicted_[f]=conductance_[f]*(dl*emf(velocity,l,d)+dr*emf(velocity,r,d));
            } else {
                const auto term=Math::equalOhmicFace(conductivity_[l],conductivity_[r],h,emf(velocity,l,d),emf(velocity,r,d));
                conductance_[f]=term.response;
                predicted_[f]=term.predicted;
            }
        }
        valid=valid && conductance_[f]>0. && std::isfinite(conductance_[f]) && std::isfinite(predicted_[f]);
    }
    grid_.require(valid,"Current requires representable electrode coefficients and positive conductivity on each nonzero fixedCurrentDensity face");
    grid_.copyFaces({{"electric.predicted",predicted_},
                     {"electric.response",conductance_,State::ExchangeKind::CanonicalFaceCoefficient}});
    // 正导纳表示本片真正接到定势端。内壁映射已经用于本面的闭合，不在分片时重新猜测。
    if(changed)projection_.anchorConductors(conductivity_,conductance_,regions_,input_.weightedReference(),
                                             grid_.relativeWidths(),input_.drivenCurrent()?&predicted_:nullptr);
    // 传给投影的量均为密度。行装配才乘切向面长，回写得到的仍为 J [A/m²]。
    divergence_=projection_.solve(predicted_,conductance_,potential_,flux_,grid_.relativeWidths(),std::nullopt,regions_.rows)/h;
}

void PlanarElectric::solve(const Array& alpha,const Array& cells,const Array& faces,const Array* occupied) {
    const int n=grid_.total;
    if(!pairedVelocity_.empty()) {
        // 与力从格心分到面互为转置。常 Bz 下每个完整对偶环的动生电压取决于四格面散度之和。
        for(int c:grid_.owned)for(int d=0;d<2;++d) {
            const int f=d*n+c;
            pairedVelocity_[f]=.5*faces[f-grid_.stride[d]]+.5*faces[f];
        }
        if(pendingAlpha_)grid_.copy("electric.velocity",pairedVelocity_,2,1);
    }
    const auto& velocity=pairedVelocity_.empty()?cells:pairedVelocity_;
    if(pendingAlpha_) {
        if(pendingAlpha_!=&alpha || pendingOccupied_!=occupied)
            throw std::logic_error("Electrode current and mechanical power require the same planar phase endpoint");
        pendingAlpha_=pendingOccupied_=nullptr;
    } else project(alpha,&velocity,occupied);
    bool valid=std::isfinite(divergence_);
    std::fill(sums_.begin(),sums_.end(),0.);
    maxForce_=0.;
    for(int c:grid_.owned) {
        // 同一格两个正交分量各占两份半格。平方必须先于平均，才能与面电阻的耗散一致。
        const double area=grid_.area(c);
        double q=0.;
        for(int d=0;d<2;++d) {
            const int i=d*n+c;
            const double lo=flux_[i-grid_.stride[d]],hi=flux_[i];
            valid=Math::ohmicPair(lo,hi,conductivity_[c],current_[i],q) && valid;
        }
        heat_[c]=q;
        const double b=magneticZ(c);
        force_[c]=current_[n+c]*b;
        force_[n+c]=-current_[c]*b;
        maxForce_=std::max(maxForce_,std::abs(force_[c])+std::abs(force_[n+c]));
        sums_[ForceX]+=area*force_[c];sums_[ForceY]+=area*force_[n+c];
        sums_[Joule]+=area*q;
        sums_[Mechanical]+=area*(force_[c]*velocity[c]+force_[n+c]*velocity[n+c]);
        if(!pairedVelocity_.empty()) {
            sums_[CellWork]+=area*(force_[c]*cells[c]+force_[n+c]*cells[n+c]);
            // 从规范单元读取两张法向面的真值。定法速面上这部分功与约束反力成对，不能归给可校正面。
            for(int d=0;d<2;++d)for(int side=0;side<2;++side) {
                const auto* patch=grid_.boundary(c,2*d+side);
                using Kind=PlanarGrid::Patch::Kind;
                if(patch && patch->kind!=Kind::Pressure && patch->kind!=Kind::TotalReducedPressure)
                    sums_[FixedFaceWork]+=.5*area*force_[d*n+c]*faces[d*n+c-(side?0:grid_.stride[d])];
            }
        }
        valid=valid && std::isfinite(potential(c)) && std::isfinite(q) && std::isfinite(maxForce_);
    }
    for(const auto& face:grid_.faces)if(face.patch) {
        const int side=boundary(face);
        const double outward=face.exterior*grid_.span(face.interior(),1-face.axis)*flux_[face.slot];
        sums_[side]+=outward;
        if(input_.potential[side] || input_.normalCurrent[side]) {
            if(input_.potential[side])sums_[Power]-=outward*(*input_.potential[side]-origin_);
            else if(*input_.normalCurrent[side]!=0.) {
                const int c=face.interior(),d=face.axis;
                const double j=face.exterior*flux_[face.slot];
                const double terminal=Math::currentTerminalVoltage(potential_[c],conductivity_[c],
                    grid_.span(c,d),emf(&velocity,c,d),face.exterior,j,input_.contactResistance?(*input_.contactResistance)[side]:0.);
                valid=valid && j==*input_.normalCurrent[side] && std::isfinite(terminal) && outward!=0.;
                sums_[Power]-=outward*terminal;
            } else valid=valid && outward==0.;
            if(input_.contactResistance) {
                // 外向 Jn 产生液侧到电极的电压降 R Jn。界面耗散只在该规范面上记一次，不加进 heat_。
                const double drop=(*input_.contactResistance)[side]*(face.exterior*flux_[face.slot]);
                sums_[Contact+side]+=drop*outward;
            }
        }
        else valid=valid && outward==0.;
    }
    // 输入功用电压差计，避免很大的任意电势零位乘微小电流不平衡。
    valid=grid_.runtime.globalSumWithValidity(sums_,valid);
    if(!std::all_of(sums_.begin(),sums_.end(),[](double x){return std::isfinite(x);}))
        throw std::runtime_error("Non-finite electric current, resistance loss or Lorentz power");
    if(!valid)throw std::runtime_error("Non-finite current solution, invalid Joule heat or conducting insulating face");
    grid_.copy({{"electric.current",current_,2},{"electric.force",force_,2},{"electric.heating",heat_}},1);
}

double PlanarElectric::stepLimit(double cfl,double maximum,double minimumDensity) const {
    // 给定驱动的位移尺度 a dt²/2；动生项另按 σ B² / ρ 限制显式磁阻尼。
    double dt=maximum;
    if(maxForce_>0.)dt=std::min(dt,std::sqrt(2.*cfl*grid_.h*minimumDensity/maxForce_));
    if(damping_>0.)dt=std::min(dt,cfl/(damping_/minimumDensity));
    return dt;
}

void PlanarElectric::report(int step,double time) const {
    if(!SF::logFromThisProcess())return;
    const double net=(sums_[Left]+sums_[Right])+(sums_[Bottom]+sums_[Top]);
    const bool motion=input_.law==FDM::ElectricInput::Law::Inductionless;
    double defect=sums_[Power]-sums_[Joule]-(motion?sums_[Mechanical]:0.);
    double contact=0.;
    if(input_.contactResistance) {
        contact=(sums_[Contact+Left]+sums_[Contact+Right])+(sums_[Contact+Bottom]+sums_[Contact+Top]);
        defect-=contact;
    }
    std::ostringstream s;
    s<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" maxDivJ="<<divergence_
      <<" potentialIterations="<<projection_.iterations()<<" solverResidual="<<projection_.solverResidual()
      <<" netCurrent="<<net<<" left="<<sums_[Left]<<" right="<<sums_[Right]
      <<" bottom="<<sums_[Bottom]<<" top="<<sums_[Top]<<" electricPower="<<sums_[Power]
      <<" joulePower="<<sums_[Joule]<<" mechanicalPower="<<sums_[Mechanical]
      <<" powerDefect="<<defect
      <<" forceX="<<sums_[ForceX]<<" forceY="<<sums_[ForceY];
    if(input_.contactResistance)
        s<<" contactPower="<<contact<<" contactLeft="<<sums_[Contact+Left]<<" contactRight="<<sums_[Contact+Right]
         <<" contactBottom="<<sums_[Contact+Bottom]<<" contactTop="<<sums_[Contact+Top];
    if(!pairedVelocity_.empty())
        s<<" fixedVelocityPower="<<sums_[FixedFaceWork]<<" freeVelocityPower="<<sums_[Mechanical]-sums_[FixedFaceWork]
         <<" cellPower="<<sums_[CellWork];
    if(!regions_.rows.empty())
        s<<" insulatingCells="<<regions_.inactive<<" floatingReferences="<<regions_.floating<<" regionBuilds="<<regions_.builds
         <<" potentialDatum="<<origin_;
    projection_.writeEquationTransfers(s);
    SF::broadcast("Electric ",s.str());
}
} // namespace SF::SolverAlgorithm
