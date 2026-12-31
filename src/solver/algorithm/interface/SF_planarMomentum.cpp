/// @file SF_planarMomentum.cpp
/// @brief 用相同的面质量完成分向或非分向动量对流，装配显式牛顿应力和同位面平衡力投影。
#include "SF_planarMomentum.h"
#include "SF_phaseViscosity.h"
#include "methods/math/discrete/SF_faceHistory.h"
#include "methods/math/discrete/SF_traceSlope.h"
#include "methods/math/discrete/SF_phaseCompression.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace SF::SolverAlgorithm {
namespace {
using Kind=FDM::InterfacePatch::Kind;
using Array=PlanarMomentum::Array;

/// 逐分量取同号两差中绝对值较小者。自变量为以格距计的流向坐标。
double minmod(double left,double right) {
    if(left>0. && right>0.)return std::min(left,right);
    if(left<0. && right<0.)return std::max(left,right);
    return 0.;
}

/// 两格仅有一条格内截线时，面力沿用该截线上的曲率。两格均为异相纯格时，
/// 界面就在公共面，左右各持半条边的测度。调用处已排除无相分数跳跃的面。
double cutWeightedCurvature(const GeometricTransport& geometry,int l,int r) {
    const auto& a=geometry.alpha;
    const auto& k=geometry.curvature;
    const bool left=a[l]>0. && a[l]<1.,right=a[r]>0. && a[r]<1.;
    if(!left && !right)return .5*(k[l]+k[r]);
    if(!left || !right)return left?k[l]:k[r];
    // 相对 h₀ 归一的两条真实长度在同一单位下比较。差值形式保留相同曲率。
    const double wl=geometry.cutMeasure(a,l),wr=geometry.cutMeasure(a,r);
    return k[l]+wr/(wl+wr)*(k[r]-k[l]);
}

/// 两个端点各自的 3×3 二项式卷积相加，得到法向 [1,3,3,1]、切向 [1,2,1] 的面模板。
/// 由每格面内相分数的单边总变差估计界面测度。实际压差仍用原面两侧的相分数跳跃。
/// 只用于非零跳跃的内面。两个端点各自的权重都严格为正。最远读取 alpha 三层、曲率两层。
double variationWeightedCurvature(const PlanarGrid& grid,const GeometricTransport& geometry,
                                  int l,int axis) {
    const auto& a=geometry.alpha;
    const auto& k=geometry.curvature;
    const int normal=grid.stride[axis],tangent=grid.stride[1-axis];
    double weight=0.,mean=0.;
    for(int j=-1;j<=1;++j)for(int i=-1;i<=2;++i) {
        const int c=l+i*normal+j*tangent;
        if(!grid.active(c))continue;
        const auto jump=[&](int t) {return grid.active(t)?std::abs(a[t]-a[c]):0.;};
        const double x=jump(c-1)+jump(c+1);
        const double y=jump(c-grid.stride[1])+jump(c+grid.stride[1]);
        if(x==0. && y==0.)continue; // 恒定相分数平台上离散界面测度为零。
        const double w=(i==0 || i==1?3.:1.)*(j==0?2.:1.)*std::hypot(x,y);
        weight+=w;
        // 递推加权均值使所有非零权重处的常曲率精确再现，不给微小面积设人为下限。
        mean+=(w/weight)*(k[c]-mean);
    }
    return mean;
}

/// 边界距中心 h/2，差分用线性延拓。对称面法向为奇，切向为偶。
double exteriorValue(const FDM::InterfacePatch& b,int component,int normal,double value,double outward,double prescribed) {
    if(b.kind==Kind::Velocity || b.kind==Kind::NoSlip)return 2.*prescribed-value;
    if((b.kind==Kind::Slip && component==normal) || (b.fixesTangent(outward) && component!=normal))
        return -value;
    return value;
}
}

double PlanarMomentum::harmonic(double a,double b) {return 2.*a*b/(a+b);}

PlanarMomentum::FaceViscosity PlanarMomentum::faceViscosity(int l,int r,int axis,double left,double right) const {
    using Model=FDM::ImmiscibleInput;
    const bool n=grid_.model.normalViscosity==Model::NormalViscosity::Linear;
    const bool t=grid_.model.interiorShear==Model::InteriorShear::Linear;
    if(n && t) {
        const double mu=grid_.atFace(l,r,axis,left,right);
        return {mu,mu};
    }
    // 线性插值中左值乘右格宽，串联时左格阻力乘自身宽度。分层混合面另按 PLIC 积分。
    const double a=grid_.span(l,axis),b=grid_.span(r,axis);
    const double series=grid_.rectilinear()?(a+b)/(a/left+b/right):harmonic(left,right);
    if(!n && !t)return {series,series};
    const double linear=grid_.atFace(l,r,axis,left,right);
    return {n?linear:series,t?linear:series};
}

PlanarMomentum::PlanarMomentum(const PlanarGrid& grid)
    :grid_(grid),projection_(grid.mesh,grid.block,grid.runtime,grid.owned,grid.model.linear,grid.model.gauge),
     speed_(3*grid.total),predicted_(3*grid.total),response_(3*grid.total),base_(3*grid.total),
     intermediate_(grid.model.unsplit()?0:2*grid.total),inertial_(2*grid.total),gradient_(4*grid.total),
     capillary_((grid.model.usesCapillaryLoops()?3:2)*grid.total),
     momentumFace_{Array(3*grid.total),Array(3*grid.total)} {
    if(grid.model.hasVariableFeed()) {
        electrodeSpeed_.resize(2*grid.total);
        candidateNormal_.resize(2*grid.total);
        bool stencil=true;
        for(const auto& face:grid.faces)if(face.patch && face.patch->variableFeed()) {
            const int c=face.interior(),d=face.axis,side=2*d+(face.exterior>0);
            const int s=grid.stride[1-d];
            const auto sample=[&](int i){return grid.exteriorSide(i,side);};
            // 不能跨无效格或转角取样。每轴每格一个槽，两个相对的供气面不能共用。
            stencil=stencil && sample(c) && !(grid.exteriorSide(c,side^1) && grid.model.boundary[side^1].variableFeed())
                && ((sample(c-s) && sample(c+s)) || (sample(c-s) && sample(c-2*s)) || (sample(c+s) && sample(c+2*s)));
        }
        grid.require(stencil,"Planar faradaicInlet needs distinct normal traces and three contiguous active samples in the electrode tangent for symmetric stress");
    }
    if(grid.model.usesCapillaryLoops() || grid.model.pairedExchange())meanCirculation_.resize(grid.total);
    if(grid.model.usesCapillaryLoops() || grid.model.tangentialExchange()) {
        // 格内份额权至多为常权的 12 倍。带掩膜或伸缩时用关联矩阵范数和最大边长比的上界。
        const bool subcell=grid.model.capillaryBalance==FDM::ImmiscibleInput::CapillaryBalance::SubcellCirculation;
        double ratio=1.;
        if(grid.rectilinear())for(const auto& f:*grid.model.planarFaces)
            for(std::size_t k=1;k<f.size();++k)ratio=std::max(ratio,(f[k]-f[k-1])/grid.h);
        if(grid.model.usesCapillaryLoops())
            capillaryStepFactor_=grid.fullSquarePlane()?9./std::sqrt(subcell?177.:89.):
                1./std::sqrt(1.+(subcell?8.:2./3.)*ratio);
        if(grid.model.tangentialExchange()) {
            // 方格用 ||PC||，一般网格用 ||C|| 和最宽边。配对两端的单次增量各不超过单边增量的一半。
            const double bound=grid.fullSquarePlane()?std::sqrt(8./27.):std::sqrt(2.)*ratio;
            capillaryStepFactor_/=grid.model.pairedExchange()?1.+.5*bound:std::sqrt(1.+bound);
        }
    }
    if(grid.model.boundedMomentum())momentScale_.resize(grid.total);
    if(grid.model.projectedStress()) {
        auto& frozen=frozen_.emplace();
        if(grid.model.projectedConvection())linearization_.resize(2*grid.total);
        else frozen.advectedVelocity.resize(2*grid.owned.size());
    }
    if(grid.model.linearUpwind())deferredGradient_.resize(4*grid.total);
    if(grid.model.viscousDiagonal()) {
        momentumDiagonal_.resize(2*grid.total);
        for(auto& coefficient:tractionCoefficients_)coefficient.resize(3*grid.total);
    }
    if(grid.model.transportedViscosity() && grid.model.unsplit() &&
       (grid.model.usesShearRate() || grid.model.liquid.mu!=grid.model.gas.mu))viscosityUpper_.resize(grid.total);
    if(grid.model.usesShearRate()) {
        shearRate_.resize(grid.total);
        phaseMu_.resize(2*grid.total);
        const auto init=[&](const FDM::ImmiscibleInput::Material& phase,int offset) {
            std::fill_n(phaseMu_.begin()+offset,grid.total,phase.mu);
            if(phase.rheology)tangentScale_=std::max(tangentScale_,phase.rheology->index);
        };
        init(grid.model.liquid,0);
        init(grid.model.gas,grid.total);
    }
    if(grid.model.interiorShear==FDM::ImmiscibleInput::InteriorShear::LayeredShear)
        interiorShear_.resize(2*grid.total);
    if(grid.model.wallTraction!=FDM::ImmiscibleInput::WallTraction::CellMixture)
        wallViscosity_.resize(2*grid.total);
    if(!wallViscosity_.empty() || grid.model.tractionSampleInterval)
        for(const auto& face:grid.faces)
            if(face.patch && face.patch->kind==Kind::NoSlip)walls_.push_back(&face);
}

void PlanarMomentum::recoverCarrier(const Array& occupied) {
    for(const auto& face:grid_.faces) {
        const int f=face.slot;
        intrinsic_[f]=face.patch?speed_[f]:(speed_[f]-volume_->rate[f])/volume_->opening(grid_,occupied,f,face.lower,face.upper);
    }
    grid_.copyFaces({{"volume.intrinsicVelocity",intrinsic_}});
}

void PlanarMomentum::prescribeInlet(int axis,int cell,std::size_t slot,double speed) {
    candidateNormal_[axis*grid_.total+cell]=predicted_[slot]=base_[slot]=speed;
}

void PlanarMomentum::copyInlet() {
    grid_.copy("volume.electrodeSpeed",candidateNormal_,2,2);
}

double PlanarMomentum::boundarySpeed(const PlanarGrid::Patch& patch,int c,int d,int axis,const Array& trace) const {
    return d==axis && patch.variableFeed()?trace[axis*grid_.total+c]:patch.velocity[d];
}

double PlanarMomentum::electrodeGradient(const PlanarGrid::Face& face,const Array& trace) const {
    const int c=face.interior(),axis=face.axis,t=1-axis,side=2*axis+(face.exterior>0),s=grid_.stride[t];
    const auto* u=trace.data()+axis*grid_.total+c;
    if(grid_.exteriorSide(c-s,side) && grid_.exteriorSide(c+s,side))
        return Math::traceInteriorSlope(u[-s],u[0],u[s],grid_.spacing(c,c-s,t),grid_.spacing(c,c+s,t));
    const int sign=grid_.exteriorSide(c+s,side)?1:-1,k=sign*s;
    return Math::traceEndSlope(u[0],u[k],u[2*k],grid_.spacing(c,c+k,t),grid_.spacing(c+k,c+2*k,t),sign);
}

void PlanarMomentum::initialFlux(const Array& a,const Array& velocity,const PlanarGrid::Displacement* volume) {
    knownPressure_.clear();
    volume_=volume;
    if(volume_) {
        intrinsic_.resize(3*grid_.total);
        if(frozen_)frozen_->carrierSpeed.resize(intrinsic_.size());
    }
    // 求速度约束的初始压力冲量。只有指定的速度和密度参加，真实外压、重力、张力从首步施加。
    assemble(a,velocity,nullptr,1.,nullptr,nullptr,nullptr);
    Array impulse(grid_.total);
    solvePressure(impulse,true);
}

double PlanarMomentum::stableStep(const Array& a,const Array& velocity,const GeometricTransport& geometry,
                                  int step,double cfl,double maximum,const std::vector<PlanarGrid::CellForce>* forces) {
    const auto& model=grid_.model;
    const bool wallsReady=model.transportedViscosity() || prepareWalls(a,velocity,geometry,step);
    if(!model.transportedViscosity() && (!interiorShear_.empty() || model.interiorShearSampleInterval))
        prepareInteriorShear(a,velocity,geometry,step);
    const int n=grid_.total;
    const double h=grid_.h;
    const bool rectangular=grid_.rectilinear();
    double dt=maximum;
    if(model.sigma>0.) {
        const double wave=std::sqrt((model.liquid.rho+model.gas.rho)*h*h*h/(4.*3.14159265358979323846*model.sigma));
        dt=std::min(dt,.5*wave*capillaryStepFactor_);
    }
    // flow/h 为总体积出入率上界。独立压缩的气液乘积至多为 1/4，故修正量须计入全部四面。
    const auto rates=[&](int c) {
        double in=0.,out=0.;
        for(int d=0;d<2;++d)for(int sign:{-1,1}) {
            const int f=d*n+(sign>0?c:c-grid_.stride[d]);
            const double normal=rectangular?sign*speed_[f]*(h/grid_.span(c,d)):sign*speed_[f];
            out+=std::max(0.,normal);in+=std::max(0.,-normal);
        }
        const double flow=std::max(in,out);
        const double coupled=model.tangentialExchange()?flow+geometry.exchangeRate(c):flow;
        return std::pair{coupled,Math::phaseSpeedBound(coupled,in,out,model.counterflow(),model.compression)};
    };
    // 非分向子段共用同一速度场。对所有可能获准的 dt，|Δα| ≤ dt*phase/h。
    // 这里只界定混合系数，不改动输运的气量。相邻行都读上界，不能只发给规范面持有者。
    if(needsCommonStepBound()) {
        for(int c:grid_.owned) {
            const auto v=phaseViscosity(c);
            const double phase=rates(c).second;
            const double sweep=phase==0.?0.:std::min(1.,dt*phase/h);
            viscosityUpper_[c]=std::min(std::max(v.liquid,v.gas),
                std::fma(sweep,std::abs(v.gas-v.liquid),v.mixture(a[c])));
        }
        grid_.copy("volume.viscosityUpper",viscosityUpper_,1,1);
    }
    const auto viscosityBound=[&](int c) {
        if(needsCommonStepBound())return viscosityUpper_[c];
        const auto phases=phaseViscosity(c);
        return model.transportedViscosity()?std::max(phases.liquid,phases.gas):phases.mixture(a[c]);
    };
    const auto transport=[&](int c) {
        double diff=0.;
        const auto [flow,phase]=rates(c);
        const double mu=viscosityBound(c);
        for(int d=0;d<2;++d)for(int sign:{-1,1}) {
            const int s=grid_.stride[d],t=c+sign*s,f=d*n+(sign>0?c:c-s);
            const double width=grid_.span(c,d);
            if(grid_.active(t)) {
                if(!interiorShear_.empty())diff+=momentumFace_[0][f];
                else {
                    const double near=viscosityBound(t);
                    const auto pair=faceViscosity(c,t,d,mu,near);
                    // 转置部分插值的是应力乘积，调和黏度本身不能界定它的两端贡献。
                    const double bound=model.deferredTranspose()?std::max({pair.normal,pair.tangent,grid_.atFace(c,t,d,mu,near)}):
                        std::max(pair.normal,pair.tangent);
                    diff+=rectangular?bound*(h/width)*(h/grid_.spacing(c,t,d)):bound;
                }
            } else {
                // 终点的接触迹由邻域梯度决定，不能用本格库存变化限制。保留两种纯相黏度的包络。
                double bound=mu;
                if(!wallViscosity_.empty() && grid_.boundary(c,2*d+(sign>0))->kind==Kind::NoSlip) {
                    const auto v=phaseViscosity(c);
                    bound=model.transportedViscosity()?std::max(v.liquid,v.gas):std::max(mu,wallViscosity_[f]);
                }
                diff+=rectangular?2.*bound*(h/width)*(h/width):2.*bound;
            }
        }
        // 对正则幂律，沿应变方向的切线/割线为 1+(n−1)γ²/(γ²+γ₀²)，其余方向为 1。
        return std::array<double,3>{flow,tangentScale_*diff,phase};
    };
    // 选步和受力行共用同一对上界。仅限制时间提议，实际分向占位和扫量仍逐格核对。
    const auto displacement=[&](int c) {
        if(!volume_)return std::pair{1.,0.};
        return std::pair{1.-volume_->maxOccupancy(c),volume_->maxSweepSpeed(c)};
    };
    const auto oldDensity=[&](int c){return volume_?model.carrierDensity(a[c],volume_->old[c]):model.density(a[c]);};
    const double jump=std::abs(model.liquid.rho-model.gas.rho);
    for(int c:grid_.owned) {
        const auto [flow,diff,phase]=transport(c);
        const auto [capacity,displaced]=displacement(c);
        const double light=std::min(capacity*model.liquid.rho,model.gas.rho);
        // 有限占位下的载流体扫掠为 Q=T-J。对最小剩余容量限制实际流体出入速度上界。
        const double cellRate=rectangular?std::abs(velocity[c])*(h/grid_.span(c,0))+
            std::abs(velocity[n+c])*(h/grid_.span(c,1)):std::abs(velocity[c])+std::abs(velocity[n+c]);
        const double rate=std::max((flow+displaced)/capacity,cellRate);
        // 非分向方法要求同一格四面流入、流出均不超过半格。分向方法保持原有上限。
        const double advective=model.unsplit()?std::min(cfl,.5):cfl;
        if(rate>0.)dt=std::min(dt,advective*h/rate);
        // 扩散使用所选黏度上界、除以新密度下界。由本格相量的最大变化率和排量界得
        // rho_new >= max(rho_min, rho_old - load dt/h)。
        const double load=jump*phase+model.liquid.rho*displaced;
        const double bound=std::max(.45*light*h*h/diff,
            .45*oldDensity(c)*h*h/(diff+.45*h*load));
        dt=std::min(dt,bound);
    }
    // 只访问受力的规范行。限制 dt [R/h + (4 D/3 + Σ w k)/M_new] ≤ 1，
    // 其中 R 是较大流入/流出速度和，D 是各面黏度之和。两条质量下界均可单独使用。
    if(forces)for(const auto& force:*forces) {
        const auto [flow,diff,phase]=transport(force.cell);
        const auto [capacity,displaced]=displacement(force.cell);
        const double light=std::min(capacity*model.liquid.rho,model.gas.rho);
        // rates 和 diff 已归一到 h₀²。物理反力对角 [kg/(m s)] 也须按面积比换算。
        const double diagonal=4./3.*diff+force.resistance/grid_.weight(force.cell);
        const double m0=oldDensity(force.cell)*h*h,ml=light*h*h;
        const double rate=(flow+displaced)/(capacity*h);
        const double load=jump*phase+model.liquid.rho*displaced;
        const double bound=std::max(ml/(ml*rate+diagonal),m0/(m0*rate+diagonal+load*h));
        dt=std::min(dt,bound);
    }
    const double limit=grid_.runtime.globalMinimum(wallsReady?dt:-1.);
    if(limit<0.)throw std::runtime_error("Nonrepresentable mixture or layered shear resistance on a no-slip face");
    return limit;
}

int PlanarMomentum::convectionDepth() const {
    return grid_.model.usesMassMoment()?2:1;
}

void PlanarMomentum::budgetMomentum(const Array& before,const GeometricTransport& transport,int sub,int count) {
    const bool limit=!momentScale_.empty();
    bool valid=true;
    for(int c:grid_.owned) {
        double outgoing=0.,scale=1.,radius=0.;
        for(int d=0;d<2;++d) {
            const int s=grid_.stride[d];
            // 端格的该向斜率在面重构时为零，不应限制另一向。仍须扣除所有流出质量。
            const bool stencil=limit && grid_.active(c-s) && grid_.active(c+s);
            double moment=0.;
            for(int sign:{-1,1}) {
                const int f=d*grid_.total+(sign>0?c:c-s);
                const double m=sign*transport.massFlux[f];
                if(m<=0.)continue;
                outgoing+=m;
                if(stencil) {
                    const double j=sign*transport.massMoment[f];
                    moment+=j;
                    if(std::abs(j)>.5*m)scale=std::min(scale,(.5*m)/std::abs(j));
                }
            }
            radius+=std::abs(moment);
        }
        if(grid_.model.projectedConvection() && correctionChanges_.empty()) {
            // 积分面质量按 h₀² 归一化。除 A_c/h₀² 得两个速度方程共同的迎风对角 [kg/m³]。
            momentumDiagonal_[c]=momentumDiagonal_[grid_.total+c]=outgoing/grid_.weight(c);
        }
        const double mass=volume_?grid_.model.carrierDensity(before[c],volume_->occupancy(c,sub,count)):
                                   grid_.model.density(before[c]);
        const double retained=std::fma(mass,grid_.weight(c),-outgoing);
        if(retained<0.)impulses_.convectiveExcessMass-=retained*grid_.h*grid_.h;
        if(!limit)continue;
        if(!(retained>=0. && std::isfinite(retained) && std::isfinite(radius))) {
            valid=false;
            continue;
        }
        // 以本格全宽作坐标。流出各向一阶矩之和由剩余质量反向承担，限制其 1 范数。
        // 一个给体只使用一个比例，两向线性增量同缩，面质量及其几何记录保持原值。
        if(radius>.5*retained)scale=std::min(scale,(.5*retained)/radius);
        momentScale_[c]=scale;
        if(scale<1.)impulses_.momentLimitedCells+=1.;
    }
    if(limit) {
        grid_.require(valid,"boundedMinmod requires finite face moments and nonnegative retained donor mass over each momentum update. Step-start velocities cannot carry mass received between sweeps");
        grid_.copyFaceCells({{"volume.momentumSlope",momentScale_}});
    }
}

void PlanarMomentum::convectSubcycle(const Array& before,const Array& velocity,
                                      const GeometricTransport& geometry,double dt,int sub,int step) {
    if(!sub)impulses_={};
    const int count=grid_.model.sweepSubcycles;
    // 全部规范面在更新任何格心前已构造并同步。后续段的输入与输出可以共用惯性速度存储。
    convect(before,sub?inertial_:velocity,geometry,dt/count,step,sub);
    if(sub+1<count)grid_.copy("volume.subcycleVelocity",inertial_,2,convectionDepth());
}

void PlanarMomentum::convect(const Array& a,const Array& velocity,
                             const GeometricTransport& transport,double dt,int step,int sub,const Array* donorVelocity) {
    const int first=step%2;
    const int n=grid_.total;
    const auto& model=grid_.model;
    const bool rectangular=grid_.rectilinear();
    const bool simultaneous=model.unsplit();
    const bool relative=model.relativeMomentum();
    const int passes=simultaneous?1:2;
    const bool sync=model.subcycleMomentum();
    const int count=sync?model.sweepSubcycles:1;
    if(model.boundedMomentum() || donorVelocity || model.twoSidedLimiter())
        budgetMomentum(a,transport,sub,count);
    if(model.linearUpwind() && (!donorVelocity || correctionChanges_.empty())) {
        velocityGradient(velocity,deferredGradient_,electrodeSpeed_);
        grid_.copyFaceCells({{"volume.deferredGradient",deferredGradient_,4}});
    }
    const auto faces=[&](int axis,const Array& from) {
        const int s=grid_.stride[axis];
        for(int d=0;d<2;++d) {
            // 此轴与给体固壁相切时，仅沿流向的速度采用线性距壁剖面。质量本身仍决定上游及流向。
            const bool shear=d==axis && !transport.shearMass.empty();
            const auto& weight=shear?transport.shearMass:transport.massFlux;
            const auto& moment=shear?transport.shearMoment:transport.massMoment;
            for(const auto& face:grid_.faces)if(face.axis==axis) {
                const int f=face.slot;
                const double m=transport.massFlux[f];
                const bool inflow=face.exterior*m<0.;
                const int donor=inflow?face.interior():m>=0.?face.lower:face.upper;
                double u=from[d*n+donor];
                if(inflow && face.patch->kind==Kind::Velocity)u=boundarySpeed(*face.patch,face.interior(),d,axis,electrodeSpeed_);
                if(inflow && face.opening() && d!=axis) {
                    if(face.patch->fixesTangent(face.exterior*speed_[f]))u=0.;
                    impulses_.backflowTangent+=std::abs(m*u)*grid_.h*grid_.h;
                }
                momentumFace_[d][f]=relative?std::fma(weight[f],u,0.):weight[f]*u;
                if(model.linearUpwind() && !face.patch && m!=0.) {
                    // 正负质量分别从给体沿正负半格外推。修正冻结在对流区间起点，主项使用本轮给体。
                    const double offset=std::copysign(.5*grid_.span(donor,axis),m);
                    momentumFace_[d][f]+=m*offset*deferredGradient_[(2*d+axis)*n+donor];
                }
                if(!moment.empty() && !face.patch && m!=0.) {
                    // 两侧模板在同一分向版本上取值。端格的限制器按域外零跃度定义，斜率为零。
                    if(grid_.active(donor-s) && grid_.active(donor+s)) {
                        const int p=d*n+donor;
                        const double width=grid_.span(donor,axis);
                        // massMoment 的轴向坐标以给体全宽为单位。两侧差商先换到这一共同自变量。
                        const double slope=rectangular?
                            minmod((u-from[p-s])*width/grid_.spacing(donor,donor-s,axis),
                                   (from[p+s]-u)*width/grid_.spacing(donor,donor+s,axis)):
                            minmod(u-from[p-s],from[p+s]-u);
                        const double limited=momentScale_.empty()?slope:momentScale_[donor]*slope;
                        momentumFace_[d][f]+=limited*moment[f];
                    }
                }
                if(face.exterior)impulses_.advective[d]+=face.exterior*momentumFace_[d][f]*grid_.h*grid_.h;
            }
        }
    };
    for(int pass=0;pass<passes;++pass) {
        const bool last=pass+1==passes;
        const int direction=simultaneous?-1:pass==0?first:1-first;
        const auto& from=pass==0?velocity:intermediate_;
        auto& into=last?inertial_:intermediate_;
        const auto& before=pass==0?a:transport.intermediate;
        const auto& after=last?transport.alpha:transport.intermediate;
        // 点路径的两个方向只决定点通量。同步载流体从等份排量得到端点，分向载流体仍读实际中间占位。
        const auto density=[&](double fraction,int c,bool end) {
            if(!volume_)return model.density(fraction);
            if(simultaneous)return model.carrierDensity(fraction,volume_->occupancy(c,sub+int(end),count));
            const auto& start=pass==0?volume_->old:volume_->middle;
            const auto& finish=last?volume_->next:volume_->middle;
            return model.carrierDensity(fraction,end?finish[c]:start[c]);
        };
        // 同时更新时两向都用本次对流区间的起点速度。两个方向生成完再一次 COPY，共享面不能由下游格重算。
        if(simultaneous) {
            const auto& donor=donorVelocity?*donorVelocity:from;
            faces(0,donor);faces(1,donor);
        }
        else faces(direction,from);
        grid_.copyFaces({{"volume.momentumX",momentumFace_[0]},{"volume.momentumY",momentumFace_[1]}},direction);
        // 逐段推进可原地覆盖输入速度，必须在格心更新前保存。迭代对流每次重写同一份全步记录。
        if(last && volume_ && volume_->sample(step+1))
            captureParticleFaces(a,donorVelocity?*donorVelocity:velocity,transport,dt,first,sub,count);
        for(int d=0;d<2;++d) {
            const auto& flux=momentumFace_[d];
            for(int c:grid_.owned) {
                const int p=d*n+c;
                // 两向使用同一时间积分系数。以本次相量积分中实际选用的多数相修正投影散度。
                const double ref=sync?(a[c]<.5?model.liquid.rho:model.gas.rho):transport.dilatationDensity(a,c);
                const auto divergence=[&](int axis) {
                    const int hi=axis*n+c,lo=hi-grid_.stride[axis];
                    return dt/grid_.span(c,axis)*(speed_[hi]-speed_[lo]);
                };
                // 两个乘积各自舍入。若以 fma(-m,u,P) 代替 P−round(m u)，恒速下反而会留下乘法舍入项。
                const double base=from[p];
                const auto incoming=[&](const Array& values,bool subtractMass) {
                    const auto value=[&](int f) {
                        return subtractMass?values[f]-std::fma(transport.massFlux[f],base,0.):values[f];
                    };
                    const auto pair=[&](int axis) {
                        const int hi=axis*n+c,lo=hi-grid_.stride[axis];
                        return value(lo)-value(hi);
                    };
                    const double sum=simultaneous?pair(0)+pair(1):pair(direction);
                    return rectangular?sum/grid_.weight(c):sum;
                };
                const double dilatation=simultaneous?divergence(0)+divergence(1):divergence(direction);
                // 占位的变化已由点通量散度给出。压缩项固定取无散总通量，不能再扣一次点排量。
                const double rho0=density(before[c],c,false);
                const double rho1=density(after[c],c,true);
                // 两侧消费同一个按 h₀² 归一的面动量，只有在规范格更新时才除以 A_c/h₀²。
                const double net=incoming(flux,relative);
                const double start=velocity[p];
                if(relative) {
                    // 第二个分向的接收格参考是中间速度，膨胀项的乘子仍是完整区间的步首速度。
                    const double defect=(rho1-rho0)-incoming(transport.massFlux,false)-ref*dilatation;
                    const double coupled=base*defect*grid_.area(c);
                    impulses_.continuity[d]+=coupled;
                    impulses_.continuityL1[d]+=std::abs(coupled);
                    into[p]=base+(net+ref*(start-base)*dilatation)/rho1;
                } else {
                    const double m=rho0*base+net+ref*start*dilatation;
                    into[p]=m/rho1;
                }
                if(rectangular)impulses_.dilatation[d]+=ref*start*dilatation*grid_.area(c);
                else impulses_.dilatation[d]+=ref*start*dilatation*grid_.h*grid_.h;
            }
        }
        if(!last)grid_.copy("volume.intermediateVelocity",into,2,convectionDepth());
    }
}

void PlanarMomentum::velocityGradient(const Array& velocity,Array& gradient,const Array& trace) const {
    const int n=grid_.total;
    const double h=grid_.h;
    const bool rectangular=grid_.rectilinear();
    for(int c:grid_.owned)for(int d=0;d<2;++d)for(int axis=0;axis<2;++axis) {
        const int s=grid_.stride[axis],p=d*n+c;
        const auto u=[&](int sign) {
            const auto* b=grid_.boundary(c,2*axis+(sign>0));
            if(!b)return velocity[p+sign*s];
            const int f=axis*n+(sign>0?c:c-s);
            return exteriorValue(*b,d,axis,velocity[p],sign*speed_[f],boundarySpeed(*b,c,d,axis,trace));
        };
        if(rectangular) {
            // 格心处用非等距三点导数。物理边界位于本格的半宽，线性延拓点距本格心一整格。
            const double width=grid_.span(c,axis);
            const double dl=grid_.active(c-s)?grid_.spacing(c,c-s,axis):width;
            const double dr=grid_.active(c+s)?grid_.spacing(c,c+s,axis):width;
            gradient[(2*d+axis)*n+c]=(dr*((velocity[p]-u(-1))/dl)+dl*((u(1)-velocity[p])/dr))/(dl+dr);
        } else gradient[(2*d+axis)*n+c]=.5*(u(1)-u(-1))/h;
    }
}

void PlanarMomentum::prepareRheology(const Array& velocity) {
    // 必须在接受的面速度已知以后，回流开口的切向速度延拓由该面的流向决定。
    velocityGradient(velocity,gradient_,electrodeSpeed_);
    const int n=grid_.total;
    bool valid=true;
    for(int c:grid_.owned) {
        const double xx=gradient_[c],yy=gradient_[3*n+c];
        const double xy=gradient_[n+c]+gradient_[2*n+c];
        shearRate_[c]=std::hypot(std::sqrt(2.)*xx,std::sqrt(2.)*yy,xy);
        valid=valid && std::isfinite(shearRate_[c]);
    }
    valid=updatePhaseViscosities(grid_.model,grid_.owned,shearRate_,phaseMu_) && valid;
    grid_.require(valid,"regularizedPowerLaw needs finite shearRate and finite positive apparent viscosities on every active cell");
    grid_.copy({{"volume.velocityGradient",gradient_,4},{"volume.shearRate",shearRate_},
                {"volume.phaseViscosities",phaseMu_,2}},1);
}

void PlanarMomentum::stress(const Array& a,const Array& velocity,const Array& oldVelocity,const Array& next,double dt) {
    const int n=grid_.total;
    const auto& model=grid_.model;
    const double h=grid_.h;
    const bool rectangular=grid_.rectilinear();
    const bool assembleDiagonal=model.viscousDiagonal() && correctionChanges_.empty();
    const bool deferred=model.deferredTranspose();
    const auto& fraction=model.transportedViscosity()?next:a;
    // 首轮使用步首法速。重算投影应力要选候选迹，延迟的转置部分仍保留步首取值。
    const auto& trace=correctionChanges_.empty()?electrodeSpeed_:candidateNormal_;
    const auto& transposeTrace=deferred?electrodeSpeed_:trace;
    // 流变模型已经计算并同步步首梯度。延迟的转置部分在校正中只读该版本。
    if(correctionChanges_.empty()?shearRate_.empty():!deferred) {
        velocityGradient(deferred?oldVelocity:velocity,gradient_,transposeTrace);
        grid_.copyFaceCells({{"volume.velocityGradient",gradient_,4}});
    }
    for(const auto& face:grid_.faces) {
        const int l=face.lower,r=face.upper,axis=face.axis,t=1-axis,c=face.interior();
        const double spacing=face.patch?grid_.span(c,axis):grid_.spacing(l,r,axis);
        const auto viscosity=[&](int i){return phaseViscosity(i).mixture(fraction[i]);};
        const bool wet=face.patch && face.patch->kind==Kind::NoSlip &&
            model.wallTraction==FDM::ImmiscibleInput::WallTraction::ContactMixture;
        const double wallMu=face.patch?(wet?wallViscosity_[face.slot]:viscosity(c)):0.;
        const auto coefficients=face.patch?FaceViscosity{wallMu,wallMu}:
            faceViscosity(l,r,axis,viscosity(l),viscosity(r));
        const auto difference=[&](const Array& u,int component,const Array& boundaryTrace) {
            if(!face.patch)return (u[component*n+r]-u[component*n+l])/spacing;
            const double v=u[component*n+c];
            const double b=boundarySpeed(*face.patch,c,component,axis,boundaryTrace);
            return face.exterior*(exteriorValue(*face.patch,component,axis,v,face.exterior*speed_[face.slot],b)-v)/spacing;
        };
        for(int d=0;d<2;++d) {
            const auto normal=[&](int component) {return difference(velocity,component,trace);};
            const auto tangential=[&](int component) {
                const int p=(2*component+t)*n;
                if(!face.patch)return grid_.atFace(l,r,axis,gradient_[p+l],gradient_[p+r]);
                if(component==axis && face.patch->variableFeed())return electrodeGradient(face,transposeTrace);
                const auto kind=face.patch->kind;
                if(kind==Kind::Velocity || kind==Kind::NoSlip || (kind==Kind::Slip && component==axis) ||
                   (component!=axis && face.patch->fixesTangent(face.exterior*speed_[face.slot])))return 0.;
                return gradient_[p+c];
            };
            const bool layered=!wet && !wallViscosity_.empty() && d==t && face.patch && face.patch->kind==Kind::NoSlip;
            const bool pair=!interiorShear_.empty() && d==t && !face.patch;
            const double mu=pair?interiorShear_[face.slot].viscosity:layered?wallViscosity_[face.slot]:
                d==axis?coefficients.normal:coefficients.tangent;
            if(deferred) {
                // μ ∂_a U_d 用本轮两点差。转置偏量 ∂_d U_a − (2/3) δ_ad div U 在格心先乘 μ。
                const auto transpose=[&](int i) {
                    const double strain=d==axis?(gradient_[3*axis*n+i]-2.*gradient_[3*t*n+i])/3.:
                        gradient_[(2*axis+t)*n+i];
                    return viscosity(i)*strain;
                };
                const double explicitStress=face.patch?
                    wallMu*(d==axis?(difference(oldVelocity,axis,transposeTrace)-2.*tangential(t))/3.:tangential(axis)):
                    grid_.atFace(l,r,axis,transpose(l),transpose(r));
                momentumFace_[d][face.slot]=mu*normal(d)+explicitStress;
            } else {
                const double strain=d==axis?(4.*normal(axis)-2.*tangential(t))/3.:
                    pair?normal(t)+interiorShear_[face.slot].arm*tangential(axis):normal(t)+tangential(axis);
                momentumFace_[d][face.slot]=mu*strain;
            }
            if(assembleDiagonal) {
                // 本分量的法向差分贡献对角，交叉导数读取另一分量。定值面到格心只有半格。
                const bool fixed=face.patch && (face.patch->kind==Kind::Velocity || face.patch->kind==Kind::NoSlip ||
                    (face.patch->kind==Kind::Slip && d==axis) ||
                    (d==t && face.patch->fixesTangent(face.exterior*speed_[face.slot])));
                const double factor=face.patch?(fixed?2.:0.):1.;
                tractionCoefficients_[d][face.slot]=factor*(!deferred && d==axis?4./3.:1.)*mu/spacing;
            }
            if(face.exterior) {
                const double length=grid_.span(c,t);
                impulses_.stress[d]+=face.exterior*dt*length*momentumFace_[d][face.slot];
            }
        }
    }
    const PlanarGrid::FaceField tx{"volume.stressX",momentumFace_[0]},ty{"volume.stressY",momentumFace_[1]};
    if(assembleDiagonal) {
        using Kind=State::ExchangeKind;
        grid_.copyFaces({tx,ty,{"volume.tractionXX",tractionCoefficients_[0],Kind::CanonicalFaceCoefficient},
                             {"volume.tractionYY",tractionCoefficients_[1],Kind::CanonicalFaceCoefficient}});
        bool finite=true;
        for(int d=0;d<2;++d)for(int c:grid_.owned) {
            const auto& k=tractionCoefficients_[d];
            const double out=model.projectedConvection()?momentumDiagonal_[d*n+c]:0.;
            const double diagonal=out+dt*((k[c]+k[c-1])/grid_.span(c,0)+
                (k[n+c]+k[n+c-grid_.stride[1]])/grid_.span(c,1));
            finite=finite && std::isfinite(diagonal) && diagonal>=0.;
            momentumDiagonal_[d*n+c]=diagonal;
        }
        grid_.require(finite,"Nonfinite or negative stress diagonal in the pressure response");
        grid_.copyFaceCells({{"volume.momentumDiagonal",momentumDiagonal_,2}});
    } else grid_.copyFaces({tx,ty});
    if(!shearFaces_.empty())captureInteriorStress(velocity);
    for(int d=0;d<2;++d) {
        const auto& stress=momentumFace_[d];
        for(int c:grid_.owned) {
            const double dx=stress[c]-stress[c-1],dy=stress[n+c]-stress[n+c-grid_.stride[1]];
            const double rho=volume_?model.carrierDensity(next[c],volume_->next[c]):model.density(next[c]);
            const double change=rectangular?dt*(dx/grid_.span(c,0)+dy/grid_.span(c,1))/rho:
                dt*(dx+dy)/(h*rho);
            inertial_[d*n+c]+=change;
            // 这个数组只用于不同传递权的差量与面预测取样。物理单元已收到全部应力。
            if(!stressChange_.empty())stressChange_[d*n+c]=model.viscousDiagonal()?
                change*(rho/(rho+momentumDiagonal_[d*n+c])):change;
        }
    }
}

void PlanarMomentum::prepareCapillary(const GeometricTransport& geometry) {
    const auto& model=grid_.model;
    const auto& a=geometry.alpha;
    using Transfer=FDM::ImmiscibleInput::CurvatureTransfer;
    const double reference=model.separatesPressure()?model.referenceBend():0.;
    if(model.separatesPressure()) {
        // 势以初始背景相为零。这样单一背景相通向零表压开口时，静态圆滴内外都只需求解零余压。
        knownPressure_.resize(grid_.total);
        // local 不含外层端点。alpha 和活动标签已发布三层，面所有者可以在另一分区的行上求同一个势。
        for(int c=0;c<grid_.total;++c)if(grid_.active(c))
            knownPressure_[c]=(model.sigma*reference)*model.capillaryDifference(model.alpha0,a[c]);
    }
    for(const auto& face:grid_.faces)if(!face.patch) {
        const int f=face.slot,l=face.lower,r=face.upper,d=face.axis;
        capillary_[f]=0.;
        if(model.usesCapillaryTrace()) {
            if(a[l]==a[r] && (a[l]==0. || a[l]==1.))continue;
            const double kl=geometry.curvature[l]-reference,kr=geometry.curvature[r]-reference;
            const double jump=model.capillaryDifference(a[l],a[r]);
            const double skew=geometry.capillaryTraceSkew(l,r,d);
            // 左右半面沿同一势积分。差值形式使常曲率严格回到原压力模板，且不除以可能为零的相分数差。
            if(skew==jump)capillary_[f]=model.sigma*kl*jump;
            else if(skew==-jump)capillary_[f]=model.sigma*kr*jump;
            else if(model.curvatureTransfer==Transfer::TraceVariation && std::abs(skew)>std::abs(jump)) {
                // 两个半格增量异号时，(|u|-|v|)/(|u|+|v|)=(u+v)/(u-v)。
                // 分母严格非零。以两段的总变差配曲率，净压力仍只乘有向总跳跃。
                const double k=.5*(kl+kr)+.5*(kl-kr)*(jump/skew);
                capillary_[f]=model.sigma*k*jump;
            } else capillary_[f]=model.sigma*(.5*(kl+kr)*jump+.5*(kl-kr)*skew);
            continue;
        }
        if(model.capillaryIndicator(a[l])==model.capillaryIndicator(a[r]))continue;
        const double k=model.curvatureTransfer==Transfer::VariationWeighted
            ?variationWeightedCurvature(grid_,geometry,l,d)
            :model.curvatureTransfer==Transfer::CutLength
                ?cutWeightedCurvature(geometry,l,r):.5*(geometry.curvature[l]+geometry.curvature[r]);
        capillary_[f]=model.sigma*(k-reference)*model.capillaryDifference(a[l],a[r]);
    }
    if(!meanCirculation_.empty())balanceCirculation(geometry);
}

void PlanarMomentum::assemble(const Array& a,const Array& velocity,const GeometricTransport* geometry,
                              double dt,const Array* oldVelocity,const Array* lorentz,const Array* stressVelocity) {
    const auto& model=grid_.model;
    const int n=grid_.total;
    const double h=grid_.h;
    const bool rectangular=grid_.rectilinear();
    const Array* occupied=volume_?(geometry?&volume_->next:&volume_->old):nullptr;
    const auto density=[&](int c){return occupied?model.carrierDensity(a[c],(*occupied)[c]):model.density(a[c]);};
    const auto& oldFace=fluidSpeed();
    // H/A = U^k + rho/(rho+D) (U* - U^k)。两种预测共用一次应力通量和同一旧面历史。
    const auto cellBase=[&](int c,int d) {
        const int i=d*n+c;
        if(!stressVelocity)return velocity[i];
        const double rho=density(c),u=(*stressVelocity)[i];
        return std::fma(rho/(rho+momentumDiagonal_[i]),velocity[i]-u,u);
    };
    using Weight=FDM::ImmiscibleInput::FaceWeight;
    const bool inertia=model.velocityTransfer==Weight::FaceInertia;
    const bool viscousInertia=model.stressTransfer==Weight::FaceInertia;
    using Predictor=FDM::ImmiscibleInput::FacePredictor;
    const bool limitHistory=model.facePredictor==Predictor::FluxLimitedTransient;
    const bool mismatchCourant=model.facePredictor==Predictor::MismatchCourant;
    for(const auto& face:grid_.faces) {
        const int f=face.slot,d=face.axis,l=face.lower,r=face.upper;
        if(face.patch && !face.opening()) {
            base_[f]=predicted_[f]=boundarySpeed(*face.patch,face.interior(),d,d,candidateNormal_);
            response_[f]=0.;
            continue;
        }
        // 对应一阶迎风与中心黏性通量的对角速率。只作用于旧的面插值差，
        // 不衰减动量预测本身。开口左右使用同一内点，给定法向速度的面不参与。
        const auto baseSpeed=[&](int left,int right,double rho,double mL,double mR) {
            const int i=d*n+left,j=d*n+right;
            // 双半格质量回写每一端各取一半面增速，其质量内积伴随使用本次输运后的载流质量。
            // 两侧共同的切向宽和 1/2 约去。旧值与本步增量必须用同一权，开口只有一个内格。
            const auto interpolate=[&](double u,double v) {
                if(!inertia || left==right || (!rectangular && mL==mR))
                    return grid_.atFace(left,right,d,u,v);
                return u==v?u:(mL*u+mR*v)/(mL+mR);
            };
            const double vl=cellBase(left,d),vr=cellBase(right,d);
            if(!oldVelocity)return interpolate(vl,vr);
            const auto& old=*oldVelocity;
            const double mismatch=oldFace[f]-interpolate(old[i],old[j]);
            // e' = -|e| e / d 的精确区间解再乘以已有历史份额。只计算损失 1-w，
            // 以旧面速为基值累加增量，避免先形成接近 1 的 w 再相减。
            const auto dampMismatch=[&](double loss) {
                const double swept=dt*std::abs(mismatch)/grid_.spacing(left,right,d);
                const double increment=interpolate(vl-old[i],vr-old[j]);
                return oldFace[f]+increment-Math::historyLoss(loss,swept)*mismatch;
            };
            const auto historyLimit=[&] {
                // 不把零通量格附近的插值差当成历史通流。压力校正仍可改变流向。
                return Math::fluxHistoryShare(oldFace[f],mismatch);
            };
            if(model.historyDecay==FDM::ImmiscibleInput::HistoryDecay::MomentumDiagonal) {
                // I(rho/A) 已无量纲，两侧用同一端点密度和本分量真实对角。开口只有一个内侧半格。
                const auto share=[&](int c) {
                    const double mass=density(c),diagonal=momentumDiagonal_[d*n+c];
                    return (mismatchCourant?diagonal:mass)/(mass+diagonal);
                };
                const double fraction=left==right?share(left):grid_.atFace(left,right,d,share(left),share(right));
                if(mismatchCourant)return dampMismatch(fraction);
                const double weight=limitHistory?historyLimit()*fraction:fraction;
                return std::fma(weight,mismatch,interpolate(vl,vr));
            }
            const int t=(1-d)*n;
            double chi;
            if(rectangular) {
                // 历史衰减在面两侧构成的对偶格估计。开口通过重复内格取内侧完整格的速率。
                const double aL=grid_.span(left,d),aR=grid_.span(right,d);
                const double normal=grid_.spacing(left,right,d),tangent=grid_.span(left,1-d);
                const double transverse=grid_.atFace(left,right,d,std::abs(old[t+left]),std::abs(old[t+right]));
                const double mu=(aL*phaseViscosity(left).mixture(a[left])+aR*phaseViscosity(right).mixture(a[right]))/(aL+aR);
                chi=dt*(std::abs(oldFace[f])/normal+transverse/tangent+
                    (2.*mu/rho)*(1./(normal*normal)+1./(tangent*tangent)));
            } else {
                const double transverse=.5*(std::abs(old[t+left])+std::abs(old[t+right]));
                const double mu=.5*(phaseViscosity(left).mixture(a[left])+phaseViscosity(right).mixture(a[right]));
                chi=(dt/h)*(std::abs(oldFace[f])+transverse+4.*mu/(rho*h));
            }
            if(mismatchCourant)return dampMismatch(chi/(1.+chi));
            if(limitHistory) {
                return std::fma(historyLimit()/(1.+chi),mismatch,interpolate(vl,vr));
            }
            const double increment=interpolate(vl-old[i],vr-old[j]);

            // 先做格内相减，短区间不用先算接近 1 的历史权重再相减。
            return oldFace[f]+increment-(chi/(1.+chi))*mismatch;
        };
        const double gravity=geometry?dt*model.gravity[d]:0.;
        if(face.patch) {
            const int c=face.interior();
            // 边界不允许点穿越，故面开度为一，但内侧半格质量仍须扣除同一版点占位。
            // 外部回流物性只用于总压迹，不能替代压力响应中的载流质量。
            const double rho=density(c);
            const double width=grid_.span(c,d);
            const double x=grid_.x[c]+(d==0?.5*face.exterior*width:0.);
            const double y=grid_.y[c]+(d==1?.5*face.exterior*width:0.);
            double pressure=face.patch->pressure;
            if(face.patch->kind==Kind::TotalReducedPressure) {
                // 压力边界与本步 PLIC 使用同一流向和进入相。半格压差响应仍由内部流体给定。
                const double outward=face.exterior*speed_[f];
                const double traceRho=outward<0.?model.density(face.patch->gasFraction):rho;
                pressure+=traceRho*(x*model.gravity[0]+y*model.gravity[1]);
                if(outward<0.) {
                    const double normal=cellBase(c,d);
                    const double tangent=face.patch->fixesTangent(outward)?0.:cellBase(c,1-d);
                    pressure-=.5*traceRho*(normal*normal+tangent*tangent);
                }
            }
            // 物理边界没有外侧毛细跳跃，故 P 取内格迹。给定外压减去同一个 P 才是未知量的边值。
            if(geometry && !knownPressure_.empty())pressure-=knownPressure_[c];
            response_[f]=2.*dt/(width*(stressVelocity?rho+momentumDiagonal_[d*n+c]:rho));
            // 压力开口只约束外压。cellPredictor 取单侧无压速度，独立于内面历史和回流组成。
            base_[f]=model.openingHistory==FDM::ImmiscibleInput::OpeningHistory::CellPredictor?
                cellBase(c,d):baseSpeed(c,c,rho,rho,rho);
            if(stressVelocity)predicted_[f]=base_[f]+response_[f]*(.5*width*rho*model.gravity[d]-face.exterior*pressure);
            else predicted_[f]=base_[f]+gravity-(geometry?face.exterior*response_[f]*pressure:0.);
        } else {
            // 双格质量决定静水所需的压差。选用比容插值时，重力也按此压差乘同一个面响应。
            const double left=density(l),right=density(r);
            const double L=grid_.span(l,d),R=grid_.span(r,d);
            const double rho=rectangular?(L*left+R*right)/(L+R):.5*(left+right);
            if(stressVelocity) {
                const double aL=left+momentumDiagonal_[d*n+l],aR=right+momentumDiagonal_[d*n+r];
                response_[f]=model.inverseResponse()?(dt/grid_.spacing(l,r,d))*grid_.atFace(l,r,d,1./aL,1./aR):
                    dt/(.5*(L*aL+R*aR));
            }
            else if(model.inverseResponse())
                response_[f]=(dt/grid_.spacing(l,r,d))*grid_.atFace(l,r,d,1./left,1./right);
            else response_[f]=rectangular?dt/(.5*(L*left+R*right)):dt/(h*rho);
            base_[f]=baseSpeed(l,r,rho,rectangular?L*left:left,rectangular?R*right:right);
            if(geometry && !stressChange_.empty() && (left!=right || L!=R)) {
                // 无压增速已包含黏性。只校正两种权的差，不能对同一份应力加两次。
                const double dl=stressChange_[d*n+l],dr=stressChange_[d*n+r],raw=base_[f];
                const double shift=rectangular?(R*right/(L*left+R*right)-L/(L+R))*(dr-dl):
                    .5*((right-left)/(right+left))*(dr-dl);
                if(inertia!=viscousInertia)base_[f]+=viscousInertia?shift:-shift;
                if(sampleStress_) {
                    // 样本的 velocityMean 始终表示仅把黏性换为几何权时的值。
                    const double geometric=inertia?raw-shift:raw;
                    stressKeys_.push_back(2*grid_.globalCell(l)+d);
                    stressSamples_.insert(stressSamples_.end(),{left,right,dl,dr,geometric,base_[f],response_[f]});
                    // 非等距网格上的速度权和质量权均需两侧真实法向宽度。携带切向长度便可还原半格质量。
                    if(rectangular)stressSamples_.insert(stressSamples_.end(),{L,R,grid_.span(l,1-d)});
                }
            }
            // 与压力完全共置。初始投影还没有物理区间，不应施加非零的张力冲量。
            if(!geometry)capillary_[f]=0.;
            if(model.inverseResponse() || stressVelocity) {
                const double hydrostatic=geometry?.5*(L*left+R*right)*model.gravity[d]:0.;
                predicted_[f]=base_[f]+response_[f]*(hydrostatic+capillary_[f]);
            } else predicted_[f]=base_[f]+gravity+response_[f]*capillary_[f];
        }
    }
    // 局部面力与原预测保持同一次乘加。可选约束只更新闭合支撑上的候选，随后统一发布。
    if(geometry && model.capillaryBalance==FDM::ImmiscibleInput::CapillaryBalance::ClosedSupport)
        balanceClosed(*geometry,dt);
    // 以压差为单位加到同一响应上。固定法速面的外侧反力平衡该半格的法向力，不产生独立速度修正。
    if(lorentz)for(const auto& face:grid_.faces)if(!face.patch || face.opening()) {
        const int d=face.axis,k=d*n,f=face.slot;
        const int c=face.patch?face.interior():face.lower;
        // 体积力在本格两侧各占一半。乘面长后与 oppositeFaces 的格心取样互为功率伴随。
        double jump;
        if(rectangular) {
            const auto half=[&](int i){return .5*grid_.span(i,d)*(*lorentz)[k+i];};
            jump=face.patch?half(c):half(c)+half(face.upper);
        } else {
            const double load=face.patch?(*lorentz)[k+c]:
                .5*(*lorentz)[k+c]+.5*(*lorentz)[k+face.upper];
            jump=(face.patch?.5*h:h)*load;
        }
        predicted_[f]+=response_[f]*jump;
        const double impulse=dt*grid_.span(c,1-d)*jump;
        impulses_.lorentz[d]+=impulse;
        // 开口的压力账由最终速度相对无压基值计算，须扣掉已知力；内面直接相对 predicted_ 计算。
        if(face.patch)impulses_.pressure[d]-=impulse;
    }
    if(occupied)for(const auto& face:grid_.faces)if(!face.patch) {
        // 先在本征流速上完成物理受力，再把同一组面量映到总容积约束。
        // -grad(p) 全部作用在载流体，故本征响应 dt/(h rho_c) 再乘流体面份额。
        const int f=face.slot;
        const double open=volume_->opening(grid_,*occupied,f,face.lower,face.upper);
        base_[f]=open*base_[f]+volume_->rate[f];
        predicted_[f]=open*predicted_[f]+volume_->rate[f];
        response_[f]*=open;
    }
    const PlanarGrid::FaceField prediction{"volume.predicted",predicted_};
    const PlanarGrid::FaceField coefficient{"volume.pressureResponse",response_,State::ExchangeKind::CanonicalFaceCoefficient};
    if(geometry)grid_.copyFaces({prediction,coefficient,{"volume.baseFace",base_}});
    else grid_.copyFaces({prediction,coefficient});
}

void PlanarMomentum::predictCells(const Array& a,const Array& velocity,const GeometricTransport& geometry,double dt,int step,
                             const std::vector<PlanarGrid::CellForce>* forces,const Array* projected) {
    const bool coupled=grid_.model.projectedConvection();
    if(!projected) {
        if(frozen_) {
            correctionChanges_.clear();
            iterationResiduals_.clear();
        }
        if(grid_.model.transportedViscosity()) {
            // 终点截线和相量已就绪。应力系数和采样几何都使用同一份版本，固定到最后一次压力校正。
            if(!wallViscosity_.empty() || grid_.model.tractionSampleInterval) {
                const bool valid=prepareWalls(geometry.alpha,velocity,geometry,step);
                if(!wallViscosity_.empty())grid_.require(valid,"Transported wall traction needs a finite contact trace and viscosity");
            }
            if(grid_.model.interiorShearSampleInterval)prepareInteriorShear(geometry.alpha,velocity,geometry,step);
        }
        if(grid_.model.momentumTime==FDM::ImmiscibleInput::MomentumTime::StepStart) {
            impulses_={};
            convect(a,velocity,geometry,dt,step,0);
        }
        if(frozen_ && !coupled) {
            // 加黏性和体力只改持有格。等冲量全部装好，再按规范端点发布一次。
            std::size_t k=0;
            for(int d=0;d<2;++d)for(int c:grid_.owned)
                frozen_->advectedVelocity[k++]=inertial_[d*grid_.total+c];
            frozen_->advection=impulses_;
        }
    } else {
        if(!frozen_ || correctionChanges_.empty())
            throw std::logic_error("A repeated momentum prediction needs a completed pressure solve in this interval");
        // 旧面历史只在步首取一次。上轮投影和冲量不能当成本轮的旧物理状态。
        frozen_->volumeSpeed.swap(speed_);
        frozen_->carrierSpeed.swap(intrinsic_);
        if(coupled)grid_.copy("volume.momentumLinearization",linearization_,2,convectionDepth());
        else {
            std::size_t k=0;
            for(int d=0;d<2;++d)for(int c:grid_.owned)
                inertial_[d*grid_.total+c]=frozen_->advectedVelocity[k++];
            impulses_=frozen_->advection;
        }
    }
    // 首轮直接读上一步已发布的速度，只有后续轮才消费本区间产生的迭代工作值。
    const auto& evaluation=!projected?velocity:coupled?linearization_:*projected;
    if(coupled) {
        impulses_={};
        convect(a,velocity,geometry,dt,step,0,&evaluation);
    }
    if(projected)refreshWallSamples(evaluation,step);
    work_.reset();
    if(grid_.model.samplePressureResponse(step+1)) {
        work_.emplace();
        responseKeys_.clear();responseSamples_.clear();
    }
    const auto interval=grid_.model.stressSampleInterval;
    sampleStress_=interval && (step==0 || (step+1)%*interval==0);
    if(sampleStress_) {stressKeys_.clear();stressSamples_.clear();}
    const bool transfer=grid_.model.stressTransfer!=grid_.model.velocityTransfer;
    if(transfer || sampleStress_)stressChange_.resize(2*grid_.total);
    else stressChange_.clear();
    stress(a,evaluation,velocity,geometry.alpha,dt);
    // 以守恒动量加冲量，再除以本次输运后的单元质量。旧态受力不能在完成投影后单独改写速度。
    if(forces)for(const auto& load:*forces) {
        const int c=load.cell;
        const double rho=volume_?grid_.model.carrierDensity(geometry.alpha[c],volume_->next[c]):
                           grid_.model.density(geometry.alpha[c]);
        const double mass=grid_.rectilinear()?rho*grid_.area(c):rho*grid_.h*grid_.h;
        for(int d=0;d<2;++d) {
            const double impulse=dt*load.value[d];
            inertial_[d*grid_.total+load.cell]+=impulse/mass;
            impulses_.reaction[d]+=impulse;
        }
    }
    // 同一旧态形函数已沉积 beta。返回等量反向浮力，连同阻力反作用一起参加本次投影。
    if(volume_)for(int c:grid_.owned)if(volume_->old[c]>0.) {
        const auto& m=grid_.model;
        const double rho=m.carrierDensity(geometry.alpha[c],volume_->next[c]);
        for(int d=0;d<2;++d) {
            const double impulse=dt*volume_->old[c]*m.liquid.rho*m.gravity[d];
            inertial_[d*grid_.total+c]+=impulse/rho;
            impulses_.buoyancy[d]+=grid_.rectilinear()?impulse*grid_.area(c):impulse*grid_.h*grid_.h;
        }
    }
}

void PlanarMomentum::predictFaces(const Array& velocity,const GeometricTransport& geometry,double dt,int step,
                                  const Array* lorentz,const Array* projected) {
    const auto& evaluation=!projected?velocity:grid_.model.projectedConvection()?linearization_:*projected;
    // 面预测只取相邻两格，开口取内格。投影后更新单元速度时只读持有行。
    if(stressChange_.empty())grid_.copyFaceCells({{"volume.inertialVelocity",inertial_,2}});
    else grid_.copyFaceCells({{"volume.inertialVelocity",inertial_,2},{"volume.viscousChange",stressChange_,2}});
    // 初始化只投影了面。首步可选择让单元接收启动冲量，或保留该投影造成的面格差。
    // 同一压力校正序列的界面没有变化。闭合支撑约束会就地改变候选，须逐轮从未约束面力重建。
    if(!projected || grid_.model.capillaryBalance==FDM::ImmiscibleInput::CapillaryBalance::ClosedSupport)
        prepareCapillary(geometry);
    const bool transient=grid_.model.usesFaceHistory(step);
    assemble(geometry.alpha,inertial_,&geometry,dt,transient?&velocity:nullptr,lorentz,
             grid_.model.viscousDiagonal()?&evaluation:nullptr);
}

double PlanarMomentum::baseDivergence(int cell) const {
    const int y=grid_.total+cell;
    if(grid_.rectilinear())return (base_[cell]-base_[cell-1])/grid_.span(cell,0)+
        (base_[y]-base_[y-grid_.stride[1]])/grid_.span(cell,1);
    return ((base_[cell]-base_[cell-1])+(base_[y]-base_[y-grid_.stride[1]]))/grid_.h;
}

double PlanarMomentum::cellJump(int f,int c,int adjacent,int axis,double rho,double dt,const Array& alpha) const {
    const double change=speed_[f]-base_[f];
    // 开口只更新内侧的一个半格。指定速度面在 base 和投影结果中取相同值。
    if(!grid_.active(adjacent)) {
        // 定速边界没有压差自由度。开口法向按物理半格质量接受冲量，D 只用于面预测。
        if(!grid_.model.viscousDiagonal() || response_[f]==0.)return change;
        return (2.*dt/grid_.span(c,axis))*(change/response_[f])/rho;
    }
    if(grid_.model.inverseResponse()) {
        // 总面速度的变化和响应已同乘剩余开度。相除时开度抵消，得到两侧共用的真实压差。
        const double jump=change/response_[f];
        return (dt/grid_.spacing(c,adjacent,axis))*jump/rho;
    }
    if(grid_.model.viscousDiagonal()) {
        // 面压力用含 D 的惯性求解，真实两侧半格只含载流质量。两端从同一压差得到相同的速度增量。
        const double other=volume_?grid_.model.carrierDensity(alpha[adjacent],volume_->next[adjacent]):
            grid_.model.density(alpha[adjacent]);
        const double mass=.5*(grid_.span(c,axis)*rho+grid_.span(adjacent,axis)*other);
        return (dt/mass)*(change/response_[f]);
    }
    return volume_?change/volume_->opening(grid_,volume_->next,f,c,adjacent):change;
}

void PlanarMomentum::solvePressure(Array& pressure,bool initial) {
    divergence_=projection_.solve(predicted_,response_,pressure,speed_,grid_.relativeWidths(),
                                  std::nullopt,{},knownPressure_)/grid_.h;
    if(volume_)recoverCarrier(initial?volume_->old:volume_->next);
}

void PlanarMomentum::reproject(Array& pressure,bool initial) {
    // 仅定速外面改变。响应和域内预测均是首轮已 COPY 的同一份，压力行不重新组装物理源。
    grid_.copyFaces({{"volume.predicted",predicted_},{"volume.baseFace",base_}});
    solvePressure(pressure,initial);
}

void PlanarMomentum::project(Array& pressure) {
    // 求解器覆盖所有规范面并 COPY 到副本。交换缓冲区即可同时保存步首历史和本轮结果。
    // 初始面约束不经过此处。末轮之后不再交换，下一次相输运直接读取投影结果。
    if(frozen_) {
        frozen_->volumeSpeed.swap(speed_);
        frozen_->carrierSpeed.swap(intrinsic_);
    }
    solvePressure(pressure,false);
}

void PlanarMomentum::recoverProjection(const Array& pressure,const Array* start,Array& velocity,
                                        const GeometricTransport& geometry,double dt,std::optional<int> velocityDepth) {
    const bool first=correctionChanges_.empty();
    if(start && !particleSlots_.empty())captureProjectedFaces();
    const auto& model=grid_.model;
    const auto& a=geometry.alpha;
    const auto density=[&](int c){return volume_?model.carrierDensity(a[c],volume_->next[c]):model.density(a[c]);};
    bool valid=true;
    double changeSquared=0.,residualSquared=0.;
    for(int c:grid_.owned)for(int d=0;d<2;++d) {
        const int hi=d*grid_.total+c,lo=hi-grid_.stride[d];
        // 单元速度只接收面冲量。下一次 PLIC 直接读投影后的面速度，不能再由中心速度插值替代。
        const double rho=density(c);
        const double upper=cellJump(hi,c,c+grid_.stride[d],d,rho,dt,a);
        const double lower=cellJump(lo,c,c-grid_.stride[d],d,rho,dt,a);
        const double updated=inertial_[hi]+.5*(upper+lower);
        if(start && frozen_) {
            const double du=updated-(first?(*start)[hi]:velocity[hi]);
            changeSquared+=grid_.area(c)*du*du;
        }
        if(start && model.projectedConvection()) {
            // 对角迭代给下一轮装配使用，不改变本轮真实守恒候选。尚未收敛的部分单独计入诊断。
            const double iterate=first?(*start)[hi]:linearization_[hi];
            const double du=updated-iterate;
            residualSquared+=grid_.area(c)*du*du;
            linearization_[hi]=std::fma(rho/(rho+momentumDiagonal_[hi]),du,iterate);
        }
        velocity[hi]=updated;
        if(start && work_) {
            const double mass=rho*grid_.area(c);
            const double spread=upper-lower;
            work_->cell+=.5*mass*(velocity[hi]-inertial_[hi])*(velocity[hi]+inertial_[hi]);
            work_->variance+=.125*mass*spread*spread;
        }
        valid=valid && std::isfinite(velocity[hi]);
    }
    grid_.require(valid,"Nonfinite cell velocity after balanced face projection");
    // 旧宿主上的液体随动点可能比新宿主的四点模板多用一层，按已选消费者准备。
    if(velocityDepth)grid_.copy("volume.projectedVelocity",velocity,2,*velocityDepth);
    if(!start)return;
    if(frozen_)correctionChanges_.push_back(changeSquared);
    if(model.projectedConvection())iterationResiduals_.push_back(residualSquared);
    // 与单元首尾动量差独立，按每个规范面的投影增量求和。开口外侧没有控制体，
    // 故只计一侧的半格质量。外界的给定压力已合入 predicted，亦属压力冲量。
    const double h=grid_.h;
    for(const auto& face:grid_.faces) {
        const int l=face.lower,r=face.upper,d=face.axis,f=face.slot;
        if(face.patch && !face.opening())continue;
        const double mass=grid_.rectilinear()?
            .5*(face.patch?grid_.area(face.interior())*density(face.interior()):
                grid_.area(l)*density(l)+grid_.area(r)*density(r)):
            .5*h*h*(face.patch?density(face.interior()):density(l)+density(r));
        const double open=volume_ && !face.patch?volume_->opening(grid_,volume_->next,f,l,r):1.;
        const double gravity=dt*model.gravity[d];
        impulses_.gravity[d]+=mass*gravity;
        // 账本按物理压力和完整毛细力分项，已相消的已知势要在两项中成对还原。
        const double knownJump=knownPressure_.empty()?0.:(face.patch?
            -face.exterior*knownPressure_[face.interior()]:knownPressure_[r]-knownPressure_[l]);
        const double cap=face.patch?0.:capillary_[f]+knownJump;
        if(!face.patch) {
            const double length=grid_.span(l,1-d);
            impulses_.capillary[d]+=dt*length*cap;
            if(!knownPressure_.empty())impulses_.pressure[d]-=dt*length*knownJump;
        }
        const double before=face.patch?base_[f]+gravity:predicted_[f];
        if(face.patch && model.viscousDiagonal())
            impulses_.pressure[d]+=dt*grid_.span(face.interior(),1-d)*((speed_[f]-base_[f])/response_[f])-mass*gravity;
        else if(!face.patch && (model.inverseResponse() || model.viscousDiagonal()))
            impulses_.pressure[d]+=dt*grid_.span(l,1-d)*((speed_[f]-before)/response_[f]);
        else impulses_.pressure[d]+=mass*(speed_[f]-before)/open;
        if(!work_)continue;
        // 正向共享面只在规范持有者记一次功。比较本征速度，不能把排液率算成载流体动能。
        const double base=volume_ && !face.patch?(base_[f]-volume_->rate[f])/open:base_[f];
        const double delta=(speed_[f]-base_[f])/open;
        work_->face+=mass*delta*(base+.5*delta);
        const int offset=d*grid_.total;
        const auto side=[&](int cell,int other) {
            const double rho=density(cell),half=.5*grid_.area(cell)*rho;
            const double u=inertial_[offset+cell];
            if((model.inverseResponse() && !face.patch) || model.viscousDiagonal()) {
                const int adjacent=face.patch?cell+face.exterior*grid_.stride[d]:other;
                const double jump=cellJump(f,cell,adjacent,d,rho,dt,a);
                work_->distribution+=half*(jump-delta)*(u+.5*(jump+delta));
            }
            return half*(u-base);
        };
        double slip=side(face.patch?face.interior():l,r);
        if(!face.patch)slip+=side(r,l);
        const double mismatch=delta*slip;
        work_->mismatch+=mismatch;
        work_->mismatchL1+=std::abs(mismatch);
        // 已知还有对流校正时，临时候选只有本地行，下一轮会重置功账。仅在速度已发布时读对侧。
        if(velocityDepth) {
            const auto midpoint=[&](int c) { return .5*(inertial_[offset+c]+velocity[offset+c]); };
            const int c=face.patch?face.interior():l;
            double u=midpoint(c);
            if(!face.patch) {
                // cellJump 里的比容响应把面冲量按法向宽分摊，双半格质量响应则按真实半格质量分摊。
                const auto weight=[&](int i) {
                    return model.inverseResponse()?grid_.span(i,d):grid_.span(i,d)*density(i);
                };
                const double left=weight(l),right=weight(r);
                u=(left*u+right*midpoint(r))/(left+right);
            }
            const double areaTime=dt*grid_.span(c,1-d);
            const double correction=(speed_[f]-predicted_[f])/response_[f]-knownJump;
            const double prescribed=(predicted_[f]-base_[f])/response_[f]-(face.patch?0.:capillary_[f])
                +(face.patch?knownJump:0.);
            work_->capillaryCell+=areaTime*cap*u;
            work_->correctionCell+=areaTime*correction*u;
            work_->prescribedCell+=areaTime*prescribed*u;
            work_->correctionEnd+=areaTime*correction*speed_[f];
            if(!face.patch) {
                work_->capillarySweep+=cap*(h*h)*(geometry.sweptGas(f)+geometry.sweptLiquid(f));
                work_->capillaryEnd+=areaTime*cap*fluidSpeed()[f];
            }
        }
        const bool trace=model.usesCapillaryTrace();
        if(!face.patch && (density(l)!=density(r) || grid_.span(l,d)!=grid_.span(r,d)
                           || (trace && (a[l]!=a[r] || (a[l]>0. && a[l]<1.))))) {
            responseKeys_.push_back(2*grid_.globalCell(l)+d);
            responseSamples_.insert(responseSamples_.end(),{dt,grid_.span(l,d),grid_.span(r,d),grid_.span(l,1-d),
                density(l),density(r),open,response_[f],pressure[l],pressure[r],cap,base_[f],
                predicted_[f]+response_[f]*knownJump,speed_[f],.5*cellJump(f,l,r,d,density(l),dt,a),.5*cellJump(f,r,l,d,density(r),dt,a),
                a[l],a[r],geometry.curvature[l],geometry.curvature[r],
                h*geometry.cutMeasure(a,l),h*geometry.cutMeasure(a,r),inertial_[offset+l],inertial_[offset+r],base});
        }
    }
}
} // namespace SF::SolverAlgorithm
