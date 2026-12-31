/// @file SF_spatialTransport.cpp
/// @brief 按有限切面的时空覆盖率或代数面值请求三向气液扫量。共享六面给体库存或双侧极值限制。
#include "SF_volumeSpace.h"
#include "SF_phaseBounds.h"
#include "SF_interfaceSamples.h"
#include "methods/math/discrete/SF_phaseCompression.h"
#include "methods/math/discrete/SF_cellLoops.h"
#include "methods/math/discrete/SF_counterSweep.h"
#include "methods/math/discrete/SF_discreteBudget.h"
#include "methods/math/discrete/SF_compensatedDot.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <iomanip>
#include <sstream>

namespace SF::SolverAlgorithm {
namespace {
double minor(double a) {return a<=.5?a:1.-a;}

// 次正规库存必须逐个最小单位结算。正常量级的活动约束则由连续分配等式给出留量。
bool emptyAfterSweep(double a,double retained) {
    return retained==0. && minor(a)>=std::numeric_limits<double>::min();
}
}

void SpatialVolume::prepareCirculation() {
    // 投影已把规范面送到低端格。按低端格复制三个方向的边，补齐相邻回路所需的斜角。
    copy({{"space.loopVelocity",base_,3}},1);
    const auto active=[&](int c){return grid_.active[c]!=0;};
    bool valid=true;
    for(int d=0;d<3;++d) {
        const int u=(d+1)%3,v=(d+2)%3;
        const Math::CellLoops plane{grid_.stride[u],grid_.stride[v]};
        for(int c:grid_.owned) {
            // 对轴向平层，两层相邻回路各占半权。乘二恢复跨这两层的速度跳量。
            const double value=2.*plane.mean(c,base_.data()+u*n_,base_.data()+v*n_,active);
            response_[d*n_+c]=value;
            valid=valid && std::isfinite(value);
        }
    }
    require(valid,"Tangential transport requires finite circulation on all complete interior velocity loops");
    copy({{"space.integratedVorticity",response_,3}},1);
}

double SpatialVolume::exchangeVelocity(const Array& a,int l,int r,int d,double scale) const {
    if(!mixed(a[l]) || !mixed(a[r]))return 0.;
    const int u=(d+1)%3,v=(d+2)%3;
    const auto jump=[&](int c) {
        return normal_[u*n_+c]*response_[v*n_+c]-normal_[v*n_+c]*response_[u*n_+c];
    };
    return (scale*Math::CounterSweep<6>::weight(a[l],a[r],model_.pairedExchange()))*(.5*jump(l)+.5*jump(r));
}

void SpatialVolume::integrateVelocity(bool start) {
    // 增量式冻结末态几何，只算本次投影新增的折点。端点式则计算两个完整矩之差，
    // 当混合格变回纯相时旧矩会被扣除。步首环量在步长提议时已经就绪。
    if(!start) {
        if(model_.endpointIntegral())base_=speed_;
        else for(int c:grid_.owned)for(int d=0;d<3;++d) {
            const int f=d*n_+c;
            if(grid_.active[c+grid_.stride[d]])base_[f]=speed_[f]-base_[f];
        }
        prepareCirculation();
    }
    const auto& fraction=start?old_:alpha_;
    Array* impulse[]={&predicted_,&capillary_,&target_};
    const auto rho=[&](int c){return density(fraction[c],c,start?0:model_.sweepSubcycles);};
    for(const auto& face:projection_.faces()) {
        const int f=face.slot,l=face.lower,r=face.upper;
        for(auto* column:impulse)(*column)[f]=0.;
        if(face.exterior)continue;
        const double change=exchangeVelocity(fraction,l,r,face.axis,1.);
        if(change==0.)continue;
        // 混合格间以共同的调和密度将速度换成单位体积冲量 [kg/(m² s)]。
        // 气到液的平均法向取负。折线的积分还需半权，故系数为负四分之一。
        const double a=rho(l),b=rho(r);
        const double mass=2.*std::min(a,b)*(std::max(a,b)/(a+b));
        for(int d=0;d<3;++d)
            (*impulse[d])[f]=(-.25*mass*change)*(normal_[d*n_+l]+normal_[d*n_+r]);
    }
    copyFaces({{"space.recoveryX",predicted_,3},{"space.recoveryY",capillary_,3},{"space.recoveryZ",target_,3}});
    bool valid=true;
    for(int c:grid_.owned)for(int d=0;d<3;++d) {
        const auto& J=*impulse[d];
        double increment=0.;
        for(int k=0;k<3;++k)increment+=J[slot(c,k,1)]-J[slot(c,k,-1)];
        const int j=d*n_+c;
        double& value=candidate_[j];
        if(start)value=increment;
        else if(model_.endpointIntegral())value=inertial_[j]+(increment-value)/rho(c);
        else value+=increment/rho(c);
        valid=valid && std::isfinite(value);
    }
    require(valid,start?"endpointIntegral requires finite initial mixed-cell moments":
                        "Mixed-face integral recovery requires finite corrected cell velocities");
}

void SpatialVolume::tangentialSweep(const Array& a,double scale,const Array& retained) {
    using Budget=Math::CounterSweep<6>;
    // 法向由气相指向液相。n × Ω 估计气相相对液相的切向速度，乘指示量方差得到气通量协方差。
    for(const auto& face:projection_.faces()) {
        const int f=face.slot;
        target_[f]=face.exterior?0.:exchangeVelocity(a,face.lower,face.upper,face.axis,scale);
    }
    copyFaces({{"space.baseGas",gas_,3},{"space.baseLiquid",liquid_,3},{"space.tangentialRequest",target_,3}});
    // 一次面交换由两个给体分别支付。此时截面移动量与原始给体系数已耗尽，复用作气、液预算列。
    bool valid=true;
    for(int c:grid_.owned) {
        if(!mixed(a[c])) {
            factor_[c]=motion_[c]=0.;
            continue;
        }
        Budget gas,liquid;
        const bool empty=model_.netBudget() && emptyAfterSweep(a[c],retained[c]);
        int j=0;
        for(int d=0;d<3;++d)for(int side:{-1,1}) {
            const int f=slot(c,d,side);
            gas.sides[j]={side*gas_[f],side*target_[f]};
            liquid.sides[j]={side*liquid_[f],-side*target_[f]};
            // 基础面已完成 COPY，每个同向流出面只有一个给体。借用已读完的环量输入保存
            // 耗尽行的旧面支付，待切向交换发布后逐面计入已兑现的减少量。
            if(empty && side*(gas_[f]+liquid_[f])>0.)base_[f]=a[c]<=.5?gas.sides[j].base:liquid.sides[j].base;
            ++j;
        }
        factor_[c]=gas.allocation(a[c]);
        motion_[c]=liquid.allocation(1.-a[c]);
        if(model_.twoSidedLimiter()) {
            // 基础双侧分配保存在 base_ 中的上下界同样约束追加交换。两相的增益和损失互换。
            const bool smallGas=a[c]<=.5;
            const auto& small=smallGas?gas:liquid;
            const double lo=base_[c],hi=base_[n_+c],z=minor(a[c]);
            factor_[c]=small.restrictTo(z,1.,smallGas,smallGas?lo:hi,factor_[c]);
            motion_[c]=small.restrictTo(z,1.,!smallGas,smallGas?hi:lo,motion_[c]);
        }
        valid=valid && factor_[c]>=0. && motion_[c]>=0.;
        // 已耗尽的小相不能用浮点乘法留下的末位再次支付。另一相仍按自己的库存分配。
        if(empty)(a[c]<=.5?factor_[c]:motion_[c])=0.;
    }
    require(valid,"Tangential phase transport needs finite signed face volumes and payable gas and liquid before exchange");
    copy({{"space.gasShare",factor_},{"space.liquidShare",motion_}},1);
    for(const auto& face:projection_.faces()) {
        const int f=face.slot;
        const double q=target_[f];
        if(q==0.)continue;
        const int donor=q>0.?face.lower:face.upper,other=q>0.?face.upper:face.lower;
        const double factor=std::min(factor_[donor],motion_[other]);
        gas_[f]=std::fma(factor,q,gas_[f]);
        liquid_[f]=std::fma(-factor,q,liquid_[f]);
        massFlux_[f]=model_.gas.rho*gas_[f]+model_.liquid.rho*liquid_[f];
        ledger_.tangentialDemand+=std::abs(q);
        ledger_.tangentialL1+=factor*std::abs(q);
        if(factor<1.)++ledger_.limitedPairs;
        if((gas_[f]>0. && liquid_[f]<0.) || (gas_[f]<0. && liquid_[f]>0.))
            ledger_.opposedL1+=std::min(std::abs(gas_[f]),std::abs(liquid_[f]));
        valid=valid && std::isfinite(massFlux_[f]);
    }
    require(valid,"Tangential gas and liquid sweeps require a finite signed face mass");
}

bool SpatialVolume::limitDonors(const Array& a,Array& finish,double scale,int sub) {
    const bool net=model_.netBudget();
    const int count=model_.sweepSubcycles;
    bool valid=true;
    const auto flow=[&](int f){return carrierSweep(f,scale);};
    // 预测面速和毛细跳量此时没有活跃版本。只有次正规行需要六个分配值，正常行仍 COPY 一个系数。
    auto& lowerPayment=predicted_;
    auto& upperPayment=capillary_;
    const auto discrete=[&](double z){return net && z>0. && z<std::numeric_limits<double>::min();};
    bool hasDiscrete=false;
    for(int c:grid_.owned) {
        const double z=minor(a[c]);
        Math::DonorBudget row(net);
        double incoming=0.;
        for(int d=0;d<3;++d)for(int side:{-1,1}) {
            const int f=slot(c,d,side);
            const double q=side*flow(f);
            if(q>0.)row.add(q,z,target_[f]);
            else incoming-=q;
        }
        const double half=.5*(volume_?1.-volume_->occupancy(c,sub,count):1.);
        valid=valid && row.outgoing<=half && incoming<=half;
        const auto allocation=row.allocate(1.,z);
        // finish 是本次子段的工作气率，物理写回尚未发生。反向附加交换需要重算两相的实际支付。
        if(net)finish[c]=allocation.retained;
        const double request=allocation.factor;
        factor_[c]=request;
        if(!mixed(a[c]))continue;
        if(discrete(z)) {
            Math::DiscreteBudget<6> units;
            for(int d=0;d<3;++d)for(int side:{-1,1}) {
                const int f=slot(c,d,side);
                const double q=side*flow(f);
                if(q>0.)units.sides[2*d+(side>0)]={q,target_[f]};
            }
            std::array<double,6> payment;
            if(!units.allocate(z,payment)) {valid=false;continue;}
            hasDiscrete=true;
            double paid=0.;
            for(int d=0;d<3;++d) {
                lowerPayment[d*n_+c]=payment[2*d];
                upperPayment[d*n_+c]=payment[2*d+1];
                paid+=payment[2*d]+payment[2*d+1];
            }
            valid=valid && paid<=z;
            ++ledger_.discreteRows;
            if(paid>0.)++ledger_.discretePaid;
            if(paid==z)++ledger_.discreteEmpty;
            continue;
        }
        // 求已舍入通量的可行系数。判据与面乘法、格心逐项求和顺序一致，来流不可弥补旧库存透支。
        const auto payable=[&](double factor) {
            double cost=0.;
            for(int d=0;d<3;++d)for(int side:{-1,1}) {
                const int f=slot(c,d,side);
                const double q=side*flow(f);
                if(q>0.)cost+=std::fma(q,Math::DonorBudget::corrected(z,target_[f],factor),0.);
            }
            return cost<=z;
        };
        if(!(request>=0. && request<=1. && payable(0.)))valid=false;
        else factor_[c]=Math::DonorBudget::representable(request,payable);
    }
    // 在原可行性归约内同步 COPY 分支。无次正规行的时间步不搬运附加列，不多做一次全局迟滞。
    const double mode=runtime_.globalMinimum(!valid?-1.:hasDiscrete?0.:1.);
    if(mode<0.)throw std::runtime_error("3D donor allocation needs payable inventory, representable discrete quotas and incoming and outgoing sweeps at most half the available cell volume");
    if(mode==0.)
        copy({{"space.donorFactor",factor_},{"space.lowerQuota",lowerPayment,3},{"space.upperQuota",upperPayment,3}},1);
    else copy({{"space.donorFactor",factor_}},1);
    return mode==0.;
}

void SpatialVolume::algebraicDemand(const Array& a,double scale) {
    // 切向环量已经转入 response_。这两个三列工作区在面请求形成后又可用于上下界与试量。
    auto& gradient=base_;
    auto& slope=predicted_;
    const bool slopes=model_.fractionSlope(),normal=model_.compression>0.;
    const bool strip=model_.fctReconstruction==Model::FCTReconstruction::VanLeerStrip;
    const bool counter=model_.counterflow();
    if(normal || slopes) {
        for(int c:grid_.owned) {
            const auto g=fractionGradient(a,c,model_.compressionWall,slopes?&slope[c]:nullptr);
            for(int d=0;d<3;++d)gradient[d*n_+c]=g[d];
        }
        if(slopes && normal)copy({{"space.fractionGradient",gradient,3},{"space.fractionSlope",slope,3}},1);
        else if(slopes)copy({{"space.fractionSlope",slope,3}},1);
        else copy({{"space.fractionGradient",gradient,3}},1);
    }
    bool valid=scale>0. && std::isfinite(scale);
    for(const auto& face:projection_.faces()) {
        const int f=face.slot,d=face.axis;
        const double q=carrierSweep(f,scale);
        valid=valid && std::isfinite(q) && (speed_[f]==0. || scale*speed_[f]!=0.) &&
            (!volume_ || volume_->sweep[f]==0. || volume_->sweep[f]/model_.sweepSubcycles!=0.);
        if(face.exterior) {
            // 实际流入只服从入口组成。墙面法向扫量为零，流出不强加入口的相别。
            target_[f]=minor(face.exterior*q<0.?wall(face).gasFraction:a[face.interior()]);
            continue;
        }
        const int l=face.lower,r=face.upper,c=q>=0.?l:r;
        const double old=a[c];
        const auto linear=[&] {return std::pair{.5*(a[l]+a[r]),.5*((1.-a[l])+(1.-a[r]))};};
        double k=0.;
        if(normal) {
            Vec g;
            for(int j=0;j<3;++j)g[j]=.5*(gradient[j*n_+l]+gradient[j*n_+r]);
            const double length=std::sqrt(g[0]*g[0]+g[1]*g[1]+g[2]*g[2]);
            k=std::copysign(model_.compression,q)*(g[d]/(length+1.e-8));
        }
        if(slopes) {
            const double sweep=strip?q:0.;
            const double center=.5*(std::copysign(1.,q)-sweep);
            target_[f]=Math::compressedProfile(old,old<=.5,slope[d*n_+c],center,k,counter,linear,
                model_.endpointProfile(),a[q>=0.?r:l],std::abs(sweep));
        } else {
            const auto [gas,liquid]=linear();
            target_[f]=Math::compressedFraction(gas,liquid,old<=.5,k);
        }
        valid=valid && Math::admissibleFraction(target_[f],counter);
        if(q!=0. && model_.fctPrelimit!=Model::FCTPrelimit::None) {
            const int receiver=q>0.?r:l;
            if(model_.sweptSupport()) {
                // 三维等宽格的 q 已按单格体积归一。对压缩逆流要查看真实供相侧的切面。
                const auto present=[&](bool reverse,bool gas) {
                    const int source=reverse?receiver:c;
                    if(!mixed(a[source]))return gas==(a[source]==1.);
                    if(gas!=(a[source]<=.5))return true;
                    const int side=(q>0.)!=reverse?1:-1;
                    return cut(source,a[source]).minorityInStrip(d,side,std::abs(q));
                };
                try {target_[f]=Math::supportedFraction(target_[f],old<=.5,present);}
                catch(const std::exception&) {valid=false;}
            } else target_[f]=Math::supportedFraction(target_[f],old,a[receiver],old<=.5);
        }
    }
    require(valid,"3D algebraic transport needs representable carrier sweeps, admissible phase compression and valid cut strips when using sweptSupport");
}

void SpatialVolume::geometricDemand(const Array& a,double scale) {
    const int count=model_.sweepSubcycles;
    const auto flow=[&](int f){return carrierSweep(f,scale);};
    bool valid=scale>0. && std::isfinite(scale);
    std::string message="3D movingPLIC requires a finite displacement at the cut centroid";
    try {
        for(int c:grid_.owned) {
            motion_[c]=0.;
            if(!mixed(a[c]))continue;
            const auto plane=cut(c,a[c]);
            const auto x=plane.moments().centroid;
            // 三个速度分量沿本轴从两侧投影面插值。同一质心法向位移用于这个供体的全部出流面。
            for(int d=0;d<3;++d) {
                const double u=(.5-x[d])*speed_[slot(c,d,-1)]+(.5+x[d])*speed_[slot(c,d,1)];
                motion_[c]+=plane.normal[d]*u;
            }
            motion_[c]*=scale;
            valid=valid && std::isfinite(motion_[c]);
        }
    } catch(const std::exception& e) {valid=false;message+=". ";message+=e.what();}
    require(valid,message.c_str());
    copy({{"space.cutMotion",motion_}},1);

    message="3D movingPLIC failed to integrate an outgoing face over the unit interval";
    try {
        for(const auto& face:projection_.faces()) {
            const auto f=face.slot;
            const double q=flow(f);
            const bool inward=face.exterior*q<0.;
            const int c=face.exterior?face.interior():q>=0.?face.lower:face.upper;
            const double old=inward?wall(face).gasFraction:a[c];
            valid=valid && std::isfinite(q) && (speed_[f]==0. || scale*speed_[f]!=0.) &&
                  (!volume_ || volume_->sweep[f]==0. || volume_->sweep[f]/count!=0.);
            target_[f]=minor(old);
            if(inward || q==0. || !mixed(old))continue;
            auto plane=cut(c,old);
            // 直接求小相的时空覆盖率。极薄液膜不能通过 1 减去近一的气相面积恢复。
            double travel=motion_[c];
            if(plane.complement) {
                for(double& x:plane.normal)x=-x;
                plane.complement=false;
                travel=-travel;
            }
            target_[f]=plane.sweptFace(face.axis,q>0.?1:-1,travel);
            valid=valid && target_[f]>=0. && target_[f]<=1.;
        }
    } catch(const std::exception& e) {valid=false;message+=". ";message+=e.what();}
    require(valid,message.c_str());
}

void SpatialVolume::gasSweep(const Array& a,Array& finish,double dt,int sub) {
    const double scale=dt/h_;
    const int count=model_.sweepSubcycles;
    const bool net=model_.netBudget(),settleNet=net && !model_.tangentialExchange();
    // 体积投影约束的是总容积速度。载流体使用本次真实点位移穿过该面的补量，
    // 不用端点点相速度乘 dt 冒充这段时间的排液体积。
    const auto flow=[&](int f){return carrierSweep(f,scale);};
    if(model_.algebraicNormal())algebraicDemand(a,scale);
    else geometricDemand(a,scale);
    bool valid=true;
    copyFaces({{"space.faceDemand",target_,3,State::ExchangeKind::CanonicalFaceCoefficient}});

    // 双侧预算读完位移后用 factor_、motion_ 分别发布气相损失与增益。predicted_ 借作面试量。
    // 已由 prepareCirculation 发布的是 response_，基础速度列现在可借给追加交换的上下界。
    const bool local=model_.twoSidedLimiter();
    auto& accepted=predicted_;
    const auto& lowerPayment=predicted_;
    const auto& upperPayment=capillary_;
    bool quotas=false;
    if(local) {
        const bool descending=model_.mulesFCT();
        for(const auto& face:projection_.faces()) {
            const int f=face.slot;
            const double q=flow(f);
            const int c=face.exterior?face.interior():q>=0.?face.lower:face.upper;
            accepted[f]=descending || face.exterior*q<0.?target_[f]:
                        PhaseBounds<3>::reference(model_,minor(a[c]),target_[f]);
        }
        // 试算份额与最终库存核准使用同一个规范给体，交换两端时不随扫量变号。
        const FieldColumn trial{"space.boundedFraction",accepted,3,State::ExchangeKind::CanonicalFaceCoefficient};
        if(!descending)copyFaces({trial});
        PhaseBounds<3> bounds{model_,a,target_,accepted,factor_.data(),motion_.data(),
                              model_.tangentialExchange()?&base_:nullptr,trialBudgets_,freeLimits_};
        bounds.limit(grid_,projection_.faces(),[](double gas){return gas<=.5;},
            [&](int c){return std::pair{1.,.5*(volume_?1.-volume_->occupancy(c,sub,count):1.)};},flow,
            [&](int c,int d,int side){return grid_.active[c+side*grid_.stride[d]]?nullptr:&wall(c,d,side);},
            [&](bool ok,const char* why){require(ok,why);},
            [&](bool extra){
                if(extra)copy({{"space.gasLoss",factor_},{"space.gasGain",motion_},{"space.gasEnvelope",freeLimits_,2}},1);
                else copy({{"space.gasLoss",factor_},{"space.gasGain",motion_}},1);
            },
            [&]{copyFaces({trial});});
    } else quotas=limitDonors(a,finish,scale,sub);

    for(const auto& face:projection_.faces()) {
        const auto f=face.slot;
        const double q=flow(f);
        const int c=face.exterior?face.interior():q>=0.?face.lower:face.upper;
        const bool inward=face.exterior*q<0.;
        const double old=inward?wall(face).gasFraction:a[c];
        double small;
        if(local) {
            small=std::fma(q,accepted[f],0.);
            valid=valid && Math::admissibleFraction(accepted[f],model_.counterflow());
        } else if(!inward && q!=0. && net && minor(old)>0. && minor(old)<std::numeric_limits<double>::min()) {
            const int j=face.axis*n_+c;
            small=q>0.?upperPayment[j]:-lowerPayment[j];
            valid=valid && quotas && std::abs(small)<=std::abs(q);
        } else {
            const double ratio=inward?target_[f]:Math::DonorBudget::corrected(minor(old),target_[f],factor_[c]);
            small=std::fma(q,ratio,0.);
        }
        gas_[f]=old<=.5?small:q-small;
        liquid_[f]=old<=.5?q-small:small;
        massFlux_[f]=model_.gas.rho*gas_[f]+model_.liquid.rho*liquid_[f];
        valid=valid && std::isfinite(massFlux_[f]);
        if(face.exterior) {
            ledger_.gasOut+=face.exterior*gas_[f];
            ledger_.liquidOut+=face.exterior*liquid_[f];
            ledger_.massOut+=face.exterior*massFlux_[f];
            const int side=grid_.patch(mesh_,face.interior(),face.axis,face.exterior);
            if(model_.boundary[side].faradaic)ledger_.inletGas[side]-=face.exterior*gas_[f];
        }
    }
    require(valid,"3D volume.sweep requires an admissible corrected fraction and finite face mass");
    if(sampleOpening())for(auto& sample:openings_) {
        const auto f=sample.face.slot;
        const int sign=sample.face.exterior;
        if(!sub)sample.gas=sample.liquid=sample.mass=0.;
        sample.gas+=sign*gas_[f];
        sample.liquid+=sign*liquid_[f];
        sample.mass+=sign*massFlux_[f];
    }
    auto* sample=phaseRows_.empty()?nullptr:&phaseRows_[sub];
    Array initialDemand;
    if(sample && model_.tangentialExchange())initialDemand=target_;
    if(model_.tangentialExchange())tangentialSweep(a,scale,finish);
    copyFaces({{"space.gas",gas_,3},{"space.liquid",liquid_,3},{"space.mass",massFlux_,3}});

    if(model_.normalHistory>0. && advectedDirection_.empty())advectedDirection_.resize(grid_.owned.size());
    std::size_t row=0;
    enum Issue {None,Refund,Budget,Range,Direction,GasSupport};
    constexpr auto none=std::numeric_limits<std::int64_t>::max();
    auto failure=none;
    std::array<double,8+6*4> record{};
    const std::int64_t nx=grid_.size[0],ny=grid_.size[1];
    const auto number=[&](int c) {
        const auto loc=index(c);
        return loc[0]+nx*(loc[1]+ny*loc[2]);
    };
    for(int c:grid_.owned) {
        Issue issue=None;
        const Array& phase=a[c]<=.5?gas_:liquid_;
        Vec incoming{};
        const double b0=volume_?volume_->occupancy(c,sub,count):0.;
        const double b1=volume_?volume_->occupancy(c,sub+1,count):0.;
        bool touched=b0!=0. || b1!=0.,gasCrossing=false;
        const bool returned=net && !settleNet && emptyAfterSweep(a[c],finish[c]);
        double in=0.,out=0.,refund=0.,gas=0.,volume=0.,mass=0.;
        for(int d=0;d<3;++d)for(int side:{-1,1}) {
            const int f=slot(c,d,side);
            if(volume_) {
                touched=touched || volume_->sweep[f]!=0.;
                gasCrossing=gasCrossing || gas_[f]!=0.;
            }
            const double value=side*phase[f];
            if(value>0.)out+=value;
            else {
                in-=value;
                if(!advectedDirection_.empty())incoming[d]+=side*value;
            }
            if(returned) {
                const double before=side*flow(f)>0.?base_[f]:0.;
                // 反向越过零的部分属于真实来流，已在 in 单独计一次。
                const double reduction=before-std::max(0.,value);
                if(!(reduction>=0.))issue=Refund;
                refund+=reduction;
            }
            gas+=side*gas_[f];
            volume+=side*(gas_[f]+liquid_[f]);
            mass+=side*massFlux_[f];
        }
        const double z=minor(a[c]);
        // 活动约束由给体等式给出零留量。次正规库存按最终可表示的面量计数，来流永远另加。
        const double retained=returned?refund:
            settleNet && z>=std::numeric_limits<double>::min()?finish[c]:z-out;
        if(issue==None && net && !Math::DonorBudget::reconciled(z,retained,out))issue=Budget;
        const double portion=retained+in;
        if(issue==None && !(retained>=0. && portion>=0. && portion<=1.))issue=Range;
        finish[c]=a[c]<=.5?portion:1.-portion;
        if(!advectedDirection_.empty()) {
            auto& prior=advectedDirection_[row++];
            prior={};
            if(mixed(finish[c])) {
                // 不把一个极小相量先乘法向再归一，避免次正规乘积提前丢失。进入的气体
                // 靠近入口面，气到液指向域内。进入液体时方向相反。未定向的纯相不带历史。
                const double stay=retained/portion;
                for(int d=0;d<3;++d) {
                    const double approach=(a[c]<=.5?incoming[d]:-incoming[d])/portion;
                    prior[d]=std::fma(stay,normal_[d*n_+c],approach);
                    if(issue==None && !std::isfinite(prior[d]))issue=Direction;
                }
            }
        }
        if(sample && (model_.sampleAllCorrections || touched || mixed(a[c]) || mixed(finish[c]) || a[c]!=finish[c])) {
            sample->ids.push_back(number(c));
            auto& data=sample->values;
            data.insert(data.end(),{a[c],finish[c],retained,in,out});
            if(volume_)data.insert(data.end(),{b0,b1});
            // 纯代数子段没有重拟合时不把前一截面当作本段法向。
            if(sweepCut(sub))
                data.insert(data.end(),{normal_[c],normal_[n_+c],normal_[2*n_+c]});
            if(!advectedDirection_.empty()) {
                const auto& prior=advectedDirection_[row-1];
                data.insert(data.end(),prior.begin(),prior.end());
            }
            const auto& requested=initialDemand.empty()?target_:initialDemand;
            for(int d=0;d<3;++d)for(int side:{-1,1}) {
                const int f=slot(c,d,side);
                data.insert(data.end(),{side*scale*speed_[f],side*flow(f),requested[f],
                    side*gas_[f],side*liquid_[f],side*massFlux_[f]});
            }
        }
        ledger_.gasL1+=std::abs(finish[c]-a[c]+gas);
        ledger_.volumeL1+=std::abs(volume-(b1-b0));
        ledger_.massL1+=std::abs(density(finish[c],c,sub+1)-density(a[c],c,sub)+mass);
        // particleExclusion 直接检查因子。进一步要求扫过的格各面都没有气量，不能只看净变化。
        if(issue==None && touched && (a[c]!=0. || finish[c]!=0. || gasCrossing))issue=GasSupport;
        if(issue!=None && number(c)<failure) {
            failure=number(c);
            record={double(issue),a[c],finish[c],b0,b1,retained,in,out};
            // 与已接受子段使用同一份共享面结果，按该格外向为正。失败的子段不会进入已接受样本。
            int col=8;
            for(int d=0;d<3;++d)for(int side:{-1,1}) {
                const int f=slot(c,d,side);
                record[col++]=side*flow(f);
                record[col++]=side*gas_[f];
                record[col++]=side*liquid_[f];
                record[col++]=side*massFlux_[f];
            }
        }
    }
    // 成功仍只作一次全域判定。失败时只有最小全局格号的规范行贡献该子段的收支，其他行不贡献。
    const auto first=runtime_.globalMinimum(failure);
    if(first!=none) {
        std::vector<double> details(record.size());
        if(first==failure)std::copy(record.begin(),record.end(),details.begin());
        if(runtime_.distributed())runtime_.globalSum(details);
        constexpr const char* cause[]={"","nonnegative face refund","matching inventory and face payments",
            "bounded retained and final volumes","finite advected normal history",
            "pure liquid on old, new and swept particle support"};
        std::ostringstream error;
        error<<std::setprecision(17)<<"3D volume.sweep needs "<<cause[int(details[0])]
             <<" at ("<<first%nx<<","<<first/nx%ny<<","<<first/nx/ny<<")"
             <<" step="<<state_.step+1<<" subcycle="<<sub+1<<"/"<<count
             <<" old="<<details[1]<<" end="<<details[2]<<" pointOld="<<details[3]<<" pointEnd="<<details[4]
             <<" minor="<<(details[1]<=.5?"gas":"liquid")<<" retained="<<details[5]
             <<" incoming="<<details[6]<<" outgoing="<<details[7];
        int col=8;
        for(const char* face:{"Xm","Xp","Ym","Yp","Zm","Zp"}) {
            error<<" q"<<face<<"="<<details[col]<<" gas"<<face<<"="<<details[col+1]
                 <<" liquid"<<face<<"="<<details[col+2]<<" mass"<<face<<"="<<details[col+3];
            col+=4;
        }
        throw std::runtime_error(error.str());
    }
    copy({{"space.sweptAlpha",finish}},3);
}

void SpatialVolume::sweep() {
    check(volume_?Version::Routed:Version::Old,"3D volume.sweep");
    ledger_={};
    // 相量所有子段冻结步首的已投影法速。不能用更新完电导后的另一个端点电流核算本步。
    if(!electrodeSpeed_.empty())for(std::size_t i=0;i<model_.boundary.size();++i)
        if(model_.boundary[i].variableFeed())ledger_.spentCurrent[i]=current_->terminalCurrent(i);
    if(storedFeed_)advanceSurface(current_->faceCurrent());
    if(volume_) {
        for(const auto& face:projection_.faces())ledger_.sweepL1+=std::abs(volume_->sweep[face.slot]);
        for(int c:grid_.owned) {
            double defect=volume_->next[c]-volume_->old[c];
            for(int d=0;d<3;++d)defect+=volume_->sweep[slot(c,d,1)]-volume_->sweep[slot(c,d,-1)];
            ledger_.displacementL1+=std::abs(defect);
        }
    }
    const int count=model_.sweepSubcycles;
    const double dt=state_.dt/count;
    if(!(dt>0.))throw std::runtime_error("3D volume.sweep needs a positive representable subinterval");
    const auto& sample=model_.correctionSampleInterval;
    if(sample && (state_.step==0 || (state_.step+1)%*sample==0))phaseRows_.resize(count);
    const bool accumulate=count>1 && !model_.subcycleMomentum();
    if(accumulate)std::fill(integral_.begin(),integral_.end(),0.);
    for(int sub=0;sub<count;++sub) {
        if(sub)alpha_.swap(partial_);
        const auto& start=sub?partial_:old_;
        if(sub && sweepCut(sub))fitPlanes(start,nullptr);
        gasSweep(start,alpha_,dt,sub);
        // 这里是本段实际核准的通量。下一子段会覆写相量，整步质量还可能与 integral_ 交换。
        for(auto& section:sections_)for(auto& f:section) {
            if(!sub)f.gas=f.liquid=f.mass=0.;
            f.gas+=gas_[f.slot];
            f.liquid+=liquid_[f.slot];
            f.mass+=massFlux_[f.slot];
        }
        if(!contacts_.empty())updateWetting(&start,alpha_);
        if(thermal_)thermal_->sweep(*temperature_,heating_,old_,alpha_,gas_,liquid_,state_.dt,sub);
        if(model_.subcycleMomentum()) {
            advection(start,alpha_,sub?convected_:velocity_,inertial_,sub,sub+1);
            if(sub+1<count)inertial_.swap(convected_);
        }
        if(accumulate)
            for(std::size_t f=0;f<massFlux_.size();++f)integral_[f]+=massFlux_[f];
    }
    if(accumulate)integral_.swap(massFlux_);
    version_=Version::Swept;
}

void SpatialVolume::publishPhaseRows() {
    const auto count=phaseRows_.size();
    const bool prior=model_.normalHistory>0.;
    const double dt=state_.dt/count;
    for(std::size_t sub=0;sub<count;++sub) {
        auto& table=phaseRows_[sub];
        const bool cut=sweepCut(sub);
        const int columns=5+(volume_?2:0)+3*int(cut)+3*int(prior)+6*6;
        const auto order=sampleOrder(runtime_,table.ids,table.values,columns);
        for(auto i:order) {
            const auto* p=table.values.data()+i*columns;
            std::ostringstream line;
            line<<std::setprecision(17)<<"step="<<state_.step+1<<" time="<<state_.time+state_.dt
                <<" subcycle="<<sub+1<<" subcycles="<<count<<" subDt="<<dt<<" cell="<<table.ids[i]
                <<" old="<<p[0]<<" end="<<p[1]<<" retained="<<p[2]<<" incoming="<<p[3]<<" outgoing="<<p[4];
            const bool hadPlane=mixed(p[0]);
            p+=5;
            if(volume_) {
                line<<" pointOld="<<p[0]<<" pointEnd="<<p[1];
                p+=2;
            }
            if(cut) {
                if(hadPlane)line<<" nx="<<p[0]<<" ny="<<p[1]<<" nz="<<p[2];
                p+=3;
            }
            if(prior) {
                line<<" priorX="<<p[0]<<" priorY="<<p[1]<<" priorZ="<<p[2];
                p+=3;
            }
            for(const char* side:{"Xm","Xp","Ym","Yp","Zm","Zp"}) {
                line<<" total"<<side<<"="<<p[0]<<" q"<<side<<"="<<p[1]<<" target"<<side<<"="<<p[2]
                    <<" gas"<<side<<"="<<p[3]<<" liquid"<<side<<"="<<p[4]<<" mass"<<side<<"="<<p[5];
                p+=6;
            }
            SF::broadcast("FluxCorrection3D ",line.str());
        }
    }
    phaseRows_.clear();
}

void SpatialVolume::transportHeat() {
    check(Version::Swept,"3D heat.transport");
    thermal_->finalize(*temperature_,old_,alpha_);
    version_=Version::Heated;
}

void SpatialVolume::transportDistance() {
    check(thermal_?Version::Heated:Version::Swept,"3D distance.advect");
    const double scale=state_.dt/h_;
    // 预测量由已同步的旧距离和本次位移组成。在恒定平台上，小于一个 ulp 的位移仍可决定切面方向。
    // 距离是载流体的几何标量。体积约束的总速以及本步已扣点扫量的平均通量都不是 U^n。
    const auto& fluid=volume_?intrinsic_:speed_;
    distanceShift_.resize(n_);
    bool valid=true;
    for(int c:grid_.owned) {
        Math::CompensatedDot delta(0.);
        for(int d=0;d<3;++d)for(int s:{-1,1}) {
            const double q=s*scale*fluid[slot(c,d,s)];
            if(q>=0.)continue;
            const int other=c+s*grid_.stride[d];
            if(grid_.active[other])delta.addProduct(-q,phi_[other]-phi_[c]);
            else {
                const double sign=1.-2.*wall(c,d,s).gasFraction;
                // 纯入口从格心沿给定相的单位距离梯度再走一格，延拓范围与重测距窄带相同。
                const bool trace=inlets_.index(c)==2*d+(s>0);
                const double diff=trace?sign*std::min(h_,band*h_-sign*phi_[c]):sign*band*h_-phi_[c];
                delta.addProduct(-q,diff);
            }
        }
        distanceShift_[c]=delta.value();
        valid=valid && std::isfinite(distanceShift_[c]) && std::isfinite(phi_[c]+distanceShift_[c]);
    }
    require(valid,"3D distance.advect needs finite upwind inflow values");
    copy({{"space.distanceShift",distanceShift_}},1);
    version_=Version::Transported;
}

void SpatialVolume::correctDistance() {
    check(Version::Transported,"3D interface.correct");
    reconstruct(alpha_,&distanceShift_);
    version_=Version::Geometry;
}

void SpatialVolume::rebuild() {
    check(thermal_?Version::Heated:Version::Swept,"3D interface.rebuild");
    reconstruct(alpha_,nullptr);
    version_=Version::Geometry;
}

} // namespace SF::SolverAlgorithm
