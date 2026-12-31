/// @file SF_planarThermal.cpp
/// @brief 先用步首热源和导热更新显热，再让同一气液条带携带各自的热量，最后在端点恢复共同温度。
#include "SF_planarThermal.h"
#include <cmath>

namespace SF::SolverAlgorithm {
PlanarThermal::PlanarThermal(const PlanarGrid& grid,const PlanarGrid::Displacement* volume,
                             std::optional<double> particleDensity)
    :grid_(grid),input_(grid.model.thermal.value()),volume_(volume),
     capacity_{grid.model.liquid.rho*input_.heatCapacity.liquid,grid.model.gas.rho*input_.heatCapacity.gas,
               volume?std::optional<double>(particleDensity.value()*input_.heatCapacity.dispersed.value()):std::nullopt},
     temperature_(grid.total,input_.initial),gasFace_(3*grid.total),liquidFace_(3*grid.total),increment_(grid.total) {
    if(input_.conductivity)conductive_.resize(3*grid.total);
    if(!grid.model.unsplit())intermediate_.resize(2*grid.total);
    if(volume_) {
        pointFace_.resize(3*grid.total);
        pointDonor_.resize(grid.total);
    }
}

double PlanarThermal::initialProperty(const Heat::Properties& field,const Array& alpha,int c) const {
    return field.mixture(alpha[c],volume_?volume_->old[c]:0.);
}

int PlanarThermal::side(const PlanarGrid::Face& face) const {
    const int d=2*face.axis+(face.exterior>0);
    return grid_.exteriorSide(face.interior(),d)?d:grid_.model.internalWall.value();
}

double PlanarThermal::stepLimit(const Array& alpha,const Array& speed,double maximum) {
    if(!input_.conductivity)return maximum;
    const auto& k=*input_.conductivity;
    bool valid=true;
    for(const auto& face:grid_.faces) {
        const int d=face.axis,f=face.slot;
        // 定压口仅在回流时给温度；外排时采用零梯度。绝热壁的导热量恒为零。
        if(face.patch) {
            if(!input_.boundary[side(face)] || (face.opening() && face.exterior*speed[f]>=0.)) {
                conductive_[f]=0.;
                continue;
            }
            const int c=face.interior();
            conductive_[f]=2.*initialProperty(k,alpha,c)*(grid_.span(c,1-d)/grid_.span(c,d));
        } else {
            const int l=face.lower,r=face.upper;
            const double kl=initialProperty(k,alpha,l),kr=initialProperty(k,alpha,r);
            const double dl=.5*grid_.span(l,d),dr=.5*grid_.span(r,d);
            const double resistance=kl<=kr?dl+dr*(kl/kr):dr+dl*(kr/kl);
            conductive_[f]=std::min(kl,kr)*(grid_.span(l,1-d)/resistance);
        }
        valid=valid && conductive_[f]>0. && std::isfinite(conductive_[f]);
    }
    grid_.copyFaces({{"heat.response",conductive_,State::ExchangeKind::CanonicalFaceCoefficient}});
    for(int c:grid_.owned) {
        const int y=grid_.total+c;
        const double diagonal=(conductive_[c-1]+conductive_[c])+
                              (conductive_[y-grid_.stride[1]]+conductive_[y]);
        const double capacity=grid_.area(c)*initialProperty(capacity_,alpha,c);
        valid=valid && std::isfinite(diagonal) && capacity>0. && std::isfinite(capacity);
        // 旧温度在独立扩散更新中的系数 1 - dt sum(G)/(A C) 非负。
        if(diagonal>0.)maximum=std::min(maximum,capacity/diagonal);
    }
    grid_.require(valid && maximum>0.,"heatTransport needs positive finite cell capacities, face conductances and a representable diffusion step");
    return maximum;
}

void PlanarThermal::prepareSecond(const Array& oldAlpha,const GeometricTransport& transport,int first) {
    // 首向后两相分别混合。WY 的多数相补量是几何校正，没有从邻格收到对应显热。
    // 因此只用真实的保留量和流入量形成下一向的给体温度。末端再做热平衡。
    const int n=grid_.total;
    bool valid=true;
    for(int c:grid_.owned) {
        const int hi=first*n+c,lo=hi-grid_.stride[first];
        const int hi2=(1-first)*n+c,lo2=hi2-grid_.stride[1-first];
        const double weight=grid_.weight(c),t=temperature_[c];
        const auto donor=[&](bool gas,const Array& heat,int slot) {
            const auto quantity=[&](int f){return gas?transport.sweptGas(f):transport.sweptLiquid(f);};
            if(quantity(lo2)>=0. && quantity(hi2)<=0.)return; // 本相次向无外流，永远不会读取此槽。
            const double a=quantity(lo),b=quantity(hi);
            const bool minority=gas==(oldAlpha[c]<.5);
            const double fraction=gas?oldAlpha[c]:1.-oldAlpha[c]-(volume_?volume_->old[c]:0.);
            const double swept=gas?transport.intermediate[c]:1.-transport.intermediate[c];
            // 少数相直接用几何保留积分，避免两个接近全量的数相减。多数相首向流出不超过半格。
            const double volume=minority?swept*weight:(fraction*weight+a)-b;
            const double incoming=(a>0.?heat[lo]-a*t:0.)+(b<0.?b*t-heat[hi]:0.);
            if(!(volume>0. && std::isfinite(volume))) {valid=false;return;}
            intermediate_[slot]=t+incoming/volume;
            valid=valid && intermediate_[slot]>0. && std::isfinite(intermediate_[slot]);
        };
        donor(true,gasFace_,c);
        donor(false,liquidFace_,n+c);
    }
    grid_.require(valid,"heatTransport cannot supply positive finite phase temperatures for second-sweep donors");
    grid_.copy("heat.phaseDonors",intermediate_,2,1);
}

double PlanarThermal::netIn(const Array& f,int c) const {
    const int n=grid_.total;
    return (f[c-1]-f[c])+(f[n+c-grid_.stride[1]]-f[n+c]);
}

void PlanarThermal::prepareSource(const State::DistributedFieldView& oldT,const State::DistributedFieldView* oldHeating,
                                  const Array& oldAlpha,double dt) {
    if(bool(oldHeating)!=input_.jouleHeating)
        throw std::invalid_argument("heatTransport requires exactly the configured old-endpoint Joule source");
    balance_={};
    const bool diffusion=!conductive_.empty();
    bool valid=true;
    if(diffusion) {
        for(int c:grid_.owned)temperature_[c]=oldT.read(grid_.fieldCell(c),0);
        grid_.copy("heat.oldT",temperature_,1,1);
        for(const auto& face:grid_.faces) {
            const int f=face.slot;
            if(conductive_[f]==0.)continue; // 本步已定为绝热或开口外排。
            const double jump=face.patch?face.exterior*(temperature_[face.interior()]-input_.boundary[side(face)].value()):
                                         temperature_[face.lower]-temperature_[face.upper];
            conductive_[f]*=jump;
            if(face.patch)balance_.conductionOut+=dt*face.exterior*conductive_[f];
        }
        grid_.copyFaces({{"heat.conduction",conductive_}});
    }
    for(int c:grid_.owned) {
        const double q=oldHeating?oldHeating->read(grid_.fieldCell(c),0):0.;
        const double area=grid_.area(c);
        const double rate=q+(diffusion?netIn(conductive_,c)/area:0.);
        increment_[c]=dt*rate;
        temperature_[c]=oldT.read(grid_.fieldCell(c),0)+increment_[c]/initialProperty(capacity_,oldAlpha,c);
        balance_.jouleInput+=dt*area*q;
        valid=valid && q>=0. && temperature_[c]>0. && std::isfinite(temperature_[c]);
    }
    grid_.require(valid,"heatTransport needs finite nonnegative old heating and positive temperatures after explicit diffusion");
    grid_.copy("heat.postSource",temperature_,1,1);
}

void PlanarThermal::sweepPoints(int first,int sub) {
    // 即使载流体同时沿两轴更新，点轨迹本身仍是有序的两段。第二向可能从本段初没有点的格流出。
    const auto& v=*volume_;
    const int count=grid_.model.sweepSubcycles,n=grid_.total;
    const auto send=[&](int direction,const Array& donor) {
        for(const auto& face:grid_.faces)if(face.axis==direction) {
            const int f=face.slot;
            const double j=v.sweep[f]/count;
            pointFace_[f]=j==0.?0.:j*donor[j>0.?face.lower:face.upper];
        }
        grid_.copyFaces({{"heat.pointSweep",pointFace_}},direction);
    };
    send(first,temperature_);
    bool valid=true;
    for(int c:grid_.owned) {
        const int hi=first*n+c,lo=hi-grid_.stride[first];
        const int top=(1-first)*n+c,bottom=top-grid_.stride[1-first];
        const double left=v.sweep[lo]/count,right=v.sweep[hi]/count;
        // 冻结全步点面量，每段取 1/N。在第 k 段内部保留 N-k-1 份旧点和 k 份新点。
        const double middle=grid_.weight(c)*(count==1?v.middle[c]:
            ((count-sub-1)*v.old[c]+v.middle[c]+sub*v.next[c])/count);
        // 每向的几何守恒已在沉积时独立验证。保留量同时等于始量减流出和末量减流入。
        // 选库存较小的一端，避免排空时从两个独立舍入的近等量相减。比较前消去共同的 1/N。
        const double carry=(count-sub-1)*v.old[c]+sub*v.next[c];
        const auto retained=[&](int low,int high,double before,double after) {
            if(before<=after)
                return grid_.weight(c)*(carry+before)-
                    (std::max(-v.sweep[low],0.)+std::max(v.sweep[high],0.));
            return grid_.weight(c)*(carry+after)-
                (std::max(v.sweep[low],0.)+std::max(-v.sweep[high],0.));
        };
        valid=valid && retained(lo,hi,v.old[c],v.middle[c])>=0.;
        if(v.sweep[bottom]>=0. && v.sweep[top]<=0.)continue;
        if(!(middle>0. && retained(bottom,top,v.middle[c],v.next[c])>=0.)){valid=false;continue;}
        const double t=temperature_[c];
        const double incoming=(left>0.?pointFace_[lo]-left*t:0.)+(right<0.?right*t-pointFace_[hi]:0.);
        pointDonor_[c]=t+incoming/middle;
        valid=valid && pointDonor_[c]>0. && std::isfinite(pointDonor_[c]);
    }
    grid_.require(valid,"heatTransport needs point sweep outflow within the actual stage occupancy and a positive intermediate point donor temperature");
    grid_.copyFaceCells({{"heat.pointDonor",pointDonor_}});
    send(1-first,pointDonor_);
}

void PlanarThermal::sweep(const State::DistributedFieldView& oldT,const State::DistributedFieldView* oldHeating,
                          const Array& oldAlpha,const GeometricTransport& transport,double dt,int first,int sub) {
    // 扩散限步使用步首热容和面热阻，按物理步长更新一次。其余段只输运已加入的显热。
    if(sub==0)prepareSource(oldT,oldHeating,oldAlpha,dt);
    if(volume_)sweepPoints(first,sub);
    const int n=grid_.total;
    const double area0=grid_.h*grid_.h;
    const bool split=!intermediate_.empty();
    for(int pass=0;pass<(split?2:1);++pass) {
        const int direction=split?(pass==0?first:1-first):-1;
        for(const auto& face:grid_.faces)if(!split || face.axis==direction) {
            const int f=face.slot;
            const auto sweptHeat=[&](double q,int offset) {
                if(q==0.)return 0.; // 没有本相条带就没有给体。
                if(face.exterior*q<0.)return q*input_.boundary[side(face)].value();
                const int donor=q>0.?face.lower:face.upper;
                return q*(pass?intermediate_[offset+donor]:temperature_[donor]);
            };
            gasFace_[f]=sweptHeat(transport.sweptGas(f),0);
            liquidFace_[f]=sweptHeat(transport.sweptLiquid(f),n);
            if(face.patch)balance_.advectionOut+=face.exterior*area0*
                (capacity_.gas*gasFace_[f]+capacity_.liquid*liquidFace_[f]);
        }
        grid_.copyFaces({{"heat.gasSweep",gasFace_},{"heat.liquidSweep",liquidFace_}},direction);
        if(split && pass==0)prepareSecond(oldAlpha,transport,first);
    }
}

void PlanarThermal::equilibrate(const State::DistributedFieldView& oldT,const Array& oldAlpha,
                                const Array& alpha,int end) {
    const int count=grid_.model.sweepSubcycles;
    bool valid=true;
    for(int c:grid_.owned) {
        const double before=initialProperty(capacity_,oldAlpha,c);
        const double after=capacity_.mixture(alpha[c],volume_?volume_->occupancy(c,end,count):0.);
        double received=capacity_.gas*netIn(gasFace_,c)+capacity_.liquid*netIn(liquidFace_,c);
        if(volume_)received+=*capacity_.dispersed*netIn(pointFace_,c);
        const double t0=oldT.read(grid_.fieldCell(c),0);
        // 每段只加一次真实面收支。用步首显热和累计量恢复给体，避免重复把舍入后的 T 乘回热容。
        increment_[c]+=received/grid_.weight(c);
        const double t=t0+std::fma(before-after,t0,increment_[c])/after;
        temperature_[c]=t;
        valid=valid && t>0. && std::isfinite(t);
    }
    grid_.require(valid,"heatTransport yielded a nonfinite or nonpositive equilibrium temperature; no clipping is applied");
    if(end==count)grid_.copy("heat.acceptCandidate",temperature_,1,1);
    else grid_.copyFaceCells({{"heat.subcycleDonor",temperature_}});
}

void PlanarThermal::finalize(const State::DistributedFieldView& oldT,const Array& oldAlpha,
                             const Array& alpha,const Array* exchanged) {
    const bool remap=exchanged && !exchanged->empty();
    bool valid=true;
    for(int c:grid_.owned) {
        const double before=initialProperty(capacity_,oldAlpha,c);
        const double after=capacity_.mixture(alpha[c],volume_?volume_->next[c]:0.);
        const double t0=oldT.read(grid_.fieldCell(c),0),area=grid_.area(c);
        if(remap) {
            // 点气体交接共用解析气体的热容。固有表示变化不产热，只有非局部搬运才改变本格显热。
            const double mapped=capacity_.gas*(*exchanged)[c]+capacity_.liquid*(*exchanged)[grid_.total+c];
            balance_.exchange+=area*mapped;
            balance_.exchangeL1+=area*std::abs(mapped);
            increment_[c]+=mapped;
            temperature_[c]=t0+std::fma(before-after,t0,increment_[c])/after;
            valid=valid && temperature_[c]>0. && std::isfinite(temperature_[c]);
        }
        const double t=temperature_[c];
        const double measured=std::fma(after,t-t0,(after-before)*t0);
        balance_.energy+=area*(after*t);
        balance_.change+=area*measured;
        balance_.defectL1+=area*std::abs(measured-increment_[c]);
    }
    if(remap) {
        grid_.require(valid,"heatTransport requires a finite positive temperature after gas transfer and liquid remap");
        grid_.copy("heat.exchangedCandidate",temperature_,1,1);
    }
}
} // namespace SF::SolverAlgorithm
