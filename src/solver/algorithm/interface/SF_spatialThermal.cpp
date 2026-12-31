/// @file SF_spatialThermal.cpp
/// @brief 步首显热源更新后，按非分向气液扫量与有序点扫量更新三维共同温度及体显热收支。
#include "SF_spatialThermal.h"
#include "SF_spatialDisplacement.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace SF::SolverAlgorithm {

SpatialThermal::SpatialThermal(Field& mesh,int block,FDM::IExecutionRuntime& runtime,
                               const FDM::ImmiscibleInput& model,const CartesianBox& grid,
                               const std::vector<Face>& faces,const SpatialDisplacement* volume,
                               std::optional<double> particleDensity)
    :mesh_(mesh),block_(block),runtime_(runtime),model_(model),input_(model.thermal.value()),
     grid_(grid),faces_(faces),volume_(volume),n_(mesh.TotalSize()),
     capacity_{model.liquid.rho*input_.heatCapacity.liquid,model.gas.rho*input_.heatCapacity.gas,
               volume && particleDensity && input_.heatCapacity.dispersed?
                   std::optional<double>(*particleDensity * *input_.heatCapacity.dispersed):std::nullopt},
     face_(3*std::size_t(n_)),temperature_(n_,input_.initial),increment_(n_) {
    if(!(capacity_.liquid>0. && std::isfinite(capacity_.liquid) &&
         capacity_.gas>0. && std::isfinite(capacity_.gas)))
        throw std::invalid_argument("3D heatTransport requires positive finite phase values of rho*cp");
    if(volume_ && (volume_->middle.size()!=grid_.owned.size() || !capacity_.dispersed ||
                   !(*capacity_.dispersed>0. && std::isfinite(*capacity_.dispersed)) ||
                   (input_.conductivity && !input_.conductivity->dispersed)))
        throw std::invalid_argument("3D heatTransport needs both intermediate particle deposits, positive finite dispersed rho*cp and dispersed conductivity when conducting");
}

void SpatialThermal::require(bool valid,const char* why) const {
    if(runtime_.globalMinimum(valid?1.:0.)<.5)throw std::runtime_error(why);
}

void SpatialThermal::copyTemperature(const char* name) {
    if(!runtime_.distributed())return;
    std::vector<View> views{State::workspaceView(name,block_,mesh_,temperature_,1,State::ExchangeKind::BoxState)};
    views.front().boxDepth=1;
    runtime_.synchronizeTransient(views);
}

void SpatialThermal::copyFaces(const char* name,State::ExchangeKind kind,int axis) {
    if(!runtime_.distributed())return;
    std::vector<View> views{State::workspaceView(name,block_,mesh_,face_,3,kind,State::FieldLocation::Face)};
    views.front().faceAxis=axis;
    runtime_.synchronizeTransient(views);
}

double SpatialThermal::initialProperty(const Heat::Properties& field,const Array& alpha,int c) const {
    return field.mixture(alpha[c],volume_?volume_->old[c]:0.);
}

double SpatialThermal::netIn(int c) const {
    double sum=0.;
    for(int d=0;d<3;++d) {
        const auto hi=std::size_t(d)*n_+c;
        sum+=face_[hi-grid_.stride[d]]-face_[hi];
    }
    return sum;
}

double SpatialThermal::stepLimit(const Array& alpha,const Array& speed,double maximum) {
    if(nextSub_>0)throw std::logic_error("3D heatTransport cannot rebuild conductances during a sweep");
    nextSub_=0;
    if(!input_.conductivity)return maximum;
    const auto& k=*input_.conductivity;
    bool valid=true;
    for(const auto& face:faces_) {
        const auto f=face.slot;
        const int d=face.axis;
        const double geometry=grid_.area[d]/grid_.width[d];
        if(face.exterior) {
            const int side=grid_.patch(mesh_,face.interior(),d,face.exterior);
            const bool opening=model_.boundary[side].opening();
            // 流向由步首冻结的实际面速给出。定压口外排和绝热壁都没有导热通量。
            if(!input_.boundary[side] || (opening && face.exterior*speed[f]>=0.)) {
                face_[f]=0.;
                continue;
            }
            face_[f]=2.*geometry*initialProperty(k,alpha,face.interior());
        } else {
            const double a=initialProperty(k,alpha,face.lower),b=initialProperty(k,alpha,face.upper);
            // 串联两段半格热阻。以小热导率为尺度，避免先乘两个热导率。
            const double lo=std::min(a,b),hi=std::max(a,b);
            face_[f]=(2.*geometry/(1.+lo/hi))*lo;
        }
        valid=valid && face_[f]>0. && std::isfinite(face_[f]);
    }
    if(volume_ && runtime_.distributed())
        require(valid,"3D heatTransport requires finite positive occupied-cell conductances before face exchange");
    copyFaces("space.heatResponse",State::ExchangeKind::CanonicalFaceCoefficient);
    for(int c:grid_.owned) {
        double diagonal=0.;
        for(int d=0;d<3;++d) {
            const auto hi=std::size_t(d)*n_+c;
            diagonal+=face_[hi-grid_.stride[d]]+face_[hi];
        }
        const double capacity=grid_.volume*initialProperty(capacity_,alpha,c);
        valid=valid && std::isfinite(diagonal) && capacity>0. && std::isfinite(capacity);
        if(diagonal>0.)maximum=std::min(maximum,capacity/diagonal);
    }
    require(valid && maximum>0.,"3D heatTransport requires finite positive conductances, capacities and a representable diffusion step");
    return maximum;
}

void SpatialThermal::prepareSource(const View& oldT,const View* oldHeating,const Array& oldAlpha,double dt) {
    if(input_.jouleHeating!=(oldHeating!=nullptr))
        throw std::logic_error("3D heatTransport needs the accepted Joule source exactly when jouleHeating is enabled");
    balance_={};
    const bool diffusion=input_.conductivity.has_value();
    bool valid=true;
    for(int c:grid_.owned)temperature_[c]=oldT.read(c,0);
    if(diffusion) {
        copyTemperature("space.heatOld");
        for(const auto& face:faces_) {
            const auto f=face.slot;
            if(face_[f]==0.)continue; // 已由 stepLimit 确认为绝热或开口外排。
            const double jump=face.exterior?
                face.exterior*(temperature_[face.interior()]-input_.boundary[grid_.patch(mesh_,face.interior(),face.axis,face.exterior)].value()):
                temperature_[face.lower]-temperature_[face.upper];
            face_[f]*=jump;
            if(volume_)valid=valid && std::isfinite(face_[f]);
            if(face.exterior)balance_.conductionOut+=dt*face.exterior*face_[f];
        }
        if(volume_ && runtime_.distributed())
            require(valid,"3D heatTransport requires finite occupied-cell heat fluxes before face exchange");
        copyFaces("space.heatConduction",State::ExchangeKind::CanonicalFaceFlux);
    }
    for(int c:grid_.owned) {
        const double q=oldHeating?oldHeating->read(c,0):0.;
        const double t=temperature_[c];
        increment_[c]=dt*(q+(diffusion?netIn(c)/grid_.volume:0.));
        temperature_[c]=t+increment_[c]/initialProperty(capacity_,oldAlpha,c);
        balance_.jouleInput+=grid_.volume*(dt*q);
        valid=valid && t>0. && std::isfinite(t) && q>=0. && std::isfinite(q) &&
              temperature_[c]>0. && std::isfinite(temperature_[c]);
    }
    require(valid,"3D heatTransport requires finite nonnegative old heating and positive finite temperatures before and after diffusion");
    copyTemperature("space.heatPostSource");
}

void SpatialThermal::sweepPoints(int sub) {
    const auto& v=*volume_;
    const int count=model_.sweepSubcycles;
    if(v.firstAxis<0 || v.firstAxis>=3)
        throw std::logic_error("3D heatTransport requires ordered particle sweeps before endpoint remapping");
    // 气液已取完段首共同温度。面列按轴改存 J T/N，温度列只在点相内部作有序给体。
    for(int pass=0;pass<3;++pass) {
        const int d=(v.firstAxis+pass)%3;
        bool valid=true;
        for(const auto& face:faces_)if(face.axis==d) {
            const auto f=face.slot;
            const double j=v.sweep[f]/count;
            if(v.sweep[f]==0.) {face_[f]=0.;continue;}
            if(face.exterior || j==0.) {valid=false;continue;}
            face_[f]=j*temperature_[j>0.?face.lower:face.upper];
            valid=valid && std::isfinite(face_[f]) && face_[f]!=0.;
        }
        require(valid,"3D heatTransport needs representable interior particle volume and temperature fluxes in each direction");
        copyFaces("space.heatPointSweep",State::ExchangeKind::CanonicalFaceFlux,d);

        for(std::size_t i=0;i<grid_.owned.size();++i) {
            const int c=grid_.owned[i],hi=d*n_+c,lo=hi-grid_.stride[d];
            const double left=v.sweep[lo],right=v.sweep[hi];
            // 子段中一份沿整步轨迹推进，其余为尚未出发的旧份和已经到达的新份。
            // 库存比较消去共同的 1/N。在两种等价的留存量公式中从较小的端点扣减，减少排空时的相消。
            const double carry=(count-sub-1)*v.old[c]+sub*v.next[c];
            const double before=pass==0?v.old[c]:v.middle[i][pass-1];
            const double after=pass==2?v.next[c]:v.middle[i][pass];
            const double out=std::max(-left,0.)+std::max(right,0.);
            const double in=std::max(left,0.)+std::max(-right,0.);
            const double retained=before<=after?(carry+before)-out:(carry+after)-in;
            valid=valid && retained>=0. && (out==0. || carry+before>0.) && (in==0. || carry+after>0.);
            if(pass==2) {
                increment_[c]+=*capacity_.dispersed*netIn(c);
                valid=valid && std::isfinite(increment_[c]);
            } else if(in>0.) {
                // 只混合本向点相流入与真实留存。即使下一向没有流出，也要为第三向保留已传入的热量。
                const double amount=(carry+after)/count;
                if(!(amount>0.)) {valid=false;continue;}
                const double t=temperature_[c];
                const double incoming=(left>0.?face_[lo]-(left/count)*t:0.)+
                                      (right<0.?(right/count)*t-face_[hi]:0.);
                temperature_[c]=t+incoming/amount;
                valid=valid && temperature_[c]>0. && std::isfinite(temperature_[c]);
            }
        }
        require(valid,"3D heatTransport needs payable particle sweep inventory and finite positive intermediate particle donor temperatures");
        if(pass<2)copyTemperature("space.heatPointDonor");
    }
}

void SpatialThermal::sweep(const View& oldT,const View* oldHeating,const Array& oldAlpha,const Array& finish,
                           const Array& gas,const Array& liquid,double dt,int sub) {
    if(sub!=nextSub_ || sub<0 || sub>=model_.sweepSubcycles)
        throw std::logic_error("3D heatTransport requires stepLimit then every volume sweep in order");
    if(sub==0)prepareSource(oldT,oldHeating,oldAlpha,dt);
    bool valid=true;
    for(const auto& face:faces_) {
        const auto f=face.slot;
        if(face.exterior && (face.exterior*gas[f]<0. || face.exterior*liquid[f]<0.) &&
           !input_.boundary[grid_.patch(mesh_,face.interior(),face.axis,face.exterior)]) {
            valid=false; // 仅本区可见的边界错误须全域拒绝，不能让别的区进入后续面通信。
            continue;
        }
        // 两相各自携带给体显热。扫量已含段时长，且已按整格体积归一化。
        const auto carried=[&](double q,double capacity) {
            if(q==0.)return 0.;
            if(face.exterior*q<0.)return q*capacity*input_.boundary[grid_.patch(mesh_,face.interior(),face.axis,face.exterior)].value();
            return q*capacity*temperature_[q>0.?face.lower:face.upper];
        };
        face_[f]=carried(gas[f],capacity_.gas)+carried(liquid[f],capacity_.liquid);
        valid=valid && std::isfinite(face_[f]);
        if(face.exterior)balance_.advectionOut+=face.exterior*grid_.volume*face_[f];
    }
    require(valid,"3D heatTransport requires a temperature at every inflow and finite swept face heat");
    copyFaces("space.heatSweep",State::ExchangeKind::CanonicalFaceFlux);
    for(int c:grid_.owned)increment_[c]+=netIn(c);
    if(volume_)sweepPoints(sub);
    ++nextSub_;
    if(nextSub_<model_.sweepSubcycles)recover(oldT,oldAlpha,finish,false);
}

void SpatialThermal::recover(const View& oldT,const Array& oldAlpha,const Array& alpha,bool final) {
    bool valid=true;
    for(int c:grid_.owned) {
        const double before=initialProperty(capacity_,oldAlpha,c);
        const double after=capacity_.mixture(alpha[c],volume_?volume_->occupancy(c,nextSub_,model_.sweepSubcycles):0.);
        const double t0=oldT.read(c,0);
        // 以步首为同一参考点，保留累计的微小显热增量。中间段舍入后的 T 仅作给体。
        const double t=t0+std::fma(before-after,t0,increment_[c])/after;
        temperature_[c]=t;
        valid=valid && after>0. && std::isfinite(after) && t>0. && std::isfinite(t);
        if(final) {
            const double measured=std::fma(after,t-t0,(after-before)*t0);
            balance_.energy+=grid_.volume*(after*t);
            balance_.change+=grid_.volume*measured;
            balance_.defectL1+=grid_.volume*std::abs(measured-increment_[c]);
        }
    }
    if(final)valid=valid && std::isfinite(balance_.energy) && std::isfinite(balance_.change) &&
        std::isfinite(balance_.advectionOut) && std::isfinite(balance_.conductionOut) &&
        std::isfinite(balance_.jouleInput) && std::isfinite(balance_.defectL1);
    require(valid,"3D heatTransport needs positive finite capacities and equilibrium temperatures and a finite heat balance");
    copyTemperature(final?"space.heatCandidate":"space.heatDonor");
}

void SpatialThermal::finalize(const View& oldT,const Array& oldAlpha,const Array& alpha) {
    if(nextSub_!=model_.sweepSubcycles)
        throw std::logic_error("3D heat.transport must follow all volume sweeps exactly once");
    recover(oldT,oldAlpha,alpha,true);
    nextSub_=-1;
}

void SpatialThermal::counterflow(const std::vector<SpatialRelease>& sites,const Array& alpha) {
    // 局地留下的气液已共温。对同格退出多组气量的情形，气相与液相可以同时有流入。
    // 交回前点为气体，密度与比热恰好相同。小温差不从两项大显热之差反推。
    bool valid=nextSub_==-1 && volume_ && capacity_.dispersed && *capacity_.dispersed==capacity_.gas;
    for(const auto& site:sites) {
        const int c=site.cell;
        const double a=alpha[c],b=site.before,d=a-b;
        const double g=site.gasGain,l=std::max(0.,-d);
        if(g==0. && d==0.)continue;
        const double gas=g*capacity_.gas,liquid=l*capacity_.liquid;
        const double sent=(g-d)*capacity_.gas+std::max(d,0.)*capacity_.liquid;
        const double old=temperature_[c],after=capacity_.mixture(a,0.);
        const double next=old+(gas*(site.gasTemperature-old)+liquid*(site.liquidTemperature-old))/after;
        const double change=std::fma(after,next-old,(after-capacity_.mixture(0.,b))*old);
        balance_.energy+=grid_.volume*change;
        balance_.change+=grid_.volume*change;
        const double received=gas*site.gasTemperature+liquid*site.liquidTemperature;
        balance_.defectL1+=grid_.volume*std::abs(change-(received-sent*old));
        valid=valid && g>=0. && g>=d && (g==0. || site.gasTemperature>0.) &&
              (l==0. || site.liquidTemperature>0.) && next>0. && std::isfinite(next);
        temperature_[c]=next;
    }
    require(valid && std::isfinite(balance_.energy) && std::isfinite(balance_.change) &&
            std::isfinite(balance_.defectL1),"3D supportSphere needs gas heat capacity, positive transported temperatures and finite group heat exchange");
    copyTemperature("space.heatCounterflow");
}

} // namespace SF::SolverAlgorithm
