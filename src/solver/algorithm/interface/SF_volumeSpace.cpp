/// @file SF_volumeSpace.cpp
/// @brief 六物理面的体积区间。校验格距与支撑，准备初始切面，给出时间约束并统一提交格心状态。
#include "SF_volumeSpace.h"
#include "SF_interfaceSamples.h"
#include "methods/math/geometry/SF_cosineSection.h"
#include "methods/math/discrete/SF_phaseCompression.h"
#include "methods/math/discrete/SF_upwindStep.h"
#include "core/interfaces/SF_log.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace SF::SolverAlgorithm {

SpatialVolume::SpatialVolume(const EquationBindingInput& input)
    :VolumeInterval(input),mesh_(state_.singlePatch()),
     cutArea_(equationField(input.views,{"plicArea"},mesh_,true,true)),
     grid_(cartesianBox(mesh_,a_.blockId,runtime_,(input.numerical.electric && input.numerical.electric->selfField) ||
                                  model_.capillaryBalance==Model::CapillaryBalance::ClosedSupport,model_.cellSet,model_.internalWall)),
     n_(mesh_.TotalSize()),h_(grid_.width[0]),
     projection_(mesh_,a_.blockId,runtime_,grid_.owned,model_.linear,LinearAlgebra::GlobalDofSpace::Pressure,
                 model_.gauge.referenceCell,model_.gauge.referencePressure,{1.,1.,1.},0,State::ExchangeKind::BoxState,&grid_.active),
     inlets_{model_.boundary,{}},phaseBits_(2*n_),alpha_(n_),phi_(n_),kappa_(n_),height_(model_.usesHeight()?n_:0),
     normal_(3*n_),area_(n_),intercept_(n_),
     speed_(3*n_),gas_(3*n_),liquid_(3*n_),massFlux_(3*n_),
     target_(3*n_),factor_(n_),motion_(n_),
     partial_(model_.sweepSubcycles>1?n_:0),
     integral_((model_.sweepSubcycles>1 && !model_.subcycleMomentum()) ||
               (model_.projectedConvection() && model_.linearUpwind())?3*n_:0),
     convected_(model_.sweepSubcycles>1 && model_.subcycleMomentum()?3*n_:0),
     predicted_(3*n_),response_(3*n_),base_(3*n_),capillary_(3*n_),inertial_(3*n_),stressDelta_(3*n_) {
    if(model_.projectedStress()) {
        auto& work=iteration_.emplace();
        if(model_.viscousDiagonal())work.diagonal.resize(3*n_);
        if(model_.projectedConvection())work.linearization.resize(3*n_);
    }
    bool valid=h_>0.;
    for(double width:grid_.width)
        valid=valid && std::abs(width-h_)<=512.*std::numeric_limits<double>::epsilon()*h_;
    require(valid,"3D volume projection requires equal x/y/z widths");
    sections_=bindFluxSections(model_,grid_.origin,h_,projection_.faces(),[&](int c){return index(c);},runtime_);
    if(model_.inletNormal==Model::InletNormal::PureTrace) {
        // 三层邻格内也可能存在入口。按全域坐标和已 COPY 的活动标志识别，不把分区边界视作入口。
        inlets_.side.assign(n_,-1);
        bool supported=true;
        for(int c=0;c<n_;++c)if(grid_.active[c]) {
            const auto xyz=index(c);
            for(int d=0;d<3;++d)for(int e=0;e<2;++e) {
                const int side=2*d+e;
                if(xyz[d]!=(e?grid_.size[d]-1:0) || model_.boundary[side].kind!=Kind::Velocity)continue;
                supported=supported && inlets_.side[c]<0;
                inlets_.side[c]=static_cast<signed char>(side);
            }
        }
        require(supported,"pureTrace needs at most one prescribed inflow side on each spatial cell");
    }
    if(model_.mulesFCT())trialBudgets_.resize(grid_.owned.size());
    if(model_.faceOutflow())freeLimits_.resize(2*n_);
    bindWetting();
    if(grid_.internalPatch) {
        if(model_.distancePath==Model::DistancePath::Fluid)bindDistanceWindows();
        if(input.numerical.particles)
            throw std::invalid_argument("3D particle paths and deposition stencils cannot cross a masked internalWall. A wall intersection law is missing");
        if(input.numerical.electric && input.numerical.electric->selfField)
            throw std::invalid_argument("3D selfField requires the exterior magnetic continuation across excluded cells");
        if(model_.usesHeight() && model_.heightBoundary==Model::HeightBoundary::OrthogonalWall)
            throw std::invalid_argument("3D orthogonalWall needs transverse mirror columns across masked corners");
        if(model_.curvature!=Model::Curvature::FractionDivergence || model_.wallNormal==Model::WallNormal::ConstrainedPLIC ||
           model_.normalFit==Model::NormalFit::JointGradient) {
            for(int c:grid_.owned)for(int s:grid_.stride)
                valid=valid && (grid_.active[c-s] || grid_.active[c+s]);
            require(valid,"3D distance gradients, jointGradient and constrainedPLIC require at least one active neighbour per axis");
        }
    }
    for(const auto& boundary:model_.boundary)if(boundary.openVelocity==Patch::OpenVelocity::PressureInletOutlet) {
        backflow_.resize(n_);
        break;
    }
    if(model_.openingSampleInterval) {
        for(const auto& face:projection_.faces())if(face.exterior && wall(face).opening())
            openings_.push_back({face});
        if(runtime_.globalSum(std::int64_t(openings_.size()))==0)
            throw std::invalid_argument("3D openingFluxSamples requires active pressure or totalPressureRgh faces");
    }
    if(const auto& current=input.numerical.electric) {
        current_=std::make_unique<SpatialCurrent>(mesh_,a_.blockId,runtime_,*current,grid_);
        if(currentFeedback_ || storedFeed_) {
            electrodeSpeed_.resize(3*n_);
            // 同轴两侧要有独立的迹。横向使用内点中心差或棱边的单侧三点差。
            bool stencil=true;
            for(const auto& face:projection_.faces())if(face.exterior && wall(face).variableFeed()) {
                const int c=face.interior(),d=face.axis;
                bindFeedFace({d,face.exterior,c,face.slot},h_*h_);
                if(!grid_.active[c-face.exterior*grid_.stride[d]])
                    stencil=stencil && !wall(c,d,-face.exterior).variableFeed();
                for(int j=0;j<3;++j)if(j!=d) {
                    const int s=grid_.stride[j];
                    const bool lo=grid_.active[c-s],hi=grid_.active[c+s];
                    stencil=stencil && ((lo && hi) || (lo && grid_.active[c-2*s]) || (hi && grid_.active[c+2*s]));
                }
            }
            require(stencil,"3D faradaicInlet needs distinct normal traces and three contiguous active samples in each electrode tangent for symmetricCentral stress");
        }
        if(current->selfField)magnetic_=std::make_unique<SpatialMagnetic>(mesh_,a_.blockId,runtime_,*current,grid_);
        faceForce_=current->carrierVelocity==FDM::ElectricInput::Velocity::OppositeFaces;
        for(int i=0;i<6;++i)fixedNormal_[i]=!model_.boundary[i].opening();
    }
    if(model_.usesShearRate()) {
        shearRate_=&equationField(input.views,{"shearRate"},mesh_,true,true);
        rate_.resize(n_);
        phaseMu_.resize(2*n_);
        const auto init=[&](const Model::Material& phase,int offset) {
            std::fill_n(phaseMu_.begin()+offset,n_,phase.mu);
            if(phase.rheology)tangentScale_=std::max(tangentScale_,phase.rheology->index);
        };
        init(model_.liquid,0);
        init(model_.gas,n_);
    }
    if(input.numerical.particles) {
        particles_=std::make_unique<SpatialParticles>(mesh_,a_.blockId,runtime_,grid_,inlets_,model_,
                                                      *input.numerical.particles,projection_.faces());
        volume_=particles_->displacement();
        if(volume_)occupancy_=&equationField(input.views,{"particleFraction"},mesh_,true,true);
        if(particles_->exchange())conversion_=&equationField(input.views,{"gasTransfer"},mesh_,true,true);
    }
    if(model_.thermal) {
        temperature_=&equationField(input.views,{"T"},mesh_,true,true);
        if(model_.thermal->jouleHeating)
            heating_=&equationField(input.views,{"jouleHeating"},mesh_,true,true);
        std::optional<double> density;
        if(volume_)density=input.numerical.particles->sphere->density;
        thermal_=std::make_unique<SpatialThermal>(mesh_,a_.blockId,runtime_,model_,grid_,projection_.faces(),volume_,density);
    }
    initialize();
}

void SpatialVolume::require(bool valid,const char* why) const {
    if(runtime_.globalMinimum(valid?1.:0.)<.5)throw std::runtime_error(why);
}

SpatialVolume::Index SpatialVolume::index(int c) const {
    Index result;
    mesh_.getIJK(c,result[0],result[1],result[2]);
    for(int d=0;d<3;++d)result[d]+=grid_.offset[d]-mesh_.NG();
    return result;
}

SpatialVolume::Vec SpatialVolume::centre(int c) const {
    const auto ijk=index(c);
    Vec result;
    for(int d=0;d<3;++d)result[d]=grid_.origin[d]+ijk[d]*h_;
    return result;
}

void SpatialVolume::copy(std::initializer_list<FieldColumn> fields,int depth) const {
    if(!runtime_.distributed())return;
    std::vector<View> views;
    views.reserve(fields.size());
    for(const auto& f:fields) {
        auto view=State::workspaceView(f.name,a_.blockId,mesh_,f.data,f.components,State::ExchangeKind::BoxState);
        view.boxDepth=depth;
        views.push_back(std::move(view));
    }
    runtime_.synchronizeTransient(views);
}

void SpatialVolume::copyFaces(std::initializer_list<FieldColumn> fields) const {
    if(!runtime_.distributed())return;
    std::vector<View> views;
    views.reserve(fields.size());
    for(const auto& f:fields)
        views.push_back(State::workspaceView(f.name,a_.blockId,mesh_,f.data,f.components,
                                             f.kind,State::FieldLocation::Face));
    runtime_.synchronizeTransient(views);
}

void SpatialVolume::initialize() {
    // 同一格内的多张不相交界面无法仅凭一个体积分数反演成原来的多面几何。
    bool valid=true;
    std::string message=model_.cosine?
        "3D initial alpha.cosine requires representable phase volumes and at least two cells per active wavelength":
        "3D initial volume needs disjoint sphere supports and finite fractions. A mixed cell can contain only one sphere";
    try {
        for(int c:grid_.owned) {
            for(int d=0;d<3;++d)velocity_[d*n_+c]=model_.velocity0[d];
            if(const auto& wave=model_.cosine) {
                // 公共格面始终由全域下标计算，避免通过两侧格心加减半个网格产生不同交点。
                const auto ijk=index(c);
                Vec low,high;
                for(int d=0;d<3;++d) {
                    low[d]=grid_.origin[d]+(ijk[d]-.5)*h_;
                    high[d]=grid_.origin[d]+(ijk[d]+.5)*h_;
                }
                if(const auto& z=wave->zModulation)
                    old_[c]=Math::Geometry::cosineProductFraction(low,high,wave->meanY,wave->amplitude,
                        wave->wavelength,wave->originX,z->wavelength,z->originZ);
                else old_[c]=Math::Geometry::cosineUpperFraction(low[0],high[0],low[1],high[1],
                        wave->meanY,wave->amplitude,wave->wavelength,wave->originX);
                valid=valid && old_[c]>=0. && old_[c]<=1.;
                continue;
            }
            const Vec x=centre(c);
            double volume=0.;
            for(const auto& sphere:model_.spheres) {
                Vec dx;
                for(int d=0;d<3;++d)dx[d]=(sphere.centre[d]-x[d])/h_;
                const double part=Math::Geometry::sphereCellFraction(dx,sphere.radius/h_);
                valid=valid && (volume==0. || part==0.);
                volume+=part;
            }
            old_[c]=model_.alpha0==0.?volume:1.-volume;
            valid=valid && old_[c]>=0. && old_[c]<=1.;
        }
    } catch(const std::exception& e) {valid=false;message+=". ";message+=e.what();}
    require(valid,message.c_str());
    if(volume_) {
        for(int c:grid_.owned)valid=valid && (volume_->old[c]==0. || old_[c]==0.);
        require(valid,"3D displacement requires pure liquid on every initial particle support cell");
    }
    copy({{"space.alpha0",old_}},3);
    copy({{"space.U0",velocity_,3}},convectionDepth());
    if(!contacts_.empty())updateWetting(&old_,old_);
    reconstruct(old_,nullptr);
    // 单位区间的压力冲量只把初始面速投到无散空间。它不会提前施加重力、张力或给定压力。
    formPrediction(old_,velocity_,1.,true);
    if(currentFeedback_ && !feedCoupling_)prepareElectrode(true);
    if(storedFeed_ || (currentFeedback_ && !feedCoupling_))installInletSpeeds();
    projectSpeed();
    if(feedCoupling_) {
        solveCurrent(true);
        if(feedCoupling_->totalField())current_->completeMagnetic(*magnetic_);
        closeElectrode(true);
    }
    for(int c:grid_.local)pressure_[c]=model_.pressure0;
    if(!backflow_.empty()) {
        classifyBackflow();
        copy({{"space.backflow",backflow_}},1);
    }
    if(model_.openingSampleInterval)publishOpenings(true);
    if(shearRate_)prepareRheology(old_,velocity_);
    if(current_ && !feedCoupling_)solveCurrent(true);
    if(magnetic_ && !(feedCoupling_ && feedCoupling_->totalField()))current_->completeMagnetic(*magnetic_);
    if(storedFeed_)checkSurfaceCurrent(current_->faceCurrent());
    publish(old_,velocity_);
    if(particles_)particles_->report(state_.step,state_.time,velocity_,old_,phi_,normal_,intercept_);
    if(current_)current_->publish(state_);
    if(magnetic_)magnetic_->publish(state_,current_->faceCurrent(),state_.step,state_.time);
}

void SpatialVolume::publishOpenings(bool initial) const {
    const auto& velocity=initial?velocity_:candidate_;
    std::vector<std::int64_t> keys;
    Array values;
    for(const auto& m:openings_) {
        const auto& face=m.face;
        const int c=face.interior(),d=face.axis,s=face.exterior;
        const auto loc=index(c);
        const auto id=loc[0]+std::int64_t(grid_.size[0])*(loc[1]+std::int64_t(grid_.size[1])*loc[2]);
        const double normal=s*speed_[face.slot];
        keys.push_back(6*id+2*d+(s>0));
        values.insert(values.end(),{normal,s*velocity[d*n_+c],velocity[((d+1)%3)*n_+c],
            velocity[((d+2)%3)*n_+c],double(wall(face).fixesTangent(normal))});
        if(!initial)values.insert(values.end(),{m.outward,m.rho,m.traceRho,m.pressure,m.base,
            m.predictor[0],m.predictor[1],m.predictor[2],m.gas*grid_.volume,m.liquid*grid_.volume,m.mass*grid_.volume});
    }
    const int columns=initial?5:16;
    const auto order=sampleOrder(runtime_,keys,values,columns);
    for(auto i:order) {
        const auto* p=values.data()+i*columns;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<(initial?state_.step:state_.step+1)
            <<" time="<<(initial?state_.time:state_.time+state_.dt)<<" cell="<<keys[i]/6
            <<" axis="<<keys[i]/2%3<<" side="<<((keys[i]%2)?1:-1)
            <<" area="<<grid_.area[keys[i]/2%3]<<" faceOut="<<p[0]<<" cellOut="<<p[1]
            <<" cellTangent1="<<p[2]<<" cellTangent2="<<p[3]<<" fixesTangent="<<p[4];
        if(!initial)line<<" dt="<<state_.dt<<" oldOut="<<p[5]<<" rho="<<p[6]<<" traceRho="<<p[7]
            <<" boundaryP="<<p[8]<<" baseOut="<<p[9]<<" predictorX="<<p[10]<<" predictorY="<<p[11]
            <<" predictorZ="<<p[12]<<" gasOut="<<p[13]<<" liquidOut="<<p[14]<<" massOut="<<p[15];
        SF::broadcast("OpeningFlux3D ",line.str());
    }
}

double SpatialVolume::stepSize() {
    requireAccepted();
    double dt=surfaceStepLimit();
    if(model_.sigma>0.) {
        const double wave=std::sqrt((model_.liquid.rho+model_.gas.rho)*h_*h_*h_/(4.*3.14159265358979323846*model_.sigma));
        // 每对坐标的回路增益 ≤8/81，每面属于两对。格内份额权至多放大该增量 12 倍。
        const double share=model_.capillaryBalance==Model::CapillaryBalance::SubcellCirculation?9./std::sqrt(273.):
                           model_.capillaryBalance==Model::CapillaryBalance::Circulation?9./std::sqrt(97.):1.;
        // 两倍回路、单位法向叉乘、面平均及不超过 1/4 的双相权的冻结速度增量范数 ≤4/√27。
        // 配对时两个方向各至多半权，分别计入输运和力的冻结增益。
        const double exchange=model_.pairedExchange()?1./(1.+2./std::sqrt(27.)):
                              model_.tangentialExchange()?1./std::sqrt(1.+4./std::sqrt(27.)):1.;
        // 十三柱增益 1+(f-1/2)² λ−λu λv/(4λ)，在两个横向波数上至多为 5/2。
        const double bend=model_.heightBend==Model::HeightBend::WaveCorrected?1./std::sqrt(2.5):1.;
        dt=std::min(dt,.5*wave*share*exchange*bend);
    }
    // 内面按三份、外面半格按六份黏度估计。若方程使用输运后的相分数，
    // 步长提议时只知道步首冻结的相黏度，每个内面须包住两端各自的液、气值。
    const bool linear=model_.normalViscosity==Model::NormalViscosity::Linear ||
                      model_.interiorShear==Model::InteriorShear::Linear;
    const double available=volume_?particles_->capacity():1.;
    const double light=std::min(model_.liquid.rho*available,model_.gas.rho);
    const double jump=std::abs(model_.liquid.rho-model_.gas.rho);
    if(current_)dt=current_->stepLimit(limit_.cfl,dt,light);
    if(thermal_)dt=thermal_->stepLimit(old_,speed_,dt);
    if(volume_)dt=particles_->stepLimit(limit_.cfl,dt,old_,velocity_);
    if(volume_ && advectsDistance_) {
        // 点通量和开度即将由位移覆盖。此处从同一已接受端点恢复，保留到距离和历史预测读完。
        // 若电荷已用成对面速，电流求解留下的同代内面及共享面均已就绪。
        if(!faceForce_)recoverIntrinsic(volume_->old,true);
        for(int c:grid_.owned)dt=Math::upwindStep<3>([&](int d,int s) {
            return s*intrinsic_[slot(c,d,s)]/h_;
        },limit_.cfl,dt);
    }
    // 步首迹先冻结，等压缩和曲率消费新迹后，应力仍读取同一份旧系数。
    if(!model_.transportedViscosity() && !prepareWallViscosity(old_))dt=0.;
    const double swept=volume_?particles_->sweepSpeed():0.;
    if(model_.tangentialExchange()) {
        // 步首面速度始终保留。工作副本可按低端格补齐回路所需的斜角。
        base_=speed_;
        prepareCirculation();
    }
    for(int c:grid_.owned) {
        double in=0.,out=0.,local=0.;
        double diffusion=0.;
        const auto properties=phaseViscosity(c);
        const double maximum=std::max(properties.liquid,properties.gas);
        const double mu=properties.mixture(old_[c]);
        for(int d=0;d<3;++d) {
            local+=std::abs(velocity_[d*n_+c]);
            for(int s:{-1,1}) {
                const double v=s*speed_[slot(c,d,s)];
                if(v>0.)out+=v;
                else in-=v;
                const int t=c+s*grid_.stride[d];
                if(model_.transportedViscosity()) {
                    if(grid_.active[t]) {
                        const auto v=phaseViscosity(t);
                        diffusion+=3.*std::max({maximum,v.liquid,v.gas});
                    } else diffusion+=6.*maximum;
                } else if(!grid_.active[t]) {
                    const bool wet=!wallViscosity_.empty() && wall(c,d,s).kind==Kind::NoSlip;
                    const double boundary=wet?wallViscosity_[contactIndex_[c]][2*d+(s>0)]:mu;
                    diffusion+=6.*std::max(mu,boundary);
                } else {
                    const double adjacent=phaseViscosity(t).mixture(old_[t]);
                    const double face=linear?.5*(mu+adjacent):2.*mu*adjacent/(mu+adjacent);
                    diffusion+=3.*face;
                }
            }
        }
        diffusion*=tangentScale_;
        double rate=std::max(in,out);
        if(model_.tangentialExchange()) {
            // 子段内法向和相份额可变。上界只使用冻结的速度环量，任一面至多交换 1/4 倍的切向速度差。
            for(int d=0;d<3;++d) {
                const int u=(d+1)%3,v=(d+2)%3;
                const auto bound=[&](int i){return std::hypot(response_[u*n_+i],response_[v*n_+i]);};
                for(int s:{-1,1}) {
                    const int t=c+s*grid_.stride[d];
                    if(grid_.active[t])rate+=.125*(bound(c)+bound(t));
                }
            }
        }
        const double budget=std::max((rate+swept)/available,local);
        if(budget>0.)dt=std::min(dt,std::min(limit_.cfl,.5)*h_/budget);
        // 混合格不允许有点扫量。纯液格除总流外，还须包住点排液引起的质量变化率。
        const double oldMass=density(old_[c],c,0);
        const double phase=Math::phaseSpeedBound(rate,in,out,model_.counterflow(),model_.compression);
        const double loss=volume_?.45*h_*(jump*phase+model_.liquid.rho*swept):.45*h_*jump*phase;
        if(!(diffusion>0. && std::isfinite(diffusion)))dt=0.;
        else dt=std::min(dt,std::max(.45*light*h_*h_/diffusion,
                                     .45*oldMass*h_*h_/(diffusion+loss)));
    }
    if(particles_ && !volume_)dt=particles_->stepLimit(limit_.cfl,dt,old_,velocity_);
    dt=runtime_.globalMinimum(dt);
    if(!(dt>0. && std::isfinite(dt)))throw std::runtime_error("3D CFL, diffusion and capillary limits must give a positive finite step");
    return particles_ && particles_->limitsByContact()?particles_->contactLimit(dt):dt;
}

void SpatialVolume::recoverIntrinsic(const Array& beta,bool publishFaces) {
    intrinsic_.resize(3*n_);
    bool valid=true;
    for(const auto& face:projection_.faces()) {
        const int f=face.slot;
        intrinsic_[f]=face.exterior?speed_[f]:
            (speed_[f]-volume_->rate[f])/volume_->opening(beta,f,face.lower,face.upper);
        valid=valid && std::isfinite(intrinsic_[f]);
    }
    require(valid,"3D distance advection, face history and electric velocity need finite intrinsic carrier speeds");
    if(publishFaces)copyFaces({{"space.intrinsic",intrinsic_,3}});
}

void SpatialVolume::installInletSpeeds() {
    // 先消费步首迹，再按同一组端点值覆盖预测、基值和应力用的迹。压力不改变指定法速。
    const auto apply=[&](const FeedFace& face) {
        electrodeSpeed_[face.axis*n_+face.cell]=predicted_[face.slot]=base_[face.slot]=face.next;
    };
    for(const auto& item:storedFaces_)apply(item.face);
    if(!feedCoupling_)for(const auto& face:feedFaces_)apply(face);
    if(iteration_?iteration_->changes.empty():!feedCoupling_)
        copy({{"space.electrodeSpeed",electrodeSpeed_,3}},2);
}

void SpatialVolume::prepareElectrode(bool initial) {
    const auto* beta=volume_?(initial?&volume_->old:&volume_->next):nullptr;
    const auto& flux=current_->projectInlet(initial?old_:alpha_,beta,target_);
    bool valid=true;
    for(auto& face:feedFaces_)
        face.next=mappedSpeed(face.axis,face.exterior,flux[face.slot],valid);
    require(valid,"3D faradaicInlet solved current needs cathodic J.n >= 0 or anodic J.n <= 0 on every feed face and a representable gas velocity");
}

void SpatialVolume::closeElectrode(bool initial) {
    double first=0.;
    for(int count=1;!electrodeConverged(current_->faceCurrent(),speed_,base_,initial,count,first);++count) {
        for(const auto& face:feedFaces_)predicted_[face.slot]=base_[face.slot]=face.next;
        // 气量、占位、温度和动量预测均冻结。重解压力后才用当前本征速度重投电流。
        projectSpeed();
        if(!initial)recoverProjection(ProjectionUse::Electrode);
        solveCurrent(initial);
        if(feedCoupling_->totalField())current_->completeMagnetic(*magnetic_);
    }
    for(const auto& face:feedFaces_)electrodeSpeed_[face.axis*n_+face.cell]=speed_[face.slot];
    copy({{"space.electrodeSpeed",electrodeSpeed_,3}},2);
    if(!initial) {
        bookProjection();
        if(iteration_)recordCorrection(false);
    }
}

void SpatialVolume::projectSpeed() {
    copyFaces({{"space.predicted",predicted_,3},{"space.response",response_,3,State::ExchangeKind::CanonicalFaceCoefficient},
               {"space.base",base_,3}});
    divergence_=projection_.solve(predicted_,response_,pressure_,speed_)/h_;
}

void SpatialVolume::solveCurrent(bool initial) {
    const auto* beta=volume_?(initial?&volume_->old:&volume_->next):nullptr;
    if(beta && faceForce_)recoverIntrinsic(*beta,true);
    current_->solve(initial?old_:alpha_,initial?velocity_:candidate_,beta && faceForce_?intrinsic_:speed_,
                    initial?state_.step:state_.step+1,initial?state_.time:state_.time+state_.dt,fixedNormal_,beta);
}

void SpatialVolume::snapshot() {
    VolumeInterval::snapshot();
    // 相量、切面及步骤提议的环量均为步首版本。尚无速度候选，原槽可存放旧的界面积分矩。
    if(model_.endpointIntegral())integrateVelocity(true);
    // 位移刷新端点 j 和开度前还原载流体分量。若电动势已使用同代面速度，直接复用。
    if(volume_ && !faceForce_ && !advectsDistance_ && model_.facePredictor!=Model::FacePredictor::Interpolated)
        recoverIntrinsic(volume_->old,false);
    if(particles_ && particles_->balance())particles_->snapshot(state_.dt,velocity_);
}

void SpatialVolume::publish(const Array& a,const Array& u) {
    for(int c:grid_.local) {
        const int sub=version_==Version::Accepted?0:model_.sweepSubcycles;
        const double rho=density(a[c],c,sub);
        if(occupancy_)occupancy_->write(c,0,volume_->occupancy(c,sub,model_.sweepSubcycles));
        if(conversion_)conversion_->write(c,0,particles_->exchange()->gas[c]);
        a_.write(c,0,a[c]);
        p_.write(c,0,pressure_[c]);
        rho_.write(c,0,rho);
        if(shearRate_)shearRate_->write(c,0,rate_[c]);
        mu_.write(c,0,phaseViscosity(c).mixture(a[c]));
        distance_.write(c,0,phi_[c]);
        curvature_.write(c,0,kappa_[c]);
        cutArea_.write(c,0,area_[c]);
        if(thermal_)temperature_->write(c,0,thermal_->temperature(c));
        if(heightWeight_)heightWeight_->write(c,0,height_[c]);
        for(int d=0;d<3;++d) {
            u_.write(c,d,u[d*n_+c]);
            rhoU_.write(c,d,rho*u[d*n_+c]);
            cutNormal_->write(c,d,normal_[d*n_+c]);
        }
    }
    for(View* f:{&a_,&p_,&rho_,&u_,occupancy_,conversion_,shearRate_,&mu_,&rhoU_,&distance_,&curvature_,cutNormal_,&cutArea_,heightWeight_,temperature_})
        if(f)state_.distributed.markModified(f->name,f->blockId);
    rememberAccepted();
}

void SpatialVolume::report() const {
    // 收支先在规范格/外面上逐项计算。各项方向相同，流出为正，体力为作用在流体上的冲量。
    enum {Gas,Liquid,Mass,OldMass,OldGas,Area,Mixed,Energy,GasOut,LiquidOut,MassOut,
          MassL1,GasL1,AllL1,OldP,P=OldP+3,Advection=P+3,Continuity=Advection+3,Viscous=Continuity+3,
          Gravity=Viscous+3,Surface=Gravity+3,Pressure=Surface+3,Lorentz=Pressure+3,Count=Lorentz+3};
    enum {Heat=Count,HeatChange,AdvOut,DiffOut,Joule,HeatL1,HeatCount};
    Array sum(thermal_?int(HeatCount):int(Count));
    const double vol=grid_.volume;
    const int rheologyOffset=thermal_?10:8;
    Array extremes(rheologyOffset+(shearRate_?4:0),-std::numeric_limits<double>::infinity());
    const auto* event=conversion_?particles_->exchange():nullptr;
    double initialVolume=0.,nextVolume=0.,peak=0.,change=0.;
    for(int c:grid_.owned) {
        const double a=alpha_[c],rho=density(a,c,model_.sweepSubcycles),start=density(old_[c],c,0);
        const double b=volume_?volume_->next[c]:0.;
        if(volume_) {
            initialVolume+=vol*volume_->old[c];
            nextVolume+=vol*b;
            peak=std::max(peak,b);
            if(event)change+=vol*event->gas[c];
        }
        sum[OldGas]+=vol*old_[c];
        sum[Gas]+=vol*a;
        sum[Liquid]+=vol*(1.-a-b);
        sum[OldMass]+=vol*start;
        sum[Mass]+=vol*rho;
        sum[Area]+=area_[c];
        if(mixed(a))++sum[Mixed];
        double u2=0.;
        for(int d=0;d<3;++d) {
            const int j=d*n_+c;
            sum[OldP+d]+=vol*start*velocity_[j];
            sum[P+d]+=vol*rho*candidate_[j];
            u2+=candidate_[j]*candidate_[j];
        }
        sum[Energy]+=.5*vol*rho*u2;
        const double sample[]={-a,a,-rho,rho,-pressure_[c],pressure_[c],std::sqrt(u2),std::abs(kappa_[c])};
        for(int j=0;j<8;++j)extremes[j]=std::max(extremes[j],sample[j]);
        if(thermal_) {
            extremes[8]=std::max(extremes[8],-thermal_->temperature(c));
            extremes[9]=std::max(extremes[9],thermal_->temperature(c));
        }
        if(shearRate_) {
            const double mu=phaseViscosity(c).mixture(a);
            const double bounds[]={-rate_[c],rate_[c],-mu,mu};
            for(int j=0;j<4;++j)extremes[rheologyOffset+j]=std::max(extremes[rheologyOffset+j],bounds[j]);
        }
    }
    sum[GasOut]=vol*ledger_.gasOut;
    sum[LiquidOut]=vol*ledger_.liquidOut;
    sum[MassOut]=vol*ledger_.massOut;
    sum[MassL1]=vol*ledger_.massL1;
    sum[GasL1]=vol*ledger_.gasL1;
    sum[AllL1]=vol*ledger_.volumeL1;
    for(int d=0;d<3;++d) {
        sum[Advection+d]=vol*ledger_.advOut[d];
        sum[Continuity+d]=vol*ledger_.continuity[d];
        sum[Viscous+d]=vol*ledger_.viscous[d];
        sum[Gravity+d]=vol*ledger_.gravity[d];
        sum[Surface+d]=vol*ledger_.surface[d];
        sum[Pressure+d]=vol*ledger_.pressure[d];
        sum[Lorentz+d]=vol*ledger_.lorentz[d];
    }
    if(thermal_) {
        const auto& q=thermal_->balance();
        sum[Heat]=q.energy;
        sum[HeatChange]=q.change;
        sum[AdvOut]=q.advectionOut;
        sum[DiffOut]=q.conductionOut;
        sum[Joule]=q.jouleInput;
        sum[HeatL1]=q.defectL1;
    }
    const bool paired=model_.opposing();
    const auto* drag=particles_?particles_->balance():nullptr;
    const auto row=sum.size();
    if(drag) {
        for(const auto* values:{&drag->reaction,&drag->pointDrag,&drag->body,&drag->change,&drag->fluidMoment,&drag->pointMoment})
            sum.insert(sum.end(),values->begin(),values->end());
        sum.insert(sum.end(),{drag->fluidWork,drag->pointWork,drag->dissipation});
    }
    const auto pointOffset=sum.size();
    if(volume_) {
        sum.insert(sum.end(),{initialVolume,nextVolume,vol*ledger_.displacementL1,vol*ledger_.sweepL1});
        for(double impulse:ledger_.buoyancy)sum.push_back(vol*impulse);
        extremes.push_back(peak);
    }
    const auto exchangeOffset=sum.size();
    if(event) {
        sum.insert(sum.end(),{change,vol*event->gasL1,vol*event->momentumL1,vol*event->kinetic,vol*event->pointKinetic});
        for(double impulse:event->momentum)sum.push_back(vol*impulse);
    }
    auto feed=sum.size();
    for(std::size_t i=0;i<model_.boundary.size();++i)
        if(model_.boundary[i].faradaic)appendFeedBudget(sum,i,vol*ledger_.inletGas[i]);
    const auto tangential=sum.size();
    if(model_.tangentialExchange())sum.insert(sum.end(),{vol*ledger_.tangentialDemand,vol*ledger_.tangentialL1,
                                                         vol*ledger_.opposedL1,ledger_.limitedPairs});
    const auto discrete=sum.size();
    if(model_.netBudget())sum.insert(sum.end(),{ledger_.discreteRows,ledger_.discretePaid,ledger_.discreteEmpty});
    const auto patchOffset=sum.size(),patchMin=extremes.size();
    if(model_.normalizedPatch()) {
        sum.insert(sum.end(),{double(gapCuts_),double(partialCuts_)});
        extremes.push_back(-minPatchMeasure_);
    }
    const auto changeBegin=sum.size();
    if(iteration_) {
        sum.insert(sum.end(),iteration_->changes.begin(),iteration_->changes.end());
        sum.insert(sum.end(),iteration_->residuals.begin(),iteration_->residuals.end());
    }
    const auto sectionBegin=appendSections(sum,vol,volume_?&volume_->sweep:nullptr);
    if(paired)sum.push_back(opposingCuts_);
    runtime_.globalSum(sum);
    runtime_.globalMaximum(extremes);
    for(double x:sum)if(!std::isfinite(x))throw std::runtime_error("Non-finite 3D volume or impulse balance");
    for(double x:extremes)if(!std::isfinite(x))throw std::runtime_error("Non-finite 3D volume field extremum");
    if(!SF::logFromThisProcess())return;
    const double transferred=event?sum[exchangeOffset]:0.;
    std::ostringstream s;
    s<<std::setprecision(17)<<"step="<<state_.step+1<<" time="<<state_.time+state_.dt
     <<" dt="<<state_.dt<<" cells="<<grid_.count<<" h="<<h_
     <<" gas="<<sum[Gas]<<" liquid="<<sum[Liquid]<<" mass="<<sum[Mass]<<" area="<<sum[Area]
     <<" mixed="<<sum[Mixed]<<" kinetic="<<sum[Energy]
     <<" gasOut="<<sum[GasOut]<<" liquidOut="<<sum[LiquidOut]<<" massOut="<<sum[MassOut]
     <<" gasError="<<sum[Gas]-sum[OldGas]+sum[GasOut]-transferred
     <<" massError="<<sum[Mass]-sum[OldMass]+sum[MassOut]-model_.gas.rho*transferred
     <<" gasL1="<<sum[GasL1]<<" massL1="<<sum[MassL1]<<" volumeL1="<<sum[AllL1]
     <<" minAlpha="<<-extremes[0]<<" maxAlpha="<<extremes[1]
     <<" minRho="<<-extremes[2]<<" maxRho="<<extremes[3]
     <<" minP="<<-extremes[4]<<" maxP="<<extremes[5]<<" maxU="<<extremes[6]<<" maxKappa="<<extremes[7];
    for(std::size_t i=0;i<model_.boundary.size();++i)
        if(model_.boundary[i].faradaic)
            writeFaradaicBalance(s,i,model_.boundary[i].variableFeed()?
                                  ledger_.spentCurrent[i]:current_->terminalCurrent(i),sum,feed);
    if(model_.tangentialExchange())
        s<<" tangentialDemand="<<sum[tangential]<<" tangentialL1="<<sum[tangential+1]
         <<" opposedL1="<<sum[tangential+2]<<" limitedPairs="<<sum[tangential+3];
    if(model_.netBudget())
        s<<" discreteRows="<<sum[discrete]<<" discretePaid="<<sum[discrete+1]<<" discreteEmpty="<<sum[discrete+2];
    if(model_.capillaryBalance==Model::CapillaryBalance::ClosedSupport && model_.sigma>0.)
        s<<" closedGroups="<<ledger_.closedGroups<<" boundaryGroups="<<ledger_.boundaryGroups
         <<" closedFaces="<<ledger_.closedFaces<<" singleGroups="<<ledger_.singleGroups<<" lineGroups="<<ledger_.lineGroups
         <<" closedForce0="<<ledger_.closedForce0<<" closedForce1="<<ledger_.closedForce1
         <<" closedTorque0="<<ledger_.closedTorque0<<" closedTorque1="<<ledger_.closedTorque1
         <<" jumpCorrectionMax="<<ledger_.jumpCorrectionMax;
    if(paired)s<<" opposingCuts="<<sum.back();
    if(model_.normalizedPatch()) {
        s<<" emptyHeights="<<sum[patchOffset]<<" partialHeights="<<sum[patchOffset+1];
        if(sum[patchOffset]+sum[patchOffset+1]>0.)s<<" minPatchMeasure="<<-extremes[patchMin];
    }
    if(volume_)s<<" particleVolume="<<sum[pointOffset+1]<<" particleVolumeChange="<<sum[pointOffset+1]-sum[pointOffset]
                <<" particleDefectL1="<<sum[pointOffset+2]<<" particleSweepL1="<<sum[pointOffset+3]
                <<" maxParticleFraction="<<extremes[rheologyOffset+(shearRate_?4:0)];
    if(event)s<<" gasTransfer="<<transferred<<" totalGas="<<sum[Gas]+sum[pointOffset+1]
              <<" pointDefect="<<sum[pointOffset+1]-sum[pointOffset]+transferred
              <<" transferGasL1="<<sum[exchangeOffset+1]<<" transferMomentumL1="<<sum[exchangeOffset+2]
              <<" transferKinetic="<<sum[exchangeOffset+3]<<" transferPointKinetic="<<sum[exchangeOffset+4]
              <<" mixingLoss="<<-sum[exchangeOffset+3]-sum[exchangeOffset+4]
              <<" previousParticles="<<event->before<<" captured="<<event->captured<<" released="<<event->released
              <<" captureGroups="<<event->captureGroups<<" releaseGroups="<<event->releaseGroups<<" gapRounds="<<event->gapRounds;
    if(event && event->apertureGroups)
        s<<" apertureGroups="<<event->apertureGroups<<" jointRejected="<<event->jointRejected;
    for(int d=0;d<3;++d) {
        const char axis="XYZ"[d];
        const double defect=sum[P+d]-sum[OldP+d]+sum[Advection+d]-sum[Continuity+d]-sum[Viscous+d]-
                            sum[Gravity+d]-sum[Surface+d]-sum[Pressure+d]-sum[Lorentz+d]-(drag?sum[row+d]:0.)-
                            (volume_?sum[pointOffset+4+d]:0.)-(event?sum[exchangeOffset+5+d]:0.);
        s<<" momentum"<<axis<<"="<<sum[P+d]<<" advOut"<<axis<<"="<<sum[Advection+d]
         <<" continuity"<<axis<<"="<<sum[Continuity+d]<<" viscous"<<axis<<"="<<sum[Viscous+d]<<" gravity"<<axis<<"="<<sum[Gravity+d]
         <<" surface"<<axis<<"="<<sum[Surface+d]<<" pressure"<<axis<<"="<<sum[Pressure+d]
         <<" impulseError"<<axis<<"="<<defect;
        if(event)s<<" transferM"<<axis<<"="<<sum[exchangeOffset+5+d];
        if(volume_)s<<" returnBuoyancy"<<axis<<"="<<sum[pointOffset+4+d];
        if(current_)s<<" lorentz"<<axis<<"="<<sum[Lorentz+d];
        if(drag)s<<" reaction"<<axis<<"="<<sum[row+d]<<" particleDrag"<<axis<<"="<<sum[row+3+d]
                 <<" particleWeight"<<axis<<"="<<sum[row+6+d]<<" particleDm"<<axis<<"="<<sum[row+9+d]
                 <<" carrierDragMoment"<<axis<<"="<<sum[row+12+d]<<" particleDragMoment"<<axis<<"="<<sum[row+15+d];
    }
    if(drag)s<<" carrierDragWork="<<sum[row+18]<<" particleDragWork="<<sum[row+19]
             <<" dragLoss="<<sum[row+20]<<" dragIterations="<<drag->iterations<<" dragResidual="<<drag->residual;
    if(thermal_)
        s<<" minT="<<-extremes[8]<<" maxT="<<extremes[9]<<" heat="<<sum[Heat]
         <<" heatChange="<<sum[HeatChange]<<" heatAdvOut="<<sum[AdvOut]<<" heatDiffOut="<<sum[DiffOut]
         <<" heatJoule="<<sum[Joule]<<" heatL1="<<sum[HeatL1]
         <<" heatError="<<sum[HeatChange]+sum[AdvOut]+sum[DiffOut]-sum[Joule];
    if(shearRate_)
        s<<" minShearRate="<<-extremes[rheologyOffset]<<" maxShearRate="<<extremes[rheologyOffset+1]
         <<" minMu="<<-extremes[rheologyOffset+2]<<" maxMu="<<extremes[rheologyOffset+3];
    if(iteration_) {
        s<<" pressureCorrectors="<<iteration_->changes.size();
        for(std::size_t k=0;k<iteration_->changes.size();++k)
            s<<" correctionRms"<<k+1<<'='<<std::sqrt(sum[changeBegin+k]/grid_.count);
        for(std::size_t k=0;k<iteration_->residuals.size();++k)
            s<<" momentumResidualRms"<<k+1<<'='<<std::sqrt(sum[changeBegin+iteration_->changes.size()+k]/grid_.count);
    }
    s<<" maxDiv="<<divergence_<<" pressureIterations="<<projection_.iterations()<<" solverResidual="<<projection_.solverResidual();
    if(const auto rounded=projection_.roundedResidual())s<<" roundedResidual="<<*rounded;
    projection_.writeEquationTransfers(s);
    SF::broadcast("Volume3D ",s.str());
    writeSections(sum,sectionBegin,volume_!=nullptr);
}

void SpatialVolume::trace() {
    check(Version::Projected,"3D particle.trace");
    particles_->trace(state_.dt);
    version_=Version::Routed;
}

void SpatialVolume::drift() {
    check(volume_?Version::Old:Version::Projected,"3D particle.drift");
    particles_->drift(state_.dt);
    version_=Version::Drifted;
}

void SpatialVolume::accelerate() {
    check(Version::Drifted,"3D particle.accelerate");
    particles_->accelerate();
    version_=volume_?Version::Accelerated:Version::Routed;
}

void SpatialVolume::accelerateInLiquid() {
    check(Version::Drifted,"3D particle.accelerate with liquid inertia");
    particles_->accelerateInLiquid(state_.dt,alpha_,candidate_);
    version_=Version::Routed;
}

void SpatialVolume::coalesce() {
    check(Version::Accelerated,"3D particle.coalesce");
    particles_->coalesce(state_.dt);
    version_=Version::Collided;
}

void SpatialVolume::displace() {
    check(particles_->hasCoalescence()?Version::Collided:Version::Accelerated,"3D particle.displace");
    particles_->displace(int(state_.step%3));
    version_=Version::Routed;
}

void SpatialVolume::transferGas() {
    check(transferPredictor_?Version::Inertial:Version::Projected,"3D particle.transfer");
    auto& carrier=transferPredictor_?inertial_:candidate_;
    auto* viscous=transferPredictor_ && model_.velocityTransfer!=model_.stressTransfer?&stressDelta_:nullptr;
    const bool capture=particles_->releaseGas(alpha_,carrier,normal_,intercept_,
        thermal_?&thermal_->temperatures():nullptr,viscous,state_.time,state_.time+state_.dt,state_.step+1);
    const auto& t=*particles_->exchange();
    Array spheres;
    if(t.spherical) {
        // 仅本次重建可用。三层内每个混合格保存同一球的精确位置，跨区也能直接求距离。
        spheres.resize(std::size_t(4)*n_);
        for(const auto& site:t.cells)if(mixed(alpha_[site.cell])) {
            for(int d=0;d<3;++d)spheres[d*n_+site.cell]=site.radial[d];
            spheres[std::size_t(3)*n_+site.cell]=site.radius;
        }
        copy({{"space.releasedSphere",spheres,4}},3);
        if(thermal_)thermal_->counterflow(t.cells,alpha_);
    }
    if(t.released) {
        copy({{"space.releasedGas",alpha_}},3);
        copy({{"space.releasedVelocity",carrier,3}},transferPredictor_?1:convectionDepth());
        // 同一端点的定期筛选必须看到刚交回的障碍。交回格本轮不允许再捕获。
        if(capture)fitPlanes(alpha_,nullptr,t.spherical?&spheres:nullptr);
    }
    if(capture)particles_->captureGas(alpha_,carrier,normal_,intercept_);
    if(t.changed()) {
        if(t.captured)copy({{"space.capturedGas",alpha_}},3);
        particles_->publishExchange();
        if(!transferPredictor_)checkPointFlux(alpha_);
        // 前置交接由随后的面装配核对新点通量。两种顺序都须按新气量重建，不能复用交接前的距离预测。
        if(!contacts_.empty())updateWetting(nullptr,alpha_);
        reconstruct(alpha_,nullptr,t.spherical?&spheres:nullptr);
    }
    version_=Version::Exchanged;
}

void SpatialVolume::charge() {
    if(feedCoupling_) {
        check(Version::ElectrodeTrial,"3D electric.charge after trial pressure");
        solveCurrent(false);
        if(!feedCoupling_->totalField())closeElectrode(false);
        version_=magnetic_?Version::Charged:Version::Projected;
        return;
    }
    if(currentFeedback_) {
        check(transferPredictor_?Version::Exchanged:Version::Geometry,"3D electric.charge before electrode projection");
        prepareElectrode(false);
        version_=Version::FaceCurrent;
        return;
    }
    check(conversion_ && !transferPredictor_?Version::Exchanged:particles_ && !volume_?Version::Routed:Version::Projected,"3D electric.charge");
    solveCurrent(false);
    version_=Version::Charged;
}

void SpatialVolume::magnetize() {
    check(!currentFeedback_ || feedCoupling_?Version::Charged:particles_ && !volume_?Version::Routed:Version::Projected,
          "3D magnetic.selfField");
    current_->completeMagnetic(*magnetic_);
    if(feedCoupling_ && feedCoupling_->totalField())closeElectrode(false);
    version_=feedCoupling_?Version::Projected:Version::Magnetized;
}

void SpatialVolume::accept() {
    check(magnetic_ && !feedCoupling_?Version::Magnetized:current_ && !currentFeedback_?Version::Charged:
          conversion_ && !transferPredictor_?Version::Exchanged:particles_ && !volume_?Version::Routed:Version::Projected,"3D volume.accept");
    if(storedFeed_)checkSurfaceCurrent(current_->faceCurrent());
    if(shearRate_)prepareRheology(alpha_,candidate_);
    report();
    if(sampleOpening())publishOpenings(false);
    if(!phaseRows_.empty())publishPhaseRows();
    publish(alpha_,candidate_);
    if(particles_) {
        particles_->accept();
        particles_->report(state_.step+1,state_.time+state_.dt,candidate_,alpha_,phi_,normal_,intercept_);
    }
    if(current_)current_->publish(state_);
    if(magnetic_)magnetic_->publish(state_,current_->faceCurrent(),state_.step+1,state_.time+state_.dt);
    if(storedFeed_)commitSurface();
    old_.swap(alpha_);
    velocity_.swap(candidate_);
    version_=Version::Accepted;
}

} // namespace SF::SolverAlgorithm
