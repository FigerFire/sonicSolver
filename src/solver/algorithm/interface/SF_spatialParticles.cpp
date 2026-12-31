/// @file SF_spatialParticles.cpp
/// @brief 在唯一旧宿主计算示踪位置和小球松弛响应，整条记录迁移，接受后在新宿主查询界面。
#include "SF_spatialParticles.h"
#include "core/field/SF_field.h"
#include "core/interfaces/SF_executionRuntime.h"
#include "core/interfaces/SF_log.h"
#include "methods/math/discrete/SF_linearRelaxation.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>

namespace SF::SolverAlgorithm {

SpatialParticles::SpatialParticles(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const CartesianBox& grid,
                                   const SpatialInlets& inlets,const Model& carrier,const Input& input,
                                   const std::vector<Pressure::FaceProjection::Face>& faces)
    :mesh_(mesh),block_(block),n_(mesh.TotalSize()),runtime_(runtime),grid_(grid),carrier_(carrier),input_(input),
     sampling_(mesh,block,runtime,grid,inlets,input.interpolation) {
    if(input.addedMassCoefficient)liquid_.emplace(input,carrier.liquid,grid.width[0]);
    if(input.representativeCount) {
        if(!input.sphere)throw std::invalid_argument("3D drag reaction requires an inertial sphere");
        auto& work=drag_.emplace();
        const double d=input.sphere->diameter;
        work.mass=*input.representativeCount*input.sphere->density*(3.14159265358979323846/6.)*d*d*d;
        if(!(work.mass>0. && std::isfinite(work.mass)))
            throw std::invalid_argument("3D particle mass must be finite and positive");
        if(input.response==Input::Response::CoupledImplicit)work.increment.resize(3*n_);
    }
    if(input.binarySticking) {
        if(!input.maximumFraction || input.endDrift() ||
           (input.gasTransfer && (input.gasTransfer->captureCells || input.gasTransfer->byCapture)))
            throw std::invalid_argument("3D binarySticking needs displacedVolume, equal counts, separate old hosts and no implicitEnd drift");
        merges_.emplace();
    }
    if(input.maximumFraction) {
        if(!drag_ || input.sphere->diameter>grid.width[0])
            throw std::invalid_argument("3D displacement requires supported spheres with diameter <= h");
        volume_=std::make_unique<SpatialDisplacement>(mesh,block,runtime,grid,sampling_,faces,
                                                       input.quadratic(),input.faceOccupancy,*input.maximumFraction,carrier.thermal.has_value());
    }
    // 对同一份初值只需一次按记录计数的 SUM。位于棱角交点的半开宿主也必须恰有一个持有者。
    population_=std::int64_t(input.initial.size());
    if(input.gasTransfer) {
        const auto& policy=*input.gasTransfer;
        for(auto gap:{policy.captureGapCells,policy.releaseGapCells})
            if(gap && !(*gap+.5*(merges_?1.:input.sphere->diameter/grid.width[0])<3.))
                throw std::invalid_argument("3D gasTransfer needs gap plus particle radius strictly within the 3h PLIC search");
        auto& t=transfer_.emplace();
        t.gas.resize(n_);
        for(const auto& seed:input.initial)lastAssigned_=std::max(lastAssigned_,seed.id);
    }
    Array count(input.initial.size());
    for(std::size_t k=0;k<count.size();++k) {
        const auto& seed=input.initial[k];
        const auto at=sampling_.locate(seed.position);
        if(at && at->owner==block_) {
            current_.push_back({seed.id,seed.position,seed.velocity,*at,
                                volume_?drag_->mass/(input.sphere->density*grid.volume):0.});
            count[k]=1.;
        }
    }
    if(!count.empty())runtime_.globalSum(count);
    for(std::size_t k=0;k<count.size();++k)if(count[k]!=1.)
        throw std::invalid_argument("3D particle "+std::to_string(input.initial[k].id)+
                                   " requires one owner and complete active interpolation support");
    std::sort(current_.begin(),current_.end(),[](const Record& a,const Record& b){return a.id<b.id;});
    if(volume_)volume_->initialize(current_);
}

void SpatialParticles::require(bool valid,const char* why) const {
    if(runtime_.globalMinimum(valid?1.:0.)<.5)throw std::runtime_error(why);
}

SpatialParticles::Vec SpatialParticles::velocity(const Record& p,const Array& u) const {
    return {p.at.sample(u),p.at.sample(u,n_),p.at.sample(u,2*n_)};
}

double SpatialParticles::stepLimit(double cfl,double maximum,const Array& alpha,const Array& u) {
    motion_.resize(current_.size());
    double upper=0.;
    const bool frozen=input_.response==Input::Response::FrozenExponential;
    const auto speed=[](const Vec& v){return std::abs(v[0])+std::abs(v[1])+std::abs(v[2]);};
    bool valid=true;
    try {
        for(std::size_t k=0;k<current_.size();++k) {
            const auto& p=current_[k];
            auto& m=motion_[k];
            m.u=velocity(p,u);
            double bound=speed(m.u);
            if(input_.sphere) {
                const auto& sphere=*input_.sphere;
                const double a=p.at.sampleFraction(alpha);
                if(volume_ && a!=0.) {valid=false;break;}
                if(liquid_ && !p.at.pureLiquid(alpha)) {valid=false;break;}
                const double mu=carrier_.referenceViscosity().mixture(a);
                const double rho=carrier_.density(a);
                const double d=diameter(p.units);
                m.tau=liquid_?liquid_->tau:sphere.density*d*d/(18.*mu);
                if(input_.finiteRe()) {
                    const double slip=std::hypot(m.u[0]-p.v[0],m.u[1]-p.v[1],m.u[2]-p.v[2]);
                    m.tau/=sphere.resistance(slip*d*rho/mu);
                }
                if(!(m.tau>0. && std::isfinite(m.tau) && rho>0. && std::isfinite(rho))) {valid=false;break;}
                Vec terminal;
                for(int d=0;d<3;++d) {
                    m.drag[d]=(m.u[d]-p.v[d])/m.tau;
                    m.body[d]=(liquid_?liquid_->reduced:1.-rho/sphere.density)*carrier_.gravity[d];
                    terminal[d]=m.u[d]+m.tau*m.body[d];
                    valid=valid && std::isfinite(m.drag[d]) && std::isfinite(m.body[d]) &&
                          (!frozen || std::isfinite(terminal[d]));
                }
                // 在冻结问题中，平均速度在初速与终端速度之间。两端 1 范数的最大值也限制跨角位移。
                // 两条特征线都限制在旧宿主的一层邻格内，故其端点插值只需要两层副本。
                bound=liquid_?std::max(bound,speed(p.v)):speed(p.v);
                if(frozen)bound=std::max(bound,speed(terminal));
                else if(input_.response==Input::Response::OldSample)maximum=std::min(maximum,m.tau);
            }
            valid=valid && std::isfinite(bound);
            upper=std::max(upper,bound);
            if(bound>0. && !input_.endDrift()) {
                const double step=(merges_?std::min(cfl,.25):liquid_?std::min(cfl,.5):cfl)*grid_.width[0]/bound;
                maximum=std::min(maximum,volume_?std::nextafter(step,0.):step);
            }
        }
    } catch(const std::invalid_argument&) {valid=false;}
    require(valid,liquid_?"3D fluidInertia needs a complete pure-liquid old stencil and finite velocity and response time":
        "3D step limit requires finite old carrier samples, drift speeds and positive finite sphere response times");
    if(!drag_)return maximum;
    drag_->distance=cfl*grid_.width[0];
    const auto& sphere=*input_.sphere;
    double minimumTime=sphere.density*sphere.diameter*sphere.diameter/(18.*std::max(carrier_.gas.mu,carrier_.liquid.mu));
    if(input_.finiteRe() && population_ && (input_.response!=Input::Response::CoupledImplicit ||
            input_.projectionBound==Input::ProjectionBound::Longitudinal)) {
        // 最大载荷行和最短响应时间未必在同一区。点已在旧宿主核验，空区不设局部上限。
        minimumTime=std::numeric_limits<double>::infinity();
        for(const auto& m:motion_)minimumTime=std::min(minimumTime,m.tau);
        minimumTime=runtime_.globalMinimum(minimumTime);
        if(!std::isfinite(minimumTime))throw std::runtime_error("Missing 3D sphere response times for nonempty cloud");
    }
    maximum=prepareRows(maximum,alpha,minimumTime);
    if(input_.endDrift())maximum=endLimit(maximum,alpha,upper);
    if(volume_) {
        // 单轴累计权重对位置的导数绝对值不超过一。把每条记录的最大贡献相加，
        // 得到任一格六面点扫量的流入或流出上界，无需在选步前试算终态轨迹。
        // 黏结会减少记录数，仍用所有初级球的总量限制自由漂移。
        // 到共同质心的有限重排另按实际分向占位、扫量和给体余量检查。
        double total=double(merges_?input_.initial.size():std::size_t(population_))*drag_->mass/(input_.sphere->density*grid_.volume);
        if(transfer_ && !merges_) {
            double peak=0.;
            for(const auto& p:current_)peak=std::max(peak,p.fraction);
            total=double(population_)*runtime_.globalMaximum(peak);
        }
        sweepSpeed_=runtime_.globalMaximum(upper)*total;
        if(!std::isfinite(sweepSpeed_))throw std::runtime_error("3D displacement needs a finite swept-volume rate bound");
        // 纵向模态只作用于步首已有的点。空块仍须服从全域点群的限制，端点捕获从下步才参与响应。
        if(population_ && input_.projectionBound==Input::ProjectionBound::Longitudinal) {
            const double b=*input_.maximumFraction,d=input_.sphere->diameter;
            const double tau=input_.finiteRe()?minimumTime:sphere.density*d*d/(18.*carrier_.liquid.mu);
            maximum=std::min(maximum,tau*(frozen?-std::log(b):(1.-b)/b));
        }
    }
    return maximum;
}

void SpatialParticles::trace(double dt) {
    pending_=current_;
    for(std::size_t k=0;k<pending_.size();++k)for(int d=0;d<3;++d)
        pending_[k].x[d]+=dt*motion_[k].u[d];
    migrate();
}

void SpatialParticles::drift(double dt) {
    const bool frozen=input_.response==Input::Response::FrozenExponential;
    pending_=current_;
    bool valid=true;
    try {
        for(std::size_t k=0;k<pending_.size();++k) {
            auto& p=pending_[k];
            auto& m=motion_[k];
            const auto q=frozen?Math::linearRelaxation(dt/m.tau):Math::LinearRelaxation{};
            double speed=0.;
            for(int d=0;d<3;++d) {
                const double a=m.drag[d]+m.body[d];
                const double mean=frozen?p.v[d]+q.complement*(m.tau*a):
                    input_.endDrift()?p.v[d]+m.increment[d]:p.v[d];
                speed+=std::abs(mean);
                p.x[d]+=dt*mean;
                if(!drag_ && !liquid_)m.increment[d]=frozen?q.decayLoss*(m.tau*a):dt*a;
            }
            valid=valid && (!volume_ || dt*speed<=drag_->distance);
        }
    } catch(const std::exception&) {valid=false;}
    if(frozen || volume_)require(valid,"3D drift needs representable relaxation moments and displacement within the drift budget");
}

void SpatialParticles::accelerate() {
    for(std::size_t k=0;k<pending_.size();++k)for(int d=0;d<3;++d)
        pending_[k].v[d]+=motion_[k].increment[d];
    if(!volume_)migrate();
}

void SpatialParticles::accelerateInLiquid(double dt,const Array& transported,const Array& projected) {
    std::int64_t status=1;
    for(std::size_t k=0;k<current_.size();++k) {
        const auto& p=current_[k];
        const auto& m=motion_[k];
        Vec x=p.x;
        for(int d=0;d<3;++d)x[d]+=dt*m.u[d];
        const auto fluid=sampling_.locate(x);
        const auto particle=sampling_.locate(pending_[k].x);
        if(!fluid || !particle || !fluid->pureLiquid(transported) || !particle->pureLiquid(transported)) {
            status=-1-p.id;
            break;
        }
        try {
            const double relax=1.-dt/m.tau;
            for(int d=0;d<3;++d) {
                const double next=fluid->sample(projected,d*n_);
                pending_[k].v[d]=liquid_->advance(p.v[d],m.u[d],next,relax,dt,carrier_.gravity[d]);
            }
        } catch(const std::invalid_argument&) {
            status=-1-p.id;
            break;
        }
    }
    if(runtime_.distributed())status=runtime_.globalMinimum(status);
    if(status<0)throw std::runtime_error("3D fluidInertia particle "+std::to_string(-1-status)+
        " requires pure-liquid stencils at both advected endpoints and finite projected liquid samples");
    migrate();
}

void SpatialParticles::displace(int first) {
    const bool merged=merges_ && merges_->count;
    if(merged) {
        const double unit=drag_->mass/(input_.sphere->density*grid_.volume);
        for(auto& p:pending_)p.fraction=unit*p.units;
    }
    volume_->move(current_,pending_,first,merged);
    if(merged)pending_.erase(std::remove_if(pending_.begin(),pending_.end(),
        [](const Record& p){return p.units==0;}),pending_.end());
    migrate();
}

void SpatialParticles::migrate() {
    std::vector<int> destinations;
    std::vector<std::int64_t> ids;
    Array payload;
    const bool lineage=input_.gasTransfer && input_.gasTransfer->byCapture;
    std::size_t retained=0;
    std::int64_t status=1;
    for(const auto& p:pending_) {
        const auto at=sampling_.locate(p.x);
        if(!at || !std::isfinite(p.v[0]) || !std::isfinite(p.v[1]) || !std::isfinite(p.v[2])) {
            status=-1-p.id;
            break;
        }
        if(at->owner==block_) {
            pending_[retained]={p.id,p.x,p.v,*at,p.fraction,p.groupOffset,p.units};
            ++retained;
        } else {
            status=0;
            destinations.push_back(at->owner);
            ids.push_back(p.id);
            payload.insert(payload.end(),p.x.begin(),p.x.end());
            if(input_.sphere)payload.insert(payload.end(),p.v.begin(),p.v.end());
            if(volume_)payload.push_back(p.fraction);
            if(lineage)payload.push_back(double(p.groupOffset));
            if(merges_)payload.push_back(double(p.units));
        }
    }
    // ID 单独传输。正数全局不移动，零表示有跨区，负数保留失败 ID（含 INT64_MAX）。
    if(runtime_.distributed())status=runtime_.globalMinimum(status);
    if(status<0)throw std::runtime_error("3D particle "+std::to_string(-1-status)+
        " has nonfinite motion or leaves its full interpolation stencil. No exit or wall law is active");
    if(status>0)return;
    pending_.resize(retained);
    const int size=volume_?7+int(lineage)+int(bool(merges_)):input_.sphere?6:3;
    runtime_.routeEntities(destinations,size,ids,payload);
    bool valid=true;
    for(std::size_t k=0;k<ids.size();++k) {
        const double* r=payload.data()+size*k;
        const Vec x{r[0],r[1],r[2]};
        const auto at=sampling_.locate(x);
        if(!at || at->owner!=block_) {valid=false;break;}
        if(volume_ && !(r[6]>0. && std::isfinite(r[6]))) {valid=false;break;}
        // 只把同一批内的 int 序差放进数值列。记录 ID 与捕获组 ID 从不经 double 转换。
        if(lineage && !(r[7]>=0. && r[7]<=std::numeric_limits<int>::max() && r[7]==std::floor(r[7]) &&
                        std::int64_t(r[7])<=ids[k])) {valid=false;break;}
        if(merges_ && !(r[7]>=1. && r[7]<=double(input_.initial.size()) && r[7]==std::floor(r[7]) &&
                       r[6]==(drag_->mass/(input_.sphere->density*grid_.volume))*r[7])) {valid=false;break;}
        pending_.push_back({ids[k],x,input_.sphere?Vec{r[3],r[4],r[5]}:Vec{},*at,
                            volume_?r[6]:0.,lineage?int(r[7]):0,merges_?int(r[7]):1});
    }
    std::sort(pending_.begin(),pending_.end(),[](const Record& a,const Record& b){return a.id<b.id;});
    for(std::size_t i=1;i<pending_.size();++i)valid=valid && pending_[i-1].id!=pending_[i].id;
    require(valid,"3D migration needs a unique received particle on its new host");
}

void SpatialParticles::accept() {
    if(transfer_) {
        population_=transfer_->before+transfer_->captured-transfer_->released;
        lastAssigned_=transfer_->last;
    } else if(merges_)population_-=std::int64_t(merges_->count);
    if(volume_)volume_->old.swap(volume_->next);
    current_.swap(pending_);
    pending_.clear();
}

void SpatialParticles::report(std::int64_t step,double time,const Array& u,const Array& alpha,const Array& phi,
                              const Array& normal,const Array& intercept) const {
    if(merges_ && merges_->count)publishMerges(step,time);
    if(step%input_.intervalSteps)return;
    std::vector<std::int64_t> ids;
    Array values;
    enum {Owner,I,J,K,X,Y,Z,Vx,Vy,Vz,Ux,Uy,Uz,Gas,Phase,Band,Phi,GradientValid,Gx,Gy,Gz,CutValid,Cut,Columns};
    const bool lineage=input_.gasTransfer && input_.gasTransfer->byCapture;
    const int size=(input_.plicBoundary?int(Columns):int(CutValid))+(input_.proximityNormal?4:0)+int(bool(volume_))+int(lineage)+int(bool(merges_));
    bool valid=true;
    try {
        for(const auto& p:current_) {
            const auto v=velocity(p,u);
            const auto& w=input_.sphere?p.v:v;
            std::optional<Math::Geometry::PathDirection<3>> paths;
            if(input_.proximityNormal)paths.emplace(*input_.proximityNormal);
            const auto q=sampling_.probe(p.at,alpha,phi,normal,intercept,input_.plicBoundary,paths?&*paths:nullptr);
            const auto& c=p.at.index;
            ids.push_back(p.id);
            values.insert(values.end(),{double(block_),double(c[0]),double(c[1]),double(c[2]),
                p.x[0],p.x[1],p.x[2],w[0],w[1],w[2],v[0],v[1],v[2],p.at.sampleFraction(alpha),double(q.phase),
                double(q.inBand),q.distance,double(q.normalValid),q.gradient[0],q.gradient[1],q.gradient[2]});
            if(input_.plicBoundary)values.insert(values.end(),{double(q.boundaryValid),q.boundary});
            if(paths) {
                const auto n=paths->finish(q.boundary/grid_.width[0],3.);
                values.insert(values.end(),{double(n.status),n.unit[0],n.unit[1],n.unit[2]});
            }
            if(volume_)values.push_back(p.fraction*grid_.volume);
            if(lineage)values.push_back(double(p.groupOffset));
            if(merges_)values.push_back(double(p.units));
        }
    } catch(const std::exception&) {valid=false;}
    require(valid,"3D accepted particle samples require complete finite velocity, distance and requested PLIC data");
    runtime_.routeEntities(std::vector<int>(ids.size(),-1),size,ids,values);
    std::vector<std::size_t> order(ids.size());
    std::iota(order.begin(),order.end(),std::size_t(0));
    std::sort(order.begin(),order.end(),[&](auto a,auto b){return ids[a]<ids[b];});
    if(SF::logFromThisProcess()) {
        valid=ids.size()==std::size_t(population_);
        for(std::size_t k=1;k<order.size();++k)valid=valid && ids[order[k-1]]!=ids[order[k]];
    }
    require(valid,"Missing or repeated particle ID at 3D publication");
    if(!SF::logFromThisProcess())return;
    for(auto k:order) {
        const double* r=values.data()+k*size;
        std::ostringstream s;
        s<<std::setprecision(std::numeric_limits<double>::max_digits10)
         <<"step="<<step<<" time="<<time<<" id="<<ids[k]<<" ownerBlock="<<int(r[Owner])
         <<" cellX="<<int(r[I])<<" cellY="<<int(r[J])<<" cellZ="<<int(r[K])
         <<" x="<<r[X]<<" y="<<r[Y]<<" z="<<r[Z]<<" vx="<<r[Vx]<<" vy="<<r[Vy]<<" vz="<<r[Vz]
         <<" ux="<<r[Ux]<<" uy="<<r[Uy]<<" uz="<<r[Uz]<<" alpha="<<r[Gas]
         <<" side="<<(r[Phase]==1.?"liquid":r[Phase]==-1.?"gas":r[Phase]==0.?"interface":"unresolved")
         <<" inBand="<<int(r[Band])<<" distance="<<r[Phi]<<" normalValid="<<int(r[GradientValid])
         <<" gradX="<<r[Gx]<<" gradY="<<r[Gy]<<" gradZ="<<r[Gz];
        if(input_.plicBoundary)
            s<<" boundaryValid="<<int(r[CutValid])<<" plicDistance="<<r[Cut];
        if(input_.proximityNormal) {
            const auto status=static_cast<Math::Geometry::DirectionStatus>(int(r[Columns]));
            const bool unique=status==Math::Geometry::DirectionStatus::Unique;
            s<<" plicNormalValid="<<int(unique)<<" plicNormalStatus="<<Math::Geometry::directionName(status);
            if(unique)s<<" plicNx="<<r[Columns+1]<<" plicNy="<<r[Columns+2]<<" plicNz="<<r[Columns+3];
        }
        if(volume_)s<<" representedVolume="<<r[size-1-int(lineage)-int(bool(merges_))];
        if(merges_)s<<" units="<<int(r[size-1])<<" diameter="<<diameter(int(r[size-1]));
        if(input_.finiteRe() || liquid_) {
            const double d=diameter(merges_?int(r[size-1]):1);
            const double slip=std::hypot(r[Ux]-r[Vx],r[Uy]-r[Vy],r[Uz]-r[Vz]);
            const double mu=carrier_.referenceViscosity().mixture(r[Gas]);
            const double re=slip*d*carrier_.density(r[Gas])/mu;
            const double factor=input_.sphere->resistance(re);
            s<<" tau="<<(liquid_?liquid_->tau:input_.sphere->density*d*d/(18.*mu))/factor<<" Re="<<re<<" dragFactor="<<factor;
        }
        if(lineage)s<<" captureRoot="<<ids[k]-std::int64_t(r[size-1]);
        SF::broadcast("Particle3D ",s.str());
    }
}

} // namespace SF::SolverAlgorithm
