/// @file SF_planarParticles.cpp
/// @brief 用已同步的步首单流体场推进拉格朗日点，按全局网格坐标确定唯一新宿主。
#include "SF_planarParticles.h"
#include "SF_geometricTransport.h"
#include "core/interfaces/SF_log.h"
#include "methods/math/discrete/SF_knotGradient.h"
#include "methods/math/discrete/SF_fractionAverage.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>
#include <sstream>

namespace SF::SolverAlgorithm {

std::array<double,4> PlanarParticles::Stencil::corners(const Array& field,int offset) const {
    return {field[offset+cells[0]],field[offset+cells[1]],field[offset+cells[2]],field[offset+cells[3]]};
}
double PlanarParticles::Stencil::sample(const Array& field,bool spline,int offset) const {
    if(!spline)return interpolation.value(corners(field,offset));
    double value=0.;
    eachWeight(true,[&](int cell,std::int64_t,std::int64_t,double w){value+=w*field[cell+offset];});
    return value;
}

double PlanarParticles::Stencil::sampleFraction(const Array& alpha,bool spline) const {
    Math::FractionAverage a;
    eachWeight(spline,[&](int c,std::int64_t,std::int64_t,double w){a.add(w,alpha[c]);});
    return a.value();
}

std::optional<PlanarParticles::Stencil> PlanarParticles::locate(const Pair& x) const {
    // 宿主由物理面划分，插值矩形由格心划分。先在全域面表上决定二者，跨分区重算时不减本块浮点原点。
    struct Axis {
        std::int64_t lower; ///< 插值区间较小格心的全局下标
        int side; ///< 宿主相对 lower 的整数偏移
        double weight,offset; ///< 较大格心的线性权重与宿主内的归一位置
        bool knot=false; ///< 只有精确位于格心且选择流体侧闭区间时，才可在两侧取迹。
    };
    const auto axis=[&](int d)->std::optional<Axis> {
        const double value=x[d];
        if(!std::isfinite(value))return {};
        if(grid_.rectilinear()) {
            const auto& f=(*grid_.model.planarFaces)[d];
            const auto right=std::upper_bound(f.begin(),f.end(),value);
            if(right==f.begin() || right==f.end())return {};
            const std::int64_t host=right-f.begin()-1;
            const auto centre=[&](std::int64_t k) {return f[k]+.5*(f[k+1]-f[k]);};
            if(input_.fluidKnots() && value==centre(host))return Axis{host,0,0.,0.,true};
            const int side=value<centre(host);
            const auto lower=host-side;
            if(lower<0 || lower+2>=std::int64_t(f.size()))return {};
            const double a=centre(lower),b=centre(lower+1);
            const double w=(value-a)/(b-a);
            if(!(value>=a && value<b && w>=0. && w<1.) || (w==0. && value!=a))return {};
            // 点在宿主的局部坐标与格心之间的插值坐标分开。PLIC 和交接以同一宿主为准。
            const double width=f[host+1]-f[host];
            const double offset=value==centre(host)?0.:side?(value-f[host])/width-.5:.5-(f[host+1]-value)/width;
            if((input_.plicBoundary || (transfer_ && input_.gasTransfer->releaseGapCells)) &&
               !(offset>=-.5 && offset<.5))return {};
            return Axis{lower,side,w,offset};
        }
        const double base=d?grid_.bottom:grid_.left;
        double u=(value-base)/grid_.h;
        if(!(u>=0. && u<0x1p53))return {};
        // 格心求积点按同一个全局公式生成。只识别逐位相同的格心，近邻小位移不得吸附。
        if(transfer_ || input_.fluidKnots()) {
            const double k=std::round(u);
            if(value==std::fma(k,grid_.h,base))
                return Axis{std::int64_t(k),0,0.,0.,input_.fluidKnots()};
        }
        const double l=std::floor(u),w=u-l;
        return Axis{std::int64_t(l),int(w>=.5),w,w-int(w>=.5)};
    };
    const auto a=axis(0),b=axis(1);
    if(!a || !b)return {};
    const auto& mesh=grid_.mesh;
    const int g=mesh.NG();
    const auto i=a->lower-grid_.offsetX+g,j=b->lower-grid_.offsetY+g;
    if(i<int(a->knot) || j<int(b->knot) || i>=mesh.MX()-1 || j>=mesh.MY()-1)return {};
    const int host=grid_.cell(int(i)+a->side,int(j)+b->side);
    if(owner_[host]<=0.)return {};
    if(input_.quadratic()) {
        if(i+a->side<1 || i+a->side>=mesh.MX()-1 || j+b->side<1 || j+b->side>=mesh.MY()-1)return {};
        for(int y=-1;y<=1;++y)for(int x=-1;x<=1;++x)
            if(!grid_.active(host+x+y*mesh.MX()))return {};
    }
    // 点值与转置只用一份闭矩形。折点轴留给距离探针，以便在当前距离带上对相邻梯度取迹。
    for(int y=0;y<=int(b->knot);++y)for(int x=0;x<=int(a->knot);++x) {
        const int c=grid_.cell(int(i)-x,int(j)-y);
        const std::array<int,4> cells{c,c+1,c+mesh.MX(),c+mesh.MX()+1};
        if(!std::all_of(cells.begin(),cells.end(),[&](int t){return grid_.active(t);}))continue;
        const Math::Bilinear weights{x?1.:a->weight,y?1.:b->weight};
        return Stencil{a->side+x+2*(b->side+y),int(owner_[host]-1.),a->lower+a->side,b->lower+b->side,
                       cells,weights,{a->offset,b->offset},unsigned(a->knot)+2u*unsigned(b->knot)};
    }
    return {};
}

PlanarParticles::PlanarParticles(const PlanarGrid& grid,const Input& input)
    :grid_(grid),input_(input),owner_(grid.total) {
    if(input.endDrift() && (input.response!=Input::Response::CoupledImplicit || input.binarySticking))
        throw std::invalid_argument("implicitEnd requires coupledImplicit and has no bound for binary sticking centroid relocation");
    for(int c:grid.owned)owner_[c]=1.+double(grid.block);
    // 排液的候选和跨块样条阻力行都可触及第二层，包括对角分区。
    const bool wideDrag=input.response==Input::Response::CoupledImplicit && input.quadratic();
    grid.copy("particle.hostBlock",owner_,1,(input.maximumFraction || wideDrag)?2:1);
    // 配置在所有分区可读。一次向量归约同时判定无宿主和重复持有，不为每颗粒子发起一轮通信。
    if(input.gasTransfer)transfer_.emplace();
    if(input.binarySticking)merges_.emplace();
    population_=input.initial.size();
    Array count(input.initial.size());
    for(std::size_t k=0;k<input.initial.size();++k) {
        const auto& point=input.initial[k];
        lastAssigned_=std::max(lastAssigned_,point.id);
        const Pair xy{point.position[0],point.position[1]};
        const auto at=locate(xy);
        if(at && at->owner==grid.block) {
            current_.push_back({point.id,xy,{point.velocity[0],point.velocity[1]},*at});
            count[k]=1.;
        }
    }
    if(!count.empty())grid.runtime.globalSum(count);
    for(std::size_t k=0;k<count.size();++k)if(count[k]!=1.)
        throw std::runtime_error("Particle "+std::to_string(input.initial[k].id)+
            " needs one active host and all declared interpolation centres at initialization");
    if(input.representativeCount) {
        if(!input.sphere)throw std::invalid_argument("A particle reaction requires an inertial sphere");
        const auto& sphere=*input.sphere;
        const double d=sphere.diameter;
        const double mass=*input.representativeCount*sphere.density*(3.14159265358979323846/6.)*d*d*d;
        if(!(mass>0. && std::isfinite(mass)))
            throw std::invalid_argument("Non-finite or non-positive particle mass per span");
        reaction_.emplace();
        reaction_->lineMass=mass;
        if(transfer_ && !merges_)for(auto& p:current_)p.fraction=(mass/sphere.density)/(grid.h*grid.h);
    }
    if(input.response==Input::Response::CoupledImplicit) {
        if(!reaction_ || input.addedMassCoefficient || !(input.dragTolerance>0. && input.dragTolerance<1.) ||
           input.dragIterations<1 || (input.projectionBound==Input::ProjectionBound::Longitudinal && !input.maximumFraction))
            throw std::invalid_argument("coupledImplicit requires two-way sphere drag, valid CG controls and occupancy for a projection bound");
        implicit_.emplace().increment.resize(2*grid.total);
    }
    if(input.maximumFraction) {
        if(!reaction_ || !(*input.maximumFraction>0. && *input.maximumFraction<1.) || input.sphere->diameter>grid.h)
            throw std::invalid_argument("Displaced volume needs a two-way sphere of diameter <= h and maximumFraction in (0,1)");
        if(transfer_ && input.gasTransfer->releaseGapCells) {
            const double reach=*input.gasTransfer->releaseGapCells*grid.h+.5*input.sphere->diameter;
            if(!(reach<GeometricTransport::pointBand*grid.h))
                throw std::invalid_argument("releaseGapCells*h + particle radius must be strictly inside the 3h distance band");
        }
        if(transfer_ && input.gasTransfer->captureGapCells) {
            const double reach=*input.gasTransfer->captureGapCells*grid.h+.5*input.sphere->diameter;
            if(!(reach<GeometricTransport::pointBand*grid.h))
                throw std::invalid_argument("captureGapCells*h + particle radius must be strictly inside the 3h distance band");
        }
        auto& volume=volume_.emplace();
        volume.maximum=*input.maximumFraction;
        if(input.localDisplacementBound)volume.support.resize(grid.total);
        volume.faceSampleInterval=input.faceSampleInterval;
        for(auto* field:{&volume.old,&volume.middle,&volume.next})field->resize(grid.total);
        for(auto* field:{&volume.sweep,&volume.rate})field->resize(3*grid.total);
        if(input.derivativeOpening())volume.faceFraction.resize(3*grid.total);
        if(input.cellMoments())volume.cellRate.resize(2*grid.total);
        deposit(0,DepositStage::Initial);
    }
    if(input.addedMassCoefficient) {
        liquid_.emplace(input,grid.model.liquid,grid.h);
    } else if(input.sphere) {
        for(double f:{0.,1.}) {
            const double tau=responseTime(f);
            if(!(tau>0. && std::isfinite(tau)))
                throw std::runtime_error("Non-finite or non-positive Stokes response time in a pure carrier phase");
        }
    }
}

PlanarParticles::Pair PlanarParticles::fluid(const Stencil& at,const Array& velocity) const {
    return {at.sample(velocity,input_.quadratic()),at.sample(velocity,input_.quadratic(),grid_.total)};
}

double PlanarParticles::lineMass(const Record& p) const {
    if(merges_)return reaction_->lineMass*p.units;
    return transfer_?representedFraction(p)*(grid_.h*grid_.h)*input_.sphere->density:reaction_->lineMass;
}

double PlanarParticles::representedFraction(const Record& p) const {
    if(transfer_ && !merges_)return p.fraction*p.referenceArea;
    return ((reaction_->lineMass/input_.sphere->density)/(grid_.h*grid_.h))*p.units;
}

double PlanarParticles::diameter(int units) const {
    return aggregateDiameter(input_.sphere->diameter,units);
}

double PlanarParticles::responseTime(double a,int units) const {
    const double d=diameter(units);
    return input_.sphere->density*d*d/(18.*grid_.model.referenceViscosity().mixture(a));
}

PlanarParticles::Rate PlanarParticles::rate(const Record& p,const Array& alpha,const Array& velocity) const {
    const auto u=fluid(p.at,velocity);
    const double a=liquid_?0.:p.at.sampleFraction(alpha,input_.quadratic());
    const double rho=grid_.model.density(a);
    const double reduced=liquid_?liquid_->reduced:1.-rho/input_.sphere->density;
    double tau=liquid_?liquid_->tau:responseTime(a,p.units);
    if(input_.finiteRe()) {
        const double slip=std::hypot(u[0]-p.v[0],u[1]-p.v[1]);
        const double re=slip*diameter(p.units)*rho/grid_.model.referenceViscosity().mixture(a);
        tau/=input_.sphere->resistance(re);
    }
    Rate r;
    r.tau=tau;
    r.reduced=reduced;
    for(int d=0;d<2;++d)r.drag[d]=(u[d]-p.v[d])/tau;
    return r;
}

double PlanarParticles::stepLimit(double cfl,double maximum,const Array& alpha,const Array& velocity) {
    // 等距格上示踪速度的凸组合继承格心 CFL。变宽格的速率界已除以各自格宽，
    // 对示踪位移和液体特征线另用 h_min，使新宿主至多跨过一层分区标签。
    if(grid_.rectilinear() && (!input_.sphere || liquid_))for(const auto& p:current_) {
        const auto u=fluid(p.at,velocity);
        const double speed=std::abs(u[0])+std::abs(u[1]);
        if(speed>0.)maximum=std::min(maximum,cfl*grid_.h/speed);
    }
    if(!input_.sphere)return maximum;
    // 旧值显式响应约束 dt/tau；冻结响应改用平均位移与两向载荷界。
    const bool mean=input_.response==Input::Response::FrozenExponential;
    // 隐式反力必须等实际区间就绪后再求。先使上一步的力和收支失效，保留这次提议的位移界至终检。
    if(implicit_) {
        reaction_->forces.clear();
        balance_={};
    }
    const bool corrected=input_.finiteRe();
    if(corrected || mean || (reaction_ && !implicit_)) {
        rates_.clear();
        for(const auto& p:current_)rates_.push_back(rate(p,alpha,velocity));
    }
    double minimumTime=liquid_?liquid_->tau:std::min(responseTime(0.),responseTime(1.));
    if(corrected && population_) {
        // 滑差与球径在步首才已知。最短松弛时间和最重受力行可能分处两区。
        // 仅需一个全局 MIN。无纵向约束的隐式解在消元时检查各点系数，无须额外集合通信。
        double local=std::numeric_limits<double>::infinity();
        for(const auto& r:rates_) {
            if(!(r.tau>0. && std::isfinite(r.tau))) {local=0.;break;}
            local=std::min(local,r.tau);
        }
        if(reaction_ && (!implicit_ || input_.projectionBound==Input::ProjectionBound::Longitudinal)) {
            minimumTime=grid_.runtime.globalMinimum(local);
            if(!(minimumTime>0. && std::isfinite(minimumTime)))
                throw std::runtime_error("Schiller-Naumann requires finite slip and a positive representable step-start response time");
        } else if(!reaction_) {
            grid_.require(local>0.,"One-way Schiller-Naumann requires positive finite response times");
            minimumTime=local;
        }
    }
    const double relax=(mean || reaction_)?maximum:minimumTime;
    double dt=std::min(maximum,relax);
    double maxSpeed=0.;
    bool valid=true;
    if(input_.endDrift()) {
        auto& estimate=balance_.endDrift.emplace();
        estimate.distance=cfl*grid_.h;
        estimate.bound=maxSpeed=implicitDriftBound(estimate.distance,maximum,alpha,velocity);
        if(maxSpeed>0.)dt=std::min(dt,estimate.distance/maxSpeed);
    } else for(std::size_t k=0;k<current_.size();++k) {
        const auto& p=current_[k];
        double speed=std::abs(p.v[0])+std::abs(p.v[1]);
        if(mean) {
            // 冻结速度沿初速与终端速度间的直线演化。两端的 1 范数最大值也约束区间平均位移。
            const auto& r=rates_[k];
            double terminal=0.;
            for(int d=0;d<2;++d)
                terminal+=std::abs(p.v[d]+r.tau*(r.drag[d]+r.reduced*grid_.model.gravity[d]));
            valid=valid && std::isfinite(terminal);
            speed=std::max(speed,terminal);
        }
        if(volume_)maxSpeed=std::max(maxSpeed,speed);
        if(speed>0.) {
            dt=std::min(dt,cfl*grid_.h/speed);
            // 每个试算端点至多走 h/4。D<=h 时两粒可能接触的旧宿主每方向相差不超过两格。
            if(merges_)dt=std::min(dt,.25*grid_.h/speed);
        }
    }
    // 空集合由上一次物理提交在全域发布。当前块没有点并不意味着收不到邻块贡献。
    if(!population_)grid_.require(current_.empty(),"Accepted zero global particle count with a local record");
    else if(mean)grid_.require(valid,"Non-finite terminal velocity in the frozen drag interval bound");
    double horizon=maximum;
    if(volume_) {
        // 每个方向上单球可带过任一格边的面积至多为 B |V_d| dt/h。无需假定端点间权重不变。
        const double occupied=reaction_->lineMass/input_.sphere->density;
        // 转换生成的每条记录至多对应一格允许的最大占位。记录数与最快速度不依赖归并括号。
        double maxArea=transfer_ && !merges_?std::max(occupied,volume_->maximum*grid_.h*grid_.h):occupied;
        if(transfer_ && !merges_ && grid_.rectilinear() && population_) {
            double largest=0.;
            for(const auto& p:current_)largest=std::max(largest,representedFraction(p));
            maxArea=grid_.runtime.globalMaximum(largest)*(grid_.h*grid_.h);
        }
        // 黏结只减少记录数。仍用初级球总体积上界限速，重定位引起的额外扫掠按实际分向通量检查。
        const auto records=merges_?input_.initial.size():population_;
        const double peak=input_.endDrift()?maxSpeed:population_?grid_.runtime.globalMaximum(maxSpeed):0.;
        volume_->speedBound=peak*double(records)*maxArea/(grid_.h*grid_.h);
        if(!std::isfinite(volume_->speedBound))throw std::runtime_error("Non-finite particle volume speed bound");
        if(!volume_->support.empty()) {
            // 点移动不超过 cfl 格。任何穿过本格面的形函数导数均受步首三格权重和 / retained 控制。
            // 横向权重和任一候选格心权重直接受三格和控制。张量积后只需现有一层含角点副本。
            // 受力格与最快点可能不归同一区。估计载荷行的可达质量必须用共同试算时长，
            // 不能先对本地 dt 作非线性质量估计，再指望全域最小值消除分区差别。
            if((input_.dragBound==Input::DragBound::EnergyStable ||
                input_.projectionBound==Input::ProjectionBound::Longitudinal) && peak>0.)
                horizon=std::min(maximum,cfl*grid_.h/peak);
            const double retained=input_.quadratic()?1.-.5*cfl*cfl:1.-cfl;
            volume_->supportSpeed=peak/retained;
            if(!(cfl>0. && cfl<=.5 && std::isfinite(volume_->supportSpeed)))
                throw std::runtime_error("localSupport needs CFL in (0,0.5] and a finite drift speed bound");
            if(!population_)std::fill(volume_->support.begin(),volume_->support.end(),0.);
            else for(int c:grid_.owned) {
                double sum=0.;
                for(int j=-1;j<=1;++j)for(int i=-1;i<=1;++i) {
                    const int t=c+i+j*grid_.stride[1];
                    if(grid_.active(t))sum+=volume_->old[t]*(grid_.weight(t)/grid_.weight(c));
                }
                volume_->support[c]=sum;
            }
        }
    }
    if(reaction_)dt=std::min(dt,implicit_?implicitStepBound(horizon,minimumTime):prepareReaction(velocity,horizon,minimumTime));
    return dt;
}

void PlanarParticles::trace(const Array& velocity,double dt) {
    pending_=current_;
    for(auto& p:pending_) {
        const auto u=fluid(p.at,velocity);
        for(int d=0;d<2;++d)p.x[d]+=dt*u[d];
    }
    migrate();
}

void PlanarParticles::drift(double dt) {
    pending_=current_;
    const bool interval=input_.response==Input::Response::FrozenExponential || input_.endDrift();
    auto& endpoint=balance_.endDrift;
    double peak=0.;
    bool valid=true;
    for(std::size_t k=0;k<pending_.size();++k) {
        const auto& speed=interval?responses_[k].driftVelocity:current_[k].v;
        auto& x=pending_[k].x;
        for(int d=0;d<2;++d)x[d]+=dt*speed[d];
        if(endpoint) {
            const auto& old=current_[k].x;
            const double norm=std::abs(speed[0])+std::abs(speed[1]);
            const double travelled=std::abs(x[0]-old[0])+std::abs(x[1]-old[1]);
            // 同时检查真实速度、未舍入的位移尺度及写入坐标后的距离。只在比较中计入坐标加法的舍入。
            const double rounding=8.*std::numeric_limits<double>::epsilon()*
                std::max({std::abs(old[0]),std::abs(old[1]),endpoint->distance});
            valid=valid && norm<=endpoint->bound && dt*norm<=endpoint->distance*(1.+8.*std::numeric_limits<double>::epsilon()) &&
                  travelled<=std::min(endpoint->distance,dt*endpoint->bound)+rounding;
            peak=std::max(peak,norm);
        }
    }
    if(endpoint && population_) {
        endpoint->speed=grid_.runtime.globalMaximum(valid?peak:std::numeric_limits<double>::infinity());
        if(!std::isfinite(endpoint->speed))
            throw std::runtime_error("implicitEnd drift exceeded the mass-norm speed bound or the particle displacement CFL");
    }
}

void PlanarParticles::accelerate(const Array& alpha,const Array& velocity,double dt) {
    for(std::size_t k=0;k<current_.size();++k) {
        const auto& p=current_[k];
        if(input_.response==Input::Response::OldSample) {
            const auto r=reaction_ || input_.finiteRe()?rates_[k]:rate(p,alpha,velocity);
            // 保留原显式公式的乘加次序。将重力加速度单独存成 double 会额外引入一次舍入。
            for(int d=0;d<2;++d)pending_[k].v[d]=p.v[d]+dt*(r.drag[d]+r.reduced*grid_.model.gravity[d]);
        } else if(input_.endDrift())pending_[k].v=responses_[k].driftVelocity;
        else for(int d=0;d<2;++d)pending_[k].v[d]=p.v[d]+responses_[k].velocityChange[d];
        if(reaction_)for(int d=0;d<2;++d)balance_.momentumChange[d]+=lineMass(p)*(pending_[k].v[d]-p.v[d]);
    }
    if(!volume_)migrate();
}

void PlanarParticles::displace(int first) {
    if(!volume_)throw std::runtime_error("Particle volume transport was not bound");
    deposit(first,DepositStage::Motion);
    if(!population_)return; // 已集体核验候选也为空。投影后的气区筛选仍可在本端点创建记录。
    if(merges_ && merges_->count)
        pending_.erase(std::remove_if(pending_.begin(),pending_.end(),[](const Record& p){return p.units==0;}),pending_.end());
    migrate();
}

void PlanarParticles::accelerateInLiquid(const Array& alpha,const Array& velocity,const Array& transported,
                                         const Array& projected,double dt) {
    const auto pure=[&](const Stencil& s,const Array& a) {
        if(input_.quadratic()) {
            const int h=s.host();
            for(int y=-1;y<=1;++y)for(int x=-1;x<=1;++x)
                if(a[h+x+y*grid_.stride[1]]!=0.)return false;
        } else for(int c:s.cells)if(a[c]!=0.)return false;
        return true;
    };
    liquidDelta_.resize(current_.size());
    std::int64_t status=1;
    for(std::size_t k=0;k<current_.size();++k) {
        const auto& p=current_[k];
        const auto u=fluid(p.at,velocity);
        // 流体质点按 U 走，离散球按 V 走。两条路径的终点只在无滑移时重合。
        const auto end=locate({p.x[0]+dt*u[0],p.x[1]+dt*u[1]});
        const auto sphere=locate(pending_[k].x);
        if(!end || !sphere || !pure(p.at,alpha) || !pure(*end,transported) || !pure(*sphere,transported)) {
            status=-1-p.id;
            break;
        }
        const auto next=fluid(*end,projected);
        const double relax=1.-dt/(input_.finiteRe()?rates_[k].tau:liquid_->tau);
        for(int d=0;d<2;++d) {
            const double change=next[d]-u[d];
            liquidDelta_[k][d]=change;
            // 以液体终速为基准，避免极短尾步先除 dt 再乘回。等密度无滑移时精确保留随动性。
            pending_[k].v[d]=liquid_->advance(p.v[d],u[d],next[d],relax,dt,grid_.model.gravity[d]);
        }
    }
    if(grid_.runtime.distributed())status=grid_.runtime.globalMinimum(status);
    if(status<0)throw std::runtime_error("Particle "+std::to_string(-1-status)+
        " needs its full pure-liquid stencil at the old position, fluid endpoint and sphere endpoint for fluidInertia");
    migrate();
}

void PlanarParticles::migrate() {
    destinations_.clear();ids_.clear();payload_.clear();
    const bool carryArea=transfer_ && !merges_ && grid_.rectilinear();
    const bool lineage=transfer_ && input_.gasTransfer->byCapture;
    std::size_t retained=0;
    std::int64_t status=1;
    for(std::size_t i=0;i<pending_.size();++i) {
        auto& p=pending_[i];
        const auto at=locate(p.x);
        // 已限制每步位移；只需一层新宿主标签和两层活动标签。缺少四点支撑时没有壁面延拓。
        if(!at || !std::isfinite(p.v[0]) || !std::isfinite(p.v[1])) {
            status=-1-p.id;
            break;
        }
        if(at->owner==grid_.block) {
            p.at=*at;
            if(liquid_)liquidDelta_[retained]=liquidDelta_[i];
            pending_[retained++]=p;
        } else {
            status=0;
            destinations_.push_back(at->owner);
            ids_.push_back(p.id);
            payload_.insert(payload_.end(),{p.x[0],p.x[1]});
            if(input_.sphere)payload_.insert(payload_.end(),{p.v[0],p.v[1]});
            if(merges_)payload_.push_back(double(p.units));
            else if(transfer_) {
                payload_.push_back(p.fraction);
                if(carryArea)payload_.push_back(p.referenceArea);
                if(lineage)payload_.push_back(double(p.groupOffset));
            }
            if(liquid_)payload_.insert(payload_.end(),{liquidDelta_[i][0],liquidDelta_[i][1]});
        }
    }
    // 所有分区同一分支。负数编码失败 ID，零表示本步要路由，正数表示全部留在本地。
    if(grid_.runtime.distributed())status=grid_.runtime.globalMinimum(status);
    if(status<0)throw std::runtime_error("Particle "+std::to_string(-1-status)+
        " has non-finite motion or leaves its active interpolation stencil; no wall or exit law selected");
    if(status>0)return;
    pending_.resize(retained);
    if(liquid_)liquidDelta_.resize(retained);
    const int size=liquid_?6:(transfer_ || merges_)?5+int(carryArea)+int(lineage):input_.sphere?4:2;
    grid_.runtime.routeEntities(destinations_,size,ids_,payload_);
    bool valid=true;
    for(std::size_t k=0;k<ids_.size();++k) {
        const double* row=payload_.data()+size*k;
        const Pair x{row[0],row[1]};
        const auto at=locate(x);
        if(!at || at->owner!=grid_.block) {valid=false;break;}
        const Pair v=input_.sphere?Pair{row[2],row[3]}:Pair{};
        if((transfer_ || merges_) && !(row[4]>0. && std::isfinite(row[4]))) {valid=false;break;}
        if(merges_ && (row[4]>double(input_.initial.size()) || std::floor(row[4])!=row[4])) {valid=false;break;}
        if(carryArea && !(row[5]>0. && std::isfinite(row[5]*row[4]))) {valid=false;break;}
        const double offset=lineage?row[size-1]:0.;
        if(!(offset>=0. && offset<=std::numeric_limits<int>::max() && offset==std::floor(offset) &&
             int(offset)<=ids_[k])) {valid=false;break;}
        pending_.push_back({ids_[k],x,v,*at,transfer_ && !merges_?row[4]:0.,carryArea?row[5]:1.,
                            merges_?int(row[4]):1,int(offset)});
        if(liquid_)liquidDelta_.push_back({row[4],row[5]});
    }
    grid_.require(valid,"Received a moving point without its canonical interpolation host");
}

void PlanarParticles::accept() {
    if(merges_)population_-=merges_->count;
    if(transfer_)for(const auto& event:transfer_->events) {
        population_=event.after;
        if(event.capture)lastAssigned_+=static_cast<std::int64_t>(event.after-event.before);
    }
    current_.swap(pending_);
    pending_.clear();
    if(volume_)volume_->old.swap(volume_->next);
}

void PlanarParticles::report(const Array& alpha,const Array& velocity,const GeometricTransport& geometry,
                             int step,double time) const {
    if(merges_ && merges_->count)publishMerges(step,time);
    if(transfer_)for(const auto& event:transfer_->events)publishTransfer(event,step,time);
    if(step%input_.intervalSteps!=0)return;
    if(!population_) {
        // 已先发布本端点的交接。仍检查全部持有者，避免空报告掩盖意外遗留的记录。
        grid_.require(current_.empty(),"A particle is still present after accepting zero global count");
        return;
    }
    // 采样与转交分开。位置、速度和距离均取同一已接受时刻；采样副本永不变成活跃实体。
    enum Column {X,Y,Vx,Vy,Ux,Uy,Gas,Owner,I,J,Phase,InBand,Distance,HasNormal,Nx,Ny,Plic};
    const int delta=Plic+int(input_.plicBoundary)+(input_.proximityNormal?3:0);
    const bool withDelta=liquid_ && step>0;
    const bool lineage=transfer_ && input_.gasTransfer->byCapture;
    const int columns=delta+(withDelta?2:0)+(merges_?2:int(bool(transfer_)))+int(lineage);
    std::vector<std::int64_t> ids;
    Array values;
    ids.reserve(current_.size());
    values.reserve(current_.size()*columns);
    bool valid=true;
    for(std::size_t i=0;i<current_.size();++i) {
        const auto& p=current_[i];
        const auto u=fluid(p.at,velocity);
        const auto v=input_.sphere?p.v:u;
        const double a=p.at.sampleFraction(alpha,input_.quadratic());
        const auto d=p.at.corners(geometry.distance);
        const auto w=p.at.interpolation.weights();
        const double band=GeometricTransport::distanceBand*grid_.h;
        bool inBand=true,normalBand=true,gas=true,liquid=true;
        for(int k=0;k<4;++k) {
            const bool inside=std::abs(d[k])<band;
            normalBand=normalBand && inside;
            valid=valid && std::isfinite(d[k]);
            if(w[k]!=0.) {
                inBand=inBand && inside;
                gas=gas && d[k]<0.;
                liquid=liquid && d[k]>0.;
            }
        }
        // 平台端点会低估距离，不能先插值再判断。梯度还要读权重恰好为零的角点，因而要求完整未截断模板。
        const double distanceAtPoint=p.at.interpolation.value(d);
        auto grad=p.at.interpolation.gradient(d);
        if(grid_.rectilinear()) {
            const auto& c=p.at.cells;
            grad[0]/=grid_.x[c[1]]-grid_.x[c[0]];
            grad[1]/=grid_.y[c[2]]-grid_.y[c[0]];
        }
        if(p.at.knotAxes) {
            const auto inside=[&](int c) {
                if(!grid_.active(c))return false;
                const double v=geometry.distance[c];
                valid=valid && std::isfinite(v);
                return std::abs(v)<band;
            };
            const auto length=[&](int c,unsigned axis) {
                if(!grid_.rectilinear())return grid_.h;
                const auto& centre=axis?grid_.y:grid_.x;
                return centre[c+grid_.stride[axis]]-centre[c];
            };
            const auto& t=p.at.interpolation;
            const auto mean=Math::knotGradient(p.at.cells[0],Pair{t.x,t.y},grid_.stride,p.at.knotAxes,
                                  inside,[&](int c){return geometry.distance[c];},length);
            normalBand=mean.has_value();
            if(mean)grad=*mean;
        }
        const double norm=std::hypot(grad[0],grad[1]);
        valid=valid && std::isfinite(norm);
        const bool normal=normalBand && norm>0.;
        const int phase=inBand?(distanceAtPoint>0.?1:distanceAtPoint<0.?-1:0):(gas?-1:liquid?1:2);
        valid=valid && std::isfinite(a) && std::isfinite(u[0]) && std::isfinite(u[1]);
        ids.push_back(p.id);
        values.insert(values.end(),{p.x[0],p.x[1],v[0],v[1],u[0],u[1],a,double(grid_.block),
            double(p.at.i),double(p.at.j),double(phase),double(inBand),distanceAtPoint,
            double(normal),grad[0],grad[1]});
        if(input_.plicBoundary) {
            try {
                std::optional<Math::Geometry::PathDirection<2>> paths;
                if(input_.proximityNormal)paths.emplace(*input_.proximityNormal);
                const double exact=geometry.pointDistance(alpha,p.at.host(),{p.at.offset[0],p.at.offset[1]},paths?&*paths:nullptr);
                valid=valid && std::isfinite(exact);
                values.push_back(exact);
                if(paths) {
                    const auto n=paths->finish(exact/grid_.h,GeometricTransport::pointBand);
                    values.insert(values.end(),{double(n.status),n.unit[0],n.unit[1]});
                }
            } catch(const std::exception&) {
                if(!grid_.runtime.distributed())throw;
                valid=false;
                break;
            }
        }
        if(transfer_ || merges_)values.push_back(representedFraction(p));
        if(merges_)values.push_back(double(p.units));
        if(lineage)values.push_back(double(p.groupOffset));
        if(withDelta)values.insert(values.end(),{liquidDelta_[i][0],liquidDelta_[i][1]});
    }
    grid_.require(valid,"Invalid particle field, distance or half-open host coordinate at publication");
    grid_.runtime.routeEntities(std::vector<int>(ids.size(),-1),columns,ids,values);
    std::vector<std::size_t> order(ids.size());
    std::iota(order.begin(),order.end(),std::size_t(0));
    std::sort(order.begin(),order.end(),[&](auto i,auto j){return ids[i]<ids[j];});
    if(SF::logFromThisProcess()) {
        valid=ids.size()==population_;
        for(std::size_t k=1;k<order.size();++k)valid=valid && ids[order[k-1]]!=ids[order[k]];
    }
    grid_.require(valid,"Lost or repeated particle ID at physical publication");
    if(!SF::logFromThisProcess())return;
    for(auto k:order) {
        const double* r=values.data()+columns*k;
        std::ostringstream s;
        s<<std::setprecision(std::numeric_limits<double>::max_digits10)
         <<"step="<<step<<" time="<<time<<" id="<<ids[k]<<" ownerBlock="<<int(r[Owner])
         <<" cellX="<<std::int64_t(r[I])<<" cellY="<<std::int64_t(r[J])
         <<" x="<<r[X]<<" y="<<r[Y]<<" vx="<<r[Vx]<<" vy="<<r[Vy]<<" ux="<<r[Ux]<<" uy="<<r[Uy]
         <<" alpha="<<r[Gas]<<" side="<<(r[Phase]==1.?"liquid":r[Phase]==-1.?"gas":r[Phase]==0.?"interface":"unresolved")
         <<" inBand="<<int(r[InBand]);
        const int units=merges_?int(r[delta+1]):1;
        const double d=input_.sphere?diameter(units):0.;
        if(merges_)s<<" units="<<units<<" diameter="<<d;
        if(input_.sphere) {
            const double slip=std::hypot(r[Ux]-r[Vx],r[Uy]-r[Vy]);
            const double re=slip*d*grid_.model.density(r[Gas])/grid_.model.referenceViscosity().mixture(r[Gas]);
            const double factor=input_.sphere->resistance(re);
            s<<" tau="<<(liquid_?liquid_->tau:responseTime(r[Gas],units))/factor<<" Re="<<re;
            if(input_.finiteRe())s<<" dragFactor="<<factor;
        }
        if(transfer_ || merges_)s<<" representedFraction="<<r[delta]<<" area="<<r[delta]*(grid_.h*grid_.h);
        if(lineage)s<<" captureRoot="<<ids[k]-std::int64_t(r[columns-1]);
        if(withDelta)s<<" liquidDux="<<r[delta]<<" liquidDuy="<<r[delta+1];
        if(r[InBand]) {
            s<<" distance="<<r[Distance];
            if(input_.sphere)s<<" gap="<<std::abs(r[Distance])-.5*d;
        }
        if(r[HasNormal]) {
            const double norm=std::hypot(r[Nx],r[Ny]);
            s<<" nx="<<r[Nx]/norm<<" ny="<<r[Ny]/norm;
        }
        if(input_.plicBoundary) {
            const bool near=std::abs(r[Plic])<GeometricTransport::pointBand*grid_.h;
            s<<" plicSide="<<(r[Plic]>0.?"liquid":r[Plic]<0.?"gas":"interface")<<" plicInBand="<<int(near);
            if(near) {
                s<<" plicDistance="<<r[Plic];
                if(input_.sphere)s<<" plicGap="<<std::abs(r[Plic])-.5*d;
            }
            if(input_.proximityNormal) {
                const auto status=static_cast<Math::Geometry::DirectionStatus>(int(r[Plic+1]));
                const bool unique=status==Math::Geometry::DirectionStatus::Unique;
                s<<" plicNormalValid="<<int(unique)<<" plicNormalStatus="<<Math::Geometry::directionName(status);
                if(unique)s<<" plicNx="<<r[Plic+2]<<" plicNy="<<r[Plic+3];
            }
        }
        SF::broadcast("Particle ",s.str());
    }
}

} // namespace SF::SolverAlgorithm
