/// @file SF_implicitDrag.cpp
/// @brief 消去固定支撑上的后向欧拉球速，用质量内积共轭梯度求规范格增量，按同一组点冲量交付两相。
#include "SF_planarParticles.h"
#include "SF_dragSystem.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <tuple>

namespace SF::SolverAlgorithm {

double PlanarParticles::dragCellMass(const Array& alpha,int c) const {
    const auto& model=grid_.model;
    const double rho=volume_?model.carrierDensity(alpha[c],volume_->old[c]):model.density(alpha[c]);
    return grid_.rectilinear()?rho*grid_.area(c):rho*grid_.h*grid_.h;
}

double PlanarParticles::implicitDriftBound(double distance,double maximum,const Array& alpha,const Array& velocity) const {
    if(!population_)return 0.;
    const auto& model=grid_.model;
    const bool spline=input_.quadratic();
    const double invalid=std::numeric_limits<double>::infinity();
    // 每条记录只在旧宿主上计一次。lambda 是从质量二范数到该点速度二范数的插值算子范数。
    struct Envelope {double speed,body,lambda;};
    std::vector<Envelope> local;
    local.reserve(current_.size());
    bool valid=distance>0. && std::isfinite(distance) && maximum>0. && std::isfinite(maximum);
    double loading=0.,slip=0.,forcing=0.;
    for(const auto& p:current_) {
        double lambda=0.;
        p.at.eachWeight(spline,[&](int c,std::int64_t,std::int64_t,double weight) {
            const double mass=dragCellMass(alpha,c);
            if(!(owner_[c]>=1. && weight>0. && mass>0. && std::isfinite(mass))) {valid=false;return;}
            lambda=std::hypot(lambda,weight/std::sqrt(mass));
        });
        const double mass=lineMass(p);
        if(!(mass>0. && std::isfinite(mass) && lambda>0. && std::isfinite(lambda))) {valid=false;continue;}
        const double root=std::sqrt(mass);
        const auto u=fluid(p.at,velocity);
        const double reduced=1.-model.density(p.at.sampleFraction(alpha,spline))/input_.sphere->density;
        const double bx=reduced*model.gravity[0],by=reduced*model.gravity[1];
        const double s=std::hypot(u[0]-p.v[0],u[1]-p.v[1]),g=std::hypot(bx,by);
        const double speed=std::max(std::abs(p.v[0])+std::abs(p.v[1]),std::abs(u[0])+std::abs(u[1]));
        valid=valid && std::isfinite(speed) && std::isfinite(s) && std::isfinite(g) &&
            root*lambda>0. && (s==0. || root*s>0.) && (g==0. || root*g>0.);
        local.push_back({speed,std::abs(bx)+std::abs(by),lambda});
        loading=std::max(loading,root*lambda);
        slip=std::max(slip,root*s);
        forcing=std::max(forcing,root*g);
    }
    // sqrt(N) max 是按全域真实记录数形成的二范数上界。MAX 不受各分区浮点求和括号影响。
    const double count=std::sqrt(double(population_));
    std::vector<double> maxima{valid?loading:invalid,slip,forcing};
    grid_.runtime.globalMaximum(maxima);
    loading=count*maxima[0];
    if(!std::isfinite(loading))
        throw std::runtime_error("implicitEnd requires positive old support masses, finite loading, slip, forcing and drift budget");
    slip=count*maxima[1];
    forcing=count*maxima[2];
    // B=M^(-1/2) W K^(1/2)。||(I+BB^T)^(-1) B||<=1/2，真残差另计 tolerance ||B||。
    // 端点球速是 V+t b 与更新后流速的凸组合。二维二范数换一范数时至多放大 sqrt(2)。
    const double gain=std::sqrt(2.)*(.5+input_.dragTolerance*loading);
    double peak=0.;
    for(const auto& p:local) {
        const double factor=p.lambda*gain;
        const double a=p.speed+factor*slip,c=p.body+factor*forcing;
        if(!(std::isfinite(a) && std::isfinite(c))) {valid=false;continue;}
        // |V_end|_1 <= a+c t。取 P^2=a P+c distance 的正根，t<=distance/P 时速度不超过 P。
        // 若公共上限先截断，只需 a+c maximum，避免在未设 maxDeltaT 时直接乘巨大的上限。
        double bound=a;
        if(c>0.) {
            const double root=.5*a+std::hypot(.5*a,std::sqrt(distance)*std::sqrt(c));
            bound=maximum<distance/root?a+c*maximum:root;
            valid=valid && bound>0.;
        }
        peak=std::max(peak,bound);
    }
    // 向外预留舍入余量。任何无效输入令全体拒绝本次估计，禁止各区独自跳过失效记录。
    peak=grid_.runtime.globalMaximum(valid?peak*(1.+32.*std::numeric_limits<double>::epsilon()):invalid);
    if(!std::isfinite(peak))throw std::runtime_error("Non-finite or unrepresentable implicitEnd speed bound");
    return peak;
}

double PlanarParticles::implicitStepBound(double maximum,double tau) {
    if(!population_ || input_.projectionBound!=Input::ProjectionBound::Longitudinal)return maximum;
    // 均匀占位、单一纵向速度模态。消元后的点响应不超过 dt/(tau+dt)，
    // 再要求该系数不超过 1-beta，防止单独的体积投影引起此模态反号。
    const auto bound=[&](double beta) {return std::min(maximum,tau*(1.-beta)/beta);};
    if(volume_->support.empty())return bound(volume_->maximum);
    bool valid=true;
    double limit=maximum;
    for(int c:grid_.owned) {
        const double old=volume_->old[c];
        if(old==0.)continue;
        if(!(old>0. && old<1.)) {valid=false;continue;}
        const double growth=volume_->maxSweepSpeed(c)*(bound(old)/grid_.h);
        const double upper=std::min(volume_->maxOccupancy(c),old+growth);
        valid=valid && std::isfinite(growth) && growth>=0. && upper>=old && upper<1.;
        limit=std::min(limit,bound(upper));
    }
    grid_.require(valid && limit>0. && std::isfinite(limit),"Invalid occupied support for coupledImplicit longitudinal bound");
    return limit;
}

void PlanarParticles::coupledResponse(const Array& alpha,const Array& velocity,double dt) {
    auto& work=*implicit_;
    auto& points=work.points;
    auto& links=work.links;
    auto& rows=work.rows;
    auto& forces=reaction_->forces;
    const auto& model=grid_.model;
    const bool spline=input_.quadratic();
    const int n=grid_.total;
    points.clear();links.clear();rows.clear();forces.clear();
    destinations_.clear();ids_.clear();payload_.clear();
    responses_.resize(current_.size());
    // stepLimit 已核对全域计数。没有点时仍由外层推进流体和处理端点表示转换。
    if(!population_)return;
    bool valid=dt>0. && std::isfinite(dt);
    for(std::size_t k=0;k<current_.size();++k) {
        const auto& p=current_[k];
        const double a=p.at.sampleFraction(alpha,spline),mass=lineMass(p);
        // 阻力系数用真实旧滑差，不能把下面扣除的重力冲量当作步首速度的一部分。
        const double tau=input_.finiteRe()?rates_[k].tau:responseTime(a,p.units);
        const double reduced=1.-model.density(a)/input_.sphere->density;
        const double factor=mass*(dt<tau?(dt/tau)/(1.+dt/tau):1./(1.+tau/dt));
        valid=valid && mass>0. && std::isfinite(mass) && tau>0. && std::isfinite(tau) &&
              factor>0. && std::isfinite(factor);
        Pair slip=fluid(p.at,velocity);
        for(int d=0;d<2;++d) {
            const double b=reduced*model.gravity[d];
            responses_[k].velocityChange[d]=dt*b;
            slip[d]-=p.v[d]+dt*b;
            balance_.weight[d]+=mass*b;
            if(volume_)balance_.buoyancy[d]-=mass*(model.liquid.rho/input_.sphere->density)*model.gravity[d];
            valid=valid && std::isfinite(slip[d]) && std::isfinite(balance_.weight[d]) && std::isfinite(balance_.buoyancy[d]);
        }
        points.push_back({p.id,p.at,slip,factor,tau});
        // 每个接收块只收一次系数。即使有多个正权重格归它，也只需重建一个模板。
        std::array<int,9> sent;
        auto end=sent.begin();
        p.at.eachWeight(spline,[&](int c,std::int64_t,std::int64_t,double w) {
            if(!(owner_[c]>=1. && w>0.)) {valid=false;return;}
            const int block=int(owner_[c]-1.);
            if(block==grid_.block || std::find(sent.begin(),end,block)!=end)return;
            *end++=block;
            destinations_.push_back(block);ids_.push_back(p.id);
            payload_.insert(payload_.end(),{p.x[0],p.x[1],slip[0],slip[1],factor});
        });
    }
    const double local=valid?(ids_.empty()?0.:1.):2.;
    const double status=grid_.runtime.distributed()?grid_.runtime.globalMaximum(local):local;
    if(status==2.)throw std::runtime_error("Invalid mass, drag factor, slip or cell owner for coupledImplicit");
    const bool remote=status==1.;
    if(remote) {
        grid_.runtime.routeEntities(destinations_,5,ids_,payload_);
        for(std::size_t k=0;k<ids_.size();++k) {
            const double* r=payload_.data()+5*k;
            const auto at=locate({r[0],r[1]});
            if(!at || at->owner==grid_.block) {valid=false;continue;}
            points.push_back({ids_[k],*at,{r[2],r[3]},r[4]});
        }
    }
    // 规范行只装配自己的正权重。邻块模板可能由该行向外跨两格，不能只 COPY 一圈样条方向量。
    for(std::size_t k=0;k<points.size();++k) {
        const auto begin=links.size();
        points[k].at.eachWeight(spline,[&](int c,std::int64_t,std::int64_t,double w) {
            if(!(owner_[c]>=1. && w>0.))valid=false;
            if(owner_[c]==1.+double(grid_.block))links.push_back({c,k,w});
        });
        valid=valid && links.size()>begin;
    }
    valid=assembleDragRows(work,[&](int c){return dragCellMass(alpha,c);}) && valid;
    grid_.require(valid,"Missing coupledImplicit support, duplicate (cell, ID) or non-positive carrier mass on a canonical row");
    const auto each=[&](const Stencil& at,auto visit) {
        at.eachWeight(spline,[&](int c,std::int64_t,std::int64_t,double w){visit(c,w);});
    };
    const auto copy=[&](Array& delta) {
        if(remote)grid_.copy("particle.dragDelta",delta,2,spline?2:1);
    };
    solveDragSystem<2>(work,n,each,copy,grid_.runtime,input_,balance_.dragIterations,balance_.dragResidual);

    // 不用 M*x 代替反力。即使有限容差留下行残差，两相仍按同一次终检的 I 与 -W I 成对装配。
    for(const auto& row:rows) {
        const int c=row.cell;
        const Pair f{row.impulse[0]/dt,row.impulse[1]/dt};
        forces.push_back({c,f,0.});
        for(int d=0;d<2;++d)balance_.fluidWork+=f[d]*(velocity[d*n+c]+row.x[d]);
        balance_.fluidTorque+=grid_.x[c]*f[1]-grid_.y[c]*f[0];
    }
    for(std::size_t k=0;k<current_.size();++k) {
        const auto& p=current_[k];
        const double mass=lineMass(p);
        const auto& point=points[k];
        const Pair f{point.impulse[0]/dt,point.impulse[1]/dt};
        for(int d=0;d<2;++d) {
            auto& change=responses_[k].velocityChange[d];
            change+=point.impulse[d]/mass;
            if(input_.endDrift())responses_[k].driftVelocity[d]=p.v[d]+change;
            balance_.drag[d]+=f[d];
            balance_.pointWork+=f[d]*(p.v[d]+change);
            balance_.dissipation+=f[d]*(point.localTau*(f[d]/mass));
            valid=valid && std::isfinite(p.v[d]+change) && std::isfinite(balance_.drag[d]);
        }
        balance_.pointTorque+=p.x[0]*f[1]-p.x[1]*f[0];
    }
    grid_.require(valid && std::isfinite(balance_.fluidTorque) && std::isfinite(balance_.pointTorque)
                  && std::isfinite(balance_.fluidWork) && std::isfinite(balance_.pointWork)
                  && std::isfinite(balance_.dissipation),"Non-finite coupledImplicit force, velocity or work");
}
}
