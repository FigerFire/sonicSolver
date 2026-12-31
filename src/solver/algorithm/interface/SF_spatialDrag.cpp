/// @file SF_spatialDrag.cpp
/// @brief 三维点反力的规范行、步首载荷约束、冻结或双向松弛响应和成对冲量。
#include "SF_spatialParticles.h"
#include "SF_dragSystem.h"
#include "core/state/SF_distributedField.h"
#include "methods/math/discrete/SF_linearRelaxation.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace SF::SolverAlgorithm {
namespace {
using Vector=std::array<double,3>;
double norm1(const Vector& v) {return std::abs(v[0])+std::abs(v[1])+std::abs(v[2]);}
double norm2(const Vector& v) {return std::hypot(v[0],v[1],v[2]);}
void addMoment(Vector& moment,const Vector& x,const Vector& impulse) {
    for(int d=0;d<3;++d) {
        const int i=(d+1)%3,j=(d+2)%3;
        moment[d]+=x[i]*impulse[j]-x[j]*impulse[i];
    }
}
} // namespace

double SpatialParticles::prepareRows(double maximum,const Array& alpha,double tau) {
    auto& w=*drag_;
    w.links.clear();
    w.points.clear();
    const bool variableMass=transfer_ || merges_;
    w.balance={};
    std::vector<std::int64_t> ids;
    std::vector<int> destinations;
    Array values;
    bool valid=true;
    for(std::size_t k=0;k<current_.size();++k) {
        const auto& p=current_[k];
        const auto& m=motion_[k];
        Vec slip;
        for(int d=0;d<3;++d)slip[d]=m.u[d]-p.v[d];
        const double mass=merges_?w.mass*p.units:transfer_?p.fraction*grid_.volume*input_.sphere->density:w.mass;
        valid=valid && mass>0. && std::isfinite(mass);
        w.points.push_back({p.id,p.at,slip,m.body,m.tau,mass});
        // 一份系数可以装配同块至多 27 个接收格。跨块只发位置与旧力学数据，绝不重复计算宿主速度。
        std::array<int,27> blocks;
        auto end=blocks.begin();
        p.at.eachWeight([&](int c,double) {
            const int block=sampling_.owner(c);
            if(block<0) {valid=false;return;}
            if(block==block_ || std::find(blocks.begin(),end,block)!=end)return;
            *end++=block;
            destinations.push_back(block);
            ids.push_back(p.id);
            values.insert(values.end(),p.x.begin(),p.x.end());
            values.insert(values.end(),slip.begin(),slip.end());
            values.insert(values.end(),m.body.begin(),m.body.end());
            values.push_back(m.tau);
            if(variableMass)values.push_back(mass);
        });
    }
    const double status=runtime_.globalMaximum(valid?(ids.empty()?0.:1.):2.);
    if(status>1.)throw std::runtime_error("3D drag is missing a target owner");
    w.remote=status>0.;
    if(w.remote) {
        const int span=variableMass?11:10;
        runtime_.routeEntities(destinations,span,ids,values);
        for(std::size_t k=0;k<ids.size();++k) {
            const double* r=values.data()+span*k;
            const auto at=sampling_.locate({r[0],r[1],r[2]});
            if(!at || at->owner==block_) {valid=false;continue;}
            w.points.push_back({ids[k],*at,{r[3],r[4],r[5]},{r[6],r[7],r[8]},r[9],variableMass?r[10]:w.mass});
        }
    }
    for(std::size_t k=0;k<w.points.size();++k) {
        const auto start=w.links.size();
        w.points[k].at.eachWeight([&](int c,double weight) {
            const int block=sampling_.owner(c);
            if(block<0 || !(weight>0.))valid=false;
            if(block==block_)w.links.push_back({c,k,weight});
        });
        if(start==w.links.size())valid=false;
    }
    valid=assembleDragRows(w,[&](int c) {
        return grid_.volume*(volume_?carrier_.carrierDensity(alpha[c],volume_->old[c]):carrier_.density(alpha[c]));
    }) && valid;
    require(valid,"3D reaction requires one positive entry per (cell,ID), complete support and positive carrier masses");
    if(input_.response==Input::Response::CoupledImplicit)return maximum;

    // W 的每列和为一。规范行上最大的代表质量之和与最轻纯相质量之比界定质量内积的载荷谱。
    // 选步时下一步相量还未知，不能把步首的局部大密度当作下一步的下界。
    double peak=0.;
    for(const auto& row:w.rows) {
        double loading=0.;
        for(auto j=row.begin;j<row.end;++j)loading+=w.points[w.links[j].point].mass*w.links[j].weight;
        if(!(loading>0. && std::isfinite(loading)))return 0.;
        peak=std::max(peak,loading);
    }
    if(!peak)return maximum;
    const double mass=grid_.volume*(volume_?carrier_.liquid.rho*(1.-*input_.maximumFraction):
                                    std::min(carrier_.gas.rho,carrier_.liquid.rho));
    if(!(tau>0. && mass>0. && std::isfinite(tau) && std::isfinite(mass)))return 0.;
    double limit=0.;
    if(input_.response==Input::Response::OldSample)limit=tau/(1.+peak/mass);
    else if(input_.dragBound==Input::DragBound::NonOscillatory)limit=tau*std::log1p(mass/peak);
    else if(peak<=mass)return maximum;
    else {
        const double excess=peak-mass;
        limit=tau*(mass>excess?(std::log(mass)-std::log(excess))+std::log(2.+excess/mass):std::log1p(2.*(mass/excess)));
    }
    return limit>0.?std::min(limit,maximum):0.;
}

double SpatialParticles::endLimit(double maximum,const Array& alpha,double& upper) const {
    // M^-1/2 W K^1/2 的奇异值 s 给出 s/(1+s²)≤1/2，终检的剩余误差按 ||B|| 计入。
    // 只对唯一宿主取 MAX，sqrt(N)*max 给全体记录二范数的上界，与分区无关。
    const auto& w=*drag_;
    Array maxima(3),lambda(current_.size());
    bool valid=true;
    for(std::size_t k=0;k<current_.size();++k) {
        const auto& p=w.points[k];
        const double root=std::sqrt(p.mass);
        p.at.eachWeight([&](int c,double weight) {
            const double rho=volume_?carrier_.carrierDensity(alpha[c],volume_->old[c]):carrier_.density(alpha[c]);
            lambda[k]=std::hypot(lambda[k],weight/std::sqrt(grid_.volume*rho));
        });
        const double slip=norm2(p.slip),body=norm2(p.body);
        const double local[]={root*lambda[k],root*slip,root*body};
        valid=valid && local[0]>0. && (slip==0. || local[1]>0.) && (body==0. || local[2]>0.);
        for(int j=0;j<3;++j) {
            valid=valid && std::isfinite(local[j]);
            maxima[j]=std::max(maxima[j],local[j]);
        }
    }
    if(!valid)maxima[0]=std::numeric_limits<double>::infinity();
    runtime_.globalMaximum(maxima);
    const double count=std::sqrt(double(population_));
    const double gain=std::sqrt(3.)*(.5+input_.dragTolerance*count*maxima[0]);
    if(!std::isfinite(gain))throw std::runtime_error("3D implicitEnd requires finite slip, loading and submerged gravity");
    double speed=0.;
    for(std::size_t k=0;k<current_.size();++k) {
        const auto& m=motion_[k];
        const double a=std::max(norm1(current_[k].v),norm1(m.u))+lambda[k]*gain*count*maxima[1];
        const double b=norm1(m.body)+lambda[k]*gain*count*maxima[2];
        // dt(a+b dt)≤distance。取正根的倒数形式，无需事先试算另一个全局区间。
        const double rate=.5*a+std::hypot(.5*a,std::sqrt(w.distance)*std::sqrt(b));
        if(!std::isfinite(rate))return 0.;
        speed=std::max(speed,rate);
    }
    speed*=1.+32.*std::numeric_limits<double>::epsilon();
    upper=speed;
    return speed>0.?std::min(maximum,w.distance/speed):maximum;
}

void SpatialParticles::snapshot(double dt,const Array& u) {
    auto& w=*drag_;
    auto& budget=w.balance;
    const bool coupled=input_.response==Input::Response::CoupledImplicit;
    const bool frozen=input_.response==Input::Response::FrozenExponential;
    bool valid=dt>0. && std::isfinite(dt);
    if(coupled) {
        for(auto& q:w.points) {
            q.factor=q.mass*(dt<q.tau?(dt/q.tau)/(1.+dt/q.tau):1./(1.+q.tau/dt));
            valid=valid && std::isfinite(q.factor) && q.factor>0.;
            for(int d=0;d<3;++d) {
                q.slip[d]-=dt*q.body[d];
                valid=valid && std::isfinite(q.slip[d]);
            }
        }
        require(valid,"3D coupledImplicit requires representable elimination factors and finite slip");
        const auto copy=[&](Array& delta) {
            if(!w.remote)return;
            auto view=State::workspaceView("space.dragDelta",block_,mesh_,delta,3,State::ExchangeKind::BoxState);
            view.boxDepth=input_.quadratic()?2:1;
            runtime_.synchronizeTransient({view});
        };
        solveDragSystem<3>(w,n_,[](const auto& at,auto visit){at.eachWeight(visit);},copy,
                           runtime_,input_,budget.iterations,budget.residual);
    } else {
        try {
            for(auto& q:w.points) {
                const auto r=frozen?Math::linearRelaxation(dt/q.tau):Math::LinearRelaxation{};
                for(int d=0;d<3;++d) {
                    const double a=q.slip[d]/q.tau;
                    q.impulse[d]=dt*q.mass*(frozen?r.mean*a-r.complement*q.body[d]:a);
                    valid=valid && std::isfinite(q.impulse[d]);
                }
            }
        } catch(const std::exception&) {valid=false;}
        require(valid,"3D drag requires representable interval moments and impulses");
        transposeDrag(w);
    }

    // 点在旧宿主上仅入账一次。隐式使用终检的 I 和更新后的速度，
    // 冻结响应把速度方差计入球功及耗散，不能用平均速度的平方替代均方。
    for(std::size_t k=0;k<current_.size();++k) {
        const auto& p=current_[k];
        const auto& point=w.points[k];
        auto& m=motion_[k];
        const auto r=frozen?Math::linearRelaxation(dt/m.tau):Math::LinearRelaxation{};
        Vec next;
        for(int d=0;d<3;++d) {
            const double impulse=point.impulse[d];
            const double a=m.drag[d]+m.body[d];
            const double terminalChange=m.tau*a;
            m.increment[d]=coupled?dt*m.body[d]+impulse/point.mass:
                           frozen?r.decayLoss*terminalChange:dt*a;
            next[d]=p.v[d]+m.increment[d];
            const double speed=coupled?next[d]:frozen?p.v[d]+r.complement*terminalChange:p.v[d];
            const double fluctuation=frozen?(dt/m.tau)*point.mass*r.variance*terminalChange*terminalChange:0.;
            budget.pointDrag[d]+=impulse;
            budget.body[d]+=dt*point.mass*m.body[d];
            budget.change[d]+=point.mass*(next[d]-p.v[d]);
            budget.pointWork+=impulse*speed-fluctuation;
            budget.dissipation+=impulse*(m.tau*(impulse/(dt*point.mass)))+fluctuation;
            valid=valid && std::isfinite(next[d]);
        }
        if(input_.endDrift())valid=valid && dt*norm1(next)<=w.distance;
        addMoment(budget.pointMoment,p.x,point.impulse);
    }
    for(const auto& row:w.rows) {
        Vec x;
        const auto id=sampling_.natural(row.cell);
        valid=valid && id>=0;
        auto index=id;
        for(int d=0;d<3;++d) {
            x[d]=grid_.origin[d]+double(index%grid_.size[d])*grid_.width[0];
            index/=grid_.size[d];
            budget.reaction[d]+=row.impulse[d];
            budget.fluidWork+=row.impulse[d]*(u[d*n_+row.cell]+row.x[d]);
        }
        addMoment(budget.fluidMoment,x,row.impulse);
    }
    require(valid && std::isfinite(budget.fluidWork) && std::isfinite(budget.pointWork) &&
            std::isfinite(budget.dissipation),"3D drag produced nonfinite work or motion or exceeded the implicitEnd drift budget");
}

void SpatialParticles::applyImpulse(const Array& alpha,Array& prediction) const {
    // 求解阶段的质量为步首冻结值。这里要给已经完成相输运的守恒动量加同一反向冲量。
    bool valid=true;
    for(const auto& row:drag_->rows) {
        const int c=row.cell;
        const double mass=grid_.volume*(volume_?carrier_.carrierDensity(alpha[c],volume_->next[c]):carrier_.density(alpha[c]));
        for(int d=0;d<3;++d) {
            double& v=prediction[d*n_+row.cell];
            v+=row.impulse[d]/mass;
            valid=valid && std::isfinite(v) && mass>0. && std::isfinite(mass);
        }
    }
    require(valid,"3D opposite drag needs a positive finite transported carrier mass");
}
} // namespace SF::SolverAlgorithm
