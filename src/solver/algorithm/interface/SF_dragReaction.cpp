/// @file SF_dragReaction.cpp
/// @brief 用所选格心采样的离散转置分配反力。所有粒子只在旧宿主求力一次，目标格按整数 ID 归并。
#include "SF_planarParticles.h"
#include "methods/math/discrete/SF_linearRelaxation.h"
#include <limits>
#include <algorithm>
#include <cmath>
#include <tuple>

namespace SF::SolverAlgorithm {

double PlanarParticles::prepareReaction(const Array& velocity,double maximum,double minimumTime) {
    auto& source=*reaction_;
    auto& parts=source.contributions;
    auto& forces=source.forces;
    const auto& mesh=grid_.mesh;
    const int g=mesh.NG();
    balance_={};
    parts.clear();forces.clear();
    destinations_.clear();ids_.clear();payload_.clear();
    bool valid=true;
    const bool mean=input_.response==Input::Response::FrozenExponential;
    const int columns=mean?8:5;
    for(std::size_t index=0;index<current_.size();++index) {
        const auto& p=current_[index];
        const double mass=lineMass(p);
        const auto& r=rates_[index];
        const Pair f{mass*r.drag[0],mass*r.drag[1]};
        const double resistance=mass/r.tau;
        valid=valid && std::isfinite(resistance) && resistance>0.;
        for(int d=0;d<2;++d) {
            const double gravity=r.reduced*grid_.model.gravity[d];
            valid=valid && std::isfinite(f[d]) && std::isfinite(gravity);
            balance_.weight[d]+=mass*gravity;
            if(volume_)balance_.buoyancy[d]-=mass*(grid_.model.liquid.rho/input_.sphere->density)*grid_.model.gravity[d];
            if(!mean) {
                balance_.drag[d]+=f[d];
                balance_.pointWork+=f[d]*p.v[d];
                balance_.dissipation+=f[d]*(r.tau*r.drag[d]);
            }
        }
        if(!mean)balance_.pointTorque+=p.x[0]*f[1]-p.x[1]*f[0];
        // 反力和载荷使用取样的同一个 J。右上角的对角副本也应投给真实格心持有者。
        p.at.eachWeight(input_.quadratic(),[&](int c,std::int64_t i,std::int64_t j,double w) {
            if(owner_[c]<1. || !(w>0.)) {valid=false;return;}
            const int owner=int(owner_[c]-1.);
            const Pair opposite{-w*f[0],-w*f[1]};
            const double loading=w*resistance;
            if(owner==grid_.block)parts.push_back({c,p.id,opposite,loading,w*mass,r.tau,r.reduced});
            else {
                // 此处是独立求和项，允许同一粒子向不同格投递。活跃记录始终留在旧宿主。
                destinations_.push_back(owner);
                ids_.push_back(p.id);
                payload_.insert(payload_.end(),{double(i),double(j),opposite[0],opposite[1],loading});
                // 收到最终 dt 后按每一条记录的 tau 求积分，远程贡献也只路由一次。
                if(mean)payload_.insert(payload_.end(),{w*mass,r.tau,r.reduced});
            }
        });
    }
    const double local=valid?(ids_.empty()?0.:1.):2.;
    // stepLimit 已在全域空集合时核验各块旧记录为空。仍按原式计算零加载的松弛界与有效性。
    const double status=population_ && grid_.runtime.distributed()?grid_.runtime.globalMaximum(local):local;
    if(status==2.)throw std::runtime_error("Cannot assemble drag reaction with invalid point force or missing cell owner");
    if(status==1.) {
        grid_.runtime.routeEntities(destinations_,columns,ids_,payload_);
        for(std::size_t k=0;k<ids_.size();++k) {
            const double* row=payload_.data()+columns*k;
            const double i=row[0]-grid_.offsetX+g,j=row[1]-grid_.offsetY+g;
            if(!(i>=g && i<g+mesh.NX() && j>=g && j<g+mesh.NY() && i==std::floor(i) && j==std::floor(j))) {
                valid=false;
                break;
            }
            const int c=grid_.cell(int(i),int(j));
            if(owner_[c]!=double(grid_.block)+1.) {valid=false;break;}
            if(mean)parts.push_back({c,ids_[k],{row[2],row[3]},row[4],row[5],row[6],row[7]});
            else parts.push_back({c,ids_[k],{row[2],row[3]},row[4]});
        }
    }
    // 本地与远程项一起排序后再求和。先在发送方压成子和会使加法顺序依赖分区。
    std::sort(parts.begin(),parts.end(),[](const auto& a,const auto& b) {
        return std::tie(a.cell,a.id)<std::tie(b.cell,b.id);
    });
    double largest=0.,largestMass=0.;
    const bool localBound=volume_ && !volume_->support.empty();
    // 预测的纯阻力衰减谱不大于 (1-exp(-dt/tau_min))*(1+L/M)。
    // 允许模态反号时上限为 2。L<=M 时无附加限制，仍用已有有限时长估计可达占位。
    const bool energy=input_.dragBound==Input::DragBound::EnergyStable;
    const auto energyLimit=[&](double mass,double weight) {
        if(weight<=mass)return maximum;
        const double excess=weight-mass;
        const double ratio=mass>excess?
            (std::log(mass)-std::log(excess))+std::log(2.+excess/mass):std::log1p(2.*(mass/excess));
        return minimumTime*ratio;
    };
    // 冻结均匀占位时，纵向扰动满足 (1-beta) du + beta dv = 0，
    // 因而 dv 的放大率为 1-(1-exp(-dt/tau))/(1-beta)。与反力质量比的界分别取交。
    const bool longitudinal=input_.projectionBound==Input::ProjectionBound::Longitudinal;
    const auto volumeTime=[&](double beta) {
        return -minimumTime*std::log(beta);
    };
    double rowLimit=mean?std::numeric_limits<double>::infinity():minimumTime;
    for(std::size_t k=0;k<parts.size();) {
        const int c=parts[k].cell;
        Pair f{};
        double loading=0.,weight=0.;
        do {
            const auto& entry=parts[k++];
            if(k<parts.size() && parts[k].cell==c && parts[k].id==entry.id)valid=false;
            for(int d=0;d<2;++d)f[d]+=entry.force[d];
            loading+=entry.loading;
            if(mean) {
                weight+=entry.weightedMass;
                valid=valid && entry.weightedMass>0. && entry.tau>0. && std::isfinite(entry.reduced);
            }
        } while(k<parts.size() && parts[k].cell==c);
        valid=valid && std::isfinite(loading) && std::isfinite(f[0]) && std::isfinite(f[1]);
        largest=std::max(largest,loading);
        largestMass=std::max(largestMass,weight);
        forces.push_back({c,f,loading});
        if(localBound) {
            // 在纯液支撑上定义随可用质量单调递增的谱界 T(M)。先用步首质量给试算时长，
            // 再用该时长内可进入本格的点体积收紧质量下界。只依赖规范行与全域共同速度界。
            const double full=grid_.rectilinear()?grid_.model.liquid.rho*grid_.area(c):grid_.model.liquid.rho*grid_.h*grid_.h;
            const auto bound=[&](double area) {
                const double mass=full*area;
                if(!mean)return 1./(1./minimumTime+loading/mass);
                if(energy)return energyLimit(mass,weight);
                // 极小正权重仍可参与。质量比过大时使用相反的比值，避免构造无穷大的商。
                return minimumTime*(mass>weight?
                    (std::log(mass)-std::log(weight))+std::log1p(weight/mass):std::log1p(mass/weight));
            };
            if(!(full>0. && std::isfinite(full) && (!mean || (weight>0. && std::isfinite(weight))))) {
                valid=false;
            } else {
                const double old=volume_->old[c];
                double initial=bound(1.-old);
                if(longitudinal) {
                    if(!(old>0. && old<1.)) {valid=false;continue;}
                    initial=std::min(initial,volumeTime(old));
                }
                const double trial=(energy || longitudinal)?std::min(initial,maximum):initial;
                const double growth=volume_->maxSweepSpeed(c)*(trial/grid_.h);
                const double upper=std::min(volume_->maxOccupancy(c),volume_->old[c]+growth);
                double limit=bound(1.-upper);
                if(longitudinal)limit=std::min(limit,volumeTime(upper));
                valid=valid && initial>0. && std::isfinite(initial) && std::isfinite(growth) &&
                      growth>=0. && limit>0. && std::isfinite(limit);
                rowLimit=std::min(rowLimit,limit);
            }
        }
        if(!mean) {
            balance_.fluidWork+=velocity[c]*f[0]+velocity[grid_.total+c]*f[1];
            balance_.fluidTorque+=grid_.x[c]*f[1]-grid_.y[c]*f[0];
        }
    }
    // 新密度在步长选择时未知。以最轻纯相质量给网格反馈率取上界，同一个全局最小值也覆盖空分区。
    // 本闭合将球的浮力视为相间交换。液体另受 +rho_l beta g，在动量预测时按已沉积占位精确施加。
    const double liquid=grid_.model.liquid.rho*(volume_?1.-volume_->maximum:1.);
    const double minMass=std::min(liquid,grid_.model.gas.rho)*grid_.h*grid_.h;
    const double inverse=1./minimumTime+largest/minMass;
    for(int d=0;d<2;++d)
        valid=valid && std::isfinite(balance_.drag[d]) && std::isfinite(balance_.weight[d]);
    grid_.require(valid && std::isfinite(minMass) && minMass>0. && std::isfinite(inverse) && inverse>0. && std::isfinite(balance_.dissipation)
                  && std::isfinite(balance_.fluidWork) && std::isfinite(balance_.pointWork)
                  && std::isfinite(balance_.fluidTorque) && std::isfinite(balance_.pointTorque),
                  "Inconsistent drag reaction: invalid rate, duplicate (cell, ID), or contribution outside canonical owner");
    if(localBound)return rowLimit;
    if(!mean)return 1./inverse;
    // 对冻结问题的纯阻力交换限谱。每条记录的端点响应 <= 1-exp(-dt/minimumTime)。
    // 与局部界共用同一个模态条件。默认不反号，动能界允许负的放大因子。
    // 排液支撑已要求保持纯液，载体最小质量可用液体的剩余容量。
    const double available=(volume_?liquid*grid_.h*grid_.h:minMass);
    // 没有受力行的进程不贡献有限松弛上限，但仍参与外层的统一最小值。
    double limit=largestMass>0.?
        (energy?energyLimit(available,largestMass):minimumTime*std::log1p(available/largestMass)):
        std::numeric_limits<double>::infinity();
    if(longitudinal && largestMass>0.)limit=std::min(limit,volumeTime(volume_->maximum));
    grid_.require(std::isfinite(largestMass) && limit>0. && (largestMass==0. || std::isfinite(limit)),
                  "Frozen drag exchange needs a positive representable mass-loading time bound");
    return limit;
}

void PlanarParticles::freezeResponse(const Array& velocity,double dt) {
    // 位置、速度、冲量和功率必须使用同一段局部解析解。旧记录保留到统一物理提交。
    bool valid=rates_.size()==current_.size() && dt>0. && std::isfinite(dt);
    responses_.resize(current_.size());
    const auto& gravity=grid_.model.gravity;
    try {
        for(std::size_t k=0;valid && k<current_.size();++k) {
            const auto& p=current_[k];
            const auto& rate=rates_[k];
            const auto q=Math::linearRelaxation(dt/rate.tau);
            auto& result=responses_[k];
            Pair f{};
            for(int d=0;d<2;++d) {
                const double body=rate.reduced*gravity[d];
                const double accel=rate.drag[d]+body;
                const double increment=rate.tau*accel;
                result.driftVelocity[d]=p.v[d]+q.complement*increment;
                result.velocityChange[d]=q.decayLoss*increment;
                valid=valid && std::isfinite(result.driftVelocity[d]) && std::isfinite(result.velocityChange[d]);
                if(reaction_) {
                    const double drag=q.mean*rate.drag[d]-q.complement*body;
                    const double mass=lineMass(p);
                    f[d]=mass*drag;
                    balance_.drag[d]+=f[d];
                    // 阻力与球速负相关。区间平均的功率要计入指数响应的方差，不能只乘两个均值。
                    const double covariance=mass*rate.tau*q.variance*accel*accel;
                    balance_.pointWork+=f[d]*result.driftVelocity[d]-covariance;
                    balance_.dissipation+=f[d]*(rate.tau*drag)+covariance;
                }
            }
            if(reaction_)balance_.pointTorque+=p.x[0]*f[1]-p.x[1]*f[0];
        }
        if(reaction_) {
            // 力的离散转置固定在旧位置，各条贡献先算自己的时间积分再相加。已按格与 ID 排序。
            const auto& parts=reaction_->contributions;
            std::size_t index=0;
            for(auto& row:reaction_->forces) {
                const int c=row.cell;
                if(index==parts.size() || parts[index].cell!=c) {valid=false;break;}
                Pair f{};
                do {
                    const auto& entry=parts[index++];
                    const auto q=Math::linearRelaxation(dt/entry.tau);
                    for(int d=0;d<2;++d) {
                        const double body=entry.reduced*gravity[d];
                        f[d]+=q.mean*entry.force[d]+q.complement*entry.weightedMass*body;
                    }
                } while(index<parts.size() && parts[index].cell==c);
                row.value=f;
                balance_.fluidWork+=velocity[c]*f[0]+velocity[grid_.total+c]*f[1];
                balance_.fluidTorque+=grid_.x[c]*f[1]-grid_.y[c]*f[0];
                valid=valid && std::isfinite(f[0]) && std::isfinite(f[1]);
            }
            valid=valid && index==parts.size() && std::isfinite(balance_.drag[0]) && std::isfinite(balance_.drag[1])
                && std::isfinite(balance_.dissipation) && std::isfinite(balance_.fluidWork) && std::isfinite(balance_.pointWork)
                && std::isfinite(balance_.fluidTorque) && std::isfinite(balance_.pointTorque);
        }
    } catch(const std::range_error&) {valid=false;}
      catch(const std::invalid_argument&) {valid=false;}
    // 计算段不含通信。任一分区的时间矩不可表示时，所有参与者在同一个就绪点退出。
    grid_.require(valid,"Frozen Stokes response needs paired old samples and target rows, positive representable "
                        "dt/tau and relaxation moments, finite endpoints, mean drag, torque and power");
}

} // namespace SF::SolverAlgorithm
