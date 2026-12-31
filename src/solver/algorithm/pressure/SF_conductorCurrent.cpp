/// @file SF_conductorCurrent.cpp
/// @brief 在三向正交均匀格上消去面电势，以同一离散电流闭合端功、接触损耗、体焦耳热和洛伦兹力功。
#include "SF_conductorCurrent.h"
#include "core/config/types/SF_electric.h"
#include "core/interfaces/SF_log.h"
#include "methods/math/SF_phaseMixture.h"
#include "core/state/SF_stateBundle.h"
#include "methods/math/discrete/SF_ohmicFace.h"
#include "methods/math/frame/SF_vector.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace SF::SolverAlgorithm {
namespace {
using Widths=std::array<double,3>;
using Array=std::vector<double>;
using Math::Vector3;
using Electric=FDM::ElectricInput;

// 固定导体保持原有求和列及次序。相流的对面速度分账追加在可选的六列接触损耗之后。
enum {Left,Right,Bottom,Top,Front,Back,Power,Joule,Mechanical,ForceX,ForceY,ForceZ,Contact};
enum {FixedWork,FreeWork,CellWork,FreeX,FreeY,FreeZ,WorkCount};
int workOffset(const Electric& input) {return Contact+(input.contactResistance?6:0);}
Vector3 vectorAt(const Array& values,std::size_t n,int c) {
    return {values[c],values[n+c],values[2*n+c]};
}

void require(FDM::IExecutionRuntime& runtime,bool valid,const char* message) {
    if(runtime.globalMinimum(valid?1.:0.)<.5)throw std::runtime_error(message);
}

double voltageOrigin(FDM::IExecutionRuntime& runtime,const Electric& input,bool prescribed) {
    const auto electrode=std::find_if(input.potential.begin(),input.potential.end(),[](const auto& v){return bool(v);});
    const bool grounded=electrode!=input.potential.end();
    if(prescribed) {
        require(runtime,input.conductor && !input.spatialField && grounded==(input.referenceCell<0),
                "Conductor current requires prescribed bulk properties and a reference cell exactly when no potential is prescribed.");
    } else {
        require(runtime,!input.conductor && input.spatialField && !input.magneticZGradient &&
                        (!input.dispersed || (*input.dispersed>=0. && std::isfinite(*input.dispersed))) &&
                        input.liquid>=0. && input.gas>=0. && std::isfinite(input.liquid) && std::isfinite(input.gas) &&
                        grounded==(input.referenceCell<0),
                "3D carrier current requires finite nonnegative conductivities for each material, one imposed vector B and a reference cell exactly when no potential is prescribed.");
    }
    return grounded?**electrode:input.referenceValue;
}

Widths relativeSpacing(const CartesianBox& grid) {
    Widths ratios=grid.width;
    for(double& h:ratios)h/=grid.h0;
    return ratios;
}

// 这里只形成电流密度的已知项和对电压差的响应。切向面积由投影逐行计入。
template<class Emf>
double project(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const Electric& input,
               const CartesianBox& grid,const Array& sigma,const Emf& emf,double origin,
               Pressure::FaceProjection& projection,Pressure::FaceProjection::ElectricalRegions& regions,
               bool rebuild,Array& phi,Array& flux,Array& predicted) {
    Array response(3*sigma.size());
    bool valid=true;
    for(const auto& face:projection.faces()) {
        const int d=face.axis;
        Math::OhmicFace term;
        if(face.exterior) {
            const int side=grid.patch(mesh,face.interior(),d,face.exterior);
            const auto& voltage=input.potential[side];
            if(const auto& current=input.normalCurrent[side]) {
                // 外向法通量直接进入电荷行，不在外侧再装一个定电势响应。
                predicted[face.slot]=face.exterior*(*current);
                valid=valid && (*current==0. || sigma[face.interior()]>0.);
                continue;
            }
            if(!voltage || sigma[face.interior()]==0.) {
                // 绝缘直接指定 J_n=0，包括有动生电压时。重用的预测列不能残留上次的格心电流。
                predicted[face.slot]=0.;
                continue;
            }
            const int c=face.interior();
            term=Math::electrodeOhmicFace(sigma[c],grid.width[d],emf(c,d),
                                          face.exterior,*voltage-origin,
                                          input.contactResistance?(*input.contactResistance)[side]:0.);
        } else {
            const double l=sigma[face.lower],r=sigma[face.upper];
            if(l==0. || r==0.) {
                // 任一半格断路，运动电场也不能驱动跨绝缘面的电流。响应列本次已零初始化。
                predicted[face.slot]=0.;
                continue;
            }
            if(!(l>0. && r>0.)){valid=false;continue;}
            term=Math::equalOhmicFace(l,r,grid.width[d],emf(face.lower,d),emf(face.upper,d));
        }
        predicted[face.slot]=term.predicted;
        response[face.slot]=term.response;
        valid=valid && term.response>0. && std::isfinite(term.response) && std::isfinite(term.predicted);
    }
    require(runtime,valid,"Conductor face needs a representable electrical response and positive conductivity at each nonzero fixedCurrentDensity face.");
    runtime.synchronizeTransient({
        State::workspaceView("conductor.predicted",block,mesh,predicted,3,
                             State::ExchangeKind::CanonicalFaceFlux,State::FieldLocation::Face),
        State::workspaceView("conductor.response",block,mesh,response,3,
                             State::ExchangeKind::CanonicalFaceCoefficient,State::FieldLocation::Face)});
    if(rebuild)projection.anchorConductors(sigma,response,regions,input.weightedReference(),{},
                                           input.drivenCurrent()?&predicted:nullptr);
    return projection.solve(predicted,response,phi,flux,{},std::nullopt,regions.rows)/grid.h0;
}
} // namespace

SpatialCurrent::SpatialCurrent(Field& mesh,int block,FDM::IExecutionRuntime& runtime,
                               const Electric& input,const CartesianBox& grid,double origin,State::ExchangeKind copy)
    :mesh_(mesh),block_(block),runtime_(runtime),input_(input),grid_(grid),n_(mesh.TotalSize()),origin_(origin),
     projection_(mesh,block,runtime,grid.owned,input.linear,LinearAlgebra::GlobalDofSpace::ElectricPotential,
                 input.referenceCell,0.,relativeSpacing(grid),0,copy,grid.active.empty()?nullptr:&grid.active),sigma_(n_),phi_(n_),
     sums_(workOffset(input)) {
    for(int c:grid_.owned)phi_[c]=input.initial-origin_;
}

SpatialCurrent::SpatialCurrent(Field& mesh,int block,FDM::IExecutionRuntime& runtime,
                               const Electric& input,const CartesianBox& grid)
    :SpatialCurrent(mesh,block,runtime,input,grid,voltageOrigin(runtime,input,false),State::ExchangeKind::BoxState) {
    if(input.carrierVelocity==Electric::Velocity::OppositeFaces) {
        pairedVelocity_.resize(3*n_);
        sums_.resize(workOffset(input)+WorkCount);
    }
    if(input.selfField && input.selfField->iteration) {
        // 常矢势初猜的旋度为零。后续物理步从最近收敛的同一网格自场开始。
        trial_.resize(3*n_);
        sums_.push_back(0.); // 末列单列记录动生电压使用的场与安培解之差所做的功。
    }
    const auto& b=*input.spatialField;
    const double strength=std::hypot(b[0],b[1],b[2]);
    const bool motion=input.law==Electric::Law::Inductionless;
    const double sigma=std::max({input.liquid,input.gas,input.dispersed.value_or(0.)});
    if(motion)damping_=sigma*strength*strength;
    require(runtime,std::isfinite(strength) && (!motion || strength==0. || sigma==0. || (damping_>0. && std::isfinite(damping_))),
            "3D current requires a finite imposed magnetic field and a representable inductionless damping coefficient.");
}

const SpatialCurrent::Array& SpatialCurrent::projectInlet(const Array& alpha,const Array* occupied,Array& predicted) {
    if(pending_ || inlet_ || input_.conductor || input_.law!=Electric::Law::Electrostatic)
        throw std::logic_error("Electrode supply requires one fresh electrostatic fluid solve before pressure");
    require(runtime_,alpha.size()==n_ && bool(occupied)==bool(input_.dispersed) && (!occupied || occupied->size()==n_),
            "Electrode supply needs the transported gas and any point volume on the electric grid");
    ready_=false;
    inlet_.emplace(MaterialState{alpha,occupied});
    assemble(&alpha,occupied,nullptr,predicted);
    return flux_;
}

void SpatialCurrent::solve(const Array& alpha,const Array& u,const Array& speed,int step,double time,
                           const std::array<bool,6>& fixedNormal,const Array* occupied) {
    ready_=false;
    if(pending_)throw std::logic_error("A new current cannot replace a pending total-field endpoint");
    require(runtime_,alpha.size()==n_ && u.size()==3*n_ && speed.size()==3*n_ && std::isfinite(time) &&
            bool(occupied)==bool(input_.dispersed) && (!occupied || occupied->size()==n_),
            "3D current needs endpoint fractions matching all configured materials, cell and face speeds and finite time.");
    const Flow flow{alpha,u,speed,fixedNormal,occupied};
    evaluate(&flow);
    step_=step;
    time_=time;
}

Vector3 SpatialCurrent::carrier(const Flow* flow,int cell) const {
    if(flow)return vectorAt(pairedVelocity_.empty()?flow->cells:pairedVelocity_,n_,cell);
    return input_.law==Electric::Law::Inductionless?Math::vectorFromArray(input_.conductor->velocity):Vector3{};
}

State::DistributedFieldView SpatialCurrent::column(const char* name,Array& data,int components) const {
    auto view=State::workspaceView(name,block_,mesh_,data,components,
                              input_.conductor?State::ExchangeKind::State:State::ExchangeKind::BoxState);
    if(!input_.conductor)view.boxDepth=1;
    return view;
}

bool SpatialCurrent::gatherVelocity(int cell,const Array& speed) {
    bool valid=true;
    for(int d=0;d<3;++d) {
        const auto f=d*n_+cell;
        pairedVelocity_[f]=.5*speed[f-grid_.stride[d]]+.5*speed[f];
        valid=valid && std::isfinite(pairedVelocity_[f]);
    }
    return valid;
}

void SpatialCurrent::evaluate(const Flow* flow) {
    if(inlet_) {
        if(!flow || &inlet_->alpha!=&flow->alpha || inlet_->occupied!=flow->occupied)
            throw std::logic_error("Electrode power closure needs the same endpoint fractions as the inlet potential");
        // 电势已解，只有对面速度的力功配对需要等待压力校正。此处不能重解或再次施加电流。
        if(!pairedVelocity_.empty()) {
            bool valid=true;
            for(int c:grid_.owned)valid=gatherVelocity(c,flow->speed) && valid;
            require(runtime_,valid,"Electrode work requires finite projected carrier faces");
            runtime_.synchronizeTransient({column("electric.velocity",pairedVelocity_,3)});
        }
        inlet_.reset();
    } else assemble(flow?&flow->alpha:nullptr,flow?flow->occupied:nullptr,flow,products_);
    if(input_.totalField())pending_.emplace(*flow);
    else balance(flow,nullptr);
}

void SpatialCurrent::assemble(const Array* alpha,const Array* occupied,const Flow* flow,Array& predicted) {
    minimum_=std::numeric_limits<double>::infinity();
    maximum_=0.;
    bool valid=std::isfinite(input_.initial-origin_);
    const bool paired=flow && !pairedVelocity_.empty();
    const auto& material=input_.conductor;
    const bool variable=alpha && input_.insulatingPhase();
    bool changed=variable && regions_.builds==0;
    if(alpha) {
        for(int c:grid_.owned) {
            const double a=(*alpha)[c],b=occupied?(*occupied)[c]:0.;
            const double s=occupied?Math::phaseBlend(1.,a,input_.liquid,input_.gas,b,*input_.dispersed):
                                    Math::phaseBlend(1.,a,input_.liquid,input_.gas);
            // 先按材料与正体积判定，再核对混合值。数值下溢为零不能切断一条物理导电支路。
            const bool insulating=variable && (1.-a==b || input_.liquid==0.) && (a==0. || input_.gas==0.) &&
                (b==0. || *input_.dispersed==0.);
            valid=valid && a>=0. && b>=0. && 1.-a>=b && std::isfinite(s) && (insulating?s==0.:s>0.);
            if(variable && ((sigma_[c]==0.)!=insulating ||
                            (regions_.tracksWeights && sigma_[c]!=s)))changed=true;
            minimum_=std::min(minimum_,s);
            maximum_=std::max(maximum_,s);
            sigma_[c]=s;
            if(paired)valid=gatherVelocity(c,flow->speed) && valid;
        }
    } else {
        const auto [gx,gy,gz]=material->conductivityGradient;
        for(int c:grid_.owned) {
            int i,j,k;
            mesh_.getIJK(c,i,j,k);
            const double s=std::fma(gz,mesh_.Z(i,j,k),std::fma(gy,mesh_.Y(i,j,k),
                           std::fma(gx,mesh_.X(i,j,k),material->conductivity)));
            valid=valid && s>0. && std::isfinite(s);
            minimum_=std::min(minimum_,s);
            maximum_=std::max(maximum_,s);
            sigma_[c]=s;
        }
    }
    // 材料范围、局部失效和连通片重建均已就绪。末列用 2 使失效优先于重建。
    Array limits{-minimum_,maximum_,!valid?2.:changed?1.:0.};
    runtime_.globalMaximum(limits);
    if(limits[2]==2.) {
        if(variable)throw std::runtime_error(
            "3D current needs bounded fractions, finite carrier velocity and relative initial voltage, "
            "and representable positive conductivity wherever a conducting constituent is present.");
        throw std::runtime_error(alpha?
            "3D current needs bounded gas fractions, finite relative initial voltage and carrier velocity, and positive finite mixed conductivity.":
            "Conductor current requires a finite relative initial potential and strictly positive finite cell conductivity.");
    }
    changed=limits[2]>0.;
    minimum_=-limits[0];
    maximum_=limits[1];
    // 三维流体已有一层含角的同源网格计划。给定导体仍沿用原有单列状态交换。
    if(paired)runtime_.synchronizeTransient({column("conductor.sigma",sigma_,1),
                                            column("electric.velocity",pairedVelocity_,3)});
    else runtime_.synchronizeTransient({column("conductor.sigma",sigma_,1)});

    projectCurrent(flow,changed,predicted);
}

// 固定点内只变动生电压和电势。相量、端点本征速度、混合电导与浮置区域在本次循环中不变。
void SpatialCurrent::projectCurrent(const Flow* flow,bool changed,Array& predicted) {
    const bool motion=input_.law==Electric::Law::Inductionless;
    const Vector3 b=Math::vectorFromArray(input_.conductor?input_.conductor->magneticField:*input_.spatialField);
    const Vector3 uniformEmf=input_.conductor?Math::cross(carrier(nullptr,0),b):Vector3{};
    const auto emf=[&](int c,int d) {
        if(!motion)return 0.;
        if(!flow)return uniformEmf[d];
        const auto field=trial_.empty()?b:b+vectorAt(trial_,n_,c);
        return Math::cross(carrier(flow,c),field)[d];
    };
    // 端点电流若先于动量预测求得，步首力仍在 products_。此时由调用方借出相扫掠已用完的三列。
    // 常规电流操作已消费旧力，直接将 products_ 的前三列用作面预测。
    products_.reserve(7*n_);
    predicted.resize(3*n_);
    divergence_=project(mesh_,block_,runtime_,input_,grid_,sigma_,emf,origin_,projection_,regions_,changed,
                        phi_,flux_,predicted);
}

void SpatialCurrent::completeMagnetic(SpatialMagnetic& magnetic) {
    if(!input_.selfField || input_.totalField()!=bool(pending_) || (!pending_ && !ready_))
        throw std::logic_error("Ampere balance needs the corresponding charge prediction and magnetic coupling");
    iterations_=0;
    const auto& scheme=input_.selfField->iteration;
    for(;;) {
        magnetic.solve(flux_);
        ++iterations_;
        if(!scheme)break; // 单向输出或不含动生电压的静电闭合只需一次安培解。

        // 比较未松弛的映射缺陷，不能用松弛后的微小位移宣称已收敛。
        Array norms(3);
        for(int c:grid_.owned)for(int d=0;d<3;++d) {
            const double b=magnetic.induction(c,d);
            const double change=std::abs(b-trial_[d*n_+c]);
            if(!std::isfinite(change))norms[2]=1.;
            norms[0]=std::max(norms[0],change);
            norms[1]=std::max(norms[1],std::abs(b));
        }
        runtime_.globalMaximum(norms);
        residual_=norms[0];
        scale_=norms[1];
        const double tolerance=scheme->absoluteTolerance+scheme->relativeTolerance*scale_;
        if(norms[2]!=0. || !std::isfinite(tolerance))
            throw std::runtime_error("Non-finite total-field residual or tolerance in 3D magnetic.selfField");
        if(residual_<=tolerance)break;
        if(iterations_==scheme->maxIterations) {
            std::ostringstream s;
            s<<std::setprecision(17)<<"3D magnetic.selfField did not converge at step="<<step_<<" time="<<time_
             <<" iterations="<<iterations_<<" residual_T="<<residual_<<" tolerance_T="<<tolerance
             <<" selfFieldScale_T="<<scale_<<". The electromagnetic endpoint was not accepted.";
            throw std::runtime_error(s.str());
        }
        bool valid=true;
        for(int c:grid_.owned)for(int d=0;d<3;++d) {
            double& value=trial_[d*n_+c];
            const double next=magnetic.induction(c,d);
            value=scheme->relaxation==1.?next:std::fma(scheme->relaxation,next-value,value);
            valid=valid && std::isfinite(value);
        }
        require(runtime_,valid,"3D motional current needs finite relaxed magnetic induction");
        runtime_.synchronizeTransient({column("magnetic.trial",trial_,3)});
        projectCurrent(&*pending_,false,products_);
    }
    if(!pending_)return;
    balance(&*pending_,&magnetic);
    pending_.reset();
    if(scheme) {
        // 保存收敛后的初猜。电流和功必须先使用本轮的旧猜值完成误差分账。
        for(int c:grid_.owned)for(int d=0;d<3;++d)trial_[d*n_+c]=magnetic.induction(c,d);
        runtime_.synchronizeTransient({column("magnetic.trial",trial_,3)});
    }
}

void SpatialCurrent::balance(const Flow* flow,const SpatialMagnetic* feedback) {
    const bool paired=!pairedVelocity_.empty(),motion=input_.law==Electric::Law::Inductionless;
    const Vector3 b=Math::vectorFromArray(flow?*input_.spatialField:input_.conductor->magneticField);
    const double conductivity=std::max({input_.liquid,input_.gas,input_.dispersed.value_or(0.)});
    if(feedback && motion)damping_=0.;
    bool valid=true;
    products_.resize(7*n_);

    // 功率和力只累计规范格，电源只累计规范外面。先求每份半电阻的耗散，再向格心汇总。
    std::fill(sums_.begin(),sums_.end(),0.);
    const int work=workOffset(input_);
    maxForce_=0.;
    for(int c:projection_.ownedCells()) {
        Vector3 j;
        double q=0.;
        for(int d=0;d<3;++d) {
            const auto f=d*n_+c;
            const double lo=flux_[f-grid_.stride[d]],hi=flux_[f];
            valid=Math::ohmicPair(lo,hi,sigma_[c],j[d],q) && valid;
        }
        Vector3 field=b;
        if(feedback) {
            for(int d=0;d<3;++d)field[d]+=feedback->induction(c,d);
            if(motion) {
                const double strength=std::hypot(field.x,field.y,field.z);
                const double rate=conductivity*strength*strength;
                valid=valid && std::isfinite(strength) && std::isfinite(rate) &&
                    (strength==0. || conductivity==0. || rate>0.);
                damping_=std::max(damping_,rate);
                // 以分开的自场作差，避免大外场吞掉小修正。该项仅核算有限迭代的动生功差。
                const auto db=vectorAt(trial_,n_,c)-Vector3{feedback->induction(c,0),feedback->induction(c,1),feedback->induction(c,2)};
                sums_.back()+=grid_.volume*Math::dot(carrier(flow,c),Math::cross(j,db));
            }
        }
        const Vector3 force=Math::cross(j,field);
        for(int d=0;d<3;++d) {
            products_[d*n_+c]=j[d];
            products_[(3+d)*n_+c]=force[d];
            sums_[ForceX+d]+=grid_.volume*force[d];
        }
        products_[6*n_+c]=q;
        sums_[Joule]+=grid_.volume*q;
        sums_[Mechanical]+=grid_.volume*Math::dot(carrier(flow,c),force);
        valid=valid && std::isfinite(phi_[c]+origin_) && std::isfinite(q);
        if(flow) {
            const double magnitude=std::abs(force.x)+std::abs(force.y)+std::abs(force.z);
            valid=valid && std::isfinite(magnitude);
            maxForce_=std::max(maxForce_,magnitude);
        }
        if(paired) {
            // 对面速度的转置把每个力分量各分一半给相对两面。掩码内壁也有固定法速。
            sums_[work+CellWork]+=grid_.volume*Math::dot(vectorAt(flow->cells,n_,c),force);
            for(int d=0;d<3;++d) {
                const double half=.5*grid_.volume*force[d];
                for(int s=0;s<2;++s) {
                    const int sign=s?1:-1;
                    const bool fixed=!grid_.active[c+sign*grid_.stride[d]] &&
                        flow->fixedNormal[grid_.patch(mesh_,c,d,sign)];
                    const auto f=d*n_+c-(s?0:grid_.stride[d]);
                    sums_[work+(fixed?FixedWork:FreeWork)]+=half*flow->speed[f];
                    if(!fixed)sums_[work+FreeX+d]+=half;
                }
            }
        }
    }
    for(const auto& face:projection_.faces())if(face.exterior) {
        const int side=grid_.patch(mesh_,face.interior(),face.axis,face.exterior);
        const double outward=face.exterior*grid_.area[face.axis]*flux_[face.slot];
        sums_[side]+=outward;
        if(input_.potential[side] || input_.normalCurrent[side]) {
            if(input_.potential[side])sums_[Power]-=outward*(*input_.potential[side]-origin_);
            else if(*input_.normalCurrent[side]!=0.) {
                // 反求源端电势必须使用投影时的动生电压，包含尚未更新的自场初猜。
                const int c=face.interior(),d=face.axis;
                const auto field=trial_.empty()?b:b+vectorAt(trial_,n_,c);
                const double emf=motion?Math::cross(carrier(flow,c),field)[d]:0.;
                const double j=face.exterior*flux_[face.slot];
                const double terminal=Math::currentTerminalVoltage(phi_[c],sigma_[c],grid_.width[d],emf,face.exterior,
                    j,input_.contactResistance?(*input_.contactResistance)[side]:0.);
                valid=valid && j==*input_.normalCurrent[side] && std::isfinite(terminal) && outward!=0.;
                sums_[Power]-=outward*terminal;
            } else valid=valid && outward==0.;
            if(input_.contactResistance) {
                // 同一电极上 Jn 可随位置变化。先求每个面的 R Jn × Iout，再对面积积分求和。
                const double drop=(*input_.contactResistance)[side]*(face.exterior*flux_[face.slot]);
                sums_[Contact+side]+=drop*outward;
            }
        }
        else valid=valid && outward==0.;
    }
    // 局部检查与规范面、格心积分走同一次 SUM。其余检查只依赖各区相同的全局列。
    valid=runtime_.globalSumWithValidity(sums_,valid && std::isfinite(grid_.volume*double(grid_.count)) &&
                                       std::isfinite(divergence_));
    lagPower_=trial_.empty()?0.:sums_.back();
    net_=std::accumulate(sums_.begin(),sums_.begin()+Power,0.);
    contact_=std::accumulate(sums_.begin()+Contact,sums_.begin()+work,0.);
    // 静电闭合不含 U × B，机械功只作流体载荷诊断，不属于这一电压方程的功率恒等式。
    defect_=sums_[Power]-sums_[Joule]-(motion?sums_[Mechanical]:0.)-contact_;
    for(double value:sums_)valid=valid && std::isfinite(value);
    if(!valid || !std::isfinite(net_) || !std::isfinite(defect_))
        throw std::runtime_error("Invalid conductor current, insulating flux, field, volume, force, contact or electric power integral.");
    runtime_.synchronizeTransient({column("conductor.products",products_,7)});
    ready_=true;
}

const SpatialCurrent::Array& SpatialCurrent::faceCurrent() const {
    if(!ready_)throw std::logic_error("3D Ampere balance requires canonical face currents from an accepted electric solve.");
    return flux_;
}

double SpatialCurrent::force(int cell,int axis) const {
    const bool held=inlet_ && products_.size()==7*n_;
    if((!ready_ && !held) || std::size_t(cell)>=n_ || axis<0 || axis>2)
        throw std::logic_error("3D Lorentz force requires a solved current and valid cell and axis.");
    return products_[(3+axis)*n_+cell];
}

double SpatialCurrent::heating(int cell) const {
    if(!ready_ || std::size_t(cell)>=n_)
        throw std::logic_error("3D bulk Joule power requires a solved current and valid cell.");
    return products_[6*n_+cell];
}

double SpatialCurrent::stepLimit(double cfl,double maximum,double minimumDensity) const {
    if(!ready_)throw std::logic_error("3D electromagnetic step limit requires the accepted current.");
    // 限制载荷在半加速位移中的贡献。动生项另取最小密度与最大相电导给出的磁阻尼时间尺度。
    double dt=maximum;
    if(maxForce_>0.)dt=std::min(dt,std::sqrt(2.*cfl*grid_.h0*minimumDensity/maxForce_));
    if(damping_>0.)dt=std::min(dt,cfl/(damping_/minimumDensity));
    return dt;
}

void SpatialCurrent::publish(State::StateBundle& state) const {
    if(!ready_)throw std::logic_error("3D electric fields require a solved endpoint before publication.");
    const auto& material=input_.conductor;
    const auto& b=material?material->magneticField:*input_.spatialField;
    const bool paired=!pairedVelocity_.empty();
    const bool writeVelocity=material?input_.law==Electric::Law::Inductionless:paired;
    // 结果均通过已登记的视图发布。对面速度先于它所驱动的电流标记，避免把同代电流判作过期。
    const auto view=[&](const char* name,int components)->State::DistributedFieldView* {
        for(auto* v:state.distributed.select(name,State::HaloSyncStage::None))
            if(v->blockId==block_ && v->geometry==&mesh_ && v->location==State::FieldLocation::Cell &&
               v->components==components && v->write)return v;
        return nullptr;
    };
    auto* potential=view("electricPotential",1);
    auto* conductivity=view("electricalConductivity",1);
    auto* magnetic=view("magneticInduction",3);
    auto* current=view("currentDensity",3);
    auto* lorentz=view("lorentzForce",3);
    auto* heat=view("jouleHeating",1);
    auto* carrier=writeVelocity?view("electricVelocity",3):nullptr;
    require(runtime_,potential && conductivity && magnetic && current && lorentz && heat && (!writeVelocity || carrier),
            material?"Steady conductor output needs matching scalar or three-component registered cell views for this block.":
                     "3D carrier current needs matching scalar or three-component registered cell views for this block.");
    for(int c:grid_.local) {
        potential->write(c,0,phi_[c]+origin_);
        conductivity->write(c,0,sigma_[c]);
        heat->write(c,0,heating(c));
        for(int d=0;d<3;++d) {
            magnetic->write(c,d,b[d]);
            current->write(c,d,products_[d*n_+c]);
            lorentz->write(c,d,products_[(3+d)*n_+c]);
            if(carrier)carrier->write(c,d,material?material->velocity[d]:pairedVelocity_[d*n_+c]);
        }
    }
    for(auto* output:{potential,conductivity,magnetic,carrier,current,heat,lorentz})
        if(output)state.distributed.markModified(output->name,block_);

    if(SF::logFromThisProcess()) {
        const auto& sums=sums_;
        std::ostringstream s;
        s<<std::setprecision(17);
        if(!material)s<<"step="<<step_<<" time="<<time_<<" ";
        s<<"cells="<<grid_.count<<" volume="<<grid_.volume*double(grid_.count)
         <<" dx="<<grid_.width[0]<<" dy="<<grid_.width[1]<<" dz="<<grid_.width[2]
         <<" minConductivity="<<minimum_<<" maxConductivity="<<maximum_
         <<" maxDivJ="<<divergence_<<" potentialIterations="<<projection_.iterations()
         <<" solverResidual="<<projection_.solverResidual();
        if(const auto rounded=projection_.roundedResidual())s<<" roundedResidual="<<*rounded;
        s<<" netCurrent="<<net_<<" left="<<sums[Left]<<" right="<<sums[Right]
         <<" bottom="<<sums[Bottom]<<" top="<<sums[Top]<<" front="<<sums[Front]<<" back="<<sums[Back]
         <<" electricPower="<<sums[Power]<<" joulePower="<<sums[Joule]<<" mechanicalPower="<<sums[Mechanical]
         <<" powerDefect="<<defect_<<" forceX="<<sums[ForceX]<<" forceY="<<sums[ForceY]<<" forceZ="<<sums[ForceZ];
        if(input_.contactResistance)
            s<<" contactPower="<<contact_<<" contactLeft="<<sums[Contact+Left]<<" contactRight="<<sums[Contact+Right]
             <<" contactBottom="<<sums[Contact+Bottom]<<" contactTop="<<sums[Contact+Top]
             <<" contactFront="<<sums[Contact+Front]<<" contactBack="<<sums[Contact+Back];
        if(paired) {
            const int work=workOffset(input_);
            s<<" fixedVelocityPower="<<sums[work+FixedWork]<<" freeVelocityPower="<<sums[work+FreeWork]
             <<" cellPower="<<sums[work+CellWork]<<" freeForceX="<<sums[work+FreeX]
             <<" freeForceY="<<sums[work+FreeY]<<" freeForceZ="<<sums[work+FreeZ];
        }
        if(input_.totalField())s<<" totalField=1 magneticIterations="<<iterations_;
        if(!trial_.empty())
            s<<" selfFieldResidual="<<residual_<<" selfFieldScale="<<scale_
             <<" iterationPower="<<lagPower_<<" resolvedPowerDefect="<<defect_-lagPower_;
        if(!regions_.rows.empty())
            s<<" insulatingCells="<<regions_.inactive<<" floatingReferences="<<regions_.floating
             <<" regionBuilds="<<regions_.builds<<" potentialDatum="<<origin_;
        projection_.writeEquationTransfers(s);
        SF::broadcast(material?"Conductor ":"Electric3D ",s.str());
    }
}

void solveConductorCurrent(Field& mesh,int block,FDM::IExecutionRuntime& runtime,
                           const Electric& input,State::StateBundle& state,ConductorFaces* accepted) {
    const double origin=voltageOrigin(runtime,input,true);
    ConductorFaces grid{cartesianBox(mesh,block,runtime,accepted && input.selfField),{}};
    SpatialCurrent current(mesh,block,runtime,input,grid,origin,State::ExchangeKind::State);
    current.evaluate(nullptr);
    current.publish(state);
    if(accepted) {
        // 导热只复用几何。体焦耳热已写入物理场，不再为它保留面电流或全局格号。
        if(input.selfField)grid.current=std::move(current.flux_);
        *accepted=std::move(grid);
    }
}

} // namespace SF::SolverAlgorithm
