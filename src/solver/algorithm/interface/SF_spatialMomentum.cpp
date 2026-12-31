/// @file SF_spatialMomentum.cpp
/// @brief 以实际扫掠质量输运动量，施加对称黏性应力和共置表面力，按同一面响应投影。
#include "SF_volumeSpace.h"
#include "SF_phaseViscosity.h"
#include "methods/math/discrete/SF_cellLoops.h"
#include "methods/math/discrete/SF_counterSweep.h"
#include "methods/math/discrete/SF_faceHistory.h"
#include "methods/math/discrete/SF_traceSlope.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

namespace SF::SolverAlgorithm {
namespace {
bool fixedVelocity(FDM::InterfacePatch::Kind kind,int d,int axis) {
    using Kind=FDM::InterfacePatch::Kind;
    return kind==Kind::NoSlip || kind==Kind::Velocity || (kind==Kind::Slip && d==axis);
}
}

void SpatialVolume::advection(const Array& start,const Array& finish,const Array& u,Array& result,int from,int to) {
    // 三个将由预测器覆盖的面列暂存有向动量。开口法速沿用域内预测，回流切速依所选物理边界。
    const bool relative=model_.relativeMomentum(),linear=model_.linearUpwind();
    const bool projected=model_.projectedConvection();
    const auto& donor=projected?momentumEvaluation():u;
    const auto& oldSpeed=projected?iteration_->faceStart:speed_;
    // 线性增量依赖已消费的步首梯度、回流与边界迹。只在首轮计算，规范面保留即可。
    Array* deferred[]={&gas_,&liquid_,&integral_};
    Array* flux[]={&base_,&predicted_,&capillary_};
    bool valid=true;
    for(const auto& face:projection_.faces()) {
        const auto f=face.slot;
        const double mass=massFlux_[f];
        const int c=face.exterior?face.interior():mass>=0.?face.lower:face.upper;
        const auto* incoming=face.exterior*mass<0.?&wall(face):nullptr;
        for(int d=0;d<3;++d) {
            double wind=donor[d*n_+c];
            if(incoming && incoming->kind==Kind::Velocity)
                wind=projected && incoming->variableFeed() && d==face.axis?oldSpeed[f]:boundarySpeed(*incoming,c,d,face.axis);
            if(incoming && d!=face.axis && incoming->fixesTangent(face.exterior*oldSpeed[f]))wind=0.;
            double momentum=std::fma(mass,wind,0.);
            // 由净质量确定给体和指向面心的偏移。外边界保持其给定流入或本侧外推。
            if(linear && !face.exterior && mass!=0.) {
                const double offset=std::copysign(.5*h_,mass);
                // 非迭代路径保留既有乘加表达式。拆出独立修正列会改变一次舍入。
                if(!projected)momentum+=mass*offset*velocityGradient(u,c,d,face.axis);
                else {
                    auto& correction=(*deferred[d])[f];
                    if(iteration_->changes.empty())correction=mass*offset*velocityGradient(u,c,d,face.axis);
                    momentum+=correction;
                }
            }
            valid=valid && std::isfinite(momentum);
            (*flux[d])[f]=momentum;
            if(face.exterior)ledger_.advOut[d]+=face.exterior*momentum;
        }
    }
    require(valid,"3D momentum.predict requires finite transported face momentum");
    copyFaces({{"space.advX",*flux[0],3},{"space.advY",*flux[1],3},{"space.advZ",*flux[2],3}});
    for(int c:grid_.owned) {
        const double rho=density(finish[c],c,to);
        const double rho0=density(start[c],c,from);
        double defect=rho-rho0;
        Vec received{};
        for(int j=0;j<3;++j)for(int sign:{-1,1}) {
            const int f=slot(c,j,sign);
            defect+=sign*massFlux_[f];
            for(int d=0;d<3;++d) {
                // 使用接收格的参考速度抵消常流，可展开为守恒通量加 u_old 乘离散连续性余量。
                // 两个乘积各自舍入，常速时相减应逐位为零。余量单列记账，不覆盖实际的面质量。
                const double reference=relative?std::fma(massFlux_[f],u[d*n_+c],0.):0.;
                received[d]-=sign*((*flux[d])[f]-reference);
            }
        }
        for(int d=0;d<3;++d) {
            const int j=d*n_+c;
            if(relative) {
                ledger_.continuity[d]+=u[j]*defect;
                result[j]=u[j]+received[d]/rho;
            } else result[j]=(rho0*u[j]+received[d])/rho;
            valid=valid && std::isfinite(result[j]);
        }
    }
    require(valid,"3D momentum advection produced a non-finite speed");
    // 末段之后只读持有格，压力预测前会连同应力增量统一 COPY。
    if(to<model_.sweepSubcycles)copy({{"space.subcycleVelocity",result,3}},convectionDepth());
}

void SpatialVolume::classifyBackflow() {
    // 域外面没有第二个端点，切向共享格上的副本未必持有该面。只在规范格读面速，然后复制六位标签。
    for(int c:grid_.owned) {
        unsigned mask=0;
        for(int j=0;j<3;++j)for(int side:{-1,1})
            if(!grid_.active[c+side*grid_.stride[j]] && wall(c,j,side).fixesTangent(side*speed_[slot(c,j,side)]))
                mask|=1u<<(2*j+(side>0));
        backflow_[c]=mask;
    }
}

double SpatialVolume::velocityGradient(const Array& velocity,int c,int d,int j) const {
    const double u=velocity[d*n_+c];
    const auto difference=[&](int side) {
        const int t=c+side*grid_.stride[j];
        if(grid_.active[t])return .5*(velocity[d*n_+t]-u);
        const auto& b=wall(c,j,side);
        if(d!=j && !backflow_.empty() && (unsigned(backflow_[c])&(1u<<(2*j+(side>0)))))return -u;
        return fixedVelocity(b.kind,d,j)?boundarySpeed(b,c,d,j)-u:0.;
    };
    return (difference(1)-difference(-1))/h_;
}

void SpatialVolume::prepareRheology(const Array& a,const Array& u) {
    bool valid=true;
    for(int c:grid_.owned) {
        // 2D:D 有三个对角项和三对互为转置的横导数。纯刚体转动的反对称部分不贡献剪切率。
        const auto g=[&](int d,int j){return velocityGradient(u,c,d,j);};
        const double normal=std::hypot(std::sqrt(2.)*g(0,0),std::sqrt(2.)*g(1,1),std::sqrt(2.)*g(2,2));
        const double cross=std::hypot(g(0,1)+g(1,0),g(1,2)+g(2,1),g(0,2)+g(2,0));
        rate_[c]=std::hypot(normal,cross);
        valid=valid && std::isfinite(rate_[c]);
    }
    valid=updatePhaseViscosities(model_,grid_.owned,rate_,phaseMu_) && valid;
    for(int c:grid_.owned) {
        const double mu=phaseViscosity(c).mixture(a[c]);
        valid=valid && mu>0. && std::isfinite(mu);
    }
    require(valid,"3D regularizedPowerLaw needs finite shearRate and finite positive phase and mixture viscosities");
    copy({{"space.shearRate",rate_},{"space.phaseViscosities",phaseMu_,2}},1);
}

void SpatialVolume::stress(double dt,const Array& evaluation) {
    // 法向差用面两端速度。横导数先用格心 Gauss 梯度，再插值到同一面。速度与回流标签同代，物性版本独立。
    const Array& alpha=model_.transportedViscosity()?alpha_:old_;
    const auto viscosity=[&](int c){return phaseViscosity(c).mixture(alpha[c]);};
    Array* flux[]={&base_,&predicted_,&capillary_};
    const bool assemble=model_.viscousDiagonal() && iteration_->changes.empty();
    // 扫掠和曲率均已完成。每个轴向面只需一个法向系数及两个切分量共用的系数。
    auto& normalCoeff=target_;
    auto& shearCoeff=response_;
    bool valid=!model_.transportedViscosity() || prepareWallViscosity(alpha);
    for(const auto& face:projection_.faces()) {
        const int axis=face.axis,l=face.lower,r=face.upper;
        const auto mu=[&](bool linear) {
            if(face.exterior) {
                const int c=face.interior();
                if(!wallViscosity_.empty() && wall(face).kind==Kind::NoSlip)
                    return wallViscosity_[contactIndex_[c]][2*axis+(face.exterior>0)];
                return viscosity(c);
            }
            const double ml=viscosity(l),mr=viscosity(r);
            return linear?.5*(ml+mr):2.*ml*mr/(ml+mr);
        };
        const double normalMu=mu(model_.normalViscosity==Model::NormalViscosity::Linear);
        const double shearMu=mu(model_.interiorShear==Model::InteriorShear::Linear);
        valid=valid && normalMu>0. && shearMu>0. && std::isfinite(normalMu) && std::isfinite(shearMu);
        const auto fixed=[&](int d) {
            const auto& b=wall(face);
            return fixedVelocity(b.kind,d,axis) || (d!=axis && b.fixesTangent(face.exterior*speed_[face.slot]));
        };
        if(assemble) {
            // 对本分量求负导数。法向应变含去迹项，两个交叉导数属于其他分量。边界定值距格心半格。
            const auto factor=[&](int d){return !face.exterior?1.:fixed(d)?2.:0.;};
            normalCoeff[face.slot]=factor(axis)*(4./3.)*normalMu/h_;
            shearCoeff[face.slot]=factor((axis+1)%3)*shearMu/h_;
        }
        const auto derivative=[&](int d,int j) {
            if(!face.exterior) {
                if(j==axis)return (evaluation[d*n_+r]-evaluation[d*n_+l])/h_;
                return .5*(velocityGradient(evaluation,l,d,j)+velocityGradient(evaluation,r,d,j));
            }
            const auto& b=wall(face);
            const int c=face.interior();
            const bool prescribed=fixed(d);
            if(j==axis)return prescribed?2.*face.exterior*(boundarySpeed(b,c,d,axis)-evaluation[d*n_+c])/h_:0.;
            if(d==axis && b.variableFeed()) {
                // 不均匀产气使 d_t U_n 非零。内点、两侧棱边均用同阶三点导数。
                const int stride=grid_.stride[j];
                const auto* u=electrodeSpeed_.data()+axis*n_+c;
                if(grid_.active[c-stride] && grid_.active[c+stride])
                    return Math::traceInteriorSlope(u[-stride],u[0],u[stride],h_,h_);
                const int side=grid_.active[c+stride]?1:-1;
                const int t=side*stride;
                return Math::traceEndSlope(u[0],u[t],u[2*t],h_,h_,side);
            }
            return prescribed?0.:velocityGradient(evaluation,c,d,j);
        };
        const double div=derivative(0,0)+derivative(1,1)+derivative(2,2);
        for(int d=0;d<3;++d) {
            const double traction=d==axis?normalMu*(2.*derivative(axis,axis)-(2./3.)*div):
                                   shearMu*(derivative(d,axis)+derivative(axis,d));
            (*flux[d])[face.slot]=traction;
            if(face.exterior)ledger_.viscous[d]+=face.exterior*(dt/h_)*traction;
            valid=valid && std::isfinite(traction);
        }
    }
    require(valid,"3D symmetricCentral requires finite positive face viscosities and finite normal and tangential tractions");
    const FieldColumn tx{"space.tractionX",*flux[0],3},ty{"space.tractionY",*flux[1],3},tz{"space.tractionZ",*flux[2],3};
    if(assemble) {
        using Kind=State::ExchangeKind;
        copyFaces({tx,ty,tz,{"space.normalCoefficient",normalCoeff,3,Kind::CanonicalFaceCoefficient},
                            {"space.shearCoefficient",shearCoeff,3,Kind::CanonicalFaceCoefficient}});
        for(int c:grid_.owned) {
            // 整步净流出量除以格体积，单位与黏性对角相同。按每面流向求和，不取净散度的正部。
            double outgoing=0.;
            if(model_.projectedConvection())for(int j=0;j<3;++j)for(int side:{-1,1})
                outgoing+=std::max(0.,side*massFlux_[slot(c,j,side)]);
            for(int d=0;d<3;++d) {
                double sum=0.;
                for(int j=0;j<3;++j) {
                    const auto& k=d==j?normalCoeff:shearCoeff;
                    sum+=k[slot(c,j,1)]+k[slot(c,j,-1)];
                }
                const double value=outgoing+(dt/h_)*sum;
                iteration_->diagonal[d*n_+c]=value;
                valid=valid && std::isfinite(value) && value>=0.;
            }
        }
        require(valid,"3D pressure response requires finite nonnegative component momentum diagonals");
    } else copyFaces({tx,ty,tz});
    for(int c:grid_.owned)for(int d=0;d<3;++d) {
        const auto& t=*flux[d];
        double sum=0.;
        for(int j=0;j<3;++j)sum+=t[slot(c,j,1)]-t[slot(c,j,-1)];
        const int p=d*n_+c;
        const double rho=density(alpha_[c],c,model_.sweepSubcycles);
        const double change=(dt/h_)*sum/rho;
        inertial_[p]+=change;
        // stressDelta_ 只传递面权之差。真实格心方程仍接受全应力冲量。
        stressDelta_[p]=model_.viscousDiagonal()?change*(rho/(rho+iteration_->diagonal[p])):change;
        valid=valid && std::isfinite(inertial_[p]);
    }
    require(valid,"3D symmetricCentral produced a non-finite provisional velocity");
}

double SpatialVolume::capillaryJump(const Array& a,int l,int r) const {
    const double jump=model_.capillaryDifference(a[l],a[r]);
    if(model_.sigma==0. || jump==0.)return 0.;
    double k=.5*(kappa_[l]+kappa_[r]);
    if(model_.curvatureTransfer==Model::CurvatureTransfer::CutArea && (mixed(a[l]) || mixed(a[r]))) {
        const double rightShare=area_[r]/(area_[l]+area_[r]);
        k=(1.-rightShare)*kappa_[l]+rightShare*kappa_[r];
    }
    return model_.sigma*k*jump;
}

void SpatialVolume::balanceCirculation(const Array& a) {
    // 共享面先回到低端格，再按格复制三条正向边。只在已同步的原始压差上求三组回路。
    if(model_.usesCapillaryLoops()) {
        copyFaces({{"space.capillaryJump",capillary_,3}});
        copy({{"space.capillaryEdges",capillary_,3}},1);
    }
    const auto active=[&](int c){return grid_.active[c]!=0;};
    const auto& s=grid_.stride;
    const Math::CellLoops plane[]={{s[0],s[1]},{s[1],s[2]},{s[2],s[0]}};
    // 本阶段扫掠需求、法向通量和切面质心都已耗尽。用同一工作区存 (xy,yz,zx) 三列，不分配物理场。
    auto& mean=target_;
    if(model_.usesCapillaryLoops())for(int d=0;d<3;++d) {
        const double* x=capillary_.data()+d*n_;
        const double* y=capillary_.data()+((d+1)%3)*n_;
        for(int c:grid_.owned)mean[d*n_+c]=plane[d].mean(c,x,y,active);
        if(model_.capillaryBalance==Model::CapillaryBalance::SubcellCirculation)
            for(int c:grid_.owned)mean[d*n_+c]*=Math::CellLoops::subcellWeight(a[c]);
    }
    else std::fill(mean.begin(),mean.end(),0.);
    if(model_.pairedExchange()) {
        // 未限幅的气扫量速度为 w (n_l × PCU_l + n_r × PCU_r)。逐格聚合同一正向的
        // σΔκ 后乘 n ×，再用 CᵀPᵀ 回面，即该线性映射作用于曲率差的负转置。
        for(int c:grid_.owned)if(mixed(a[c])) {
            Vec gradient{};
            for(int d=0;d<3;++d)for(int side:{-1,1}) {
                const int t=c+side*s[d];
                if(!grid_.active[t] || !mixed(a[t]))continue;
                const double w=Math::CounterSweep<6>::weight(a[c],a[t],true);
                gradient[d]+=side*w*(kappa_[t]-kappa_[c]);
            }
            for(int d=0;d<3;++d) {
                const int v=(d+1)%3;
                // mean 列按 xy、yz、zx 存，分别对应叉积的 z、x、y。公共返回处统一除以 12。
                mean[d*n_+c]+=12.*model_.sigma*(normal_[d*n_+c]*gradient[v]-normal_[v*n_+c]*gradient[d]);
            }
        }
    }
    if(model_.capillaryBalance==Model::CapillaryBalance::ClosedSupport)balanceClosed(a,&mean);
    copy({{"space.meanCirculation",mean,3}},2);
    // 一条有向边同时属于两组平面。都从同一份未修正的格心平均返回，再写唯一一次面增量。
    for(const auto& face:projection_.faces())if(!face.exterior) {
        const int c=face.lower,d=face.axis,b=(d+2)%3;
        const double x=plane[d].transpose(c,true,mean.data()+d*n_,active);
        const double y=plane[b].transpose(c,false,mean.data()+b*n_,active);
        capillary_[face.slot]+=(x+y)/12.;
    }
}

void SpatialVolume::checkPointFlux(const Array& a) const {
    if(volume_) {
        // 帽函数在格心出发的一侧可以有零占位且非零瞬时通量。端点也需独立检验两侧纯液。
        bool liquid=true;
        for(const auto& face:projection_.faces())if(!face.exterior && volume_->rate[face.slot]!=0.)
            liquid=liquid && a[face.lower]==0. && a[face.upper]==0.;
        require(liquid,"3D displacement needs pure liquid on both sides of each endpoint particle flux");
    }
}

void SpatialVolume::formPrediction(const Array& a,const Array& u,double dt,bool initial) {
    checkPointFlux(a);
    const bool loops=!initial && model_.sigma>0. && (model_.usesCapillaryLoops() || model_.pairedExchange());
    const bool closed=!initial && model_.sigma>0. && model_.capillaryBalance==Model::CapillaryBalance::ClosedSupport;
    if(loops || closed) {
        for(const auto& face:projection_.faces())
            capillary_[face.slot]=face.exterior?0.:capillaryJump(a,face.lower,face.upper);
        if(loops)balanceCirculation(a);
        else balanceClosed(a,nullptr);
    }
    const auto rhoAt=[&](int c){return density(a[c],c,initial?0:model_.sweepSubcycles);};
    using Predictor=Model::FacePredictor;
    const auto predictor=model_.facePredictor;
    const bool transient=!initial && model_.usesFaceHistory(state_.step);
    // 上一轮投影可改变应力和回流切速，不能反写本步已经使用的面历史与总压开口流向。
    const auto& startFaces=!initial && iteration_?iteration_->faceStart:speed_;
    // D 只参与无压面预测和标量压力行。后面以同一响应反求面载荷，格心惯性始终是物理质量。
    const bool diagonal=!initial && model_.viscousDiagonal();
    const auto& evaluation=diagonal?momentumEvaluation():velocity_;
    const auto cellBase=[&](int c,int d) {
        const int i=d*n_+c;
        if(!diagonal)return u[i];
        const double rho=rhoAt(c),previous=evaluation[i];
        return std::fma(rho/(rho+iteration_->diagonal[i]),u[i]-previous,previous);
    };
    const bool inertia=model_.velocityTransfer==Model::FaceWeight::FaceInertia;
    const bool shear=model_.stressTransfer==Model::FaceWeight::FaceInertia;
    const bool observe=!initial && sampleOpening();
    std::size_t sample=0;
    bool valid=true;
    for(const auto& face:projection_.faces()) {
        const auto f=face.slot;
        const int d=face.axis;
        if(!loops && !closed)capillary_[f]=initial || face.exterior?0.:capillaryJump(a,face.lower,face.upper);
        // 内面两侧的速度增量、历史差使用同一对输运后质量权。开口只有一个内侧格。
        // 本征面速历史在占位移动前已冻结。固定法速面没有压力自由度，无须此预测。
        const auto baseSpeed=[&](int l,int r,double weight,double rho) {
            const int L=d*n_+l,R=d*n_+r;
            const auto interpolate=[&](double x,double y){return x+weight*(y-x);};
            const double vl=cellBase(l,d),vr=cellBase(r,d);
            if(!transient || (face.exterior && model_.openingHistory==Model::OpeningHistory::CellPredictor))
                return interpolate(vl,vr);
            const double old=volume_?intrinsic_[f]:startFaces[f];
            const double delta=old-interpolate(velocity_[L],velocity_[R]);
            if(model_.historyDecay==Model::HistoryDecay::MomentumDiagonal) {
                // 黏性与流出对角只衰减上一步的面格差。这里插值的是单元时间份额，和速度传递权独立。
                const bool lost=predictor==Predictor::MismatchCourant;
                const auto share=[&](int c) {
                    const double mass=rhoAt(c),D=iteration_->diagonal[d*n_+c];
                    return (lost?D:mass)/(mass+D);
                };
                const double fraction=l==r?share(l):.5*(share(l)+share(r));
                if(lost)return old+interpolate(vl-velocity_[L],vr-velocity_[R])-
                    Math::historyLoss(fraction,dt*std::abs(delta)/h_)*delta;
                const double keep=predictor==Predictor::FluxLimitedTransient?
                    Math::fluxHistoryShare(old,delta)*fraction:fraction;
                return std::fma(keep,delta,interpolate(vl,vr));
            }
            double rate=std::abs(old);
            for(int j=0;j<3;++j)if(j!=d)
                rate+=.5*(std::abs(velocity_[j*n_+l])+std::abs(velocity_[j*n_+r]));
            const double mu=.5*(phaseViscosity(l).mixture(a[l])+phaseViscosity(r).mixture(a[r]));
            const double chi=(dt/h_)*(rate+6.*mu/(rho*h_));
            valid=valid && std::isfinite(chi) && chi>=0.;
            if(predictor==Predictor::FluxLimitedTransient)
                return std::fma(Math::fluxHistoryShare(old,delta)/(1.+chi),delta,interpolate(vl,vr));
            const double swept=predictor==Predictor::MismatchCourant?dt*std::abs(delta)/h_:0.;
            const double increment=interpolate(vl-velocity_[L],vr-velocity_[R]);
            // 损失项与 dt 同阶，短末步不会把已接受面速与格心插值的有限差再交给压力消除。
            return old+increment-Math::historyLoss(chi/(1.+chi),swept)*delta;
        };
        if(face.exterior) {
            const auto& b=wall(face);
            if(!b.opening()) {
                // 动生项闭合以上一接受法速起迭（启动为零）；静电定势口在电势求出后再填。
                if(!b.variableFeed() || feedCoupling_)
                    predicted_[f]=base_[f]=boundarySpeed(b,face.interior(),d,d);
                response_[f]=0.;
                continue;
            }
            const int c=face.interior();
            // 入口组成与本步扫量取相同的步首有向面速。投影响应对应域内半格惯性，不能使用外部气体的密度。
            const double rho=rhoAt(c),outward=initial?0.:face.exterior*startFaces[f];
            const double trace=outward<0.?model_.density(b.gasFraction):rho;
            double pressure=b.pressure;
            if(!initial && b.kind==Kind::TotalReducedPressure) {
                Vec x=centre(c);
                x[d]+=.5*face.exterior*h_;
                double head=0.,square=0.;
                for(int j=0;j<3;++j) {
                    head+=model_.gravity[j]*x[j];
                    if(outward<0. && (j==d || !b.fixesTangent(outward))) {
                        const double v=cellBase(c,j);
                        square+=v*v;
                    }
                }
                pressure+=trace*head;
                pressure-=.5*trace*square;
            }
            base_[f]=baseSpeed(c,c,0.,rho);
            response_[f]=2.*dt/(h_*(diagonal?rho+iteration_->diagonal[d*n_+c]:rho));
            if(diagonal)predicted_[f]=base_[f]+response_[f]*(.5*h_*rho*model_.gravity[d]-face.exterior*pressure);
            else predicted_[f]=initial?base_[f]:base_[f]+dt*model_.gravity[d]-face.exterior*response_[f]*pressure;
            if(observe) {
                auto& row=openings_[sample++];
                row.outward=outward;
                row.rho=rho;
                row.traceRho=trace;
                row.pressure=pressure;
                row.base=face.exterior*base_[f];
                for(int j=0;j<3;++j)row.predictor[j]=cellBase(c,j);
            }
        } else {
            const int l=face.lower,r=face.upper;
            const double left=rhoAt(l),right=rhoAt(r),rho=.5*(left+right);
            const int L=d*n_+l,R=d*n_+r;
            if(diagonal) {
                const double aL=left+iteration_->diagonal[L],aR=right+iteration_->diagonal[R];
                response_[f]=model_.inverseResponse()?(dt/h_)*(.5/aL+.5/aR):dt/(h_*(.5*(aL+aR)));
            } else response_[f]=model_.inverseResponse()?(dt/h_)*(.5/left+.5/right):dt/(h_*rho);
            const double weight=inertia?right/(left+right):.5;
            base_[f]=baseSpeed(l,r,weight,rho);
            if(!initial && inertia!=shear) {
                const double change=.5*(right-left)/(right+left)*(stressDelta_[R]-stressDelta_[L]);
                base_[f]+=shear?change:-change;
            }
            if(initial)predicted_[f]=base_[f];
            else {
                // 压力跳、重力静水差和毛细势差同乘一个有向面响应。定常球的内压应高于外压。
                predicted_[f]=base_[f]+response_[f]*(h_*rho*model_.gravity[d]+capillary_[f]);
            }
        }
        if(faceForce_ && !initial) {
            // oppositeFaces 的功共轭。定法速面已在上面退出，压力口只含域内半格。
            const double load=.5*h_*(face.exterior?current_->force(face.interior(),d):
                current_->force(face.lower,d)+current_->force(face.upper,d));
            predicted_[f]+=response_[f]*load;
            ledger_.lorentz[d]+=(dt/h_)*load;
            // 电流若先于压力重求，需在覆盖旧力前扣除开口半格在速度增量中已含的电磁冲量。
            if(face.exterior && currentFeedback_)
                ledger_.pressure[d]-=diagonal?(dt/h_)*load:.5*rhoAt(face.interior())*(response_[f]*load);
        }
        if(volume_ && !face.exterior) {
            // 对开度乘速度与点相体积速度之和投影，同一开度必须同时出现在基态和压力导数中。
            const double open=volume_->opening(initial?volume_->old:volume_->next,f,face.lower,face.upper);
            base_[f]=open*base_[f]+volume_->rate[f];
            predicted_[f]=open*predicted_[f]+volume_->rate[f];
            response_[f]*=open;
        }
        valid=valid && response_[f]>0. && std::isfinite(response_[f]) && std::isfinite(predicted_[f]);
    }
    require(valid,"3D volume.project requires finite predicted velocities and positive pressure responses on all free faces");
}

void SpatialVolume::predict() {
    const bool repeat=iteration_ && version_==Version::Projected;
    const auto first=currentFeedback_ && !feedCoupling_ && !transferPredictor_?Version::FaceCurrent:Version::Geometry;
    check(repeat?Version::Projected:first,"3D momentum.predict");
    const bool coupled=model_.projectedConvection();
    if(repeat) {
        if(!coupled)inertial_=iteration_->advected;
        ledger_=iteration_->transport;
    } else {
        if(model_.momentumTime==Model::MomentumTime::StepStart)
            advection(old_,alpha_,velocity_,inertial_,0,model_.sweepSubcycles);
        if(iteration_) {
            if(!coupled)iteration_->advected=inertial_;
            iteration_->faceStart=speed_;
            iteration_->transport=ledger_;
            iteration_->changes.clear();
            iteration_->residuals.clear();
            if(model_.endpointIntegral())iteration_->momentStart=candidate_;
        }
    }
    if(coupled)advection(old_,alpha_,velocity_,inertial_,0,model_.sweepSubcycles);
    stress(state_.dt,momentumEvaluation());
    if(particles_ && particles_->balance())particles_->applyImpulse(alpha_,inertial_);
    if(volume_) {
        // 球方程已扣除液体排重。反力用同一时刻的 β 沉积，除以输运后真实载流体质量。
        for(int c:grid_.owned)if(volume_->old[c]>0.)for(int d=0;d<3;++d) {
            const double back=state_.dt*volume_->old[c]*model_.liquid.rho*model_.gravity[d];
            inertial_[d*n_+c]+=back/density(alpha_[c],c,model_.sweepSubcycles);
            ledger_.buoyancy[d]+=back;
        }
    }
    if(current_ && !faceForce_) {
        bool valid=true;
        for(int c:grid_.owned)for(int d=0;d<3;++d) {
            const double impulse=state_.dt*current_->force(c,d);
            ledger_.lorentz[d]+=impulse;
            inertial_[d*n_+c]+=impulse/density(alpha_[c],c,model_.sweepSubcycles);
            valid=valid && std::isfinite(inertial_[d*n_+c]);
        }
        require(valid,"3D momentum.predict needs a finite cell Lorentz impulse");
    }
    if(transferPredictor_) {
        checkPointFlux(alpha_);
        version_=Version::Inertial;
    } else predictFaces();
}

void SpatialVolume::predictFaces() {
    const FieldColumn u{"space.inertial",inertial_,3},stress{"space.stressDelta",stressDelta_,3};
    if(model_.viscousDiagonal() && iteration_->changes.empty())
        copy({u,stress,{"space.momentumDiagonal",iteration_->diagonal,3}},1);
    else copy({u,stress},1);
    formPrediction(alpha_,inertial_,state_.dt,false);
    version_=Version::Predicted;
}

void SpatialVolume::startCorrection() {
    // stressDelta_ 已参与面预测，不再被本轮读取。下一轮重装会在全部持有格上改写它。
    if(!iteration_->changes.empty())candidate_.swap(stressDelta_);
    if(model_.endpointIntegral())candidate_=iteration_->momentStart;
}

void SpatialVolume::recordCorrection(bool repeat) {
    const bool first=iteration_->changes.empty(),coupled=model_.projectedConvection();
    const auto& previous=first?velocity_:stressDelta_;
    double sum=0.,residual=0.;
    for(int c:grid_.owned)for(int d=0;d<3;++d) {
        const int j=d*n_+c;
        const double change=candidate_[j]-previous[j];
        sum+=change*change;
        if(coupled) {
            // 迭代增量只给下一轮求值。候选已经包含全部物理冲量，末轮不能用松弛后的值替代。
            const double z=first?velocity_[j]:iteration_->linearization[j];
            const double delta=candidate_[j]-z;
            residual+=delta*delta;
            if(repeat) {
                const double rho=density(alpha_[c],c,model_.sweepSubcycles);
                iteration_->linearization[j]=std::fma(rho/(rho+iteration_->diagonal[j]),delta,z);
            }
        }
    }
    iteration_->changes.push_back(sum);
    if(coupled)iteration_->residuals.push_back(residual);
}

void SpatialVolume::project(bool anotherCorrection) {
    const bool currentFirst=currentFeedback_ && !feedCoupling_;
    if(transferPredictor_) {
        check(currentFirst?Version::FaceCurrent:Version::Exchanged,"3D volume.project face assembly");
        predictFaces();
    }
    check(Version::Predicted,"3D volume.project");
    if(anotherCorrection && !iteration_)throw std::runtime_error("3D pressure iteration requires a projected stress update");
    if(storedFeed_ || currentFirst)installInletSpeeds();
    if(iteration_)startCorrection();
    projectSpeed();
    recoverProjection(anotherCorrection?ProjectionUse::Reassemble:feedCoupling_?ProjectionUse::Electrode:ProjectionUse::Final);
    if(!anotherCorrection && currentFirst)solveCurrent(false);
    version_=!anotherCorrection && feedCoupling_?Version::ElectrodeTrial:Version::Projected;
}

void SpatialVolume::recoverProjection(ProjectionUse use) {
    const double dt=state_.dt;
    bool valid=std::isfinite(divergence_);
    auto& projected=model_.endpointIntegral()?inertial_:candidate_;
    for(int c:grid_.owned) {
        const double rho=density(alpha_[c],c,model_.sweepSubcycles);
        for(int d=0;d<3;++d) {
            const auto increment=[&](int side) {
                const int f=slot(c,d,side);
                const double du=speed_[f]-base_[f];
                const int t=c+side*grid_.stride[d];
                if(!grid_.active[t]) {
                    if(!model_.viscousDiagonal() || response_[f]==0.)return du;
                    return (2.*dt/h_)*(du/response_[f])/rho;
                }
                if(model_.inverseResponse())return (dt/h_)*(du/response_[f])/rho;
                if(model_.viscousDiagonal()) {
                    const double other=density(alpha_[t],t,model_.sweepSubcycles);
                    return (dt/h_)*(du/response_[f])/(.5*(rho+other));
                }
                return volume_?du/volume_->opening(volume_->next,f,c,t):du;
            };
            const int j=d*n_+c;
            projected[j]=inertial_[j]+.5*(increment(-1)+increment(1));
            valid=valid && std::isfinite(projected[j]);
        }
    }
    if(use==ProjectionUse::Final)bookProjection();
    require(valid,"3D pressure correction produced a non-finite face divergence or cell velocity");
    if(model_.integrateInterface())integrateVelocity(false);
    const bool repeat=use==ProjectionUse::Reassemble;
    if(iteration_ && use!=ProjectionUse::Electrode)recordCorrection(repeat);
    // 重装时只有应力和本次给体需要邻格。线性修正已冻结。只有物理候选需备齐下个区间及点的层数。
    const int depth=repeat?1:particles_?std::max(convectionDepth(),particles_->projectedDepth()):convectionDepth();
    const FieldColumn next=repeat && model_.projectedConvection()?
        FieldColumn{"space.momentumLinearization",iteration_->linearization,3}:FieldColumn{"space.correctedU",candidate_,3};
    if(backflow_.empty())copy({next},depth);
    else {
        classifyBackflow();
        copy({next,{"space.backflow",backflow_}},depth);
    }
}

void SpatialVolume::bookProjection() {
    const double dt=state_.dt;
    // 所有内部力以一对半格的总冲量记账。压力口只有一个半格，速度和壁面条件没有自由响应。
    for(const auto& face:projection_.faces()) {
        const auto f=face.slot;
        if(!response_[f])continue;
        const int d=face.axis;
        const auto rhoAt=[&](int c){return density(alpha_[c],c,model_.sweepSubcycles);};
        const double rho=.5*(face.exterior?rhoAt(face.interior()):rhoAt(face.lower)+rhoAt(face.upper));
        const double gravity=dt*model_.gravity[d];
        ledger_.gravity[d]+=rho*gravity;
        ledger_.surface[d]+=(dt/h_)*capillary_[f];
        if(face.exterior) {
            const double load=faceForce_ && !currentFeedback_?.5*h_*current_->force(face.interior(),d):0.;
            if(model_.viscousDiagonal())
                ledger_.pressure[d]+=(dt/h_)*((speed_[f]-base_[f])/response_[f]-load)-rho*gravity;
            else ledger_.pressure[d]+=rho*(speed_[f]-(base_[f]+gravity+response_[f]*load));
        }
        else if(model_.inverseResponse() || model_.viscousDiagonal())ledger_.pressure[d]+=(dt/h_)*((speed_[f]-predicted_[f])/response_[f]);
        else if(volume_)ledger_.pressure[d]+=rho*((speed_[f]-predicted_[f])/volume_->opening(volume_->next,f,face.lower,face.upper));
        else ledger_.pressure[d]+=rho*(speed_[f]-predicted_[f]);
    }
}

} // namespace SF::SolverAlgorithm
