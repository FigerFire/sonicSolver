/// @file SF_wallTraction.cpp
/// @brief 从步首截线计算壁面及内面分层剪切，记录牵引、内面应力、预测及压力增速。
#include "SF_planarMomentum.h"
#include "methods/math/discrete/SF_affineResistance.h"
#include "core/interfaces/SF_log.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <numeric>
#include <sstream>

namespace SF::SolverAlgorithm {
namespace {
/// @return 用于 2*(Uwall-Ucell)/h 的切向等效黏度 [Pa s]。
/// 给定每一层的气相覆盖率，同一距壁位置取共同的切向速度。层间剪切应力连续。
double shearViscosity(const FDM::ImmiscibleInput& model,const Math::Geometry::PlanarCut& cut,
                      int axis,int side,double alpha,FDM::ImmiscibleInput::PhaseViscosity phases) {
    double resistance=0.,weighted=0.;
    for(const auto& slab:cut.widthProfile(axis,side)) {
        const double length=slab.thickness;
        if(length==0.)continue;
        const double rho0=model.density(slab.first),rho1=model.density(slab.last);
        const auto moments=Math::affineResistance(phases.mixture(slab.first),phases.mixture(slab.last));
        // 在本段交换两重积分的次序，内层剩余质量为 L/2*[rho0*(1-t)^2+rho1*(1-t^2)]。
        weighted+=.5*length*((rho0+rho1)*resistance+length*(rho0*moments.leftTail+rho1*moments.rightTail));
        resistance+=length*moments.constant;
    }
    return .5*model.density(alpha)/weighted;
}
constexpr int columns=13;
enum ShearColumn {AlphaL,AlphaR,NxL,NyL,NxR,NyR,UtL,UtR,Iso,Effective,Arm,GradL,GradR,Stress,
                  WidthL,WidthR,Span,UnL,UnR,MuN,DivTL,DivTR,StressN,ShearColumns};
}

bool PlanarMomentum::prepareWalls(const Array& a,const Array& velocity,const GeometricTransport& geometry,int step) {
    const auto& model=grid_.model;
    const bool sample=model.tractionSampleInterval && (step==0 || (step+1)%*model.tractionSampleInterval==0);
    if(!sample && wallViscosity_.empty())return true;
    if(sample) {
        sampledWalls_.clear();
        tractionSamples_.clear();
    }
    const int n=grid_.total;
    const auto& normal=geometry.cutNormals();
    for(const auto* wall:walls_) {
        const int c=wall->interior(),axis=wall->axis;
        const double alpha=a[c],mu=phaseViscosity(c).mixture(alpha);
        const bool mixed=alpha>0. && alpha<1.;
        double effective=mu,trace=alpha;
        if(!wallViscosity_.empty()) {
            if(model.wallTraction==FDM::ImmiscibleInput::WallTraction::ContactMixture) {
                trace=geometry.wettingFraction(a,*wall);
                effective=phaseViscosity(c).mixture(trace);
                if(!(trace>=0. && trace<=1. && effective>0. && std::isfinite(effective)))return false;
            } else if(mixed) {
                try {
                    const Math::Geometry::PlanarCut cut(normal[c],normal[n+c],alpha);
                    effective=shearViscosity(model,cut,axis,wall->exterior,alpha,phaseViscosity(c));
                } catch(const std::invalid_argument&) {return false;}
                  catch(const std::overflow_error&) {return false;}
                if(!(effective>0. && std::isfinite(effective)))return false;
            }
            wallViscosity_[wall->slot]=effective;
        }
        if(sample && mixed) {
            sampledWalls_.push_back(wall);
            tractionSamples_.insert(tractionSamples_.end(),{double(axis),double(wall->exterior),alpha,
                normal[c],normal[n+c],velocity[(1-axis)*n+c],wall->patch->velocity[1-axis],mu,effective,0.,
                grid_.span(c,axis),grid_.span(c,1-axis),trace});
        }
    }
    return true;
}

void PlanarMomentum::prepareInteriorShear(const Array& a,const Array& velocity,
                                          const GeometricTransport& geometry,int step) {
    const auto& model=grid_.model;
    const auto interval=model.interiorShearSampleInterval;
    const bool sample=interval && (step==0 || (step+1)%*interval==0);
    const bool layers=!interiorShear_.empty();
    shearFaces_.clear();
    if(!sample && !layers)return;
    if(sample)shearSamples_.clear();
    const auto& normal=geometry.cutNormals();
    const int n=grid_.total;
    const auto mixed=[&](int c){return a[c]>0. && a[c]<1.;};
    // 从共面向一个格内部取单侧阻力。arm 是质量中心到该面的距离除以 h。
    // 纯相时该距离和单侧阻力分别为 1/2 与 1/(2 mu)。
    const auto half=[&](int c,int axis,int side) {
        if(!mixed(c))return Shear{phaseViscosity(c).mixture(a[c]),.5};
        const Math::Geometry::PlanarCut cut(normal[c],normal[n+c],a[c]);
        const double mu=shearViscosity(model,cut,axis,side,a[c],phaseViscosity(c));
        const auto m=cut.firstMoment(model.gas.rho-model.liquid.rho);
        const double z=.5-side*(axis==0?m.x:m.y)/model.density(a[c]);
        if(!(mu>0. && std::isfinite(mu) && z>0. && z<1.))
            throw std::overflow_error("Nonrepresentable half-cell shear or mass centroid");
        return Shear{mu,z};
    };
    bool valid=true;
    try {
        for(const auto& f:grid_.faces)if(!f.patch) {
            const int l=f.lower,r=f.upper,d=f.axis;
            const bool cut=mixed(l) || mixed(r);
            const double mL=phaseViscosity(l).mixture(a[l]),mR=phaseViscosity(r).mixture(a[r]);
            const auto coefficients=faceViscosity(l,r,d,mL,mR);
            Shear pair{coefficients.tangent,1.};
            if(layers) {
                if(cut) {
                    const auto left=half(l,d,1),right=half(r,d,-1);
                    // 两格的单侧阻力串联，横向速度梯度要乘两个质量中心的真实间距。
                    pair={harmonic(left.viscosity,right.viscosity),left.arm+right.arm};
                }
                const double cross=pair.viscosity*pair.arm;
                if(!(pair.viscosity>0. && cross>0. && std::isfinite(pair.viscosity) && std::isfinite(cross))) {
                    valid=false;break;
                }
                interiorShear_[f.slot]=pair;
                // 此时还没有对流面通量。只传递两侧选步共用的上界，法向及两个切向导数均计入。
                momentumFace_[0][f.slot]=std::max({coefficients.normal,pair.viscosity,cross});
            }
            if(sample && cut) {
                const int t=(1-d)*n;
                const double L=grid_.span(l,d),R=grid_.span(r,d);
                // 保留串联参照，法向与切向实用值单列。法线均是单位格坐标中的截线系数。
                const double series=grid_.rectilinear()?(L+R)/(L/mL+R/mR):harmonic(mL,mR);
                shearFaces_.push_back(&f);
                shearSamples_.insert(shearSamples_.end(),{a[l],a[r],normal[l],normal[n+l],normal[r],normal[n+r],
                    velocity[t+l],velocity[t+r],series,pair.viscosity,pair.arm,0.,0.,0.,L,R,grid_.span(l,1-d),
                    velocity[d*n+l],velocity[d*n+r],coefficients.normal,0.,0.,0.});
                if(!shearRate_.empty())shearSamples_.insert(shearSamples_.end(),{shearRate_[l],shearRate_[r]});
            }
        }
    } catch(const std::invalid_argument&) {valid=false;}
      catch(const std::overflow_error&) {valid=false;}
    if(layers) {
        grid_.require(valid,"Layered interior shear requires finite two-sided resistance, positive viscosity and interior mass centroids");
        grid_.copyFaces({{"volume.shearBound",momentumFace_[0],State::ExchangeKind::CanonicalFaceCoefficient}});
    }
}

void PlanarMomentum::captureInteriorStress(const Array& velocity) {
    // 格心梯度同时供接受端流变使用。必须在应力就绪时保存当前导数，不能等新速度发布后再读。
    const int stride=ShearColumns+(shearRate_.empty()?0:2);
    for(std::size_t k=0;k<shearFaces_.size();++k) {
        const auto& f=*shearFaces_[k];
        const int d=f.axis,t=1-d,offset=(2*d+t)*grid_.total;
        double* row=shearSamples_.data()+k*stride;
        row[UtL]=velocity[t*grid_.total+f.lower];row[UtR]=velocity[t*grid_.total+f.upper];
        row[UnL]=velocity[d*grid_.total+f.lower];row[UnR]=velocity[d*grid_.total+f.upper];
        row[GradL]=gradient_[offset+f.lower];row[GradR]=gradient_[offset+f.upper];
        row[Stress]=momentumFace_[t][f.slot];
        const int along=(2*t+t)*grid_.total;
        row[DivTL]=gradient_[along+f.lower];row[DivTR]=gradient_[along+f.upper];
        row[StressN]=momentumFace_[d][f.slot];
    }
}

void PlanarMomentum::publishInteriorShear(int step,double time) {
    if(step!=1 && step%*grid_.model.interiorShearSampleInterval!=0)return;
    const int stride=ShearColumns+(shearRate_.empty()?0:2);
    std::vector<std::int64_t> keys;
    keys.reserve(shearFaces_.size());
    for(const auto* f:shearFaces_)keys.push_back(2*grid_.globalCell(f->lower)+f->axis);
    if(grid_.runtime.distributed())
        grid_.runtime.routeEntities(std::vector<int>(keys.size(),-1),stride,keys,shearSamples_);
    if(!SF::logFromThisProcess())return;
    std::vector<std::size_t> order(keys.size());
    std::iota(order.begin(),order.end(),std::size_t(0));
    std::sort(order.begin(),order.end(),[&](auto i,auto j){return keys[i]<keys[j];});
    for(auto k:order) {
        const auto* p=shearSamples_.data()+k*stride;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" lower="<<keys[k]/2<<" axis="<<keys[k]%2
            <<" aL="<<p[AlphaL]<<" aR="<<p[AlphaR]<<" nxL="<<p[NxL]<<" nyL="<<p[NyL]
            <<" nxR="<<p[NxR]<<" nyR="<<p[NyR]<<" utL="<<p[UtL]<<" utR="<<p[UtR]
            <<" harmonic="<<p[Iso]<<" effective="<<p[Effective]<<" arm="<<p[Arm]
            <<" gradientL="<<p[GradL]<<" gradientR="<<p[GradR]<<" stress="<<p[Stress]
            <<" widthL="<<p[WidthL]<<" widthR="<<p[WidthR]<<" span="<<p[Span]
            <<" unL="<<p[UnL]<<" unR="<<p[UnR]<<" normalMu="<<p[MuN]
            <<" divTL="<<p[DivTL]<<" divTR="<<p[DivTR]<<" normalStress="<<p[StressN];
        if(!shearRate_.empty())line<<" shearRateL="<<p[ShearColumns]<<" shearRateR="<<p[ShearColumns+1];
        SF::broadcast("InteriorShear ",line.str());
    }
}

void PlanarMomentum::refreshWallSamples(const Array& velocity,int step) {
    const auto interval=grid_.model.tractionSampleInterval;
    if(!interval || (step!=0 && (step+1)%*interval!=0))return;
    for(std::size_t k=0;k<sampledWalls_.size();++k) {
        const auto& face=*sampledWalls_[k];
        tractionSamples_[columns*k+5]=velocity[(1-face.axis)*grid_.total+face.interior()];
    }
}

void PlanarMomentum::publishWallTraction(int step,double time) {
    if(step!=1 && step%*grid_.model.tractionSampleInterval!=0)return;
    std::vector<std::int64_t> cells;
    cells.reserve(sampledWalls_.size());
    for(std::size_t k=0;k<sampledWalls_.size();++k) {
        const auto& face=*sampledWalls_[k];
        cells.push_back(grid_.globalCell(face.interior()));
        // 从 COPY 完毕的应力工作区取实际面值，方向换成墙对流体的切向作用。
        tractionSamples_[columns*k+9]=face.exterior*momentumFace_[1-face.axis][face.slot];
    }
    if(grid_.runtime.distributed())
        grid_.runtime.routeEntities(std::vector<int>(cells.size(),-1),columns,cells,tractionSamples_);
    if(!SF::logFromThisProcess())return;
    std::vector<std::size_t> order(cells.size());
    std::iota(order.begin(),order.end(),std::size_t(0));
    std::sort(order.begin(),order.end(),[&](auto i,auto j) {
        if(cells[i]!=cells[j])return cells[i]<cells[j];
        const auto* p=tractionSamples_.data()+columns*i;
        const auto* q=tractionSamples_.data()+columns*j;
        return p[0]==q[0]?p[1]<q[1]:p[0]<q[0];
    });
    for(auto k:order) {
        const auto* p=tractionSamples_.data()+columns*k;
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" cell="<<cells[k]<<" axis="<<int(p[0])
            <<" side="<<int(p[1])<<" alpha0="<<p[2]<<" nx0="<<p[3]<<" ny0="<<p[4]
            <<" tangent0="<<p[5]<<" wallSpeed="<<p[6]<<" mixtureMu="<<p[7]
            <<" effectiveMu="<<p[8]<<" traction="<<p[9]<<" width="<<p[10]<<" span="<<p[11];
        if(grid_.model.wallTraction!=FDM::ImmiscibleInput::WallTraction::LayeredShear)line<<" wallAlpha="<<p[12];
        SF::broadcast("WallTraction ",line.str());
    }
}

namespace {
// 两种面采样都只投递规范持有者的记录，统一接受后再按全域面键排序。
template<std::size_t Width>
void publishInteriorFaces(const PlanarGrid& grid,int step,double time,const char* name,
        std::vector<std::int64_t>& keys,PlanarMomentum::Array& data,const char* const (&columns)[Width]) {
    auto& runtime=grid.runtime;
    if(runtime.distributed())runtime.routeEntities(std::vector<int>(keys.size(),-1),Width,keys,data);
    if(!SF::logFromThisProcess())return;
    std::vector<std::size_t> order(keys.size());
    std::iota(order.begin(),order.end(),std::size_t(0));
    std::sort(order.begin(),order.end(),[&](auto i,auto j){return keys[i]<keys[j];});
    for(auto k:order) {
        std::ostringstream line;
        line<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" lower="<<keys[k]/2<<" axis="<<keys[k]%2;
        for(std::size_t i=0;i<Width;++i)line<<" "<<columns[i]<<"="<<data[k*Width+i];
        SF::broadcast(name,line.str());
    }
}
}

void PlanarMomentum::publishStressTransfer(int step,double time) {
    if(!sampleStress_)return;
    if(grid_.rectilinear()) {
        constexpr const char* columns[]={"rhoL","rhoR","changeL","changeR","velocityMean","base","response","L","R","span"};
        publishInteriorFaces(grid_,step,time,"StressTransfer ",stressKeys_,stressSamples_,columns);
    } else {
        constexpr const char* columns[]={"rhoL","rhoR","changeL","changeR","velocityMean","base","response"};
        publishInteriorFaces(grid_,step,time,"StressTransfer ",stressKeys_,stressSamples_,columns);
    }
}

void PlanarMomentum::publishPressureResponse(int step,double time) {
    if(!work_)return;
    constexpr const char* columns[]={"dt","L","R","span","rhoL","rhoR","open","response","pL","pR","capillary",
                                     "base","predicted","speed","kickL","kickR",
                                     "alphaL","alphaR","kappaL","kappaR","lengthL","lengthR","inertialL","inertialR","carrierBase"};
    publishInteriorFaces(grid_,step,time,"PressureResponse ",responseKeys_,responseSamples_,columns);
}
} // namespace SF::SolverAlgorithm
