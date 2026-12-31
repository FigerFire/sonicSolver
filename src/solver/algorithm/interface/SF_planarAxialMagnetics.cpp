/// @file SF_planarAxialMagnetics.cpp
/// @brief 将轴向电流积分至标量椭圆行，用同一有向面通量重建 B、积分边界环量及磁能。
#include "SF_planarAxialMagnetics.h"
#include "core/interfaces/SF_log.h"
#include "methods/math/SF_phaseMixture.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace SF::SolverAlgorithm {
int PlanarAxialMagnetics::boundary(const PlanarGrid::Face& f) const {
    const int side=2*f.axis+(f.exterior>0);
    return grid_.exteriorSide(f.interior(),side)?side:grid_.model.internalWall.value();
}

PlanarAxialMagnetics::PlanarAxialMagnetics(const PlanarGrid& grid,const FDM::AxialMagneticsInput& input)
    :grid_(grid),input_(input),
     projection_(grid.mesh,grid.block,grid.runtime,grid.owned,input.linear,
                 LinearAlgebra::GlobalDofSpace::MagneticPotentialZ,-1,0.),
     potential_(grid.total),conductivity_(grid.total),jz_(grid.total),heat_(grid.total),
     induction_(2*grid.total),force_(2*grid.total),predicted_(3*grid.total),response_(3*grid.total),sums_(Columns) {
    const auto fixed=std::find_if(input.potential.begin(),input.potential.end(),[](const auto& v){return bool(v);});
    if(fixed==input.potential.end())throw std::invalid_argument("Magnetic potential needs a fixedValue boundary");
    origin_=**fixed;
    for(int c:grid_.owned)potential_[c]=input.initial-origin_;
    bool valid=true;
    for(const auto& face:grid_.faces) {
        const int f=face.slot,d=face.axis;
        if(face.patch) {
            const auto& a=input_.potential[boundary(face)];
            if(!a)continue; // 齐次法向导数给出零响应和零面通量。
            response_[f]=2./(input_.permeability*grid_.span(face.interior(),d));
            predicted_[f]=-face.exterior*response_[f]*(*a-origin_);
        } else response_[f]=1./(input_.permeability*grid_.spacing(face.lower,face.upper,d));
        valid=valid && response_[f]>0. && std::isfinite(response_[f]) && std::isfinite(predicted_[f]);
    }
    grid_.require(valid,"Nonrepresentable magnetic potential boundary or inverse permeability response");
    grid_.copyFaces({{"magnetic.predicted",predicted_},
                     {"magnetic.response",response_,State::ExchangeKind::CanonicalFaceCoefficient}});
}

void PlanarAxialMagnetics::solve(const Array& alpha,const Array* occupied) {
    if(bool(occupied)!=bool(input_.dispersed))
        throw std::invalid_argument("Axial conductivity and particle occupancy disagree");
    bool valid=true;
    for(int c:grid_.owned) {
        const double a=alpha[c],beta=occupied?(*occupied)[c]:0.;
        const double sigma=occupied?Math::phaseBlend(1.,a,input_.liquid,input_.gas,beta,*input_.dispersed):
                                    Math::phaseBlend(1.,a,input_.liquid,input_.gas);
        conductivity_[c]=sigma;
        jz_[c]=sigma*input_.electricFieldZ;
        heat_[c]=jz_[c]*input_.electricFieldZ; // σ=0 时 Jz Ez 仍有定义。
        valid=valid && a>=0. && beta>=0. && 1.-a>=beta && sigma>=0. && std::isfinite(sigma) &&
              std::isfinite(jz_[c]) && std::isfinite(heat_[c]);
    }
    grid_.require(valid,"Axial current needs admissible phase fractions and representable nonnegative conductivity and Joule heat");
    residual_=projection_.solve(predicted_,response_,potential_,flux_,grid_.relativeWidths(),
                                Pressure::FaceProjection::VolumeSource{jz_,grid_.h})/grid_.h;
    const int n=grid_.total;
    const double mu=input_.permeability;
    maxForce_=0.;
    std::fill(sums_.begin(),sums_.end(),0.);
    valid=std::isfinite(residual_);
    for(int c:grid_.owned) {
        const double area=grid_.area(c);
        // F = −∇Az/μ。Bx = −μ Fy，By = μ Fx。磁能按每个面的半格体积累计，平方先于平均。
        for(int d=0;d<2;++d) {
            const int f=d*n+c;
            const double lo=flux_[f-grid_.stride[d]],hi=flux_[f];
            induction_[(1-d)*n+c]=(d?-mu:mu)*(.5*lo+.5*hi);
            sums_[Energy]+=.25*area*((mu*lo)*lo+(mu*hi)*hi);
        }
        force_[c]=-jz_[c]*induction_[n+c];
        force_[n+c]=jz_[c]*induction_[c];
        const double norm=std::abs(force_[c])+std::abs(force_[n+c]);
        maxForce_=std::max(maxForce_,norm);
        sums_[Current]+=area*jz_[c];
        sums_[Joule]+=area*heat_[c];
        sums_[ForceX]+=area*force_[c];
        sums_[ForceY]+=area*force_[n+c];
        sums_[SourceWork]+=area*jz_[c]*potential_[c];
        valid=valid && std::isfinite(potential(c)) && std::isfinite(norm);
    }
    for(const auto& face:grid_.faces)if(face.patch) {
        const int side=boundary(face);
        const double outward=face.exterior*grid_.span(face.interior(),1-face.axis)*flux_[face.slot];
        sums_[side]+=outward;
        if(input_.potential[side])sums_[BoundaryWork]+=outward*(*input_.potential[side]-origin_);
        else valid=valid && outward==0.;
    }
    valid=grid_.runtime.globalSumWithValidity(sums_,valid);
    if(!std::all_of(sums_.begin(),sums_.end(),[](double x){return std::isfinite(x);}))
        throw std::runtime_error("Non-finite axial current, magnetic energy, Lorentz force or Joule power");
    if(!valid)throw std::runtime_error("Invalid magnetic solution or nonzero Ampere flux on a zeroGradient face");
    // 端点写回读本地活动格，动量只读规范面的活动端点。无其他远邻消费者。
    grid_.copyFaceCells({{"magnetic.sigma",conductivity_},{"magnetic.currentZ",jz_},{"magnetic.induction",induction_,2},
                         {"magnetic.force",force_,2},{"magnetic.heating",heat_}});
}

double PlanarAxialMagnetics::stepLimit(double cfl,double maximum,double minimumDensity) const {
    if(maxForce_>0.)return std::min(maximum,std::sqrt(2.*cfl*grid_.h*minimumDensity/maxForce_));
    return maximum;
}

void PlanarAxialMagnetics::report(int step,double time) const {
    if(!SF::logFromThisProcess())return;
    const double boundaryCurrent=(sums_[Left]+sums_[Right])+(sums_[Bottom]+sums_[Top]);
    std::ostringstream s;
    s<<std::setprecision(17)<<"step="<<step<<" time="<<time<<" maxAmpere="<<residual_
     <<" magneticIterations="<<projection_.iterations()<<" solverResidual="<<projection_.solverResidual()
     <<" axialCurrent="<<sums_[Current]<<" left="<<sums_[Left]<<" right="<<sums_[Right]
     <<" bottom="<<sums_[Bottom]<<" top="<<sums_[Top]<<" boundaryCurrent="<<boundaryCurrent
     <<" ampereDefect="<<boundaryCurrent-sums_[Current]<<" joulePower="<<sums_[Joule]
     <<" forceX="<<sums_[ForceX]<<" forceY="<<sums_[ForceY]<<" magneticEnergy="<<sums_[Energy]
     <<" sourceWork="<<sums_[SourceWork]<<" boundaryWork="<<sums_[BoundaryWork]
     <<" energyDefect="<<sums_[SourceWork]-sums_[BoundaryWork]-2.*sums_[Energy];
    projection_.writeEquationTransfers(s);
    SF::broadcast("Magnetic ",s.str());
}
} // namespace SF::SolverAlgorithm
