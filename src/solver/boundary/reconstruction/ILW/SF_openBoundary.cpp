/// @file SF_openBoundary.cpp
/// @brief 以出域左特征和定律的时间导数确定一阶法向导数，保留两个切向和黏性项。
#include "SF_openBoundary.h"
#include "methods/math/SF_newtonian.h"
#include "methods/math/discrete/SF_derivative.h"

namespace SF::Boundary::Characteristic {
using Kind=FDM::CharacteristicPatch::Kind;

Values traceState(const FDM::CharacteristicPatch& bc,const ThermophysicalContract& gas,
                  Values q,double sound,Direction direction,double shift) {
    const auto fail=[&](const char* reason) {throw std::domain_error(bc.name+": "+reason);};
    const double g=gas.gamma,R=gas.gasConstant,A=2./(g-1.);
    const double un=q[0];
    if(!(q[3]>0. && q[4]>0. && std::abs(un)<sound)) fail("interior trace must be positive and subsonic");
    const double outgoing=un+A*sound;
    if(bc.kind==Kind::TotalInlet) {
        if(un>0.) fail("total inlet encountered outward flow");
        // J+ = d V + A sqrt(c0^2 - V^2/A) decreases strictly for d<0.
        const double d=direction[0],c0=std::sqrt(g*R*bc.temperature);
        const double rhs=(A*c0-outgoing)*(A*c0+outgoing);
        if(!(rhs>=0.) || !(d<0.)) fail("no inflow root for total temperature and outgoing characteristic");
        const double b=outgoing*d;
        const double speed=rhs/(std::sqrt(b*b+(d*d+A)*rhs)-b);
        const double T=bc.temperature-speed*speed/(2.*gas.cp());
        if(!(T>0. && -d*speed<std::sqrt(g*R*T))) fail("inflow root is choked or nonphysical");
        for(int k=0;k<3;++k) q[k]=direction[k]*speed;
        q[3]=bc.pressure*std::pow(T/bc.temperature,g/(g-1.));
        q[4]=T;
    } else {
        if(un<=0.) fail("outlet requires outward normal velocity");
        // Entropy and tangential velocity travel outward. Only J- enters.
        double c;
        if(bc.kind==Kind::StaticOutlet) {
            c=sound*std::pow(bc.pressure/q[3],(g-1.)/(2.*g));
            q[3]=bc.pressure;
        } else {
            const double incoming=bc.normalVelocity-A*std::sqrt(g*R*bc.temperature)+shift;
            c=(outgoing-incoming)/(2.*A);
            if(!(c>0.)) fail("invalid outlet acoustic state");
            q[3]*=std::pow(c/sound,g*A);
        }
        q[0]=outgoing-A*c;
        if(!(q[0]>0. && q[0]<c)) fail("outlet pressure or incoming wave implies reversal or choking");
        q[4]=c*c/(g*R);
    }
    return q;
}

OpenFace::OpenFace(FDM::ExteriorReconstruction selected,Direction h,std::array<int,2> size,
                   std::array<bool,2> periodic,bool viscous)
    :order_(selected.order),h_(h),size_(size),periodic_(periodic),viscous_(viscous),
     extrapolation_(order_,selected.projectionCoefficient) {
    if(!selected.usesILW() || !FDM::isILWAccuracy(order_) || !(h[0]>0.))
        throw std::invalid_argument("Invalid characteristic ILW selection or spacing");
    for(int a=0;a<2;++a)
        if(size[a]<1 || !(h[a+1]>=0.) || (h[a+1]>0. && size[a]-int(periodic[a])<order_+2))
            throw std::invalid_argument("Insufficient independent tangential nodes for characteristic ILW");
    std::vector<double> x;
    const int radius=(order_+1)/2;
    for(int l=-radius;l<=radius;++l) x.push_back(l);
    if(!Math::Derivative::finiteDifferenceWeights(x,1,first_) ||
       !Math::Derivative::finiteDifferenceWeights(x,2,second_))
        throw std::runtime_error("Singular tangential derivative stencil");
    lines_.resize(std::size_t(size[0])*size[1]);
    normal_.resize(lines_.size());
}

Values OpenFace::setLine(int line,const std::vector<Values>& inward,const FDM::CharacteristicPatch& bc,
                         const ThermophysicalContract& gas,Direction direction,double shift) {
    auto& derivatives=lines_.at(line);
    const auto& q=inward.at(0);
    const double c=std::sqrt(gas.gamma*gas.gasConstant*q[4]);
    Values scales{c,c,c,q[3],q[4],q[5],q[6]};
    extrapolation_.project(inward,scales,derivatives,viscous_ ? 7 : 5);
    auto& value=derivatives[0];
    if(viscous_ && !(value[5]>0. && value[6]>0.))
        throw std::domain_error(bc.name+": nonpositive extrapolated viscosity or conductivity");
    value=traceState(bc,gas,value,std::sqrt(gas.gamma*gas.gasConstant*value[4]),direction,shift);
    return value;
}

Values OpenFace::sample(int i,int j,int derivative) const {
    // At a compatible symmetry plane only its normal velocity has odd parity.
    int x[]={i,j};
    bool reflect[2]{};
    for(int t=0;t<2;++t) {
        const int end=size_[t]-1;
        if(periodic_[t]) x[t]=x[t]<0 ? x[t]+end : x[t]>=end ? x[t]-end : x[t];
        else if(x[t]<0 || x[t]>end) {
            x[t]=x[t]<0 ? -x[t] : 2*end-x[t];
            reflect[t]=true;
        }
    }
    auto q=lines_.at(x[0]+size_[0]*x[1]).at(derivative);
    for(int t=0;t<2;++t) if(reflect[t]) q[t+1]=-q[t+1];
    return q;
}

namespace {
using Gradient=std::array<Values,3>;
using Hessian=std::array<Gradient,3>;

// Derivatives in D and H carry h and h², where h is the normal spacing.
// The viscous forcing is evaluated from the interior jet before the acoustic solve.
void addViscous(Values& rhs,const Values& q,const Gradient& D,const Hessian& H,
                double h,double rho,double c,const ThermophysicalContract& gas) {
    Math::Tensor3 grad;
    for(int a=0;a<3;++a) for(int b=0;b<3;++b) grad[a][b]=D[b][a];
    const auto stress=Constitutive::Newtonian::stress(q[5],grad);
    const auto gradMu=Math::Vector3{D[0][5],D[1][5],D[2][5]};
    const auto extra=Constitutive::Newtonian::traction(stress,gradMu);
    double heat=0.;
    for(int a=0;a<3;++a) {
        double divStress=extra[a]/q[5];
        for(int b=0;b<3;++b) divStress+=q[5]*(H[b][b][a]+H[a][b][b]/3.);
        rhs[a]+=divStress/(h*rho*c*c);
        Math::Vector3 unit{};
        unit[a]=1.;
        heat+=dot(Constitutive::Newtonian::traction(stress,unit),grad[a])
             +q[6]*H[a][a][4]+D[a][6]*D[a][4];
    }
    rhs[3]+=(gas.gamma-1.)*heat/(h*rho*c*c*c);
    rhs[4]+=heat/(h*rho*gas.cv()*q[4]*c);
}
}

Values OpenFace::compatible(int i,int j,const FDM::CharacteristicPatch& bc,
                            const ThermophysicalContract& gas,Direction direction,double incidentRate) const {
    const auto& line=lines_[i+size_[0]*j];
    const auto& q=line.at(0);
    Gradient D{};
    Hessian H{};
    D[0]=line[1];
    H[0][0]=line[2];
    const int r=(order_+1)/2;
    for(int a=1;a<3;++a) if(h_[a]>0.) {
        const double ratio=h_[0]/h_[a];
        for(int l=-r;l<=r;++l) {
            const int s=i+(a==1 ? l : 0), t=j+(a==2 ? l : 0);
            const auto v=sample(s,t,0);
            for(int k=0;k<(viscous_?7:5);++k)
                D[a][k]+=ratio*first_[r+l]*(v[k]-q[k]);
            if(!viscous_) continue;
            const auto dn=sample(s,t,1);
            for(int k=0;k<5;++k) {
                H[a][a][k]+=ratio*ratio*second_[r+l]*(v[k]-q[k]);
                H[0][a][k]+=ratio*first_[r+l]*(dn[k]-line[1][k]);
            }
        }
        H[a][0]=H[0][a];
    }
    if(viscous_ && h_[1]>0. && h_[2]>0.) {
        const double ratio=h_[0]*h_[0]/(h_[1]*h_[2]);
        for(int l=-r;l<=r;++l) for(int m=-r;m<=r;++m) {
            const auto v=sample(i+l,j+m,0);
            for(int k=1;k<=2;++k) H[1][2][k]+=ratio*first_[r+l]*first_[r+m]*(v[k]-q[k]);
        }
        H[2][1]=H[1][2];
    }
    const double g=gas.gamma,c=std::sqrt(g*gas.gasConstant*q[4]),rho=q[3]/(gas.gasConstant*q[4]);
    const double M=q[0]/c;
    const Values scales{c,c,c,g*q[3],q[4],1.,1.};
    // In scaled primitive variables: h/c q_t = b - A_n h q_n.
    Values b{};
    for(int a=1;a<3;++a) if(h_[a]>0.) {
        for(int v=0;v<5;++v) b[v]-=(q[a]/c)*D[a][v]/scales[v];
        b[a]-=D[a][3]/scales[3];
        b[3]-=D[a][a]/c;
        b[4]-=(g-1.)*D[a][a]/c;
    }
    if(viscous_) addViscous(b,q,D,H,h_[0],rho,c,gas);
    // Eliminate the outgoing acoustic row (dUn/c + dp/(rho c²)) analytically.
    const double plus=D[0][0]/c+D[0][3]/scales[3];
    const double plusRate=b[0]+b[3]-(M+1.)*plus;
    double entropy=D[0][4]/q[4]-(g-1.)*D[0][3]/scales[3];
    double pressureRate=0.;
    Values z=D[0];
    if(bc.kind==Kind::TotalInlet) {
        if(!(M<0.)) throw std::domain_error(bc.name+": characteristic ILW inlet needs strictly inward flow");
        // T0, p0 and direction are constant, hence ds/dt=0 and U_t is parallel to direction.
        const double speed=std::hypot(q[0],q[1],q[2])/c;
        const double speedRate=plusRate/(direction[0]-speed);
        pressureRate=-speed*speedRate;
        entropy=(b[4]-(g-1.)*b[3])/M;
        for(int a=1;a<3;++a) z[a]=c*(b[a]-direction[a]*speedRate)/M;
    } else if(bc.kind==Kind::NonReflectingOutlet) {
        // dJ-/dt includes the entropy contribution when temperature varies.
        const double entropyRate=b[4]-(g-1.)*b[3]-M*entropy;
        pressureRate=.5*(plusRate-entropyRate/(g-1.)-h_[0]*incidentRate/(c*c));
    }
    const double dp=(plus-b[3]+pressureRate)/(1.-M);
    z[0]=c*(plus-dp);
    z[3]=scales[3]*dp;
    z[4]=q[4]*(entropy+(g-1.)*dp);
    for(double value:z) if(!std::isfinite(value))
        throw std::domain_error(bc.name+": non-finite compatible normal derivative");
    return z;
}

void OpenFace::impose(const FDM::CharacteristicPatch& bc,const ThermophysicalContract& gas,
                      Direction direction,double incidentRate) {
    // Every mixed derivative must read the same unmodified interior estimate.
    for(int j=0;j<size_[1];++j) for(int i=0;i<size_[0];++i)
        normal_[i+size_[0]*j]=compatible(i,j,bc,gas,direction,incidentRate);
    for(std::size_t n=0;n<lines_.size();++n) lines_[n][1]=normal_[n];
}

Values OpenFace::at(int line,int layer) const {
    return Math::Taylor::evaluate1D<7>(lines_.at(line),layer,order_-1);
}
}
