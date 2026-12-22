/// @file open.cpp
/// @brief Independent instantaneous NS jets with analytic normal extension for all three trace laws.
#include "solver/boundary/reconstruction/ILW/SF_openBoundary.h"
#include <iostream>
#include <iomanip>
#include <cmath>

using namespace SF::Boundary::Characteristic;
using Patch=SF::FDM::CharacteristicPatch;
using Kind=Patch::Kind;
constexpr double g=1.4,R=1.,cp=g/(g-1.),cv=cp-R,Pr=.75,mu=.012;
constexpr Direction dir{-.8,.36,.48};
constexpr double rate=.03;
double variableMu(double T) {return .017*std::pow(T,1.5)/(T+.4);}

Values analytic(Kind kind,double x,double y,double z,bool viscous,int r) {
    Values q{},dx{},ddx{};
    if(kind==Kind::TotalInlet) {
        // Constant boundary velocity and thermodynamic data. At this instant
        // dV/dt varies in y,z. The normal curvature cancels the viscous RHS.
        const double V=.4,T=1.,p=1.,u=dir[0]*V;
        const double a=.07+.02*std::sin(2*y+.2)*std::cos(3*z-.3);
        const double ay=.04*std::cos(2*y+.2)*std::cos(3*z-.3);
        const double az=-.06*std::sin(2*y+.2)*std::sin(3*z-.3);
        const double B=(V+u*dir[0])/(g-u*u);
        q={u,V*dir[1],V*dir[2],p,T,mu,mu*cp/Pr};
        dx={B*a,-dir[1]*a/u,-dir[2]*a/u,-dir[0]*a-u*B*a,(V*a/cp-(g-1)*B*a)/u};
        ddx[0]=(dir[1]*ay+dir[2]*az)/(4*u);
        ddx[1]=-B*ay/3;
        ddx[2]=-B*az/3;
        ddx[4]=-mu*(4./3*dx[0]*dx[0]+dx[1]*dx[1]+dx[2]*dx[2])/q[6];
    } else {
        const double Y=2*y+.4,Z=3*z-.7,sy=std::sin(Y),cy=std::cos(Y),sz=std::sin(Z),cz=std::cos(Z);
        const double c=std::sqrt(g)+.007*sy*cz,cY=.014*cy*cz,cZ=-.021*sy*sz;
        const double lapC=-.091*sy*cz;
        const double T=c*c/g,Ty=2*c*cY/g,Tz=2*c*cZ/g,lapT=2*(c*lapC+cY*cY+cZ*cZ)/g;
        const double u=.35+2*(c-std::sqrt(g))/(g-1.),uy=2*cY/(g-1.),uz=2*cZ/(g-1.);
        const double v=.04+.013*sy*cz,w=-.07+.017*cy*sz;
        const double vy=.026*cy*cz,vz=-.039*sy*sz,wy=-.034*sy*sz,wz=.051*cy*cz;
        const double a=.013*cy*sz,b=.045*sy*cz,d=-.03*cy*sz;
        const double by=.09*cy*cz,dz=-.09*cy*cz+.025;
        const double Tx=.018*sy,div=a+vy+wz;
        const double m=variableMu(T),mt=m*(1.5/T-1/(T+.4));
        const double wn=d+.025*z;
        q={u,v,w,1.,T,m,m*cp/Pr};
        dx={a,b,wn,0.,Tx};
        ddx={.09*sy,.05*cy,.08*cz,.12*sy,-.032*cz};
        const double stressWork=m*(2*(a*a+vy*vy+wz*wz)-2./3*div*div
            +std::pow(b+uy,2)+std::pow(wn+uz,2)+std::pow(vz+wy,2));
        const double heat=viscous ? stressWork+cp/Pr*(m*(ddx[4]+lapT)+mt*(Tx*Tx+Ty*Ty+Tz*Tz)):0.;
        if(kind==Kind::StaticOutlet) {
            // Fixed p gives p_t = 0.
            dx[3]=(-g*div+(g-1)*heat)/u;
        } else {
            // A prescribed dJ-/dt fixes p_x through normal momentum and temperature.
            const double rho=1/T;
            const double Tt=-u*Tx-v*Ty-w*Tz-(g-1)*T*div+heat/(rho*cv);
            const double force=viscous ? m*(4./3*ddx[0]+2*lapC/(g-1.)+(by+dz)/3.)
                 +mt*(Tx*(2*a-2./3*div)+Ty*(uy+b)+Tz*(uz+wn)):0.;
            dx[3]=force-rho*(rate+c*Tt/((g-1)*T)+u*a+v*uy+w*uz);
        }
    }
    // Ninth-order exponential extension is at the double-precision noise floor on the finest grid.
    // Use a shorter smooth wavelength without altering the first and second derivatives at the face.
    const double perturb=r==9 ? std::sin(16*x)-16*x : std::expm1(4*x)-4*x-8*x*x;
    for(int k=0;k<5;++k) q[k]+=x*dx[k]+.5*x*x*ddx[k]+.004*(k+1)*perturb;
    if(kind!=Kind::TotalInlet) {
        q[5]=variableMu(q[4]);q[6]=q[5]*cp/Pr;
    }
    return q;
}

int main() {
    std::cout<<std::setprecision(12)<<std::unitbuf;
    SF::ThermophysicalContract gas;
    gas.gamma=g;gas.gasConstant=R;
    int bad=0;
    for(auto kind:{Kind::TotalInlet,Kind::StaticOutlet,Kind::NonReflectingOutlet})
    for(bool viscous:{false,true}) for(int r:{3,5,7,9}) {
        Patch bc{};
        bc.name="manufactured";
        bc.kind=kind;
        bc.temperature=kind==Kind::TotalInlet ? 1.+.4*.4/(2*cp) : 1.;
        bc.pressure=std::pow(bc.temperature,cp);
        bc.normalVelocity=.35;
        const int half=(r+1)/2+1,n=2*half+1;
        double previous=0.;
        for(double h:{.08,.04,.02,.01,.005}) {
            // The ninth-order test wave is under-resolved on the two coarsest grids.
            if(r==9 && h>.02) continue;
            OpenFace open({SF::FDM::ExteriorReconstruction::Method::ILW,r,2.},
                          {h,.73*h,1.17*h},{n,n},{false,false},viscous);
            std::vector<Values> donors(2*r);
            for(int j=0;j<n;++j) for(int i=0;i<n;++i) {
                for(int l=1;l<=2*r;++l)
                    donors[l-1]=analytic(kind,-h*l,(i-half)*.73*h,(j-half)*1.17*h,viscous,r);
                open.setLine(i+n*j,donors,bc,gas,dir,0.);
            }
            open.impose(bc,gas,dir,kind==Kind::NonReflectingOutlet ? rate : 0.);
            double err=0.,face=0.;
            // Only interior tangential stencils, independent of edge parity and corner ownership.
            for(int j=-1;j<=1;++j) for(int i=-1;i<=1;++i) for(int l=0;l<=std::max(3,(r+1)/2);++l) {
                const auto exact=analytic(kind,h*l,i*.73*h,j*1.17*h,viscous,r);
                const auto b=open.at(i+half+n*(j+half),l);
                if(!(b[3]>0. && b[4]>0.)) throw std::runtime_error("nonphysical manufactured extension");
                for(int k=0;k<5;++k) {
                    const double diff=std::abs(exact[k]-b[k]);
                    if(!std::isfinite(diff)) throw std::runtime_error("nonfinite open boundary");
                    err=std::max(err,diff);
                    if(!l)face=std::max(face,diff);
                }
            }
            const double order=previous ? std::log2(previous/err) : 0.;
            std::cout<<"law "<<int(kind)<<" viscous "<<viscous<<" order "<<r<<" h "<<h
                     <<" trace "<<face<<" extension "<<err<<" observed "<<order<<'\n';
            if(h==.005 && !(order>r-.35 && err<previous)) ++bad;
            previous=err;
        }
    }
    return bad?1:0;
}
