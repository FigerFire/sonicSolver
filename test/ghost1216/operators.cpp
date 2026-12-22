/// @file operators.cpp
/// @brief 直接调用生产分侧模板、特征 WENO5 和 Central6，比较两侧各自的解析延拓。
#include "models/ibm/method/ghost/SF_viscousStencil.h"
#include "models/ibm/geoProcessing/SF_STLGeometry.h"
#include "models/physics/EOS/SF_perfectGasEOS.h"
#include "models/physics/fluidStateModel/SF_singleFluidStateModel.h"
#include "solver/discretization/structured/SF_boundarySupport.h"
#include "solver/discretization/convection/SF_div.h"
#include "solver/discretization/diffusion/SF_laplacian.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using namespace SF;
using namespace SF::IBM::GhostIBM;
using namespace SF::Physics::FluidStateModel;
using Choice=FDM::GhostReconstruction;
using Gas=Physics::EOS::PerfectGasEOS;
int g=3;
constexpr int nx=17,ny=21;
int mid=g+ny/2,center=g+nx/2;
constexpr double mu=.12,kappa=.42;
constexpr Choice sheet{Choice::Method::ViscousCompatibility,5,Choice::Surface::Sheet};

void require(bool ok,const char* why) { if (!ok) throw std::runtime_error(why); }
template<class F> void reject(const char* expected,F fn) {
    try { fn(); } catch (const std::runtime_error& e) {
        if (std::string(e.what()).find(expected)==std::string::npos) throw;
        std::cout<<"rejected "<<e.what()<<'\n';
        return;
    }
    throw std::runtime_error("Expected rejection");
}

// A test model, independent of the production five-state characteristic kernel.
// Its sixth variable has an explicit algebraic closure, not an extra transport equation.
class Reordered final : public Model {
    SingleFluidStateModel gas{std::make_shared<Gas>(1.4,1.,2.5),mu,kappa};
    std::vector<Variable> vars{{"rhoE"},{"rhoV"},{"aux"},{"rho"},{"rhoW"},{"rhoU"}};
    State::StateLayout storage{{{"rhoE"},{"rhoV"},{"aux"},{"rho"},{"rhoW"},{"rhoU"}}};
public:
    bool omit=false;
    Family family() const override { return Family::SingleFluid; }
    const State::StateLayout& layout() const override {return storage;}
    const std::vector<Variable>& primaryVariables() const override {return vars;}
    int densityVariableCount() const override {return 1;}
    int momentumIndex(int i) const override {return std::array<int,3>{5,1,4}.at(i);}
    int energyIndex() const override {return 0;}
    ThermodynamicState close(const double* q,int n) const override {
        require(n==6 && q[2]==2.*q[3],"incomplete synthetic state");
        double packed[]={q[3],q[5],q[1],q[4],q[0]};
        return gas.close(packed,5);
    }
    void conservativeFromVelocityPT(const std::array<double,3>& v,double p,double t,double* q,int n) const override {
        require(n==6,"wrong extent");
        double packed[5];
        gas.conservativeFromVelocityPT(v,p,t,packed,5);
        q[3]=packed[0];q[0]=packed[4];q[1]=packed[2];q[4]=packed[3];q[5]=packed[1];
        if (!omit) q[2]=2*q[3];
    }
};

struct Primitive {std::array<double,3> u; double p,t;};
Primitive stokes(double x,double y,int side) {
    const double a=.25*side;
    return {{(.3*side+a*x)*y,-.5*a*y*y,.13*side*y},5.+.6*side-mu*a*y,3.+.04*x+.09*y*y};
}
std::shared_ptr<Model> standard() {
    return std::make_shared<SingleFluidStateModel>(std::make_shared<Gas>(1.4,1.),mu,kappa);
}
void setup(Field& f,double h,double phase,std::shared_ptr<Model> model=standard()) {
    f.setStateModel(model);
    f.setup(nx,ny,1,g);
    for (int k=0;k<f.MZ();++k) for (int j=0;j<f.MY();++j) for (int i=0;i<f.MX();++i) {
        f.X(i,j,k)=(i-center)*h;
        f.Y(i,j,k)=(j-mid-phase)*h;
        f.Z(i,j,k)=k-g;
        f.XiX(i,j,k)=1./h; f.EtY(i,j,k)=1./h; f.ZeZ(i,j,k)=1.;
        f.Jac(i,j,k)=1./(h*h);
    }
}
template<class F> void fill(Field& f,F fn) {
    for (int k=0;k<f.MZ();++k) for (int j=0;j<f.MY();++j) for (int i=0;i<f.MX();++i) {
        const auto w=fn(f.X(i,j,k),f.Y(i,j,k));
        double q[6];
        f.stateModel()->conservativeFromVelocityPT(w.u,w.p,w.t,q,f.NVar());
        for(int v=0;v<f.NVar();++v) f(i,j,k,v)=q[v];
    }
    f.invalidateThermodynamicCache();
}
void writePlate(const std::string& path,double width,double slope=0.) {
    std::ofstream out(path);
    out<<std::setprecision(17)<<"solid flat\n";
    auto wall=[&](double x,double y,double X,double Y) {
        for(int s=0;s<2;++s) {
            out<<" facet normal 0 1 0\n outer loop\n";
            const auto v=[&](double a,double b,int c){out<<" vertex "<<a<<" "<<b<<" "<<c<<'\n';};
            v(x,y,-1);
            if(!s) v(X,Y,-1);
            v(X,Y,1);
            if(s) v(x,y,1);
            out<<" endloop\nendfacet\n";
        }
    };
    const double a=width/2;
    wall(-8,-a-8*slope,8,-a+8*slope);
    if(width>0.) {wall(8,-a,8,a);wall(8,a,-8,a);wall(-8,a,-8,-a);}
    out<<"endsolid flat\n";
}

void reordered(const IBM::GeoProcessing::STLGeometry& geometry,double thickness) {
    auto gas=std::make_shared<Reordered>();
    Field f; f.setStorageLayout(FieldStorageLayout::SoA);
    setup(f,.1,.37,gas);
    auto choice=sheet;
    if (thickness) choice.surface=Choice::Surface::Closed;
    ViscousStencil wall(f,geometry,choice.viscousWall(SF::FDM::WallTemperature{}),choice.surface,choice.seedLayers);
    auto exact=[&](double x,double y,int side){return stokes(x,y-(side>0?1.:-1.)*thickness/2,side);};
    fill(f,[&](double x,double y){return exact(x,y,y>0.?2:-1);});
    const int lower=f.getIdx(center,mid,g),upper=f.getIdx(center,mid+1,g);
    const int lo=wall.bindSample(lower,upper),hi=wall.bindSample(upper,lower);
    require(lo>=0 && hi>=0 && hi!=lo,"two virtual samples");
    wall.finishBinding(mu);
    reject("has not been published",[&]{(void)wall.sample(lo);});
    wall.publish();
    double err=0.;
    for (int i=0;i<2;++i) {
        const double* q=wall.sample(i ? hi : lo);
        const auto w=exact(0.,f.Y(center,i ? mid : mid+1,g),i ? 2 : -1);
        // Compute the reference independently of the model's inverse, including its energy datum.
        const double rho=w.p/w.t;
        const double speed2=w.u[0]*w.u[0]+w.u[1]*w.u[1]+w.u[2]*w.u[2];
        const double reference[]={2.5*w.p+rho*(2.5+.5*speed2),rho*w.u[1],2.*rho,rho,rho*w.u[2],rho*w.u[0]};
        for(int v=0;v<6;++v) {
            require(std::isfinite(q[v]),"non-finite sample");
            err=std::max(err,std::abs(q[v]-reference[v]));
        }
        (void)gas->close(q,6);
    }
    std::cout<<"permuted SoA 6 with e0=2.5 thickness "<<thickness<<" max |dQ| "<<err<<'\n';
    require(err<5.e-10,"variable permutation or ghost-side leakage");
    gas->omit=true;
    reject("did not produce all finite components",[&]{wall.publish();});
    reject("has not been published",[&]{(void)wall.sample(hi);});
}

// A single wall coordinate can have two limiting pressures, with neither stored in physical Q.
void sharedTarget(const IBM::GeoProcessing::STLGeometry& geometry) {
    Field f; setup(f,.1,0.);
    ViscousStencil wall(f,geometry,sheet.viscousWall(SF::FDM::WallTemperature{}),sheet.surface,sheet.seedLayers);
    fill(f,[](double x,double y){return stokes(x,y,y>0.?2:-1);});
    const int target=f.getIdx(center,mid,g);
    const int below=wall.bindSample(f.getIdx(center,mid-1,g),target);
    const int above=wall.bindSample(f.getIdx(center,mid+1,g),target);
    require(below>=0 && above>=0 && above!=below,"same target must have distinct sides");
    wall.finishBinding(mu);
    std::array<double,5> saved{};
    for (int v=0;v<5;++v) saved[v]=f(center,mid,g,v);
    wall.publish();
    const auto lo=f.stateModel()->close(wall.sample(below),5);
    const auto hi=f.stateModel()->close(wall.sample(above),5);
    require(std::abs(lo.pressure-4.4)<1.e-10 && std::abs(hi.pressure-6.2)<1.e-10,"wall pressure traces");
    for(int v=0;v<3;++v)
        require(std::abs(lo.velocity[v])<1.e-10 && std::abs(hi.velocity[v])<1.e-10,"wall velocity traces");
    for (int v=0;v<5;++v) require(f(center,mid,g,v)==saved[v],"wall overwritten in physical Q");
    std::cout<<"one target, two traces p "<<lo.pressure<<" "<<hi.pressure<<" physical Q unchanged\n";
}

enum class Part { Convection, Diffusion, Combined };
const auto defaultRecipe=FDM::builtInConvectionRecipe(FDM::ConvectionScheme::WENO5,FDM::FluxSplitter::LaxFriedrichs);
struct Assembly {
    Residual residual;
    FluxField flux;
    void run(Field& f,const Flux::FacePlan& plan,Part part,const FDM::TermRecipe& recipe=defaultRecipe) {
        residual.setup(f.MX(),f.MY(),f.MZ(),f.NVar());
        flux.setup(3*f.TotalSize(),f.NVar());
        if (part!=Part::Diffusion)
            divDispatch(f,flux,residual,recipe,.001,plan,1.4,*f.stateModel());
        if (part!=Part::Convection) subtractCentral6(f,residual,{mu,1.,1.4,1.,nullptr},&plan);
    }
    double get(const Field& f,int i,int j,int v) const {
        const double value=Math::localSpatialResidual(f,residual,i,j,g,v);
        require(std::isfinite(value),"non-finite local residual");
        return value;
    }
};
void splitTest(const IBM::GeoProcessing::STLGeometry& geometry,double phase,double slope=0.,const FDM::TermRecipe& recipe=defaultRecipe) {
    Field f,ref;
    setup(f,.1,phase);setup(ref,.1,phase);
    const double c=1./std::hypot(1.,slope),s=slope*c;
    const auto signedY=[&](int i,int j){return c*f.Y(i,j,g)-s*f.X(i,j,g);};
    const auto rotated=[&](double x,double y,int side) {
        auto q=stokes(c*x+s*y,c*y-s*x,side);
        q.u={c*q.u[0]-s*q.u[1],s*q.u[0]+c*q.u[1],q.u[2]};
        return q;
    };
    int crossed=0;
    for (int j=g;j<g+ny;++j) for (int i=g;i<g+nx;++i) {
        if (j+1<g+ny && signedY(i,j)*signedY(i,j+1)<0.) ++crossed;
        if (i+1<g+nx && signedY(i,j)*signedY(i+1,j)<0.) ++crossed;
    }
    ViscousStencil wall(f,geometry,sheet.viscousWall(SF::FDM::WallTemperature{}),sheet.surface,sheet.seedLayers);
    fill(f,[&](double x,double y){return rotated(x,y,y>slope*x?2:-1);});
    const auto plan=Flux::buildBoundarySupport(f,wall,mu,Flux::faceSupport(recipe.convection(),FDM::ViscousScheme::Central6));
    wall.publish();
    int splits=0,transverse=0;
    for(const auto& side:plan.sides) {
        if (side.split) ++splits;
        for(std::size_t j=0;j<side.slots.size();++j)
            if (plan.support.points[j].transverse && side.slots[j]>=0) ++transverse;
    }
    require(splits==2*crossed && transverse>0,"support registration");
    for(Part part:{Part::Convection,Part::Diffusion,Part::Combined}) {
        fill(f,[&](double x,double y){return rotated(x,y,y>slope*x?2:-1);});
        wall.publish();
        Assembly both,one,next;
        both.run(f,plan,part,recipe);
        double difference=0.,leak=0.,change=0.;
        for(int side:{-1,2}) {
            fill(ref,[&](double x,double y){return rotated(x,y,side);});
            one.run(ref,{},part,recipe);
            for (int j=g;j<g+ny;++j) for (int i=g;i<g+nx;++i) if (side*signedY(i,j)>0.) {
                for (int v=0;v<5;++v)
                    difference=std::max(difference,std::abs(both.get(f,i,j,v)-one.get(ref,i,j,v)));
            }
        }
        for(int i=g;i<g+nx;++i) for(int j=g;j<g+ny;++j) for (int d=0;d<2;++d) {
            if (i+(d==0)>=g+nx || j+(d==1)>=g+ny || signedY(i,j)*signedY(i+(d==0),j+(d==1))>=0.) continue;
            const auto face=d*f.TotalSize()+f.getIdx(i,j,g);
            for (int v=0;v<5;++v) {
                if (part!=Part::Diffusion) require(both.flux(face,v)==0.,"common convective flux through wall");
                const double dir=d==0 ? both.residual.x(i,j,g,v) : both.residual.y(i,j,g,v);
                require(dir==0.,"common directional flux through wall");
            }
        }
        fill(f,[&](double x,double y){return rotated(x,y,y>slope*x?5:-1);});
        wall.publish();
        next.run(f,plan,part,recipe);
        for(int j=g;j<g+ny;++j) for(int i=g;i<g+nx;++i) for(int v=0;v<5;++v) {
            const double delta=std::abs(next.get(f,i,j,v)-both.get(f,i,j,v));
            if(signedY(i,j)<0.) leak=std::max(leak,delta);
            if(signedY(i,j)>0.) change=std::max(change,delta);
        }
        const char* label=part==Part::Convection?"Convection":part==Part::Diffusion?"Central6":"Combined";
        std::cout<<FDM::toString(recipe.id())<<" "<<label<<" slope "<<slope<<" phase "<<phase<<" split "<<splits/2
                 <<" transverse "<<transverse<<" max |R-Rext| "<<difference<<" lower leak "<<leak
                 <<" upper change "<<change<<'\n';
        require(difference<1.e-7 && leak==0. && change>1.e-4,"split flux or directional divergence");
        both.residual.clear();
        for (int j=g;j<g+ny;++j) for (int i=g;i<g+nx;++i) for (int v=0;v<5;++v)
            require(both.get(f,i,j,v)==0.,"previous stage flux remained");
    }
}

constexpr double ax=.42,ay=-1.9;
constexpr double coeff[]={1.,.35,-.3};
Primitive smooth(double x,double y) {
    const double b=y*y*std::exp(ax*x+ay*y),f=y*b;
    return {{f,coeff[1]*f,coeff[2]*f},5.+.25*b,3.+b};
}
// Exact spatial terms in div F - div Fv. No time evolution or source balancing.
std::array<double,5> exactTerm(double x,double y,bool viscous) {
    const auto w=smooth(x,y);
    const double s=std::exp(ax*x+ay*y),b=s*y*y,f=b*y;
    const double by=s*(2*y+ay*y*y),byy=s*(2.+4.*ay*y+ay*ay*y*y);
    const double fx=ax*f,fy=b+y*by,fxx=ax*fx,fyy=2.*by+y*byy,fxy=ax*fy;
    const double d=coeff[0]*fx+coeff[1]*fy;
    const double aa=1.+coeff[1]*coeff[1]+coeff[2]*coeff[2];
    std::array<double,5> out{};
    if (viscous) {
        const double gradDiv[]={fxx+coeff[1]*fxy,fxy+coeff[1]*fyy,0.};
        double work=0.;
        for(int i=0;i<3;++i) {
            out[1+i]=-mu*(coeff[i]*(fxx+fyy)+gradDiv[i]/3.);
            work+=w.u[i]*out[1+i];
        }
        out[E]=work-mu*(aa*(fx*fx+fy*fy)+d*d/3.)-kappa*(ax*ax*b+byy);
    } else {
        const double rho=w.p/w.t;
        const double db=ax*b+coeff[1]*by;
        const double drho=(.25-rho)*db/w.t;
        out[RHO]=drho*f+rho*d;
        for(int i=0;i<3;++i) out[1+i]=coeff[i]*(out[RHO]*f+rho*f*d);
        out[RU]+=.25*ax*b;out[RV]+=.25*by;
        out[E]=3.5*(.25*db*f+w.p*d)+.5*aa*(out[RHO]*f*f+2.*rho*f*f*d);
    }
    return out;
}
void convergence(const IBM::GeoProcessing::STLGeometry& geometry,int order) {
    double previous[5]{};
    for (double h:{.08,.04,.02,.01,.005}) {
        Field f;
        setup(f,h,.37);
        auto choice=sheet;choice.order=order;
        ViscousStencil wall(f,geometry,choice.viscousWall(SF::FDM::WallTemperature{}),choice.surface,choice.seedLayers);
        fill(f,smooth);
        const auto plan=Flux::buildBoundarySupport(f,wall,mu,Flux::faceSupport(FDM::ConvectionScheme::WENO5,FDM::ViscousScheme::Central6));
        wall.publish();
        double err[5]{};
        for(bool viscous:{true,false}) {
            Assembly cut,uncut;
            const auto part=viscous?Part::Diffusion:Part::Convection;
            cut.run(f,plan,part);
            uncut.run(f,{},part);
            for (int j:{mid,mid+1}) {
                const auto exact=exactTerm(0.,f.Y(center,j,g),viscous);
                for (int v=0;v<5;++v) {
                    const double a=cut.get(f,center,j,v),b=uncut.get(f,center,j,v);
                    const int col=viscous ? (v==E?1:0) : 2;
                    err[col]=std::max(err[col],std::abs(a-exact[v]));
                    err[viscous?3:4]=std::max(err[viscous?3:4],std::abs(a-b));
                }
            }
        }
        std::cout<<"RHS "<<order<<" h "<<h;
        for(int c=0;c<5;++c) {
            const double rate=previous[c] ? std::log2(previous[c]/err[c]) : 0.;
            std::cout<<" "<<err[c]<<" "<<rate;
            if (h==.005) {
                require(std::isfinite(err[c]) && std::isfinite(rate) && rate>order-.35,"first-layer convergence");
                if (c==4) require(rate>order+.6,"StateWENO5 extension error convergence");
            }
            previous[c]=err[c];
        }
        std::cout<<'\n';
    }
}

// Changing pressure behind the curved wall must not affect its continuation on the reader's side.
void curvedStencil() {
    constexpr double K=-.65;
    const auto exact=[](double x,double y) {
        const double d=y-K*x*x/2., c=std::exp(.6*x-1.7*y);
        return Primitive{{d+d*d*d*c,.7*d*d*d*c,-.3*d*d*d*c},5.-4./3.*mu*K*x+d*d*c,
            3.+x+K*x*y-K*K*x*x*x/6.+.8*d*d*c};
    };
    double previous=0.;
    int level=0;
    for (double h:{.08,.04,.02,.01,.005}) {
        const auto file="curve"+std::to_string(++level)+".stl";
        std::ofstream out(file);
        out<<std::setprecision(17)<<"solid curve\n";
        for (int i=-36;i<36;++i) {
            const double a=(i+.23)*h/2.,b=(i+1+.23)*h/2.;
            const auto v=[&](double x,int z){out<<" vertex "<<x<<" "<<K*x*x/2.<<" "<<z<<'\n';};
            for (int s=0;s<2;++s) {
                out<<"facet normal 0 1 0\n outer loop\n";
                v(a,-1); if (!s) v(b,-1); v(b,1); if (s) v(a,1);
                out<<" endloop\nendfacet\n";
            }
        }
        out<<"endsolid curve\n";
        out.close();
        IBM::GeoProcessing::STLGeometry geometry;
        require(geometry.loadSTLFiles({file},"."),"load curved STL");
        Field f; setup(f,h,.37);
        ViscousStencil wall(f,geometry,sheet.viscousWall(SF::FDM::WallTemperature{}),sheet.surface,sheet.seedLayers);
        auto set=[&](double pressure) {
            fill(f,[&](double x,double y){return y>K*x*x/2.?exact(x,y):Primitive{{0.,0.,0.},pressure,4.};});
        };
        set(15.);
        std::vector<std::pair<int,Primitive>> slots;
        for(int j=0;j<3;++j) for (int i=-2;i<=2;++i) {
            int idx=wall.bindSample(f.getIdx(center,mid+1,g),f.getIdx(center+i,mid-j,g));
            require(idx>=0,"missed curved intersection");
            slots.emplace_back(idx,exact(i*h,(-j-.37)*h));
        }
        wall.finishBinding(mu);
        wall.publish();
        std::vector<double> all;
        double err=0.;
        for (const auto& [slot,w]:slots) {
            const auto* q=wall.sample(slot);
            const auto t=f.stateModel()->close(q,5);
            err=std::max({err,std::abs(t.pressure-w.p),std::abs(t.temperature-w.t)});
            for(int i=0;i<3;++i) err=std::max(err,std::abs(t.velocity[i]-w.u[i]));
            all.insert(all.end(),q,q+5);
        }
        set(51.);
        wall.publish();
        int at=0;
        for (const auto& slot:slots) for (int i=0;i<5;++i)
            require(all[at++]==wall.sample(slot.first)[i],"curved wall leaked opposite state");
        const double rate=previous?std::log2(previous/err):0.;
        std::cout<<"curved STL h "<<h<<" maxabs "<<err<<" rate "<<rate<<" leak 0\n";
        if (h==.005) require(rate>6.5 && err<1.e-10,"curved STL convergence");
        previous=err;
    }
}
int main() {
    std::cout<<std::setprecision(12)<<std::unitbuf;
    Math::resetActiveDirections();
    Math::deactivateDirection(2);
    IBM::GeoProcessing::STLGeometry plate,thin;
    writePlate("sheet.stl",0.);
    writePlate("thin.stl",.02);
    require(plate.loadSTLFiles({"sheet.stl"},".") && thin.loadSTLFiles({"thin.stl"},"."),"load STL");
    curvedStencil();
    sharedTarget(plate);
    reordered(plate,0.);
    reordered(thin,.02);
    for(double phase:{.37,.0,.001,.999}) splitTest(plate,phase);
    IBM::GeoProcessing::STLGeometry oblique;
    writePlate("oblique.stl",0.,.4);
    require(oblique.loadSTLFiles({"oblique.stl"},"."),"load inclined plate");
    splitTest(oblique,.37,.4);
    for(int order=1;order<=5;++order) convergence(plate,order);
    using C=FDM::ConvectionScheme;
    using F=FDM::FluxSplitter;
    using W=FDM::WaveSpeed;
    for (auto recipe:{FDM::builtInConvectionRecipe(C::WENO3,F::LaxFriedrichs),
                      FDM::builtInConvectionRecipe(C::TENO5,F::LaxFriedrichs),
                      FDM::fdWeno5Recipe(F::StegerWarming,W::None),
                      FDM::fdWeno5Recipe(F::LaxFriedrichs,W::StencilMax),
                      FDM::fdWeno5Recipe(F::LaxFriedrichs,W::CharacteristicStencilMax),
                      FDM::builtInConvectionRecipe(C::WENO7,F::LaxFriedrichs)}) {
        g=recipe.haloWidth()>3?recipe.haloWidth():3;
        mid=g+ny/2;center=g+nx/2;
        splitTest(oblique,.37,.4,recipe);
    }
}
