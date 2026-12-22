/// @file bound.cpp
/// @brief Run the same manufactured wall data through the STL reader, B-rep, field and production Ghost slots.
#include "stlWall.h"
#include "models/ibm/method/ghost/SF_viscousStencil.h"
#include "models/physics/EOS/SF_perfectGasEOS.h"
#include "models/physics/fluidStateModel/SF_singleFluidStateModel.h"
#include "core/field/SF_field.h"
#include "models/ibm/SF_cellType.h"
#include <set>

using Choice=SF::FDM::GhostReconstruction;
using Gas=SF::Physics::EOS::PerfectGasEOS;
using Model=SF::Physics::FluidStateModel::SingleFluidStateModel;

void exercise(const STL& mesh,bool sphere,double h,int r,Point origin={}) {
    std::cout<<"setup sphere "<<sphere<<" r "<<r<<" h "<<h<<'\n';
    const int g=3,rad=r+3;
    const int below=sphere ? 3 : rad;
    const Index centre{rad+g,g+below,rad+g};
    const Point first=h*Point{.23,.37,-.31};
    SF::Field f;
    auto model=std::make_shared<Model>(std::make_shared<Gas>(1.4,1.),mu,kappa);
    f.setStateModel(model);
    f.setup(2*rad+1,rad+below+1,2*rad+1,g);
    const auto point=[&](Index at){return first+h*Point{double(at[0]),double(at[1]),double(at[2])};};
    const auto cell=[&](Index at){return f.getIdx(centre[0]+at[0],centre[1]+at[1],centre[2]+at[2]);};
    for(int k=g;k<g+f.NZ();++k) for(int j=g;j<g+f.NY();++j) for(int i=g;i<g+f.NX();++i) {
        Point p=point({i-centre[0],j-centre[1],k-centre[2]});
        f.X(i,j,k)=p.x+origin.x;f.Y(i,j,k)=p.y+origin.y;f.Z(i,j,k)=p.z+origin.z;
        auto w=manufactured(p,sphere);
        double q[5];
        model->conservativeFromVelocityPT({w.tangent,w.normal,w.span},w.pressure,w.temperature,q,5);
        for(int v=0;v<5;++v) f(i,j,k,v)=q[v];
    }
    f.invalidateThermodynamicCache();
    Choice choice{Choice::Method::ViscousCompatibility,r,sphere?Choice::Surface::Closed:Choice::Surface::Sheet};
    choice.seedLayers=1;
    SF::IBM::GhostIBM::ViscousStencil bound(f,mesh,choice.viscousWall(SF::FDM::WallTemperature{}),choice.surface,choice.seedLayers);
    std::map<std::pair<int,int>,int> slots;
    std::array<double,5> errors{};
    std::set<int> used;
    std::array<bool,6> cuts{};
    const auto evaluate=[&](bool bind) {
        Flux total{};
        for(int n=0;n<3;++n) for(int side:{-1,1}) {
            Index left{},right{};
            left[n]=side<0?-1:0;
            right[n]=left[n]+1;
            const auto fluid=[&](Index at){return SF::IBM::isFluidCell(f,centre[0]+at[0],centre[1]+at[1],centre[2]+at[2]);};
            auto& split=cuts[2*n+(side>0)];
            if(bind) split=fluid(left) && fluid(right) && bound.bindSample(cell(left),cell(right))>=0;
            const auto face=SF::Viscous::central6Face(n,{h,h,h},[&](int offset,int tangent,int shift){
                Index target=left;
                target[n]+=offset;
                target[tangent]+=shift;
                const Index reader=split ? Index{} : (fluid(left) && (!fluid(right) || offset<=0) ? left : right);
                const auto key=std::make_pair(cell(reader),cell(target));
                if(bind && !slots.count(key)) slots[key]=bound.bindSample(key.first,key.second);
                auto w=manufactured(point(target),sphere);
                const auto slot=slots.at(key);
                if(slot>=0 && !bind) {
                    used.insert(slot);
                    const auto s=model->close(bound.sample(slot),5);
                    std::array<double,5> diff{s.velocity[0]-w.tangent,s.velocity[1]-w.normal,
                                           s.velocity[2]-w.span,s.pressure-w.pressure,s.temperature-w.temperature};
                    for(int v=0;v<5;++v) {
                        if(!std::isfinite(diff[v])) throw std::runtime_error("Nonfinite Ghost defect");
                        errors[v]=std::max(errors[v],std::abs(diff[v]));
                    }
                    w={s.velocity[0],s.velocity[1],s.velocity[2],s.pressure,s.temperature};
                }
                return ViscousSample{{w.tangent,w.normal,w.span},w.temperature,mu,kappa};
            });
            for(int i=0;i<4;++i) total[i]+=side*face[i]/h;
        }
        return total;
    };
    const auto analyticRHS=analytic(first,sphere);
    const auto uncut=evaluate(true);
    bound.finishBinding(mu);
    bound.publish();
    const auto closed=evaluate(false);
    double base=0.,res=0.;
    for(int i=0;i<4;++i) {
        if(!std::isfinite(closed[i])) throw std::runtime_error("Non-finite viscous stencil");
        base=std::max(base,std::abs(uncut[i]-analyticRHS[i]));
        res=std::max(res,std::abs(closed[i]-analyticRHS[i]));
    }
    if(used.empty()) throw std::runtime_error("No immersed samples");
    std::cout<<"bound sphere "<<sphere<<" r "<<r<<" h "<<h<<" slots "<<used.size()
        <<" ghost "<<*std::max_element(errors.begin(),errors.end())<<" uncut "<<base<<" residual "<<res
        <<" Ux "<<errors[0]<<" Uy "<<errors[1]<<" Uz "<<errors[2]<<" p "<<errors[3]<<" T "<<errors[4]<<'\n';
}

int main(int argc,char** argv) {
    std::cout<<std::setprecision(14)<<std::unitbuf;
    const std::string group=argc==2 ? argv[1] : "";
    if(argc>2 || (!group.empty() && group!="translated" && group!="roundtrip"))
        throw std::invalid_argument("Expected no option, translated or roundtrip");
    const bool shifted=!group.empty();
    const auto origin=shifted?Point{2.4,3.,-1.6}:Point{};
    for(bool sphere:{false,true}) for(double h:{.04,.02,.01,.005,.0025,.00125,.000625}) {
        // The uncut reference on the last two levels already reaches the roundoff floor at r=5.
        const int maxOrder=h<.0025 ? 3:5;
        if(shifted && (!sphere || maxOrder<5)) continue;
        const auto file=std::string("result/")+(sphere?"sphere-":"plane-")+std::to_string(h)+".stl";
        surface(file,sphere,h,origin,group=="roundtrip");
        STL mesh;
        if(!mesh.loadSTLFiles({file},".")) throw std::runtime_error("Failed to load STL");
        for(int r=shifted?5:1;r<=maxOrder;++r) exercise(mesh,sphere,h,r,group=="translated"?origin:Point{});
    }
}
