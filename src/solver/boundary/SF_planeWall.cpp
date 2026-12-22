/// @file SF_planeWall.cpp
/// @brief 规则平壁的支撑选择、相容投影与当前版本发布。壁面与供体在不同节点，读取不依赖面遍历顺序。
#include "SF_planeWall.h"
#include "SF_boundary.h"
#include "reconstruction/ILW/SF_wallAlgorithm.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace SF::Boundary {
namespace {
using Index=std::array<int,3>;
int id(const Field& f,const Index& p) {return f.getIdx(p[0],p[1],p[2]);}
Index point(const Field& f,int cell) {
    Index p;
    f.getIJK(cell,p[0],p[1],p[2]);
    return p;
}
Index sample(const Field& f,Index p,const Index& offset) {
    for(int d=0;d<3;++d) p[d]+=offset[d];
    if(f.periodic.axis>=0) p[f.periodic.axis]=f.periodic.wrap(p[f.periodic.axis]);
    return p;
}
}

PlaneWall::PlaneWall(const System::BoundaryClosureContract& closure,const Field& f,
                     const Visibility& visible,const FDM::BoundaryConfig* exterior,std::set<int>& edges)
    :patch_(closure.viscousWall.value().exteriorPatch.value()),method_(closure.viscousWall->method) {
    const auto& wall=*closure.viscousWall;
    const bool opening=wall.pressureOpening();
    if(!opening) velocity_=std::get<System::ViscousWallLaw::Velocity>(wall.prescribed);
    const bool thermal=method_.thermal.has_value();
    const auto error=closure.id+": ";
    if(closure.order!=std::vector<System::BoundaryStep>{System::BoundaryStep::Physical})
        throw std::invalid_argument(error+"the viscous plane must run during physical boundary preparation");
    const int dim=Math::activeDimensionCount();
    if((dim!=2 && dim!=3) || thermal!=bool(exterior) || method_.order<1 || method_.order>5)
        throw std::invalid_argument(error+"expected a two- or three-dimensional viscous wall with matching state ports");
    if(!thermal && f.periodic.axis>=0)
        throw std::invalid_argument(error+"cell pressure boundaries do not have a periodic velocity/pressure stencil");
    if(opening && (thermal || f.NG()<1))
        throw std::invalid_argument(error+"a pressure opening requires a mechanical port and one exterior pressure layer");
    if(thermal && (f.NVar()!=5 || !f.hasStateModel() || !f.stateModel()->perfectGasGamma()))
        throw std::invalid_argument(error+"requires five conservative components and the bound gas model");
    const auto& cells=f.getSet(patch_);
    if(cells.empty()) throw std::invalid_argument(error+"missing boundary nodes");
    normal_=Geometry::activeBoundaryAxisForSet(f,patch_);
    if(visible && f.periodic.axis>=0)
        throw std::invalid_argument(error+"wrapped visibility segments through immersed geometry are not implemented");
    if(normal_<0 || normal_==f.periodic.axis)
        throw std::invalid_argument(error+"requires one physical nonperiodic normal");
    if(thermal && velocity_[normal_]!=0.)
        throw std::invalid_argument(error+"nonzero normal velocity needs a density and energy inflow/outflow law");
    tangent_=(normal_+1)%3;
    span_=(normal_+2)%3;
    if(!Math::isDirectionActiveIndex(tangent_)) std::swap(tangent_,span_);
    const int g=f.NG(),depth=method_.order+(opening?3:2);
    const int width=opening?1:depth+(depth%2==0);
    const Index size{f.NX(),f.NY(),f.NZ()},origin{g,g,g};
    const auto position=[&](Index p){return Geometry::point(f,p[0],p[1],p[2]);};
    const auto x0=position(origin);
    std::array<double,3> h{};
    for(int d=0;d<3;++d) if(Math::isDirectionActiveIndex(d)) {
        const int needed=d==normal_?depth:width;
        if(size[d]-(d==f.periodic.axis?1:2)<needed)
            throw std::invalid_argument(error+"insufficient independent interior nodes on axis "+std::to_string(d)
                +", need "+std::to_string(needed));
        auto next=origin;
        ++next[d];
        h[d]=position(next)[d]-x0[d];
        if(!(h[d]>0.) || !std::isfinite(h[d])) throw std::invalid_argument(error+"requires increasing Cartesian axes");
    }
    const auto check=[&](const Index& p) {
        const auto x=position(p);
        if(f.CellFlag(p[0],p[1],p[2])!=FLUID_CELL)
            throw std::invalid_argument(error+"immersed geometry cuts the wall or its interior support");
        auto base=origin;
        if(dim==2) base[span_]=p[span_];
        const auto start=position(base);
        for(int d=0;d<3;++d) {
            const double expected=start[d]+(p[d]-base[d])*h[d];
            if(!std::isfinite(x[d]) || !std::isfinite(expected) || std::abs(x[d]-expected)>
                1.e-9*h[normal_]+128.*std::numeric_limits<double>::epsilon()*std::abs(expected))
                throw std::invalid_argument(error+"requires uniform Cartesian support");
        }
    };
    // 与特征端面遵守同一对称棱边所有权。切向差分只在整面的外延完成后读取。
    std::map<int,Index> symmetry;
    std::set<int> occupied;
    if(exterior) {
        collectSideConditions(f,*exterior,patch_,occupied,symmetry);
        for(const auto& bc:exterior->characteristics) {
            const auto& side=f.getSet(bc.name);
            occupied.insert(side.begin(),side.end());
        }
    }
    std::set<int> unique;
    double impedance=0.;
    std::size_t impedanceCount=0;
    std::map<Index,std::size_t> starts;
    for(int cell:cells) {
        const auto p=point(f,cell);
        if(!Geometry::isPhysicalPoint(f,p[0],p[1],p[2])) continue;
        const int direction=p[normal_]==g?1:-1;
        if(!Geometry::onAxisBoundary(f,p[0],p[1],p[2],normal_) || !unique.insert(cell).second ||
           (!nodes_.empty() && inward_!=direction))
            throw std::invalid_argument(error+"requires exactly one complete, nonoverlapping physical face");
        inward_=direction;
        if(occupied.count(cell) || (symmetry.count(cell) && symmetry.at(cell)[normal_]))
            throw std::invalid_argument(error+"conflicting exterior writer at node "+std::to_string(cell));
        check(p);
        Index edge{},first{};
        for(int d:{tangent_,span_}) if(Math::isDirectionActiveIndex(d)) {
            const bool periodic=d==f.periodic.axis;
            if(!periodic && Geometry::onAxisBoundary(f,p[0],p[1],p[2],d)) {
                if(exterior && !symmetry[cell][d])
                    throw std::invalid_argument(error+"tangential edges require linear symmetry or periodicity");
                if(exterior && velocity_[d]!=0.)
                    throw std::invalid_argument(error+"prescribed velocity conflicts with transverse symmetry on axis "+std::to_string(d));
                edge[d]=p[d]==g?-1:1;
            }
            // 平移整个模板以避开另一面的物理节点。保持点数、次数和目标位置。
            first[d]=periodic?-width/2:std::clamp(p[d]-width/2,g+1,g+size[d]-1-width)-p[d];
        }
        if(edge!=Index{}) {
            if(!edges.insert(cell).second)
                throw std::invalid_argument(error+"intersecting coupled boundaries require a joint law at node "+std::to_string(cell));
            if(!exterior) {
                nodes_.push_back({p,edge,0});
                continue; // 交线沿用普通条件，当前面不为它构造投影行。
            }
        }
        const auto [it,created]=starts.emplace(first,windows_.size());
        if(created) {
            auto& stencil=windows_.emplace_back();
            for(int j=1;j<=depth;++j) for(int k=0;k<(dim==3?width:1);++k) for(int i=0;i<width;++i) {
                Index offset=first;
                offset[normal_]=inward_*j;
                offset[tangent_]+=i;
                offset[span_]+=k;
                stencil.offsets.push_back(offset);
            }
        }
        const auto& window=windows_[it->second];
        for(const auto& offset:window.offsets) {
            const auto q=sample(f,p,offset);
            check(q);
            if(visible && !visible(cell,id(f,q)))
                throw std::invalid_argument(error+"wall-to-donor segment crosses immersed geometry at node "+std::to_string(cell));
        }
        if(thermal && edge==Index{} && (f.periodic.axis<0 || p[f.periodic.axis]!=g+size[f.periodic.axis]-1)) {
            // 仅用相邻内点确定一次压差尺度，避免依赖未发布的横向端点或周期副本。
            auto q=p;
            q[normal_]+=inward_;
            const auto s=f.thermodynamicState(q[0],q[1],q[2]);
            if(!(s.density>0.) || !(s.soundSpeed>0.) || s.dynamicViscosity!=wall.mu || !(s.thermalConductivity>0.))
                throw std::invalid_argument(error+"invalid thermodynamic or transport input");
            impedance+=s.density*s.soundSpeed;
            ++impedanceCount;
        }
        nodes_.push_back({p,edge,it->second});
    }
    if(nodes_.size()!=std::size_t(size[tangent_])*size[span_])
        throw std::invalid_argument(error+"wall must cover the complete physical plane");
    if(opening) {
        if(windows_.size()!=1 || windows_.front().offsets.size()!=std::size_t(depth))
            throw std::logic_error(error+"pressure opening needs one uniform normal line");
        opening_.emplace(method_,h[normal_],wall.mu,std::get<double>(wall.prescribed));
        return;
    }
    const double length=depth*std::max({h[0],h[1],h[2]});
    // 无热方程时用黏性压差尺度 μ/L，无需声速或绝对参考压力。
    if(thermal && !impedanceCount) throw std::invalid_argument(error+"missing impedance support");
    impedance=thermal?impedance/impedanceCount:wall.mu/length;
    for(auto& window:windows_) {
        std::vector<ILW::SpacePoint> donors;
        for(const auto& d:window.offsets) donors.push_back({d[tangent_]*h[tangent_]/length,
            inward_*d[normal_]*h[normal_]/length,d[span_]*h[span_]/length});
        // Cell 梯度只消费端点。守恒模板还需要外层和横向混合导数。
        std::vector<ILW::SpacePoint> targets;
        for(int l=0;l<=(thermal?g:0);++l) targets.push_back({0.,-l*h[normal_]/length,0.});
        try {
            const double normalTransport=wall.advectionDensity*inward_*velocity_[normal_];
            const auto& force=wall.forceDensity;
            window.layers=ILW::planeProjection(dim,method_,length,wall.mu,impedance,donors,targets,normalTransport,
                                                {force[tangent_],inward_*force[normal_],force[span_]});
        } catch(const std::exception& e) {
            const auto& d=window.offsets.front();
            throw std::runtime_error(error+"tangential start ("+std::to_string(d[tangent_])+","+
                std::to_string(d[span_])+"): "+e.what());
        }
    }
}

template<class Value,class Read,class Write>
void PlaneWall::evaluate(const Field& f,Read read,Write write) const {
    ILW::WallEvaluation<Value> evaluation(method_);
    for(const auto& node:nodes_) {
        if(!method_.thermal && node.edge!=Index{}) continue;
        const auto& window=windows_[node.window];
        try {
            evaluation.apply(window.offsets,window.layers.data(),window.layers.size(),
                [&](const Index& offset){return read(sample(f,node.point,offset));},
                [&](std::size_t layer,const Value& result) {
                    Index p=node.point;
                    p[normal_]-=inward_*static_cast<int>(layer);
                    write(p,node.edge,layer,result,window.layers[layer]);
                });
        } catch(const std::exception& e) {
            throw std::runtime_error(patch_+" at wall node "+std::to_string(id(f,node.point))+": "+e.what());
        }
    }
}

void PlaneWall::apply(Field& f) const {
    if(!method_.thermal) throw std::logic_error("A mechanical wall cannot write thermodynamic state");
    f.invalidateThermodynamicCache();
    evaluate<ILW::WallValues>(f,[&](Index p) {
        const auto s=f.thermodynamicState(p[0],p[1],p[2]);
        if(!(s.density>0.) || !(s.pressure>0.) || !(s.temperature>0.) ||
           !std::isfinite(s.density) || !std::isfinite(s.pressure) || !std::isfinite(s.temperature))
            throw std::runtime_error("invalid wall donor at node "+std::to_string(id(f,p)));
        return ILW::WallValues{s.velocity[tangent_]-velocity_[tangent_],inward_*s.velocity[normal_],
                               s.velocity[span_]-velocity_[span_],s.pressure,s.temperature};
    },
    [&](Index p,Index edge,std::size_t layer,const ILW::WallValues& w,const ILW::WallProjection& row) {
        auto u=velocity_;
        if(layer) {
            u[tangent_]+=w.tangent;
            u[normal_]=inward_*w.normal;
            u[span_]+=w.span;
            for(int d=0;d<3;++d) if(edge[d]) u[d]=0.;
        }
        // 给定的物理值精确发布，外层保留壁面剪切。
        const double t=!layer && row.fixedTemperature>0.?row.fixedTemperature:w.temperature;
        std::array<double,5> q;
        q.fill(std::numeric_limits<double>::quiet_NaN());
        f.stateModel()->conservativeFromVelocityPT(u,w.pressure,t,q.data(),5);
        if(!std::all_of(q.begin(),q.end(),[](double v){return std::isfinite(v);}))
            throw std::runtime_error("invalid conservative state at exterior layer "+std::to_string(layer));
        for(int v=0;v<5;++v) f(p[0],p[1],p[2],v)=q[v];
    });
    for(const auto& node:nodes_) if(node.edge!=Index{})
        publishSymmetryEdges(f,node.point,normal_,-inward_,node.edge);
    f.invalidateThermodynamicCache();
}

int PlaneWall::bindPressure(const Field& f,const std::vector<FDM::CellBoundaryData>& velocity,
                            std::vector<unsigned char>& mask) const {
    if(opening_) throw std::logic_error("Prescribed pressure cannot also be a velocity-derived endpoint");
    enum : unsigned char { Prescribed=1, OtherValue=2, Gradient=4 };
    std::vector<unsigned char> flags(f.TotalSize(),0);
    for(const auto& bc:velocity) {
        const bool prescribed=std::equal(velocity_.begin(),velocity_.end(),bc.value.begin(),bc.value.end());
        const auto flag=bc.kind==FDM::ScalarBoundaryKind::FixedValue?(prescribed?Prescribed:OtherValue):Gradient;
        for(int cell:bc.cells) flags.at(cell)|=flag;
    }
    for(const auto& node:nodes_) {
        const int c=id(f,node.point);
        // 交线上的横向零梯度先于速度定值执行。不同定值写同一节点须显式解决冲突。
        if(flags.at(c)!=Prescribed && !(node.edge!=Index{} && flags[c]==(Prescribed|Gradient)))
            throw std::invalid_argument(patch_+": inconsistent prescribed velocity at node "+std::to_string(c));
        // Cell 边线沿用横向条件，避免多个写入者。压力梯度只在活动内部节点求值。
        if(node.edge!=Index{}) {
            if(!mask.at(c)) throw std::invalid_argument(patch_+": missing transverse pressure condition at wall edge");
        } else {
            if(mask.at(c)) throw std::invalid_argument(patch_+": multiple pressure writers at wall node "+std::to_string(c));
            mask[c]=1;
        }
    }
    return 2*normal_+(inward_<0);
}

int PlaneWall::bindOpening(const Field& f,const FDM::ScalarEquationData& velocity,
        const FDM::ScalarEquationData& pressure,std::vector<unsigned char>& exterior) const {
    if(!opening_) throw std::logic_error("Pressure opening is not bound");
    if(exterior.empty()) exterior.assign(f.TotalSize(),0);
    enum : unsigned char { Velocity=1, Pressure=2, SideVelocity=4, SidePressure=8, Conflict=16 };
    std::vector<unsigned char> flags(f.TotalSize(),0);
    using Kind=FDM::ScalarBoundaryKind;
    for(const auto& bc:velocity.cellBoundary) {
        const bool here=bc.patch==patch_;
        if(here && bc.kind!=Kind::ZeroGradient)
            throw std::invalid_argument(patch_+": pressure opening needs zeroGradient velocity");
        for(int c:bc.cells) flags.at(c)|=here?Velocity:SideVelocity;
    }
    for(const auto& bc:pressure.cellBoundary) {
        const bool here=bc.patch==patch_;
        const bool prescribed=bc.kind==Kind::FixedValue && bc.value.size()==1 && bc.value[0]==opening_->pressure();
        if(here && !prescribed)
            throw std::invalid_argument(patch_+": fixed pressure differs from the compiled pressure opening");
        const auto side=bc.kind==Kind::ZeroGradient || prescribed?SidePressure:Conflict;
        for(int c:bc.cells) flags.at(c)|=here?Pressure:side;
    }
    for(const auto& node:nodes_) {
        const int c=id(f,node.point);
        const bool edge=node.edge!=Index{};
        const unsigned char required=Velocity|Pressure|(edge?SideVelocity:0);
        if(flags.at(c)!=required && !(edge && flags[c]==(required|SidePressure)))
            throw std::invalid_argument(patch_+": missing or conflicting data at pressure opening node "+std::to_string(c));
        if(edge) continue;
        auto ghost=node.point;
        ghost[normal_]-=inward_;
        const int to=id(f,ghost);
        if(f.isCommunicationHalo(ghost[0],ghost[1],ghost[2]) || exterior.at(to))
            throw std::invalid_argument(patch_+": multiple writers for exterior pressure layer");
        exterior[to]=1;
    }
    return 2*normal_+(inward_<0);
}

template<class Value,class Output,class Read,class Project,class Write>
void PlaneWall::evaluateOpening(const Field& f,Read read,Project project,Write write) const {
    ILW::WallEvaluation<Value,Output> evaluation(method_);
    for(const auto& node:nodes_) if(node.edge==Index{}) {
        try {
            evaluation.evaluate(windows_.front().offsets,1,
                [&](const Index& d){return read(id(f,sample(f,node.point,d)));},
                [&](std::size_t,const auto& line){return project(line);},
                [&](std::size_t,const Output& value){write(node.point,value);});
        } catch(const std::exception& e) {
            throw std::runtime_error(patch_+" at pressure opening node "+std::to_string(id(f,node.point))+": "+e.what());
        }
    }
}

void PlaneWall::applyVelocity(State::DistributedFieldView& u) const {
    if(!opening_ || !u.geometry || u.components!=3)
        throw std::logic_error("A pressure opening needs a velocity view");
    const auto& f=*u.geometry;
    using Velocity=ILW::PressureOpening::Velocity;
    evaluateOpening<Velocity,Velocity>(f,
        [&](int c){return Velocity{u.read(c,tangent_),inward_*u.read(c,normal_),u.read(c,span_)};},
        [&](const auto& line){return opening_->velocity(line);},
        [&](Index q,const Velocity& v) {
            const int c=id(f,q);
            u.write(c,tangent_,v[0]);
            u.write(c,normal_,inward_*v[1]);
            u.write(c,span_,v[2]);
        });
}

void PlaneWall::apply(const State::DistributedFieldView& u,State::DistributedFieldView& p) const {
    if(method_.thermal || !u.geometry || u.geometry!=p.geometry || u.components!=3 || p.components!=1)
        throw std::logic_error("Viscous wall requires matching velocity and pressure views");
    const auto& f=*u.geometry;
    if(opening_) {
        using Sample=ILW::PressureOpening::NormalState;
        evaluateOpening<Sample,double>(f,
            [&](int c){return Sample{inward_*u.read(c,normal_),p.read(c,0)};},
            [&](const auto& line){return opening_->exteriorPressure(line);},
            [&](Index q,double pressure) {
                q[normal_]-=inward_;
                p.write(id(f,q),0,pressure);
            });
        return;
    }
    evaluate<ILW::WallMechanical>(f,[&](Index q){
        const int c=id(f,q);
        return ILW::WallMechanical{u.read(c,tangent_)-velocity_[tangent_],
            inward_*(u.read(c,normal_)-velocity_[normal_]),u.read(c,span_)-velocity_[span_],p.read(c,0)};
    },
    [&](Index q,Index,std::size_t,const ILW::WallMechanical& w,const auto&){p.write(id(f,q),0,w.pressure);});
}
} // namespace SF::Boundary
