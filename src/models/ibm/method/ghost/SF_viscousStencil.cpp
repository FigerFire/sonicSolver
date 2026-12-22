/// @file SF_viscousStencil.cpp
/// @brief 以真实读点和模板点之间的首次截交选择壁面，预计算同侧供体权重并发布阶段样本。

#include "SF_viscousStencil.h"
#include "solver/boundary/reconstruction/ILW/SF_wallAlgorithm.h"
#include "models/ibm/geoProcessing/SF_STLGeometry.h"
#include "models/ibm/SF_cellType.h"
#include "core/mesh/SF_dimension.h"
#include "core/state/SF_distributedField.h"
#include <type_traits>

#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>

namespace SF::IBM::GhostIBM {
namespace {
std::array<double,3> coordinates(const Field& f,const std::array<int,3>& p) {
    return {f.X(p[0],p[1],p[2]),f.Y(p[0],p[1],p[2]),f.Z(p[0],p[1],p[2])};
}

std::vector<WallSection::Edge> sectionEdges(const Field& field,
        const GeoProcessing::STLGeometry& geometry,int span) {
    if (span<0) throw std::runtime_error("ViscousCompatibility requires two active Cartesian directions and one empty direction");
    using Vertex=std::pair<double,double>;
    using Edge=std::pair<Vertex,Vertex>;
    using Range=std::pair<double,double>;
    std::map<Edge,std::map<Range,std::set<int>>> sides;
    for (const auto& tri:geometry.triangles()) {
        std::set<Vertex> vertices;
        double lo=std::numeric_limits<double>::infinity(),hi=-lo;
        for (auto v:tri.v) {
            const double p[]={v.x,v.y,v.z};
            for (double x:p) if (!std::isfinite(x)) throw std::runtime_error("Non-finite STL vertex");
            vertices.emplace(p[(span+1)%3],p[(span+2)%3]);
            lo=std::min(lo,p[span]); hi=std::max(hi,p[span]);
        }
        if (hi==lo) continue; // End caps contribute no wall in the active plane.
        if (vertices.size()!=2)
            throw std::runtime_error("ViscousCompatibility needs STL side faces extruded along the empty axis");
        // A single triangle must not be interpreted as a complete extruded wall.
        const Edge edge{*vertices.begin(),*vertices.rbegin()};
        int corners=0;
        for (auto v:tri.v) {
            const double p[]={v.x,v.y,v.z};
            if (p[span]!=lo && p[span]!=hi)
                throw std::runtime_error("Extruded wall needs rectangular strips along the empty direction");
            const Vertex a{p[(span+1)%3],p[(span+2)%3]};
            corners|=1<<((a==edge.first ? 0 : 2)+(p[span]==hi));
        }
        sides[edge][{lo,hi}].insert(corners);
    }
    const int g=field.NG();
    const double a=coordinates(field,{g,g,g})[span];
    const double b=coordinates(field,{g+field.NX()-1,g+field.NY()-1,g+field.NZ()-1})[span];
    std::vector<WallSection::Edge> edges;
    for (const auto& [edge,ranges]:sides) {
        double covered=std::min(a,b);
        bool intersects=false;
        for (const auto& [range,masks]:ranges) {
            // The two triangles share one diagonal of the four corners.
            if (!((masks.count(0b1011) && masks.count(0b1101)) || (masks.count(0b0111) && masks.count(0b1110))))
                throw std::runtime_error("Incomplete triangular pair on the extruded wall");
            if (range.first<=covered && range.second>=covered) {
                covered=range.second;
                intersects=true;
            }
        }
        if (!intersects || covered<std::max(a,b))
            throw std::runtime_error("Extruded wall does not span the empty direction");
        const auto [v,w]=edge;
        edges.push_back({WallPoint{v.first,v.second},WallPoint{w.first,w.second}});
    }
    return edges;
}

std::array<int,3> indices(const Field& field,int id) {
    std::array<int,3> p{};
    field.getIJK(id,p[0],p[1],p[2]);
    return p;
}

std::string location(const Field& field,int id) {
    const auto p=indices(field,id);
    return "("+std::to_string(p[0])+","+std::to_string(p[1])+","+std::to_string(p[2])+")";
}

} // namespace

ViscousStencil::ViscousStencil(Field& field,const GeoProcessing::STLGeometry& geometry,
        const FDM::ViscousWallRecipe& method,FDM::GhostReconstruction::Surface surface,int seedLayers)
    : field_(field),method_(method),span_(Math::singleInactiveDirectionIndex()),
      x_((span_+1)%3),y_((span_+2)%3),
      size_{field.NX(),field.NY(),field.NZ()}, donorIndex_(field.TotalSize(),-1) {
    if((method_.thermal && method_.momentum!=FDM::ViscousForm::DeviatoricStress)
        || method_.order<1 || method_.order>5 || seedLayers<0)
        throw std::invalid_argument("Incompatible viscous law, order or distance support for immersed samples");
    const int g=field.NG();
    origin_=coordinates(field,{g,g,g});
    for (int d=0;d<3;++d) if (d!=span_) {
        if (size_[d]<2) throw std::runtime_error("ViscousCompatibility requires resolved active axes");
        std::array<int,3> p{g,g,g};
        ++p[d];
        spacing_[d]=coordinates(field,p)[d]-origin_[d];
        if (!std::isfinite(spacing_[d]) || spacing_[d]<=0.)
            throw std::runtime_error("ViscousCompatibility requires positive Cartesian spacing");
    }
    const bool sheet=surface==FDM::GhostReconstruction::Surface::Sheet;
    if (span_>=0) section_.emplace(sectionEdges(field,geometry,span_),sheet,method_.order+1);
    else {
        if (Math::activeDimensionCount()!=3) throw std::runtime_error("Wall requires two or three active axes");
        using namespace Math::Geometry;
        constexpr double turn=0.5235987755982988;
        BoundaryRegions partition(geometry.topology(),turn);
        if (partition.closed==sheet) throw std::runtime_error("3D STL topology does not match sheet/closed selection");
        tolerance_=1.e-10*std::min({spacing_[0],spacing_[1],spacing_[2]});
        // A degree-six height graph needs 28 independent vertices. Extend the
        // topological support with degree, without crossing feature edges.
        const int degree=method_.order+1;
        surface_.emplace(geometry.topology(),partition,Reconstruction{degree,std::max(3,degree),0.,tolerance_,turn,{}});
        regions_=std::move(partition.regionOf);
    }
    swept_=seedLayers>0;
    const double band=seedLayers*std::max({spacing_[0],spacing_[1],spacing_[2]});
    int fluid=0,solid=0;
    for (int k=g;k<g+size_[2];++k) for (int j=g;j<g+size_[1];++j) for (int i=g;i<g+size_[0];++i) {
        const std::array<int,3> idx{i,j,k};
        const auto p=coordinates(field,idx);
        for (int d=0;d<3;++d) if (d!=span_) {
            const double expected=origin_[d]+(idx[d]-g)*spacing_[d];
            if (!std::isfinite(p[d]) || std::abs(p[d]-expected)>1.e-10*spacing_[d])
                throw std::runtime_error("ViscousCompatibility requires a uniform axis-aligned Cartesian patch");
        }
        double distance;
        bool outside;
        if (surface_) {
            using namespace Math::Geometry;
            Point q{p[0],p[1],p[2]};
            distance=std::numeric_limits<double>::infinity();
            if (!swept_ || surface_->nearBounds(q,band+tolerance_))
                distance=norm(surface_->nearest(q).point-q);
            outside=distance>tolerance_ && (sheet || surface_->classifyOffSurface(q,{1.,.1732050808,.0977197538})
                ==BoundaryRepresentation::Side::Outside);
        } else std::tie(distance,outside)=section_->classify({p[x_],p[y_]});
        field.setWallDistance(i,j,k,distance);
        field.setIBMFluidMask(i,j,k,outside);
        field.CellFlag(i,j,k)=outside ? FLUID_CELL : SOLID_CELL;
        if (outside) ++fluid; else ++solid;
    }
    if (!fluid) throw std::runtime_error("ViscousCompatibility has no fluid nodes");
    broadcast("IBM fluid cells: ",fluid);
    broadcast("IBM solid cells (including exact wall nodes): ",solid);
}

WallPoint ViscousStencil::point(int cell) const {
    // Exterior halo coordinates follow the same Cartesian axes even before physical BC publication.
    const auto p=indices(field_,cell);
    if (isPhysicalCell(field_,p[0],p[1],p[2])) {
        const auto xyz=coordinates(field_,p);
        return {xyz[x_],xyz[y_]};
    }
    const auto axis=[&](int d){return origin_[d]+(p[d]-field_.NG())*spacing_[d];};
    return {axis(x_),axis(y_)};
}

bool ViscousStencil::visible(int reader,int target) const {
    if (reader==target) return true;
    if (surface_) return surface_->visible(spatialPoint(reader),spatialPoint(target));
    return !section_->first(point(reader),point(target));
}

int ViscousStencil::bindSample(int reader,int target) {
    if (bound_) throw std::runtime_error("Cannot append to a frozen immersed stencil");
    if (reader<0 || reader>=field_.TotalSize() || target<0 || target>=field_.TotalSize())
        throw std::runtime_error("Invalid immersed stencil index");
    const auto r=indices(field_,reader);
    if (!isFluidCell(field_,r[0],r[1],r[2])) throw std::runtime_error("Immersed reader must be a physical fluid node");
    if (surface_) return bindSpatial(reader,target);
    const auto a=point(reader),b=point(target),d=b-a;
    const auto t=indices(field_,target);
    const bool solid=isIbmNonFluidCell(field_,t[0],t[1],t[2]);
    if (!swept_ && !solid && field_.wallDistance(r[0],r[1],r[2])>std::hypot(d.x,d.y)*(1.+1.e-12)) return -1;
    auto hit=section_->first(a,b);
    if (!hit) {
        if (solid)
            throw std::runtime_error("Missing surface intersection for solid support "+location(field_,target));
        return -1;
    }
    const double h=std::max(spacing_[x_],spacing_[y_]);
    const double L=(method_.order+3)*h;
    // The projected anchor is at most sqrt(3²+3²) h from a physical reader.
    // Include this reach and rounding of the donor-box centre in the isolation test.
    const bool planar=section_->projectOnPlane(*hit,b,L+5.*h);
    const auto frame=section_->frame(*hit,a,L);
    // Opposite sides can request the very same node. Only a single plane has a reader-independent projection.
    const int side=frame.normal.x>0. || (frame.normal.x==0. && frame.normal.y>0.) ? 1 : 2;
    const auto key=std::make_pair(target,planar ? -2*hit->edge-side : reader);
    const auto known=lookup_.find(key);
    if (known!=lookup_.end()) return known->second;
    const int id=static_cast<int>(slots_.size());
    auto& slot=slots_.emplace_back(Slot{frame,target,{},{},{}});
    selectDonors(slot,reader,planar);
    lookup_.emplace(key,id);
    return id;
}

void ViscousStencil::selectDonors(Slot& slot,int reader,bool isolatedPlane) {
    const auto& frame=slot.frame;
    const int g=field_.NG(),r=method_.order+3;
    auto ix=indices(field_,reader);
    const auto range=[&](int axis,double anchor) {
        // Limit the search box to real fluid data. No exterior halo is ever a fitted donor.
        const int center=g+std::clamp(static_cast<int>(std::round((anchor-origin_[axis])/spacing_[axis])),0,size_[axis]-1);
        return std::pair<int,int>{std::max(g,center-r),std::min(g+size_[axis]-1,center+r)};
    };
    const auto [i0,i1]=range(x_,frame.origin.x);
    const auto [j0,j1]=range(y_,frame.origin.y);
    for (int j=j0;j<=j1;++j) for (int i=i0;i<=i1;++i) {
        ix[x_]=i; ix[y_]=j;
        if (!isFluidCell(field_,ix[0],ix[1],ix[2])) continue;
        const int cell=field_.getIdx(ix[0],ix[1],ix[2]);
        const auto p=point(cell);
        if (!(frame.local(p).y>0.)) continue;
        if (!isolatedPlane && (section_->first(frame.origin,p,true) || section_->first(point(reader),p))) continue;
        addDonor(slot,cell);
    }
}

void ViscousStencil::addDonor(Slot& slot,int cell) {
    if(!method_.thermal) {
        // 独立 U,p 的预测、校正和松弛均只依赖本次更新的自由内点，排除外边界的代次依赖。
        const auto p=indices(field_,cell);
        for(int d=0;d<3;++d) if(d!=span_ && (p[d]==field_.NG() || p[d]==field_.NG()+size_[d]-1)) return;
    }
    auto& index=donorIndex_[cell];
    if (index<0) {
        index=static_cast<int>(donors_.size());
        donors_.push_back({cell});
    }
    slot.donors.push_back(index);
}

Math::Geometry::Point ViscousStencil::spatialPoint(int cell) const {
    auto p=indices(field_,cell);
    auto x=[&](int d){return origin_[d]+(p[d]-field_.NG())*spacing_[d];};
    return {x(0),x(1),x(2)};
}

int ViscousStencil::bindSpatial(int reader,int target) {
    using namespace Math::Geometry;
    if (reader==target) return -1;
    const auto key=std::make_pair(target,reader);
    if (auto it=lookup_.find(key);it!=lookup_.end()) return it->second;
    const auto a=spatialPoint(reader),b=spatialPoint(target);
    auto r=indices(field_,reader);
    // Swept distances can overestimate the true distance and cannot certify visibility.
    if (!swept_ && field_.wallDistance(r[0],r[1],r[2])>norm(b-a)+tolerance_) return -1;
    const auto hits=surface_->intersections(a,b);
    if (hits.empty()) {
        auto t=indices(field_,target);
        if (isIbmNonFluidCell(field_,t[0],t[1],t[2]))
            throw std::runtime_error("Missing 3D intersection for solid support "+location(field_,target));
        return -1;
    }
    const auto& hit=hits.front();
    const auto anchor=hit.incident.front().point;
    const int radius=method_.order+3,g=field_.NG();
    const double L=radius*std::max({spacing_[0],spacing_[1],spacing_[2]});
    Slot slot{};
    slot.target=target;
    std::set<int> used;
    for (const auto& at:hit.incident) {
        if (!used.insert(regions_.at(at.face)).second) continue;
        if (norm(at.point-anchor)>tolerance_) throw std::runtime_error("Inconsistent 3D joint anchor");
        auto wall=surface_->jet(at,a,L,method_.order+1);
        wall.frame.origin=anchor;
        slot.walls.push_back(wall);
    }
    // A donor must be on the reader side of every incident wall and visible along both segments.
    std::array<int,3> lo,hi;
    double xyz[]={anchor.x,anchor.y,anchor.z};
    for (int d=0;d<3;++d) {
        int center=g+static_cast<int>(std::round((xyz[d]-origin_[d])/spacing_[d]));
        lo[d]=std::max(g,center-radius);
        hi[d]=std::min(g+size_[d]-1,center+radius);
    }
    for (int k=lo[2];k<=hi[2];++k) for (int j=lo[1];j<=hi[1];++j) for (int i=lo[0];i<=hi[0];++i) {
        if (!isFluidCell(field_,i,j,k)) continue;
        int cell=field_.getIdx(i,j,k);
        auto p=spatialPoint(cell);
        if (std::any_of(slot.walls.begin(),slot.walls.end(),[&](const auto& w){
            return dot(p-anchor,w.frame.y)<=tolerance_;})) continue;
        if (cell!=reader && !surface_->visible(a,p)) continue;
        auto path=surface_->intersections(anchor,p,&hit);
        if (std::any_of(path.begin(),path.end(),[&](const auto& h){return h.fraction*norm(p-anchor)>tolerance_;})) continue;
        addDonor(slot,cell);
    }
    int id=static_cast<int>(slots_.size());
    slots_.push_back(std::move(slot));
    lookup_.emplace(key,id);
    return id;
}

void ViscousStencil::readDonors() {
    // BC may just have modified physical Q. Gather by layout, without consulting an older thermo cache.
    const auto& model=field_.stateModel();
    if (!model || model->variableCount()!=field_.NVar())
        throw std::runtime_error("ViscousCompatibility requires the bound state model and its full component layout");
    std::vector<double> q(field_.NVar());
    for (auto& donor:donors_) {
        const auto p=indices(field_,donor.cell);
        for (int v=0;v<field_.NVar();++v) q[v]=field_(p[0],p[1],p[2],v);
        const auto s=model->close(q.data(),field_.NVar());
        if (!std::isfinite(s.density) || !(s.density>0.) || !std::isfinite(s.pressure) || !(s.pressure>0.)
            || !std::isfinite(s.temperature) || !(s.temperature>0.) || !std::isfinite(s.soundSpeed) || !(s.soundSpeed>0.)
            || !std::isfinite(s.thermalConductivity) || !(s.thermalConductivity>0.) || s.dynamicViscosity!=mu_)
            throw std::runtime_error("Invalid donor thermodynamics or incompatible constant transport at "+location(field_,donor.cell));
        donor.velocity=s.velocity;
        donor.pressure=s.pressure;
        donor.temperature=s.temperature;
        donor.impedance=s.density*s.soundSpeed;
    }
}

void ViscousStencil::finishBinding(double mu,std::array<double,3> forceDensity) {
    if (bound_ || slots_.empty() || !(mu>0.) || !std::isfinite(mu))
        throw std::runtime_error("ViscousCompatibility needs a fresh intersected stencil and positive finite viscosity");
    if(method_.thermal && forceDensity!=std::array<double,3>{})
        throw std::invalid_argument("Variable density requires a thermodynamic force compatibility law");
    mu_=mu;
    lookup_.clear();
    std::vector<int>().swap(donorIndex_);
    bound_=true;
    // Initial output may have prepared physical BC and halos before the face plan existed.
    if (!method_.thermal) buildProjections(forceDensity);
    else if (pending_) publish();
}

void ViscousStencil::buildProjections(std::array<double,3> forceDensity) {
    double gain=0.,reproduction=0.,constraint=0.;
    std::size_t fewest=donors_.size(),single=0,edges=0,corners=0;
    for (auto& slot:slots_) {
        const auto& frame=slot.frame;
        std::vector<WallPoint> points;
        double impedance=0.;
        for (int index:slot.donors) {
            if (!surface_) points.push_back(frame.local(point(donors_[index].cell)));
            if(method_.thermal) impedance+=donors_[index].impedance;
        }
        try {
            if (slot.donors.empty()) throw std::runtime_error("no same-side visible fluid donors");
            if (surface_) {
                if (slot.walls.size()==1) ++single;
                else if (slot.walls.size()==2) ++edges;
                else ++corners;
                const auto& f=slot.walls.front().frame;
                auto offset=[&](int cell){
                    auto p=(spatialPoint(cell)-f.origin)/f.length;
                    return Boundary::ILW::SpacePoint{p.x,p.y,p.z};
                };
                std::vector<Boundary::ILW::SpacePoint> samples;
                for (auto index:slot.donors) samples.push_back(offset(donors_[index].cell));
                const double scale=method_.thermal ? impedance/samples.size() : mu_/f.length;
                slot.projection=Boundary::ILW::jointProjection(method_,mu_,scale,slot.walls,samples,offset(slot.target),forceDensity);
            } else {
                const double scale=method_.thermal ? impedance/points.size() : mu_/frame.length;
                const WallPoint force{forceDensity[x_],forceDensity[y_]};
                slot.projection=Boundary::ILW::wallProjection(method_,frame.length,mu_,scale,frame.graph,points,
                    frame.local(point(slot.target)),{dot(force,frame.tangent),dot(force,frame.normal),forceDensity[span_]});
            }
        } catch (const std::exception& e) {
            throw std::runtime_error("ViscousCompatibility order="+std::to_string(method_.order)+" target="+location(field_,slot.target)
                +" donors="+std::to_string(slot.donors.size())+": "+e.what());
        }
        fewest=std::min(fewest,slot.donors.size());
        gain=std::max(gain,slot.projection.amplification);
        reproduction=std::max(reproduction,slot.projection.reproductionError);
        constraint=std::max(constraint,slot.projection.constraintError);
    }
    if(method_.thermal) state_.resize(slots_.size()*field_.NVar());
    else mechanical_.resize(slots_.size());
    std::ostringstream report;
    report<<"order="<<method_.order<<" degree="<<method_.order+1<<" slots="<<slots_.size()<<" minDonors="<<fewest
          <<" maxGain="<<gain<<" maxConstraint="<<constraint<<" maxReproduction="<<reproduction;
    if (surface_) report<<" single="<<single<<" edges="<<edges<<" corners="<<corners
                        <<" geometryTolerance="<<tolerance_<<" normalJumpBound="<<surface_->normalJumpUpperBound();
    broadcast("IBM ViscousCompatibility: ",report.str());
}

template<class Values,class Write>
void ViscousStencil::evaluate(Write publishSlot) const {
    Boundary::ILW::WallEvaluation<Values> evaluation(method_);
    for (std::size_t i=0;i<slots_.size();++i) {
        const auto& slot=slots_[i];
        const auto& frame=slot.frame;
        const auto read=[&](int index)->Values {
            const auto& d=donors_[index];
            Values local{d.velocity[0],d.velocity[1],d.velocity[2],d.pressure};
            if(!surface_) {
                const WallPoint u{d.velocity[x_],d.velocity[y_]};
                local.tangent=dot(u,frame.tangent);
                local.normal=dot(u,frame.normal);
                local.span=d.velocity[span_];
            }
            if constexpr(std::is_same_v<Values,Boundary::ILW::WallValues>) local.temperature=d.temperature;
            return local;
        };
        const auto write=[&](std::size_t,const Values& w) {
            std::array<double,3> velocity{w.tangent,w.normal,w.span};
            if (!surface_) {
                const auto u=w.tangent*frame.tangent+w.normal*frame.normal;
                velocity[x_]=u.x; velocity[y_]=u.y; velocity[span_]=w.span;
            }
            publishSlot(i,velocity,w);
        };
        try {
            evaluation.apply(slot.donors,&slot.projection,1,read,write);
        } catch (const std::exception& e) {
            throw std::runtime_error("ViscousCompatibility target="+location(field_,slot.target)+": "+e.what());
        }
    }
}

void ViscousStencil::publish() {
    if(!method_.thermal) throw std::logic_error("Mechanical immersed samples require current U and p");
    ready_=false;
    if (!bound_) { pending_=true; return; }
    readDonors();
    // Fix impedance using the first boundary-ready state, independent of writeInitial.
    if (state_.empty()) buildProjections();
    evaluate<Boundary::ILW::WallValues>([&](std::size_t i,const auto& velocity,const auto& w) {
        auto* q=state_.data()+i*field_.NVar();
        std::fill_n(q,field_.NVar(),std::numeric_limits<double>::quiet_NaN());
        field_.stateModel()->conservativeFromVelocityPT(velocity,w.pressure,w.temperature,q,field_.NVar());
        for (int v=0;v<field_.NVar();++v) if (!std::isfinite(q[v]))
            throw std::runtime_error("state model did not produce all finite components");
    });
    ready_=true;
    pending_=false;
}

const std::vector<FDM::VelocityPressureSample>& ViscousStencil::publishVelocityPressure(
        const State::DistributedFieldView& u,const State::DistributedFieldView& p) {
    if(!bound_ || method_.thermal || u.geometry!=&field_ || p.geometry!=&field_ ||
       u.components!=3 || p.components!=1 || !u.read || !p.read)
        throw std::logic_error("Immersed velocity-pressure publication needs matching bound U,p views");
    if(u.requireReadable) u.requireReadable();
    if(p.requireReadable) p.requireReadable();
    for(auto& d:donors_) {
        for(int c=0;c<3;++c) d.velocity[c]=u.read(d.cell,c);
        d.pressure=p.read(d.cell,0);
        if(!std::isfinite(d.pressure) || !std::all_of(d.velocity.begin(),d.velocity.end(),[](double x){return std::isfinite(x);}))
            throw std::runtime_error("Nonfinite immersed U,p donor at "+location(field_,d.cell));
    }
    evaluate<Boundary::ILW::WallMechanical>([&](std::size_t i,const auto& velocity,const auto& w) {
        mechanical_.at(i)={velocity,w.pressure};
    });
    return mechanical_;
}

const double* ViscousStencil::sample(int slot) const {
    if (!ready_ || slot<0 || static_cast<std::size_t>(slot)>=slots_.size())
        throw std::runtime_error("Immersed sample is invalid or has not been published for this stage");
    return state_.data()+static_cast<std::size_t>(slot)*field_.NVar();
}

} // namespace SF::IBM::GhostIBM
