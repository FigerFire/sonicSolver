/// @file SF_characteristic.cpp
/// @brief 端面支撑、面积平均与阶段发布。特征约束和 ILW 的物理计算在 SF_openBoundary 中。
#include "SF_characteristic.h"
#include "SF_boundary.h"

namespace SF::Boundary::Characteristic {
namespace {
using Kind=FDM::CharacteristicPatch::Kind;
Direction point(const Field& f,const Index& p) {
    return Geometry::point(f,p[0],p[1],p[2]);
}

Direction local(Direction v,int axis,int sign) {
    return {sign*v[axis],v[(axis+1)%3],v[(axis+2)%3]};
}

// Product trapezoidal rule on the full Cartesian end face. The periodic pair
// contributes one complete interval at the canonical lower endpoint.
double nodalArea(const Field& field,Index at,int axis) {
    double area=1.;
    for(int t=0;t<3;++t) if(t!=axis) {
        const int lo=field.NG(),hi=lo+Geometry::axisSize(field,t)-1;
        if(hi==lo) {
            if(Math::isDirectionActiveIndex(t)) throw std::invalid_argument("Unresolved outlet direction");
            continue;
        }
        if(t==field.periodic.axis && at[t]==hi) return 0.;
        auto lower=at,upper=at;
        if(at[t]>lo) --lower[t];
        if(at[t]<hi) ++upper[t];
        auto dx=Geometry::subtract(point(field,upper),point(field,lower));
        if(!(dx[t]>0.)) throw std::invalid_argument("Nonpositive characteristic face width");
        for(int d=0;d<3;++d) if(d!=t && std::abs(dx[d])>1.e-9*dx[t])
            throw std::invalid_argument("Mean outlet pressure requires an axis-aligned end face");
        if(t==field.periodic.axis && at[t]==lo) {
            lower[t]=hi-1;
            upper[t]=hi;
            const auto last=Geometry::subtract(point(field,upper),point(field,lower));
            if(!(last[t]>0.)) throw std::invalid_argument("Nonpositive periodic end width");
            dx[t]+=last[t];
        }
        area*=.5*dx[t];
    }
    return area;
}

void bindFace(const Field& f,Patch& patch,const FDM::CharacteristicPatch& bc,
              FDM::ExteriorReconstruction selected,bool viscous) {
    const int n=patch.axis,a=(n+1)%3,b=(n+2)%3,g=f.NG();
    const int ni=Geometry::axisSize(f,a),nj=Geometry::axisSize(f,b);
    if(patch.nodes.size()!=std::size_t(ni)*nj)
        throw std::invalid_argument(bc.name+": mean pressure or ILW needs a complete end face");
    std::sort(patch.nodes.begin(),patch.nodes.end(),[&](const Trace& x,const Trace& y){
        return std::tie(x.point[b],x.point[a])<std::tie(y.point[b],y.point[a]);
    });
    const auto origin=patch.nodes.front().point;
    const auto x0=point(f,origin);
    const int sign=patch.nodes.front().sign;
    const int count=selected.usesILW()?2*selected.order:1;
    if(Geometry::axisSize(f,n)<count+2)
        throw std::invalid_argument(bc.name+": insufficient real interior nodes for characteristic ILW");
    Direction h{};
    for(int t=0;t<3;++t) {
        if(Geometry::axisSize(f,t)<2) {
            if(Math::isDirectionActiveIndex(t)) throw std::invalid_argument(bc.name+": unresolved active axis");
            continue;
        }
        auto other=origin;
        other[t]+=t==n?-sign:1;
        h[t]=(point(f,other)[t]-x0[t])*(t==n?-sign:1);
        if(!(h[t]>0.)) throw std::invalid_argument(bc.name+": nonpositive Cartesian spacing");
    }
    for(const auto& trace:patch.nodes) {
        if(trace.sign!=sign) throw std::invalid_argument(bc.name+": expected a single end face");
        auto p=trace.point;
        for(int l=0;l<=count;++l) {
            if(f.CellFlag(p[0],p[1],p[2])!=FLUID_CELL)
                throw std::invalid_argument(bc.name+": immersed wall obstructs characteristic support");
            const auto x=point(f,p);
            for(int t=0;t<3;++t) {
                if(!selected.usesILW() && t!=n) continue;
                const double expected=x0[t]+(p[t]-origin[t])*h[t];
                if(!std::isfinite(x[t]) || std::abs(x[t]-expected)>1.e-9*h[t]+
                   128.*std::numeric_limits<double>::epsilon()*std::abs(expected))
                    throw std::invalid_argument(bc.name+": expected Cartesian characteristic support");
            }
            p[n]-=sign;
        }
    }
    if(!selected.usesILW()) return;
    if(f.NG()<(selected.order+1)/2) throw std::invalid_argument(bc.name+": insufficient ILW halo");
    for(int t:{a,b}) {
        if(!Math::isDirectionActiveIndex(t)) h[t]=0.;
        else if(f.periodic.axis!=t)
            for(const auto& trace:patch.nodes)
                if(Geometry::onAxisBoundary(f,trace.point[0],trace.point[1],trace.point[2],t) && !trace.symmetry[t])
                    throw std::invalid_argument(bc.name+": ILW tangential edges require symmetry or periodicity");
    }
    patch.ilw.emplace(selected,Direction{h[n],h[a],h[b]},std::array<int,2>{ni,nj},
                      std::array<bool,2>{f.periodic.axis==a,f.periodic.axis==b},viscous);
}

void write(Field& field,const Trace& trace,int axis,int layer,const Values& values) {
    auto p=trace.point;
    p[axis]+=trace.sign*layer;
    Direction velocity{};
    velocity[axis]=trace.sign*values[0];
    velocity[(axis+1)%3]=values[1];
    velocity[(axis+2)%3]=values[2];
    // Enforce parity before closing energy, so U, p and T describe the same state.
    for(int t=0;t<3;++t) if(trace.symmetry[t]) velocity[t]=0.;
    double q[5];
    try {
        field.stateModel()->conservativeFromVelocityPT(velocity,values[3],values[4],q,5);
    } catch(const std::exception& e) {
        throw std::domain_error("Characteristic layer "+std::to_string(layer)+" at ("+
            std::to_string(p[0])+","+std::to_string(p[1])+","+std::to_string(p[2])+"): "+e.what());
    }
    for(int v=0;v<5;++v) field(p[0],p[1],p[2],v)=q[v];
}


}

Binding bind(const Field& field,const FDM::BoundaryConfig& config,bool viscous,
             const FDM::ITransportModel* transport,const Visibility& visible) {
    Binding result;
    if(config.characteristics.empty()) return result;
    if(!field.hasStateModel() || field.NVar()!=5 || !field.stateModel()->perfectGasGamma() || !config.thermophysical)
        throw std::invalid_argument("Characteristics require a five-component perfect gas");
    if(viscous) result.transport=transport;
    std::set<int> occupied;
    std::map<int,Index> symmetry;
    collectSideConditions(field,config,{},occupied,symmetry);
    for(const auto& bc:config.characteristics) {
        if(!field.getAllSets().count(bc.name)) throw std::invalid_argument("Missing characteristic patch "+bc.name);
        const int axis=Geometry::activeBoundaryAxisForSet(field,bc.name);
        if(axis<0 || Geometry::axisSize(field,axis)<3 || axis==field.periodic.axis)
            throw std::invalid_argument(bc.name+": characteristic patch needs a distinct interior and nonperiodic normal");
        Patch patch{axis,{},{},{}};
        if(bc.meanPressure) {
            patch.mode=result.modes.size();
            result.modes.push_back({0.,0.,bc.meanPressure->relaxationTime});
        }
        bool shared=false;
        for(int cell:field.getSet(bc.name)) {
            int i,j,k;field.getIJK(cell,i,j,k);
            if(!Geometry::isPhysicalPoint(field,i,j,k)) continue;
            if(!occupied.insert(cell).second) throw std::invalid_argument(bc.name+": conflicting boundary ownership");
            Index at{i,j,k};
            const int sign=at[axis]==field.NG()?-1:1;
            if(!Geometry::onAxisBoundary(field,i,j,k,axis))
                throw std::invalid_argument(bc.name+": characteristic point is not on the selected face");
            if(bc.kind==Kind::TotalInlet && sign*bc.direction[axis]>=0.)
                throw std::invalid_argument(bc.name+": total inlet direction must point inward");
            auto donor=at;donor[axis]-=sign;
            if(field.CellFlag(i,j,k)!=FLUID_CELL || field.CellFlag(donor[0],donor[1],donor[2])!=FLUID_CELL)
                throw std::invalid_argument(bc.name+": immersed wall obstructs characteristic trace");
            const auto dx=Geometry::subtract(point(field,at),point(field,donor));
            if(!(sign*dx[axis]>0.)) throw std::invalid_argument(bc.name+": expected increasing Cartesian axis");
            Trace trace{at,sign,bc.meanPressure ? nodalArea(field,at,axis) : 0.};
            if(auto it=symmetry.find(cell);it!=symmetry.end()) {
                trace.symmetry=it->second;
                result.edges.insert(cell);
                shared=true;
            }
            for(int d=0;d<3;++d) {
                if(d!=axis && std::abs(dx[d])>1.e-9*std::abs(dx[axis]))
                    throw std::invalid_argument(bc.name+": oblique characteristic grid line");
                if(trace.symmetry[d] && (d==axis || bc.direction[d]!=0.))
                    throw std::invalid_argument(bc.name+": incompatible characteristic/symmetry edge");
                if(!Math::isDirectionActiveIndex(d) && bc.direction[d]!=0.)
                    throw std::invalid_argument(bc.name+": inlet velocity along empty axis");
            }
            patch.nodes.push_back(trace);
        }
        if(patch.nodes.empty()) throw std::invalid_argument(bc.name+": empty characteristic face");
        const auto method=config.reconstructionFor(bc.name);
        if(bc.meanPressure || method.usesILW() || shared) bindFace(field,patch,bc,method,viscous);
        if(visible) {
            // A sheet may separate fluid nodes without changing a single cell flag.
            // The one-sided fit reads the whole normal line. Tensor-product
            // tangential differences use consecutive edges of the physical face.
            const auto id=[&](Index at){return field.getIdx(at[0],at[1],at[2]);};
            const int reach=patch.ilw ? 2*method.order : 1;
            for(const auto& trace:patch.nodes) {
                const int reader=id(trace.point);
                auto end=trace.point;
                end[axis]-=reach*trace.sign;
                if(!visible(reader,id(end)))
                    throw std::invalid_argument(bc.name+": wall cuts characteristic normal from node "+
                        std::to_string(reader)+" to "+std::to_string(id(end)));
                if(!patch.ilw) continue;
                for(int t=0;t<3;++t) if(t!=axis && Math::isDirectionActiveIndex(t)) {
                    end=trace.point;
                    if(++end[t]>=field.NG()+Geometry::axisSize(field,t)) continue;
                    if(!visible(reader,id(end)))
                        throw std::invalid_argument(bc.name+": wall cuts characteristic tangent from node "+
                            std::to_string(reader)+" to "+std::to_string(id(end)));
                }
            }
        }
        result.patches.push_back(std::move(patch));
    }
    return result;
}

void apply(Field& field,const FDM::BoundaryConfig& config,Binding& binding) {
    if(binding.patches.empty()) return;
    field.invalidateThermodynamicCache();
    const auto& gas=*config.thermophysical;
    for(std::size_t n=0;n<binding.patches.size();++n) {
        const auto& bc=config.characteristics[n];
        auto& patch=binding.patches[n];
        const int axis=patch.axis;
        auto* mode=patch.mode ? &binding.modes[*patch.mode] : nullptr;
        const double shift=mode ? mode->value : 0.;
        double error=0.,impedance=0.;
        const int count=patch.ilw ? 2*config.reconstructionFor(bc.name).order : 1;
        std::vector<Values> inward(count);
        for(std::size_t line=0;line<patch.nodes.size();++line) {
            const auto& trace=patch.nodes[line];
            const int sign=trace.sign;
            auto p=trace.point;
            if(field.periodic.axis>=0) p[field.periodic.axis]=field.periodic.wrap(p[field.periodic.axis]);
            double sound=0.;
            for(auto& value:inward) {
                p[axis]-=sign;
                const auto& s=field.thermodynamicState(p[0],p[1],p[2]);
                const auto v=local(s.velocity,axis,sign);
                double mu=s.dynamicViscosity,kappa=s.thermalConductivity;
                if(patch.ilw && binding.transport) {
                    mu=binding.transport->dynamicViscosity(field,p[0],p[1],p[2],mu);
                    kappa=binding.transport->thermalConductivity(field,p[0],p[1],p[2],kappa);
                }
                value={v[0],v[1],v[2],s.pressure,s.temperature,mu,kappa};
                sound=s.soundSpeed;
            }
            const auto direction=local(bc.direction,axis,sign);
            const auto q=patch.ilw ? patch.ilw->setLine(int(line),inward,bc,gas,direction,shift)
                                   : traceState(bc,gas,inward.front(),sound,direction,shift);
            if(mode) {
                error+=trace.area*(q[3]-bc.meanPressure->target);
                impedance+=trace.area*gas.gamma*q[3]/std::sqrt(gas.gamma*gas.gasConstant*q[4]);
            }
            if(!patch.ilw) {
                write(field,trace,axis,0,q);
                const auto& at=trace.point;
                auto target=at;
                for(int l=1;l<=field.NG();++l) {
                    target[axis]+=sign;
                    for(int v=0;v<5;++v) field(target[0],target[1],target[2],v)=field(at[0],at[1],at[2],v);
                }
            }
        }
        if(mode) {
            // At fixed outgoing J+ and entropy, dp/dJ- = -rho*c/2.
            mode->rate=2.*error/(bc.meanPressure->relaxationTime*impedance);
            if(!(impedance>0.) || !std::isfinite(mode->rate))
                throw std::domain_error(bc.name+": invalid mean-pressure response");
        }
        if(patch.ilw) {
            patch.ilw->impose(bc,gas,local(bc.direction,axis,patch.nodes.front().sign),mode ? mode->rate : 0.);
            for(std::size_t line=0;line<patch.nodes.size();++line) {
                const auto& trace=patch.nodes[line];
                for(int l=0;l<=field.NG();++l)
                    write(field,trace,axis,l,patch.ilw->at(int(line),l));
            }
        }
        if(!binding.edges.empty()) for(const auto& trace:patch.nodes)
            publishSymmetryEdges(field,trace.point,patch.axis,trace.sign,trace.symmetry);
    }
    field.invalidateThermodynamicCache();
}
}
