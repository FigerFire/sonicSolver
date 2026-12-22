/// @file SF_scalarBinding.cpp
/// @brief 绑定标量输运的实际离散、边界及工作区，按计划准备和发布各阶段状态。

#include "solver/algorithm/SF_equationBinding.h"
#include "solver/system/SF_scalarMethod.h"
#include "methods/numerics/scalar/SF_scalarTransport.h"
#include "solver/algorithm/SF_iteration.h"
#include "solver/discretization/diffusion/SF_formulaCentral2.h"
#include "solver/discretization/convection/SF_scalarUpwind.h"
#include "core/mesh/SF_dimension.h"
#include "solver/boundary/reconstruction/ILW/SF_boundaryClosure.h"
#include "core/config/SF_numericsPolicy.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

namespace SF::SolverAlgorithm {
namespace {
/// Owns only numerical workspace. Physical writes use the realized STATE view.
class ScalarOperations {
    State::StateBundle& state_;
    Field& geometry_;
    const FDM::ScalarEquationData& data_;
    const System::CompiledTimeRecipe& recipe_;
    const double& limit_;
    double cfl_,fixedDt_;int fixedStep_=-1,fixedUpdated_=-1;EquationInterval fixedInterval_;
    const System::CompiledScalarEquation& contract_;
    State::DistributedFieldView* physical_;
    std::array<int,3> shape_;
    std::array<bool,3> active_{};
    std::array<double,3> spacing_{};
    std::array<FDM::ExteriorReconstruction,6> reconstruction_;
    using Parity=Boundary::ILW::BoundaryClosure::DiffusionParity;
    std::array<std::optional<Parity>,6> parity_;
    int normalAxis_=-1;
    bool multipleNormals_=false;
    State::DistributedFieldView* boundaryVelocity_=nullptr;
    double conductivity_=0.;
    unsigned long long boundaryVelocityRevision_=0;
    std::vector<double> old_,stage_,rhs_;
    System::StateRealization::InputRevisions frozenInputs_;
    // Metric FE uses its boundary/bounds-prepared base; published OldTime stays
    // the interval-entry snapshot for every equation sharing this time group.
    std::vector<double> updateBase_;
    std::array<std::vector<double>,4> increments_;
    State::DistributedFieldView oldView_,stageView_,rhsView_;
    System::StateRealization& realized_;
    std::weak_ptr<const FDM::ScalarEquationData> lifetime_;
    bool inputsBound_=false;
    void requireData() const {
        if(!inputsBound_)throw std::runtime_error("Scalar input readers have not completed startup binding");
        if (lifetime_.expired()) throw std::runtime_error("Scalar instance data lifetime expired.");
    }
    System::FormulaValues values_;
    double stageTime_=0;
    int nextStage_=-1;
    std::shared_ptr<std::ofstream> faceTrace_;
    unsigned long scratchRevision_=0,boundaryRevision_=~0UL;
    std::map<std::string,std::function<double()>> coefficientBounds_;
    int preparedStage_=-1,preparedStep_=-1;
    double boundaryTime_=0;
    std::function<StageMassFluxView(StageFluxIdentity)> massFlux_;
public:
    void bindFluxes(const FluxReaders& fluxes) {
        if(contract_.sharedMassFlux && !fluxes.mass)
            throw std::runtime_error("Shared scalar requires a bound canonical NS mass flux producer.");
        if(contract_.sharedMassFlux)massFlux_=fluxes.mass;
        coefficientBounds_=fluxes.coefficientBounds;
        bindVolumeFlux(fluxes.volume);
    }
private:
    void bindVolumeFlux(std::function<double(std::string_view,int,int)> reader) {
        if(!contract_.volumeFlux.empty() && !reader)throw std::runtime_error("Missing published volume flux binding");
        if(!reader)return;
        values_.volumeFlux=[this,reader=std::move(reader)](int axis,int lower) {
            const double flux=reader(contract_.volumeFlux,axis,lower);
            if(faceTrace_ && *faceTrace_) {
                const int upper=values_.spatialNeighbor(lower,axis,1),upwind=flux>=0?lower:upper;
                *faceTrace_<<axis<<','<<lower<<','<<upper<<','<<flux<<','<<values_.boundReads.at(0)(upwind,0)<<'\n';
            }
            return flux;
        };
    }
private:

    int entry(int cell,int component) const {return component*geometry_.TotalSize()+cell;}
    template<class F> void ownedValues(F&& f) const {
        for(int component=0;component<contract_.components;++component)
            owned([&](int cell){f(cell,component);});
    }
    double boundaryValue(const FDM::ScalarBoundaryCondition& bc,int cell,double time,int component) const {
        if(contract_.components==1)return known(bc.value,cell,time);
        const auto at=index(cell);
        const double v=bc.componentValue(geometry_.X(at[0],at[1],at[2]),geometry_.Y(at[0],at[1],at[2]),geometry_.Z(at[0],at[1],at[2]),time,component);
        if(!std::isfinite(v))throw std::runtime_error("Non-finite component boundary value.");
        return v;
    }
    std::array<int,3> index(int cell) const {
        int i,j,k;geometry_.getIJK(cell,i,j,k);return {i,j,k};
    }
    double coordinate(int axis,const std::array<int,3>& at) const {
        return axis==0?geometry_.X(at[0],at[1],at[2])
            :axis==1?geometry_.Y(at[0],at[1],at[2]):geometry_.Z(at[0],at[1],at[2]);
    }
    double known(const FDM::ScalarKnownValue& value,int cell,double time) const {
        const auto at=index(cell);
        const double result=value(geometry_.X(at[0],at[1],at[2]),geometry_.Y(at[0],at[1],at[2]),geometry_.Z(at[0],at[1],at[2]),time);
        if (!std::isfinite(result)) throw std::runtime_error("Scalar known boundary/source value is non-finite.");
        return result;
    }
    template<class F> void owned(F&& f) const {
        const int g=geometry_.NG();
        for (int k=g;k<g+shape_[2];++k) for (int j=g;j<g+shape_[1];++j)
            for (int i=g;i<g+shape_[0];++i) f(geometry_.getIdx(i,j,k));
    }
    bool fixed(int cell) const {
        if(contract_.metric)return false;
        if(normalAxis_>=0) {
            const int node=index(cell)[normalAxis_]-geometry_.NG();
            if ((node==0 && reconstruction_[2*normalAxis_].usesILW())
                || (node==shape_[normalAxis_]-1 && reconstruction_[2*normalAxis_+1].usesILW())) return true;
        }
        const auto at=index(cell);const int g=geometry_.NG();
        for (int axis=0;axis<3;++axis) if (active_[axis])
            for (int side=0;side<2;++side)
                if (at[axis]==g+(side?shape_[axis]-1:0)
                    && data_.boundary[2*axis+side].kind==FDM::ScalarBoundaryKind::FixedValue) return true;
        return false;
    }
    void metricBoundary(bool after) {
        ScalarArrayView scratch{geometry_,stage_,contract_.target};const auto& options=*contract_.metric;
        FDM::Scalar::applyBoundaryConditions(geometry_,scratch,data_.setBoundary,options.reconstruction);
        const auto report=FDM::Scalar::applyBounds(geometry_,scratch,options.bounds);
        if(after && report.violated() && options.bounds.mode==FDM::Scalar::BoundMode::Project)
            FDM::Scalar::applyBoundaryConditions(geometry_,scratch,data_.setBoundary,options.reconstruction);
        boundaryRevision_=scratchRevision_;boundaryTime_=stageTime_;
    }
    template<class Read,class Write> void nodalBoundary(double time,const Read& read,const Write& write) {
        const int g=geometry_.NG();
        // Boundary nodes are part of the nodal physical array. Dirichlet is
        // imposed at each true stage time; conflicting corner data are errors.
        ownedValues([&](int cell,int component) {
            const auto at=index(cell);bool assigned=false;double value=0;
            for (int axis=0;axis<3;++axis) if (active_[axis])
                for (int side=0;side<2;++side) {
                    const auto& bc=data_.boundary[2*axis+side];
                    // Publish multidimensional face intersections before axial ILW sampling.
                    if ((!multipleNormals_ && reconstruction_[2*axis+side].usesILW()) || at[axis]!=g+(side?shape_[axis]-1:0)
                        || bc.kind!=FDM::ScalarBoundaryKind::FixedValue) continue;
                    const double next=boundaryValue(bc,cell,time,component);
                    if(multipleNormals_ || parity_[2*axis+side]) {
                        // Only uniform traces have the prescribed zero tangential Laplacian.
                        std::array<int,3> ref{g,g,g};
                        ref[axis]=at[axis];
                        if(next!=boundaryValue(bc,geometry_.getIdx(ref[0],ref[1],ref[2]),time,component))
                            throw std::runtime_error("Diffusion compatibility requires spatially uniform Dirichlet traces");
                    }
                    if (assigned && (parity_[2*axis+side] ? value!=next :
                        std::abs(value-next)>1e-12*std::max({1.0,std::abs(value),std::abs(next)})))
                        throw std::runtime_error("Conflicting scalar fixedValue corner boundaries.");
                    value=next;assigned=true;
                }
            if (assigned) write(cell,component,value*(contract_.primitiveStorage?geometry_(at[0],at[1],at[2],0):1));
        });
        // Legacy scalar retains its nodal reflection. Shared transport publishes
        // concentration ghosts against the prepared NS density before Ready;
        // evaluation of any participant RHS then performs no scalar Stage writes.
        for (int axis=0;axis<3;++axis) if (active_[axis])
            ownedValues([&](int cell,int component) {
                auto at=index(cell);
                for (int side=0;side<2;++side) {
                    const int wall=g+(side?shape_[axis]-1:0);
                    if (at[axis]!=wall || reconstruction_[2*axis+side].usesILW()) continue;
                    const auto& bc=data_.boundary[2*axis+side];
                    if(const auto& parity=parity_[2*axis+side]) {
                        // 先发布全部定值端点。最短的合法网格上，第三个采样点可以是对侧端点。
                        Parity::Line samples{};
                        const int outward=side?1:-1;
                        auto point=at;
                        for(int j=1;j<=parity->layers();++j) {
                            point[axis]=wall-outward*j;
                            samples[j-1]=read(geometry_.getIdx(point[0],point[1],point[2]),component);
                        }
                        const double trace=read(cell,component);
                        const auto ghost=parity->evaluate(trace,samples);
                        if(bc.thermal && (!(trace>0.) || std::any_of(ghost.begin(),ghost.begin()+parity->layers(),[](double x){return !(x>0.);})))
                            throw std::runtime_error("Nonpositive absolute temperature in DiffusionParity on "+bc.patch);
                        for(int j=1;j<=parity->layers();++j) {
                            point[axis]=wall+outward*j;
                            write(geometry_.getIdx(point[0],point[1],point[2]),component,ghost[j-1]);
                        }
                        continue;
                    }
                    auto inside=at,outside=at;inside[axis]+=side?-1:1;outside[axis]+=side?1:-1;
                    const double interior=read(geometry_.getIdx(inside[0],inside[1],inside[2]),component);
                    const int ghost=geometry_.getIdx(outside[0],outside[1],outside[2]);
                    if(contract_.sharedMassFlux) {
                        const double rho=geometry_(at[0],at[1],at[2],0),ri=geometry_(inside[0],inside[1],inside[2],0),rg=geometry_(outside[0],outside[1],outside[2],0);
                        if(!std::isfinite(rho) || !std::isfinite(ri) || !std::isfinite(rg) || rho<=0 || ri<=0 || rg<=0)
                            throw std::runtime_error("Primitive scalar boundary density must be positive and finite.");
                        const double wallConcentration=bc.kind==FDM::ScalarBoundaryKind::FixedValue?boundaryValue(bc,cell,time,component)/(contract_.primitiveStorage?1:rho):0;
                        write(ghost,component,(bc.kind!=FDM::ScalarBoundaryKind::FixedValue?read(cell,component)/rho:2*wallConcentration-interior/ri)*rg);
                    } else write(ghost,component,bc.kind!=FDM::ScalarBoundaryKind::FixedValue?interior:2*read(cell,component)-interior);
                }
            });
    }
    void compatibleBoundary(double time,int axis) {
        namespace Closure=Boundary::ILW::BoundaryClosure;
        using Kind=FDM::ScalarBoundaryKind;
        const int g=geometry_.NG();
        double speed=0.;
        if (boundaryVelocity_) {
            if (boundaryVelocity_->requireReadable) boundaryVelocity_->requireReadable();
            speed=boundaryVelocity_->read(geometry_.getIdx(g,g,g),axis);
            owned([&](int cell) {
                if (!std::isfinite(speed) || boundaryVelocity_->read(cell,axis)!=speed)
                    throw std::runtime_error("Scalar ILW requires a spatially uniform declared normal velocity.");
            });
        }
        // Every wall samples strictly interior nodes. Different depths and
        // the two boundary sides cannot read each other's writes.
        ownedValues([&](int cell,int component) {
            const auto at=index(cell);
            const int node=at[axis]-g;
            if (node!=0 && node!=shape_[axis]-1) return;
            const int side=node==0?0:1, outward=side?1:-1;
            const auto& bc=data_.boundary[2*axis+side];
            const auto method=reconstruction_[2*axis+side];
            if(!method.usesILW()) return;
            const bool fixedValue=bc.kind==Kind::FixedValue;
            if(multipleNormals_) {
                // A perpendicular Dirichlet face owns this whole line. A
                // radius-three axial Laplacian never reads its exterior.
                for(int t=0;t<3;++t) if(t!=axis && active_[t])
                    for(int end=0;end<2;++end)
                        if(at[t]==g+end*(shape_[t]-1) && data_.boundary[2*t+end].kind==Kind::FixedValue)
                            return;
                if(!fixedValue) {
                    // For constant D, d_n q=0 implies every odd normal
                    // derivative vanishes by repeated heat compatibility.
                    // Keep the wall as an evolved unknown, including corners.
                    for(int j=1;j<=3;++j) {
                        auto in=at,out=at;
                        in[axis]-=outward*j;
                        out[axis]+=outward*j;
                        stage_[entry(geometry_.getIdx(out[0],out[1],out[2]),component)]=
                            stage_[entry(geometry_.getIdx(in[0],in[1],in[2]),component)];
                    }
                    return;
                }
            }
            const auto law=fixedValue?Closure::ScalarConstraint::Value
                :bc.kind==Kind::Symmetry
                    ?(contract_.components==3 && component==axis?Closure::ScalarConstraint::Odd:Closure::ScalarConstraint::Even)
                    :Closure::ScalarConstraint::NormalGradient;
            auto sample=at;
            std::vector<double> inward;
            for(int distance=1; distance<method.order && distance<shape_[axis]-1; ++distance) {
                sample[axis]=at[axis]-outward*distance;
                if(geometry_.CellFlag(sample[0],sample[1],sample[2])!=FLUID_CELL)
                    throw std::runtime_error("Scalar ILW inward sample is outside the active fluid: "+bc.patch);
                inward.push_back(stage_[entry(geometry_.getIdx(sample[0],sample[1],sample[2]),component)]);
            }
            try {
                const double specified=fixedValue?boundaryValue(bc,cell,time,component)
                    : bc.thermal==ThermalBCType::HeatFlux?bc.heatFlux/conductivity_:0.;
                if (bc.thermal==ThermalBCType::FixedTemperature && !(specified>0.))
                    throw std::runtime_error("The prescribed absolute temperature must be positive.");
                const auto ghost=Closure::normalPolynomial(method.order,spacing_[axis],
                    outward*speed,contract_.normalEquation->diffusivity,law,
                    specified,
                    fixedValue?bc.timeDerivative.at(component):0.,inward,g);
                if(bc.thermal && std::any_of(ghost.begin(),ghost.end(),[](double value){return value<=0.;}))
                    throw std::runtime_error("Thermal ILW produced non-positive absolute temperature.");
                for(int layer=0; layer<=g; ++layer) {
                    sample[axis]=at[axis]+outward*layer;
                    stage_[entry(geometry_.getIdx(sample[0],sample[1],sample[2]),component)]=ghost[layer];
                }
            } catch(const std::exception& error) {
                throw std::runtime_error(contract_.target+"/"+bc.patch+" ILW: "+error.what());
            }
        });
    }
    unsigned long long velocityRevision() const {
        if(!boundaryVelocity_)return 0;
        if(boundaryVelocity_->revision)return boundaryVelocity_->revision();
        return state_.distributed.generation(boundaryVelocity_->name,boundaryVelocity_->blockId);
    }
    void boundary(double time) {
        if(contract_.metric){metricBoundary(false);return;}
        if(boundaryRevision_==scratchRevision_ && boundaryTime_==time
            && velocityRevision()==boundaryVelocityRevision_) return;
        boundaryRevision_=~0UL;
        if(boundaryVelocity_ && boundaryVelocity_->prepareSpatial)
            realized_.prepareSpatial({contract_.normalEquation->velocity},time);
        nodalBoundary(time,[this](int cell,int c){return stage_[entry(cell,c)];},
            [this](int cell,int c,double value){stage_[entry(cell,c)]=value;});
        if(multipleNormals_) {
            for(int axis=0;axis<3;++axis) if(active_[axis]) compatibleBoundary(time,axis);
        } else if(normalAxis_>=0) compatibleBoundary(time,normalAxis_);
        boundaryVelocityRevision_=velocityRevision();
        boundaryRevision_=scratchRevision_;boundaryTime_=time;
    }
public:
    ScalarOperations(const System::CompiledNumericalSystem& numerical,const System::CompiledEquationCall& call,
        const System::CompiledScalarEquation& contract,
        State::StateBundle& state,const std::shared_ptr<const FDM::ScalarEquationData>& data,
        System::StateRealization& realized,const double& limit,bool stencil)
        :state_(state),geometry_(state.singlePatch()),data_(*data),recipe_(numerical.time.recipe),limit_(limit),
         cfl_(numerical.dt.cfl),fixedDt_(numerical.dt.maxDeltaT),contract_(contract),
         physical_(realized.at(call.target.symbol).fields.at(0)),shape_{geometry_.NX(),geometry_.NY(),geometry_.NZ()},realized_(realized),lifetime_(data) {
        for(int axis=0;axis<3;++axis)active_[axis]=stencil && shape_[axis]>1 && data_.activeDimensions[axis] && Math::isDirectionActiveIndex(axis);
        for (const auto& read:contract_.valueReads)
            if(std::none_of(call.stateUses.begin(),call.stateUses.end(),[&](const auto& use){return use.symbol==read.symbol && use.version==read.version;}))
                throw std::runtime_error("Scalar compiled input lacks declared version binding: "+read.symbol);
        if(physical_->geometry!=&geometry_ || !physical_->read || !physical_->write)
            throw std::runtime_error("Scalar storage geometry/read/write binding mismatch.");
        if (data_.target!=contract_.target) throw std::runtime_error("Scalar boundary/source port targets a different STATE.");
        if (stencil && geometry_.NG()<1) throw std::runtime_error("Scalar Central2 requires one ghost layer.");
        if (physical_->components!=contract_.components) throw std::runtime_error("Physical storage component count differs from compiled target.");
        const std::array<int,3> origin{geometry_.NG(),geometry_.NG(),geometry_.NG()};
        if(contract_.metric && contract_.metric->reconstruction.usesTaylor() && Math::activeDimensionCount()<2)throw std::runtime_error("Metric scalar ILW requires an active tangential direction");
        for (int axis=0;axis<3;++axis) if (active_[axis]) {
            if(contract_.metric){spacing_[axis]=1;continue;}
            if (shape_[axis]<3) throw std::runtime_error("Scalar active axis requires at least three nodes.");
            auto neighbor=origin;++neighbor[axis];
            spacing_[axis]=coordinate(axis,neighbor)-coordinate(axis,origin);
            if (!std::isfinite(spacing_[axis]) || spacing_[axis]<=0)
                throw std::runtime_error("Unsupported scalar geometry: positive axis-aligned uniform spacing required.");
            for (int side=0;side<2;++side) {
                const auto& bc=data_.boundary[2*axis+side];
                if(contract_.arithmeticFaces && bc.kind!=FDM::ScalarBoundaryKind::FixedValue && bc.kind!=FDM::ScalarBoundaryKind::ZeroGradient
                    && bc.kind!=FDM::ScalarBoundaryKind::Symmetry)
                    throw std::runtime_error("Unsupported arithmetic diffusion boundary: existing fixedValue/zeroGradient ghost required");
                if (bc.kind==FDM::ScalarBoundaryKind::Unspecified
                    || (bc.kind==FDM::ScalarBoundaryKind::FixedValue && (contract_.components==1?!bc.value:!bc.componentValue)))
                    throw std::runtime_error("Missing scalar boundary contract on active axis.");
            }
        }
        if (numerical.boundary && contract_.metric) {
            const auto& config=numerical.boundary->exteriorBoundary;
            if(std::any_of(data_.setBoundary.begin(),data_.setBoundary.end(),[&](const auto& bc) {
                    return config.reconstructionFor(bc.name).usesILW() || config.patchReconstruction.count(bc.name);
                }))
                throw std::runtime_error("Metric scalar does not bind exterior patch ILW; use its explicit set-boundary method or a supported nodal method.");
        }
        if (numerical.boundary && stencil && !contract_.metric)
            for(int axis=0;axis<3;++axis) if(active_[axis]) for(int side=0;side<2;++side) {
                const int face=2*axis+side;
                reconstruction_[face]=numerical.boundary->exteriorBoundary.reconstructionFor(data_.boundary[face].patch);
                if (reconstruction_[face].usesViscousCompatibility())
                    throw std::runtime_error("Nodal boundary "+data_.boundary[face].patch+
                        ": ViscousCompatibility requires a coupled wall momentum balance, unavailable for "+contract_.target);
                if (reconstruction_[face].method==FDM::ExteriorReconstruction::Method::ConstrainedTaylor)
                    throw std::runtime_error("Nodal boundary "+data_.boundary[face].patch+
                        ": ConstrainedTaylor currently requires the fitted packed or metric boundary consumer.");
            }
        using Stencil=System::CompiledScalarEquation::Stencil;
        const bool direct=stencil && numerical.boundary && numerical.boundary->exteriorBoundary.reconstruction.usesDiffusionParity();
        if(direct && (!contract_.supportsDiffusionParity() || geometry_.NG()<call.requiredHaloWidth))
            throw std::invalid_argument("DiffusionParity needs constant scalar diffusion and enough halo for the active stencil: "+contract_.target);
        if(contract_.stencil==Stencil::Central6Even) {
            for(int axis=0;axis<3;++axis) if(active_[axis]) for(int side=0;side<2;++side) {
                const int face=2*axis+side;
                if(shape_[axis]<4 || geometry_.NG()<3 || reconstruction_[face].usesILW()
                   || data_.boundary[face].kind!=FDM::ScalarBoundaryKind::Symmetry)
                    throw std::runtime_error("Central6Even requires symmetry on every active face, >=4 nodes per axis and NG>=3");
            }
        }
        if(contract_.stencil==Stencil::Central6ILW && !direct) {
            multipleNormals_=std::count(active_.begin(),active_.end(),true)>1;
            if(geometry_.NG()<3)
                throw std::runtime_error("ScalarDiffusionCentral6 requires three ghost layers");
            for(int axis=0;axis<3;++axis) if(active_[axis]) for(int side=0;side<2;++side) {
                const auto& method=reconstruction_[2*axis+side];
                if(multipleNormals_) {
                    const auto& bc=data_.boundary[2*axis+side];
                    if(bc.thermal || bc.stationaryNoSlip ||
                       (bc.kind==FDM::ScalarBoundaryKind::FixedValue && bc.timeDerivative.size()!=1))
                        throw std::runtime_error("Multidimensional Central6 ILW needs scalar fixedValue, zeroGradient or symmetry");
                }
                // Dxx amplifies exterior value errors by h^-2.
                if(!method.usesILW() || method.order<7 || geometry_.NG()<FDM::requiredGhostLayersForILW(method.order)
                    || shape_[axis]<method.order)
                    throw std::runtime_error("ScalarDiffusionCentral6 requires ILW order >=7 with sufficient mesh ghosts and inward nodes on both ends");
            }
        }
        if(multipleNormals_ || direct) {
            owned([&](int cell) {
                const auto at=index(cell);
                if(direct && geometry_.CellFlag(at[0],at[1],at[2])!=FLUID_CELL)
                    throw std::invalid_argument("DiffusionParity requires uncut physical lines: "+contract_.target);
                for(int axis=0;axis<3;++axis) if(active_[axis]) {
                    const int offset=at[axis]-geometry_.NG();
                    if(offset==0 || offset==shape_[axis]-1) {
                        Boundary::ILW::BoundaryClosure::requireCartesianWall(geometry_,at[0],at[1],at[2],axis);
                    }
                }
            });
        } else if (std::any_of(reconstruction_.begin(),reconstruction_.end(),[](auto choice){return choice.usesILW();})) {
            if (!contract_.normalEquation || contract_.metric || contract_.sequential
                || std::count(active_.begin(),active_.end(),true)!=1)
                throw std::runtime_error("Exterior scalar ILW requires a one-dimensional explicit constant-coefficient advection/diffusion RHS: "+contract_.target);
            normalAxis_=static_cast<int>(std::find(active_.begin(),active_.end(),true)-active_.begin());
            owned([&](int cell) {
                const auto at=index(cell);
                const int offset=at[normalAxis_]-geometry_.NG();
                if ((offset==0 && reconstruction_[2*normalAxis_].usesILW())
                    || (offset==shape_[normalAxis_]-1 && reconstruction_[2*normalAxis_+1].usesILW()))
                    Boundary::ILW::BoundaryClosure::requireCartesianWall(geometry_,at[0],at[1],at[2],normalAxis_);
                if (offset==shape_[normalAxis_]-1) return;
                auto adjacent=at;
                ++adjacent[normalAxis_];
                for(int tangent=0;tangent<3;++tangent)if(tangent!=normalAxis_
                    && std::abs(coordinate(tangent,adjacent)-coordinate(tangent,at))>1e-10*spacing_[normalAxis_])
                    throw std::runtime_error("Nodal ILW requires Cartesian normal donor and ghost lines.");
            });
            const auto& velocity=contract_.normalEquation->velocity;
            if (!velocity.empty()) {
                const auto selected=std::find_if(contract_.valueReads.begin(),contract_.valueReads.end(),
                    [&](const auto& use){return use.symbol==velocity;});
                if(selected==contract_.valueReads.end() || selected->version!=System::StateVersion::Current
                    || selected->kind!=System::TargetKind::Physical)
                    throw std::runtime_error("Scalar ILW advection requires a Current Physical velocity input.");
                const auto& fields=realized_.at(velocity).fields;
                if (fields.size()!=1 || fields.front()->geometry!=&geometry_
                    || fields.front()->components!=3 || !fields.front()->read)
                    throw std::runtime_error("Scalar ILW advection requires a named velocity on the same grid.");
                boundaryVelocity_=fields.front();
            }
            for(int side=0;side<2;++side) {
                const auto& bc=data_.boundary[2*normalAxis_+side];
                if(reconstruction_[2*normalAxis_+side].usesILW() && bc.kind==FDM::ScalarBoundaryKind::FixedValue
                    && bc.timeDerivative.size()!=static_cast<std::size_t>(contract_.components))
                    throw std::runtime_error("Scalar ILW requires an explicit fixedValue time derivative binding.");
            }
        }
        for(int axis=0;axis<3;++axis) if(active_[axis]) for(int side=0;side<2;++side) {
            const int face=2*axis+side;
            const auto& bc=data_.boundary[face];
            if(bc.thermal || bc.stationaryNoSlip || (bc.kind==FDM::ScalarBoundaryKind::Symmetry && contract_.components==3)) {
                if((!reconstruction_[face].usesILW() && !direct) || !contract_.normalEquation
                    || !contract_.normalEquation->velocity.empty() || contract_.normalEquation->diffusivity<=0.)
                    throw std::runtime_error("Nodal boundary "+bc.patch+" requires a compatible pure-diffusion law.");
            }
            if (bc.thermal) {
                Math::requireCompatible(realized_.at(contract_.target).descriptor->signature,
                    Math::signature(0,{0,0,0,1,0,0,0}),"thermal ILW target");
                if (bc.thermal==ThermalBCType::HeatFlux || (!direct && bc.thermal==ThermalBCType::Adiabatic)) {
                    const auto& thermo=numerical.thermophysical;
                    if(!thermo || thermo->selection.equationOfState!="perfectGas" || thermo->selection.transport!="const"
                        || !std::isfinite(thermo->conductivity()) || thermo->conductivity()<=0.)
                        throw std::runtime_error("Thermal ILW "+bc.patch+" requires a bound positive constant conductivity.");
                    conductivity_=thermo->conductivity();
                }
            }
            if (bc.stationaryNoSlip) Math::requireCompatible(realized_.at(contract_.target).descriptor->signature,
                Math::signature(1,{0,1,-1,0,0,0,0}),"noSlipWall ILW velocity");
            if(direct) {
                using Law=Boundary::ILW::BoundaryClosure::ScalarConstraint;
                if(!reconstruction_[face].usesDiffusionParity() || reconstruction_[face].order || shape_[axis]<=call.requiredHaloWidth)
                    throw std::invalid_argument(bc.patch+": DiffusionParity requires the whole axial stencil in the physical domain");
                const bool fixed=bc.kind==FDM::ScalarBoundaryKind::FixedValue;
                if(fixed && bc.timeDerivative.size()!=1)
                    throw std::invalid_argument(bc.patch+": DiffusionParity requires the constant time derivative of the prescribed trace");
                const double derivative=fixed?bc.timeDerivative[0]:
                    bc.thermal==ThermalBCType::HeatFlux?bc.heatFlux/conductivity_:0.;
                parity_[face].emplace(call.requiredHaloWidth,spacing_[axis],contract_.normalEquation->diffusivity,
                                     fixed?Law::Value:Law::NormalGradient,derivative);
            }
        }
        if(direct) for(int face=0;face<6;++face) if(parity_[face]) {
            const auto& prescribed=data_.boundary[face];
            if(prescribed.kind!=FDM::ScalarBoundaryKind::FixedValue) continue;
            for(int t=0;t<6;++t) if(t/2!=face/2 && parity_[t]) {
                const auto& other=data_.boundary[t];
                // 两个定值面相交时所有轴向二阶导数都为零。与定值面相切的非零热流也不相容。
                if((other.kind==FDM::ScalarBoundaryKind::FixedValue && prescribed.timeDerivative[0]!=0.)
                   || (other.thermal==ThermalBCType::HeatFlux && other.heatFlux!=0.))
                    throw std::invalid_argument("Incompatible DiffusionParity intersection: "+prescribed.patch+" / "+other.patch);
            }
        }
        if (stencil && spacing_==std::array<double,3>{}) throw std::runtime_error("Scalar diffusion requires an active spatial axis.");
        if(!contract_.metric)owned([&](int cell) {
            const auto at=index(cell);
            for (int axis=0;axis<3;++axis) if(active_[axis]) {
                const double expected=coordinate(axis,origin)+(at[axis]-origin[axis])*spacing_[axis];
                const double actual=coordinate(axis,at);
                if (!std::isfinite(actual) || std::abs(expected-actual)>1e-11*std::max({1.0,std::abs(expected),std::abs(actual)}))
                    throw std::runtime_error("Unsupported scalar geometry: nonuniform/nonorthogonal coordinates.");
            }
        });
        for (const auto& name:contract_.sources)
            if (!data_.sources.count(name) || !data_.sources.at(name))
                throw std::runtime_error("Missing scalar known-source binding: "+name);
        const auto total=geometry_.TotalSize()*contract_.components;old_.resize(total);stage_.resize(total);rhs_.resize(total);if(contract_.metric)updateBase_.resize(total);
        for (int i=0;i<recipe_.stageCount();++i) increments_[i].resize(total);
        if(std::getenv("SF_SCALAR_TRACE")) {
            std::ostringstream trace;trace<<"[SF SCALAR storage] target="<<contract_.target<<" old="<<static_cast<const void*>(old_.data())<<" stage="<<static_cast<const void*>(stage_.data())<<" rhs="<<static_cast<const void*>(rhs_.data());
            std::cout<<trace.str()<<'\n';
        }
        oldView_=State::workspaceView(call.oldTimeWorkspace,0,geometry_,old_,contract_.components);
        stageView_=State::workspaceView(call.stageWorkspace,0,geometry_,stage_,contract_.components);
        stageView_.prepareSpatial=[this](double time){realized_.requireStageRead(nextStage_,stageTime_);if(time!=stageTime_)throw std::runtime_error("Scalar Stage spatial preparation time mismatch");boundary(time);};
        rhsView_=State::workspaceView(call.residualWorkspace,0,geometry_,rhs_,contract_.components);
        if(!contract_.sequential)realized.bindView(contract_.target,System::StateViewKind::Workspace,rhsView_);
        if(contract_.primitiveStorage) {
            oldView_.read=[this](int cell,int) {
                const auto& density=realized_.view("rho",System::StateViewKind::OldTime);
                const double rho=density.fields.at(0)->read(cell,0);
                if(!std::isfinite(rho) || rho<=0)throw std::runtime_error("Primitive OldTime transport density invalid.");
                return old_[cell]/rho;
            };
            stageView_.read=[this](int cell,int) {int i,j,k;geometry_.getIJK(cell,i,j,k);double rho=geometry_(i,j,k,0);
                if(!std::isfinite(rho) || rho<=0)throw std::runtime_error("Capacity stage transport density invalid.");return stage_[cell]/rho;};
        }
        if ((!contract_.sequential || contract_.fixedTime) && realized.requestsView(contract_.target,System::StateViewKind::OldTime))
            realized.bindView(contract_.target,System::StateViewKind::OldTime,oldView_);
        if(!contract_.sequential)for (int i=0;i<recipe_.stageCount();++i)
            realized.bindView(contract_.target,System::StateViewKind::Stage,stageView_,i);
        values_.metricFaceVelocity=[this](std::size_t slot,int cell,int axis) {
            const auto at=index(cell);return FDM::Scalar::metricFaceVelocity(geometry_,at[0],at[1],at[2],static_cast<Math::Dir>(axis),
                [&](int i,int j,int k,int c){return values_.boundReads.at(slot)(geometry_.getIdx(i,j,k),c);});
        };
        values_.metricDiffusion=[this](std::size_t slot,int cell,double d) {
            const auto at=index(cell);return FDM::Scalar::metricDiffusion(geometry_,[&](int i,int j,int k){return values_.boundReads.at(slot)(geometry_.getIdx(i,j,k),0);},contract_.target,at[0],at[1],at[2],d);
        };
        values_.spacing=[this](int axis) {return spacing_.at(axis);};
        values_.spatialNeighbor=[this](int cell,int axis,int sign){auto at=index(cell);at[axis]+=sign;return geometry_.getIdx(at[0],at[1],at[2]);};
        values_.inverseVolume=[this](int cell){auto at=index(cell);return geometry_.Jac(at[0],at[1],at[2]);};
        if(contract_.sequential && !contract_.metric && !contract_.conservativeTransport && !physical_->prepareSpatial)
            physical_->prepareSpatial=[this](double time) {
                requireData();
                nodalBoundary(time,physical_->read,physical_->write);
                state_.distributed.markModified(physical_->name,physical_->blockId);
            };
        if(!contract_.volumeFlux.empty())for(int axis=0;axis<3;++axis)if(active_[axis])for(int side=0;side<2;++side)
            if(data_.boundary[2*axis+side].kind!=FDM::ScalarBoundaryKind::FixedValue)
                throw std::runtime_error("Shared volume transport currently requires fixedValue scalar boundary donor nodes on each active face");

    }
    void bindInputs() {
        if(inputsBound_)throw std::runtime_error("Scalar input readers were already bound");
        for (const auto& input:contract_.valueReads) {
            if(contract_.sequential && input.symbol==contract_.target && input.version==System::StateVersion::Current) {
                values_.boundReads.push_back([this](int cell,int c){return stage_.at(entry(cell,c));});continue;
            }
            if(input.version==System::StateVersion::Current)equationField(realized_,input,geometry_);
            values_.boundReads.push_back(realized_.reader(input,recipe_.stageCount()));
        }
        values_.boundNeighbor=[this](std::size_t slot,int cell,int axis,int offset,int component) {
            auto at=index(cell);at.at(axis)+=offset;
            if(contract_.stencil==System::CompiledScalarEquation::Stencil::Central6Even) {
                const int lo=geometry_.NG(),hi=lo+shape_[axis]-1;
                if(at[axis]<lo)at[axis]=2*lo-at[axis];
                else if(at[axis]>hi)at[axis]=2*hi-at[axis];
            }
            return values_.boundReads.at(slot)(geometry_.getIdx(at[0],at[1],at[2]),component);
        };
        values_.coefficientNeighbor=[this](std::size_t slot,int cell,int axis,int offset) {
            auto at=index(cell);at.at(axis)+=offset;const int lo=geometry_.NG(),hi=lo+shape_.at(axis)-1;
            // Match the existing nodal scalar ghost reflection; the coefficient owner is read, never extended or overwritten.
            const auto& read=contract_.valueReads.at(slot);
            const auto& symbol=*realized_.at(read.symbol).descriptor;
            if(symbol.storageBinding!=System::StorageBinding::TransientWorkspace) {
                if(at[axis]<lo)at[axis]=2*lo-at[axis];else if(at[axis]>hi)at[axis]=2*hi-at[axis];
            }
            return values_.boundReads.at(slot)(geometry_.getIdx(at[0],at[1],at[2]),0);
        };
        for (const auto& name:contract_.sources) {
            auto callback=data_.sources.at(name);
            values_.boundReads.push_back([this,callback=std::move(callback)](int cell,int) {return known(callback,cell,stageTime_);});
        }
        inputsBound_=true;
    }
    double stepSize() const {
        requireData();
        if (!std::isfinite(fixedDt_) || fixedDt_<=0 || !std::isfinite(limit_) || limit_<=0)
            throw std::runtime_error("Scalar fixed dt/driver limit must be finite and positive.");
        if(contract_.fixedTime)return fixedDt_;
        if(!std::isfinite(cfl_) || cfl_<=0)throw std::runtime_error("Invalid explicit scalar CFL");
        double limit=fixedDt_;
        // For physical input fields, the maximum bounds both sides of
        // every arithmetic face average without reading unprepared halos.
        double physicalDiffusion=0;
        if(!contract_.metric)for(const auto& d:contract_.diffusions) {
            const auto& name=contract_.diffusivityState.empty()?d.coefficientState:contract_.diffusivityState;
            if(name.empty())continue;
            if(const auto bound=coefficientBounds_.find(name);bound!=coefficientBounds_.end()) {
                const double maximum=bound->second();
                for(double h:spacing_)if(h>0)physicalDiffusion+=contract_.diffusionRate()*maximum/(h*h);
                continue;
            }
            const auto& input=realized_.at(name);
            if(input.descriptor->producer || input.descriptor->storageBinding==System::StorageBinding::TransientWorkspace
               || input.fields.size()!=1)continue;
            const auto& view=*input.fields.front();
            if(view.requireReadable)view.requireReadable();
            double maximum=0;
            owned([&](int cell) {
                const double value=view.read(cell,0);
                if(!std::isfinite(value))throw std::runtime_error("Invalid scalar diffusivity: "+name);
                maximum=std::max(maximum,std::abs(value));
            });
            for(double h:spacing_)if(h>0)physicalDiffusion+=contract_.diffusionRate()*maximum/(h*h);
        }
        // At interval entry only physical fields are readable. Stage-only
        // coefficients and canonical fluxes are checked after publication.
        owned([&](int cell) {
            const auto at=index(cell);
            if(fixed(cell) || (contract_.metric && geometry_.CellFlag(at[0],at[1],at[2])!=FLUID_CELL))return;
            double rate=physicalDiffusion;
            for(const auto& d:contract_.diffusions) {
                if(!d.coefficientState.empty() || !contract_.diffusivityState.empty())continue;
                if(contract_.metric) {
                    const auto unit=[&](int i,int j,int k){return double(geometry_.getIdx(i,j,k)==cell);};
                    rate+=std::abs(FDM::Scalar::metricDiffusion(geometry_,unit,contract_.target,
                        at[0],at[1],at[2],d.coefficient));
                } else for(double h:spacing_)if(h>0)rate+=contract_.diffusionRate()*std::abs(d.coefficient)/(h*h);
            }
            for(auto slot:contract_.velocitySlots) {
                const auto& use=contract_.valueReads.at(slot);
                const auto& input=realized_.at(use.symbol);
                if(input.descriptor->producer || input.descriptor->storageBinding==System::StorageBinding::TransientWorkspace
                   || use.kind!=System::TargetKind::Physical || input.fields.size()!=1)continue;
                const auto& view=*input.fields.front();
                if(view.requireReadable)view.requireReadable();
                for(int axis=0;axis<3;++axis)if(active_[axis]) {
                    if(!contract_.metric)rate+=std::abs(view.read(cell,axis))/spacing_[axis];
                    else {
                        const auto velocity=[&](int,int,int,int c){return view.read(cell,c);};
                        rate+=std::abs(FDM::Scalar::metricFaceVelocity(geometry_,at[0],at[1],at[2],
                            static_cast<Math::Dir>(axis),velocity))*values_.inverseVolume(cell);
                    }
                }
            }
            if(!std::isfinite(rate))throw std::runtime_error("Invalid scalar transport rate: "+contract_.target);
            if(rate>0)limit=std::min(limit,cfl_/rate);
        });
        return limit;
    }
    void begin() {
        requireData();
        for(int component=0;component<contract_.components;++component) for (int cell=0;cell<geometry_.TotalSize();++cell) {
            int i,j,k;geometry_.getIJK(cell,i,j,k);
            stage_[entry(cell,component)]=physical_->read(cell,component)*(contract_.primitiveStorage?geometry_(i,j,k,0):1);
            if (!std::isfinite(stage_[entry(cell,component)])) throw std::runtime_error("Scalar physical STATE is non-finite.");
        }
        ++scratchRevision_;if(!contract_.metric)boundary(state_.time);old_=stage_;nextStage_=0;
    }
    void prepareStage(const Run::ExecutionContext& context) {
        requireData();
        recipe_.requireProviderStages(context.stageCount);
        const int n=context.stageIndex;
        if (n!=nextStage_ || n<0 || n>=recipe_.stageCount()) throw std::runtime_error("Scalar stage order does not match frozen recipe.");
        stageTime_=contract_.fixedTime?state_.time+state_.dt:state_.time+recipe_.stage(n).abscissa*state_.dt;
        if(std::getenv("SF_SCALAR_TRACE")) {
            std::ostringstream trace;trace<<std::setprecision(17)<<"[SF SCALAR stage] target="<<contract_.target<<" step="<<state_.step<<" stage="<<n<<" time="<<stageTime_<<" dt="<<state_.dt;
            std::cout<<trace.str()<<'\n';
        }
        if(contract_.sequential) {
            for(const auto& read:contract_.stencilReads) {
                if(read.symbol==contract_.target || read.version!=System::StateVersion::Current)continue;
                const auto& symbol=*realized_.at(read.symbol).descriptor;
                if(symbol.storageBinding==System::StorageBinding::TransientWorkspace) {
                    // The producing call owns final NearestInterior extension and publication.
                    const auto& fields=read.kind==System::TargetKind::Working
                        ?realized_.view(read.symbol,System::StateViewKind::Working).fields:realized_.at(read.symbol).fields;
                    if(fields.size()!=1 || !fields.front()->requireReadable)throw std::runtime_error("Missing published coefficient neighborhood: "+read.symbol);
                    fields.front()->requireReadable();continue;
                }
                realized_.prepareSpatial(read,stageTime_);
            }
        }
        if(contract_.metric)for(const auto& read:contract_.stencilReads)if(read.version==System::StateVersion::Current && read.symbol!=contract_.target) {
            const auto& actual=realized_.at(read.symbol);const auto& fields=actual.fields;
            if(!actual.descriptor->producer && actual.descriptor->storageBinding==System::StorageBinding::NamedDistributed
                && std::any_of(fields.begin(),fields.end(),[](const auto* field){return !field->prepareSpatial;}))
                throw std::runtime_error("Metric spatial input lacks a Current boundary port: "+read.symbol);
            // Existing flow preparation owns packed/producer boundaries; named
            // input ports prepare their actual backing, never a substitute Q.
            for(auto* field:fields)if(field->prepareSpatial)field->prepareSpatial(stageTime_);
        }
        boundary(stageTime_);
        preparedStage_=n;preparedStep_=state_.step;
        if(contract_.metric)updateBase_=stage_;
    }
    void evaluateRHS(const Run::ExecutionContext& context) {
        requireData();
        const int n=context.stageIndex;
        // No publisher can interleave with this synchronous RHS traversal.
        if(contract_.fixedTime) {
            if(fixedUpdated_!=state_.step && frozenInputs_.empty() &&
               std::any_of(contract_.valueReads.begin(),contract_.valueReads.end(),[](const auto& r){return r.version==System::StateVersion::Frozen;}))
                throw std::runtime_error("No Frozen capture for "+contract_.target);
            realized_.requireUnchanged(frozenInputs_,contract_.target);
        }
        if(preparedStage_!=n || preparedStep_!=state_.step || boundaryRevision_!=scratchRevision_ || boundaryTime_!=stageTime_
            || boundaryVelocityRevision_!=velocityRevision())
            throw std::runtime_error("RHS before matching boundary publication: "+contract_.target
                +" step="+std::to_string(state_.step)+" stage="+std::to_string(n));
        std::optional<StageMassFluxView> shared;
        if(contract_.sharedMassFlux) {
            shared.emplace(massFlux_({state_.step,n,stageTime_}));

        }
        // The accepted interval cannot be shortened after another participant
        // has evaluated its RHS. Reject an excessive dt before scalar advance.
        // Bound all radius-three pair coefficients using the published stage.
        double stageMaximum=0.;
        if(contract_.stencil==System::CompiledScalarEquation::Stencil::Central6Even) {
            const auto& name=contract_.diffusions.front().coefficientState;
            if(!name.empty()) {
                const auto slot=std::find_if(contract_.valueReads.begin(),contract_.valueReads.end(),
                    [&](const auto& use){return use.symbol==name;})-contract_.valueReads.begin();
                owned([&](int cell) {
                    const double D=values_.boundReads.at(slot)(cell,0);
                    if(!std::isfinite(D) || D<=0.)throw std::runtime_error("Central6Even requires finite positive diffusivity: "+name);
                    stageMaximum=std::max(stageMaximum,D);
                });
            }
        }
        if(!contract_.fixedTime)owned([&](int cell) {
            const auto at=index(cell);
            if(fixed(cell) || (contract_.metric && geometry_.CellFlag(at[0],at[1],at[2])!=FLUID_CELL))return;
            const double rho=contract_.conservativeTransport?values_.boundReads.at(1)(cell,0):1.;
            if(!(rho>0) || !std::isfinite(rho))throw std::runtime_error("Invalid scalar CFL density");
            double rate=0;
            for(int axis=0;axis<3;++axis)if(active_[axis])for(int sign:{-1,1}) {
                const auto lower=sign>0?cell:values_.spatialNeighbor(cell,axis,-1);
                const double h=spacing_[axis];
                const auto outflow=[&](double q) {
                    if(!std::isfinite(q))throw std::runtime_error("Invalid scalar CFL flux");
                    rate+=std::max(0.,sign*q);
                };
                if(shared) {
                    const auto l=index(lower);
                    outflow(shared->at(axis,l[0],l[1],l[2])*values_.inverseVolume(cell)/rho);
                } else if(contract_.conservativeTransport)
                    outflow(.5*(values_.boundReads.at(2)(cell,axis)+values_.boundNeighbor(2,cell,axis,sign,axis))/(rho*h));
                else for(auto slot:contract_.velocitySlots) {
                    if(!contract_.volumeFlux.empty())outflow(values_.volumeFlux(axis,lower)*values_.inverseVolume(cell));
                    else if(contract_.metric)outflow(values_.metricFaceVelocity(slot,lower,axis)*values_.inverseVolume(cell));
                    else outflow(.5*(values_.boundReads.at(slot)(cell,axis)+values_.boundNeighbor(slot,cell,axis,sign,axis))/h);
                }
                for(const auto& d:contract_.diffusions) {
                    if(contract_.metric)continue;
                    const auto& name=contract_.diffusivityState.empty()?d.coefficientState:contract_.diffusivityState;
                    if(stageMaximum>0.) {
                        rate+=.5*contract_.diffusionRate()*stageMaximum/(h*h);
                        continue;
                    }
                    double a=d.coefficient,b=a;
                    if(!name.empty()) {
                        const auto slot=std::find_if(contract_.valueReads.begin(),contract_.valueReads.end(),
                            [&](const auto& use){return use.symbol==name;})-contract_.valueReads.begin();
                        a=values_.boundReads.at(slot)(cell,0);
                        b=contract_.conservativeTransport?values_.boundNeighbor(slot,cell,axis,sign,0)
                            :values_.coefficientNeighbor(slot,cell,axis,sign);
                    }
                    const double rn=contract_.conservativeTransport?values_.boundNeighbor(1,cell,axis,sign,0):1.;
                    rate+=(contract_.diffusionRate()*.5)*std::abs(.5*(a*rho+b*rn))/(rho*h*h);
                }
            }
            if(contract_.metric)for(const auto& d:contract_.diffusions) {
                const auto unit=[&](int i,int j,int k){return double(geometry_.getIdx(i,j,k)==cell);};
                rate+=std::abs(FDM::Scalar::metricDiffusion(geometry_,unit,contract_.target,at[0],at[1],at[2],d.coefficient));
            }
            if(!std::isfinite(rate) || state_.dt*rate>cfl_*(1+64*std::numeric_limits<double>::epsilon()))
                throw std::runtime_error("Explicit scalar CFL exceeded: "+contract_.target+" stage="+std::to_string(n)
                    +" dt="+std::to_string(state_.dt)+" limit="+std::to_string(cfl_/rate));
        });
        if(!contract_.volumeFlux.empty())if(const auto* dir=std::getenv("SF_SCALAR_FLUX_TRACE_DIR")) {
            std::filesystem::create_directories(dir);
            faceTrace_=std::make_shared<std::ofstream>(std::filesystem::path(dir)/("faces-"+std::to_string(state_.step)+".csv"));
            *faceTrace_<<std::setprecision(17)<<"axis,lower,upper,phi,upwind\n";
        }
        const auto advection=[&](int cell) {
            if(!shared)return Discretization::conservativeScalarAdvection(values_,cell);
            double divergence=0;auto center=index(cell);
            const auto concentration=[&](const std::array<int,3>& at) {
                int node=geometry_.getIdx(at[0],at[1],at[2]);
                double rho=values_.boundReads.at(1)(node,0);
                if(!std::isfinite(rho) || rho<=0)throw std::runtime_error("Shared scalar Stage density must be positive.");
                return values_.boundReads.at(0)(node,0)/(contract_.primitiveStorage?1:rho);
            };
            for(int axis=0;axis<3;++axis)if(active_[axis]) {
                for(int sign:{-1,1}) {
                    auto left=center,right=center;
                    if(sign<0)--left[axis];else ++right[axis];
                    double mass=shared->at(axis,left[0],left[1],left[2]);
                    divergence+=sign*mass*concentration(mass>=0?left:right);
                }
            }
            return geometry_.Jac(center[0],center[1],center[2])*divergence;
        };
        ownedValues([&](int cell,int component) {
            const auto at=index(cell);
            rhs_[entry(cell,component)]=(fixed(cell) || (contract_.metric && geometry_.CellFlag(at[0],at[1],at[2])!=FLUID_CELL))?0:contract_.rhs(values_,cell,component)
                -(contract_.conservativeTransport?advection(cell):0);
            if (!std::isfinite(rhs_[entry(cell,component)])) throw std::runtime_error("Scalar RHS is non-finite.");
            increments_[n][entry(cell,component)]=rhs_[entry(cell,component)];
        });
    }
    void advanceStage(const Run::ExecutionContext& context) {
        const int n=context.stageIndex;
        ownedValues([&](int cell,int component) {
            const auto location=index(cell);if(contract_.metric && geometry_.CellFlag(location[0],location[1],location[2])!=FLUID_CELL)return;
            const auto at=entry(cell,component);std::array<double,4> increments{};
            for(int i=0;i<recipe_.stageCount();++i)increments[i]=increments_[i][at];
            stage_[at]=explicitValue(recipe_,n,state_.dt,contract_.metric?updateBase_[at]:old_[at],stage_[at],rhs_[at],increments);
        });
        ++scratchRevision_;++nextStage_;if(contract_.metric)metricBoundary(true);
    }
    void fixedSnapshot() {fixedInterval_.open(state_,contract_.target);begin();fixedStep_=state_.step;fixedUpdated_=-1;frozenInputs_.clear();}
    void loadIterate() {
        fixedInterval_.require(state_,contract_.target);
        if(fixedStep_!=state_.step)throw std::runtime_error("Missing/expired fixed-time snapshot: "+contract_.target);
        for(int cell=0;cell<geometry_.TotalSize();++cell)for(int c=0;c<contract_.components;++c)stage_[entry(cell,c)]=physical_->read(cell,c);
        ++scratchRevision_;nextStage_=0;Run::ExecutionContext context;context.stageCount=1;context.stageIndex=0;prepareStage(context);
    }
    void iterate() {
        realized_.captureInputs(contract_.valueReads,frozenInputs_,System::StateVersion::Frozen);
        loadIterate();Run::ExecutionContext context;context.stageCount=1;context.stageIndex=0;evaluateRHS(context);
        ownedValues([&](int cell,int c){if(fixed(cell))return;auto at=entry(cell,c);stage_[at]=relaxSolution(stage_[at],fixedTimeCandidate(old_[at],state_.dt*rhs_[at]),contract_.relaxation);});
        ++scratchRevision_;nextStage_=1;validatePublish();publish();fixedUpdated_=state_.step;
    }
    void acceptFixed() {fixedInterval_.require(state_,contract_.target);if(fixedUpdated_!=state_.step)throw std::runtime_error("Fixed-time result not produced: "+contract_.target);}
    bool fixedSampleAvailable(System::ResidualKind kind) const {
        if(fixedStep_!=state_.step)return false;
        if(kind==System::ResidualKind::StateChange)return true;
        if(fixedUpdated_!=state_.step)return false;
        for(const auto& [input,revision]:frozenInputs_)if(realized_.revision(input)!=revision)return false;
        return true;
    }
    std::vector<double> fixedSamples(System::ResidualKind kind) {
        fixedInterval_.require(state_,contract_.target);
        if(kind!=System::ResidualKind::StateChange && kind!=System::ResidualKind::DiscreteEquation)throw std::runtime_error("Unsupported fixed-time residual kind");
        if(kind==System::ResidualKind::DiscreteEquation){loadIterate();Run::ExecutionContext c;c.stageCount=1;c.stageIndex=0;evaluateRHS(c);}
        std::vector<double> result;ownedValues([&](int cell,int c){if(fixed(cell))return;const auto at=entry(cell,c);const double a=physical_->read(cell,c);result.push_back(kind==System::ResidualKind::StateChange?a:a-old_[at]-state_.dt*rhs_[at]);});return result;
    }
    void validatePublish() {
        requireData();
        if (nextStage_!=recipe_.stageCount()) throw std::runtime_error("Scalar cannot commit incomplete stages.");
        if(!contract_.metric)boundary(state_.time+state_.dt);
        for(int component=0;component<contract_.components;++component) for (int cell=0;cell<geometry_.TotalSize();++cell) {
            if (!std::isfinite(stage_[entry(cell,component)])) throw std::runtime_error("Scalar update is non-finite.");
        }
        if(contract_.primitiveStorage)ownedValues([&](int cell,int component){if(stage_[entry(cell,component)]<=0)throw std::runtime_error("Native stage scalar physical update nonpositive; no repair.");});
    }
    void publish() {
        if(faceTrace_)faceTrace_->flush();
        if(!contract_.volumeFlux.empty())if(const auto* dir=std::getenv("SF_SCALAR_FLUX_TRACE_DIR")) {
            std::ofstream out(std::filesystem::path(dir)/("cells-"+std::to_string(state_.step)+".csv"));
            out<<std::setprecision(17)<<"cell,old,rhs,new,volume,dt\n";
            owned([&](int cell){if(fixed(cell))return;auto at=index(cell);double volume=1/geometry_.Jac(at[0],at[1],at[2]);
                for(int axis=0;axis<3;++axis)if(!active_[axis] && shape_[axis]>1 && (at[axis]==geometry_.NG() || at[axis]==geometry_.NG()+shape_[axis]-1))volume*=.5;
                out<<cell<<','<<old_[cell]<<','<<rhs_[cell]<<','<<stage_[cell]<<','<<volume<<','<<state_.dt<<'\n';});
        }
        for(int component=0;component<contract_.components;++component) for (int cell=0;cell<geometry_.TotalSize();++cell) {
            int i,j,k;geometry_.getIJK(cell,i,j,k);
            const double value=stage_[entry(cell,component)]/(contract_.primitiveStorage?geometry_(i,j,k,0):1);
            if(contract_.primitiveStorage && (!std::isfinite(value)))throw std::runtime_error("Capacity transport update is nonpositive; no repair.");
            physical_->write(cell,component,value);
        }
        state_.distributed.markModified(physical_->name);
        nextStage_=-1;
    }
};
} // namespace

BoundEquation bindScalar(const EquationBindingInput& input) {
    const auto& call=input.call;
    const auto& numerical=input.numerical;
    auto& state=input.state;
    const auto& services=input.services;
    auto& realized=input.views;
    const auto& limit=input.limit;
    const auto& residuals=input.residuals;
    const auto& scalar=std::any_cast<const System::CompiledScalarEquation&>(call.providerContract);
    if(state.patches.size()!=1 || (services.executionRuntime && services.executionRuntime->distributed()))
        throw std::runtime_error("Scalar execution requires one serial patch: "+call.source.occurrence);
    const auto& port=equationData(services,fieldPort(call));
    const auto data=port.data.lock();
    if(!data)throw std::runtime_error("Expired scalar instance data: "+call.source.occurrence);
    const auto checked=[step=&call,&state](const char* phase,int stage,auto&& operation)->decltype(auto) {
        try {return operation();}
        catch(const std::exception& error) {
            throw std::runtime_error("Scalar operation="+std::string(phase)+" occurrence="+step->source.occurrence
                +" equation="+step->source.equation+" target="+step->target.symbol+" provider="+step->backendProvider
                +" step="+std::to_string(state.step)+" stage="+std::to_string(stage)+" patch=0: "+error.what());
        }
    };
    const auto owner=checked("STATE binding",-1,[&] {
        return std::make_shared<ScalarOperations>(numerical,call,scalar,state,data,realized,limit,
            std::any_of(call.physicalResources.begin(),call.physicalResources.end(),[](const auto& resource) {
                return resource.fields && resource.fields->boundaryRequired;
            }));
    });
    BoundEquation bound;
    bound.connect=[owner](const FluxReaders& fluxes){owner->bindFluxes(fluxes);owner->bindInputs();};
    if(!scalar.sequential) {
        auto& cb=bound.stage;
        cb.identity=call.source.occurrence;
        cb.stepSize=[owner,checked]{return checked("dt",-1,[&]{return owner->stepSize();});};
        cb.snapshot=[owner,checked]{checked("snapshot",-1,[&]{owner->begin();});};
        cb.prepare=[owner,checked](const auto& c){checked("prepare",c.stageIndex,[&]{owner->prepareStage(c);});};
        cb.rhs=[owner,checked](const auto& c){checked("rhs",c.stageIndex,[&]{owner->evaluateRHS(c);});};
        cb.advance=[owner,checked](const auto& c){checked("advance",c.stageIndex,[&]{owner->advanceStage(c);});};
        cb.validatePublish=[owner,checked]{checked("validate publish",-1,[&]{owner->validatePublish();});};
        cb.publish=[owner,checked]{checked("publish",-1,[&]{owner->publish();});};
        return bound;
    }
    bound.interval.stepSize=[owner]{return owner->stepSize();};
    if(scalar.fixedTime) {
        bound.interval.snapshot=[owner]{owner->fixedSnapshot();};
        bound.interval.accept=[owner]{owner->acceptFixed();};
        bound.interval.publishesOldTime=true;
        bound.install=[owner,step=&call,residuals](Run::OpRegistry& ops) {
            ops.bind(step->backendOperation,step->backendProvider,[owner]{owner->iterate();});
            for(const auto* residual:residuals)
                ops.bindResidual(residual->id,residual->provider,[owner,kind=residual->kind](const auto&){return owner->fixedSamples(kind);},
                    [owner,kind=residual->kind](const auto&){return owner->fixedSampleAvailable(kind);});
        };
        return bound;
    }
    bound.install=[owner,step=&call,&state](Run::OpRegistry& ops) {
        auto interval=std::make_shared<EquationInterval>();
        auto next=std::make_shared<int>(0);
        for(int phase=0;phase<5;++phase) {
            const auto& leaf=step->fragment.children.at(phase);
            ops.bind(leaf.operation,leaf.provider,[owner,interval,next,&state,phase,label=step->source.occurrence] {
                if(phase==0){interval->open(state,label);*next=0;}
                interval->require(state,label);
                if(*next!=phase)throw std::runtime_error("Out-of-order scalar operation: "+label);
                Run::ExecutionContext context;context.stageIndex=0;context.stageCount=1;
                switch(phase) {
                case 0:owner->begin();break;
                case 1:owner->prepareStage(context);break;
                case 2:owner->evaluateRHS(context);break;
                case 3:owner->advanceStage(context);break;
                case 4:owner->validatePublish();owner->publish();break;
                }
                ++*next;
            });
        }
    };
    return bound;
}

} // namespace SF::SolverAlgorithm
