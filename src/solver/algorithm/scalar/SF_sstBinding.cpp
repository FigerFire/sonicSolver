/// @file
/// @brief 将 SST 闭合所需的字段端口及系数更新接入运行操作表。

#include "solver/algorithm/SF_equationBinding.h"
#include "solver/system/SF_sstMethod.h"
#include "core/mesh/SF_dimension.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace SF::SolverAlgorithm {
namespace {
class SstClosureOperations {
    State::StateBundle& state_;
    Field& field_;
    System::StateRealization& realized_;
    int stages_;
    const System::CompiledEquationCall& call_;
    const System::CompiledSstClosure& contract_;
    std::vector<std::vector<double>> values_;
    std::vector<State::DistributedFieldView> physical_,staged_,frozen_,owners_;
    std::vector<std::function<double(int,int)>> reads_;
    System::StateRealization::InputRevisions revisions_;
    struct Publication {
        int step=-1,stage=-1;double time=0,dt=0;bool physical=false;
        void require(const State::StateBundle& state,bool current,const std::string& input,int index=-1) const {
            const bool committed=current && physical && step+1==state.step && time+dt==state.time;
            if(!committed && (step!=state.step || dt!=state.dt || physical!=current || (current?time!=state.time:stage!=index)))
                throw std::runtime_error("Unpublished closure input="+input+" view="+(current?"Current":"Stage"));
        }
    } publication_;
public:
    SstClosureOperations(State::StateBundle& state,Field& field,System::StateRealization& realized,int stages,
            const System::CompiledSstClosure& contract,const System::CompiledEquationCall& call)
        :state_(state),field_(field),realized_(realized),stages_(stages),call_(call),contract_(contract) {
        if(contract.packedVelocity && field.NVar()<5)throw std::runtime_error("SST packed primitive gradient needs its declared five-component backing");
        for(const auto& id:{contract.density,contract.momentum}) {
            if(realized.at(id).descriptor->constantValue)continue;
            const auto& backing=realized.at(id).fields;
            if(backing.size()!=1 || backing.front()->geometry!=&field)throw std::runtime_error("SST input geometry differs: "+id);
        }
        const auto count=contract.outputs.size();values_.resize(count);physical_.resize(count);owners_.resize(count);frozen_.resize(count);staged_.reserve(count*stages);
        for(std::size_t n=0;n<count;++n) {
            const auto& name=contract.outputs[n];values_[n].resize(field.TotalSize());
            auto view=State::workspaceView(name,0,field,values_[n],1);
            if(realized.at(name).descriptor->storageBinding!=System::StorageBinding::TransientWorkspace) {
                const auto& backing=realized.at(name).fields;
                if(backing.size()!=1 || backing.front()->geometry!=&field || backing.front()->components!=1 || !backing.front()->write)
                    throw std::runtime_error("Closure output lacks actual writable scalar backing: "+name);
                owners_[n]=*backing.front();view=owners_[n];
            }
            for(int stage=0;call.source.stageScoped && stage<stages;++stage) {
                auto stageView=view;
                stageView.requireReadable=[this,name,stage]{realized_.requireStageRead(stage,publication_.time);publication_.require(state_,false,name,stage);};
                stageView.read=[read=view.read,guard=stageView.requireReadable](int c,int k){guard();return read(c,k);};
                stageView.write=[](int,int,double){throw std::runtime_error("Closure Stage result is read-only");};
                staged_.push_back(std::move(stageView));realized.bindView(name,System::StateViewKind::Stage,staged_.back(),stage);
            }
            if(realized.requestsView(name,System::StateViewKind::Frozen)) {
                auto frozen=view;frozen.requireReadable=[this,name]{publication_.require(state_,true,name);};
                frozen.read=[read=view.read,guard=frozen.requireReadable](int c,int k){guard();return read(c,k);};
                frozen.write=[](int,int,double){throw std::runtime_error("Frozen closure result is read-only");};
                frozen.revision=[this,name]{return realized_.revision(name);};
                frozen_[n]=std::move(frozen);realized.bindView(name,System::StateViewKind::Frozen,frozen_[n]);
            }
            view.requireReadable=[this,name]{publication_.require(state_,true,name);if(call_.source.stepScoped)realized_.requireUnchanged(revisions_,call_.source.occurrence);};
            view.read=[read=view.read,guard=view.requireReadable](int c,int k){guard();return read(c,k);};
            view.write=[](int,int,double){throw std::runtime_error("Closure result is read-only outside its producing call");};
            physical_[n]=std::move(view);
            if(owners_[n].write)*realized.at(name).fields.front()=physical_[n];
            else realized.bindView(name,System::StateViewKind::Physical,physical_[n]);
        }
    }
    void bindInputs() {
        for(const auto& use:call_.stateUses)reads_.push_back(realized_.reader(use,stages_));
    }
    // max(a1*omega, |curl U| F2) >= a1*omega. No velocity
    // gradient, ghost preparation or speculative closure publication needed.
    double viscosityBound(const System::CompiledSstClosure::DiffusionBound* diffusion=nullptr) const {
        const auto current=[&](int n) {
            return realized_.reader({call_.stateUses.at(n).symbol,System::StateVersion::Current},stages_);
        };
        const auto rho=current(0),kinetic=current(2),frequency=current(3);
        double maximum=0,minDensity=std::numeric_limits<double>::max();
        const int g=field_.NG();
        for(int k=g;k<g+field_.NZ();++k)for(int j=g;j<g+field_.NY();++j)for(int i=g;i<g+field_.NX();++i) {
            const int cell=field_.getIdx(i,j,k);
            const double r=rho(cell,0),e=kinetic(cell,0),w=frequency(cell,0);
            if(!(r>0 && e>0 && w>0) || !std::isfinite(w) || !std::isfinite(r) || !std::isfinite(e))
                throw std::runtime_error("Invalid SST step-entry density/k/omega: "+call_.source.occurrence);
            const double bound=r*e/w;
            minDensity=std::min(minDensity,r);
            const double value=diffusion?diffusion->molecular+diffusion->sigma*bound:bound;
            if(!std::isfinite(value))throw std::runtime_error("Invalid SST diffusion bound");
            maximum=std::max(maximum,value);
        }
        // Face coefficients average rho*D before division by the receiving
        // cell density. A maximum of cellwise D alone misses density jumps.
        return diffusion?maximum/minDensity:maximum;
    }
    void refresh(bool physical,int stage=-1,double time=0) {
        if(!physical && publication_.step==state_.step && !publication_.physical && publication_.stage==stage)
            throw std::runtime_error("Repeated closure Stage evaluation requires explicit iterative stage treatment: "+call_.source.occurrence);
        publication_.step=-1;
        const bool final=physical && call_.source.stageScoped;
        const double evaluationTime=final?state_.time+state_.dt:physical?state_.time:time;
        auto inputs=reads_;
        if(final)for(std::size_t n=0;n<inputs.size();++n)
            inputs[n]=realized_.reader({call_.stateUses[n].symbol,System::StateVersion::Current},stages_);
        if(!contract_.packedVelocity)for(std::size_t n=1;n<4;++n) {
            const auto& use=call_.stateUses[n];
            if(!physical && use.version==System::StateVersion::Stage)continue;
            if(final && use.version==System::StateVersion::Stage && realized_.at(use.symbol).descriptor->storageBinding==System::StorageBinding::ProviderDistributed)continue;
            auto preparedUse=use;if(final){preparedUse.version=System::StateVersion::Current;preparedUse.kind=System::TargetKind::Physical;}
            realized_.prepareSpatial(preparedUse,evaluationTime,stage);
        }
        Discretization::SstSamples samples;
        for(int n=0;n<2;++n)samples[n]=[this,read=inputs[n+2]](int i,int j,int k) {
            const int g=field_.NG();
            const int x=field_.NX()>1 && Math::isDirectionActiveIndex(0)?std::clamp(i,g-1,g+field_.NX()):g;
            const int y=field_.NY()>1 && Math::isDirectionActiveIndex(1)?std::clamp(j,g-1,g+field_.NY()):g;
            const int z=field_.NZ()>1 && Math::isDirectionActiveIndex(2)?std::clamp(k,g-1,g+field_.NZ()):g;
            return read(field_.getIdx(x,y,z),0);
        };
        const auto density=[&](int i,int j,int k){return inputs[0](field_.getIdx(i,j,k),0);};
        const auto gradient=[&](int i,int j,int k) {
            if(contract_.packedVelocity)return Viscous::velocityGradientAt(field_,i,j,k,Viscous::CentralOrder::SECOND);
            Tensor3 result;for(int c=0;c<3;++c)result[c]=CENTRAL2::gradSampled(field_,[&](int x,int y,int z){return inputs[1](field_.getIdx(x,y,z),c);},i,j,k);return result;
        };
        const int g=field_.NG();
        for(int k=g;k<g+field_.NZ();++k)for(int j=g;j<g+field_.NY();++j)for(int i=g;i<g+field_.NX();++i) {
            const auto distance=[this](int i,int j,int k){return field_.requireWallDistance(i,j,k);};
            const int cell=field_.getIdx(i,j,k);
            std::array<double,5> output{};
            if(contract_.eddyViscosity)output[1]=Discretization::sstEddyViscosity(density(i,j,k),samples[0](i,j,k),samples[1](i,j,k),distance(i,j,k),gradient(i,j,k),contract_.parameters);
            else {
                const double viscosity=inputs[4](cell,0);
                if(!std::isfinite(viscosity) || viscosity<0)throw std::runtime_error("SST production reads invalid published viscosity");
                const auto c=Discretization::sstCentral2(field_,samples,contract_.parameters,density,gradient,distance,viscosity,i,j,k);
                output={c.blending1,viscosity,c.production[0],c.production[1],c.crossSource};
            }
            for(std::size_t n=0;n<values_.size();++n) {
                const double value=output[contract_.outputRoles[n]];
                if(!std::isfinite(value) || (contract_.eddyViscosity && value<0))throw std::runtime_error("Nonfinite closure output: "+contract_.outputs[n]);
                values_[n][cell]=value;
            }
        }
        for(std::size_t n=0;n<values_.size();++n) {
            extendNearestInterior(field_,values_[n]);
            if(owners_[n].write) {
                for(int cell=0;cell<field_.TotalSize();++cell)owners_[n].write(cell,0,values_[n][cell]);
                state_.distributed.markModified(owners_[n].name);
            } else realized_.publishWorkspace(contract_.outputs[n]);
        }
        if(call_.source.stepScoped)realized_.captureInputs(call_.stateUses,revisions_);
        publication_={state_.step,stage,physical?state_.time:time,state_.dt,physical};
    }
};
} // namespace

BoundEquation bindSst(const EquationBindingInput& input) {
    const auto& call=input.call;
    const auto& numerical=input.numerical;
    auto& state=input.state;
    const auto& services=input.services;
    auto& realized=input.views;
    if(state.patches.size()!=1 || (services.executionRuntime && services.executionRuntime->distributed())
        || services.immersed.boundary || services.immersed.constraint || services.immersed.system)
        throw std::runtime_error("Unsupported closure stage treatment: step="+call.source.occurrence+" requires serial single patch without IBM");
    const auto& recipe=numerical.time.recipe;
    auto owner=std::make_shared<SstClosureOperations>(state,state.singlePatch(),realized,recipe.stageCount(),
        std::any_cast<const System::CompiledSstClosure&>(call.providerContract),call);
    const auto& contract=std::any_cast<const System::CompiledSstClosure&>(call.providerContract);
    if(contract.eddyViscosity && !input.ports.readers.coefficientBounds.emplace(
            contract.outputs.at(0),[owner]{return owner->viscosityBound();}).second)
        throw std::runtime_error("Multiple SST step-entry bounds for "+contract.outputs.at(0));
    for(const auto& d:contract.diffusionBounds)
        if(!input.ports.readers.coefficientBounds.emplace(d.output,[owner,d]{return owner->viscosityBound(&d);}).second)
            throw std::runtime_error("Multiple SST step-entry bounds for "+d.output);
    BoundEquation bound;
    bound.connect=[owner](const FluxReaders&){owner->bindInputs();};
    bound.install=[owner,step=&call,&state,&recipe](Run::OpRegistry& ops) {
        ops.bind(step->backendOperation,step->backendProvider,[owner,&state,&recipe,physical=step->source.stepScoped](const Run::ExecutionContext& c) {
            if(physical)owner->refresh(true);
            else owner->refresh(false,c.stageIndex,state.time+recipe.stage(c.stageIndex).abscissa*state.dt);
        });
        if(!step->temporalPublish.empty())ops.bind(step->temporalPublish,step->backendProvider,[owner]{owner->refresh(true);});
    };
    return bound;
}

} // namespace SF::SolverAlgorithm
