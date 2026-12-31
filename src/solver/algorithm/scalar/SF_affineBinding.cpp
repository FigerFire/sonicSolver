/// @file SF_affineBinding.cpp
/// @brief 绑定单元局部仿射关系的输入、阶段残差采样及目标写回操作。

#include "solver/algorithm/SF_equationBinding.h"
#include "solver/system/SF_affine.h"
#include "solver/discretization/diffusion/SF_formulaCentral2.h"
#include <algorithm>
#include <cmath>

namespace SF::SolverAlgorithm {
namespace {
class AffineOperations {
    const System::CompiledEquationCall& call_;
    const System::CompiledTimeRecipe& recipe_;
    const System::CompiledAffineEquation& contract_;
    State::StateBundle& state_;
    System::StateRealization& realized_;
    Field& mesh_;
    State::DistributedFieldView* output_;
    State::DistributedFieldView materialized_,frozen_;
    bool workspace_=false,publicationRequired_=false,physicalReady_=false;
    int publishedStep_=-1;
    System::StateRealization::InputRevisions inputRevisions_;
    std::weak_ptr<const FDM::ScalarEquationData> port_;
    std::vector<double> stage_,pending_,materializedValues_;
    std::vector<State::DistributedFieldView> views_;
    System::FormulaValues values_,physicalValues_;
    bool inputsBound_=false;
    int readyStage_=-1,readyStep_=-1;
    double readyTime_=0;
    template<class F>void owned(F f){int g=mesh_.NG();for(int k=g;k<g+mesh_.NZ();++k)for(int j=g;j<g+mesh_.NY();++j)for(int i=g;i<g+mesh_.NX();++i)f(mesh_.getIdx(i,j,k));}
    bool interior(int cell) const {
        int i,j,k;mesh_.getIJK(cell,i,j,k);const int g=mesh_.NG();
        return i>=g && i<g+mesh_.NX() && j>=g && j<g+mesh_.NY() && k>=g && k<g+mesh_.NZ();
    }
    void requireRegion(int cell) const {
        if(contract_.boundaryPreparation==System::WorkspaceBoundary::None && !interior(cell))
            throw std::runtime_error("Unprepared coefficient read region: step="+call_.source.occurrence+" equation="+call_.source.equation+" target="+call_.target.symbol+" cell="+std::to_string(cell));
    }
    void requirePublication() const {
        if(!physicalReady_ || publishedStep_!=state_.step)
            throw std::runtime_error("Unpublished materialized STATE in this step: "+call_.target.symbol+"; execute its HOW relation first");
        realized_.requireUnchanged(inputRevisions_,call_.target.symbol);
    }
    // 操作计数跨阶段保留。RK4 的两个中间阶段时刻相同，残差还需匹配阶段号。
    bool stageSampleReady(const Run::ExecutionContext& context) const {
        if(context.stageIndex<0 || context.stageCount!=recipe_.stageCount())
            throw std::runtime_error("Residual Stage context mismatch");
        const double time=state_.time+recipe_.stage(context.stageIndex).abscissa*state_.dt;
        realized_.requireStageRead(context.stageIndex,time);
        return readyStep_==state_.step && readyStage_==context.stageIndex && readyTime_==time;
    }
    void calculate(const System::FormulaValues& values,std::vector<double>& output){
        if(!inputsBound_)throw std::runtime_error("Affine inputs have not completed startup binding");
        if(!workspace_ && port_.expired())throw std::runtime_error("Expired algebraic resource port");
        owned([&](int cell){double A=contract_.coefficient(values,cell,0),R=contract_.remainder(values,cell,0);if(!std::isfinite(A) || !std::isfinite(R) || A==0)throw std::runtime_error("LocalAffine singular/non-finite coefficient: equation="+call_.source.equation+" target="+call_.target.symbol);double x=-R/A;if(!std::isfinite(x))throw std::runtime_error("Non-finite LocalAffine solution");output.at(cell)=x;});
        if(contract_.boundaryPreparation==System::WorkspaceBoundary::NearestInterior)extendNearestInterior(mesh_,output);
    }
    void write(){
        if(!workspace_ && output_->requireReadable)output_->requireReadable();
        if(contract_.boundaryPreparation==System::WorkspaceBoundary::NearestInterior)
            for(int cell=0;cell<mesh_.TotalSize();++cell)output_->write(cell,0,pending_.at(cell));
        else owned([&](int cell){output_->write(cell,0,pending_.at(cell));});
        physicalReady_=true;
        publishedStep_=state_.step;realized_.captureInputs(call_.stateUses,inputRevisions_);
        if(workspace_)realized_.publishWorkspace(call_.target.symbol);
        if(call_.target.kind==System::TargetKind::Physical && !workspace_)state_.distributed.markModified(output_->name,output_->blockId);
        else if(call_.target.kind!=System::TargetKind::Physical) {
            realized_.publishWorkspace(call_.target.symbol,call_.target.kind==System::TargetKind::Working?System::StateViewKind::Working:System::StateViewKind::Correction);
        }
    }
public:
    AffineOperations(const System::CompiledEquationCall& call,const System::CompiledTimeRecipe& recipe,State::StateBundle& state,System::StateRealization& realized,const FDM::ScalarInstanceData* instance)
        :call_(call),recipe_(recipe),contract_(std::any_cast<const System::CompiledAffineEquation&>(call.providerContract)),state_(state),realized_(realized),mesh_(state.singlePatch()){
        const auto& target=*realized.at(call_.target.symbol).descriptor;
        workspace_=target.storageBinding==System::StorageBinding::TransientWorkspace;
        publicationRequired_=workspace_ || (call.target.kind==System::TargetKind::Physical
            && target.storageBinding==System::StorageBinding::ProviderDistributed
            && target.evaluation==System::StateEvaluation::Materialized);
        if(contract_.boundaryPreparation!=realized.at(call_.target.symbol).descriptor->workspaceBoundary
            || (contract_.boundaryPreparation!=System::WorkspaceBoundary::None && contract_.boundaryPreparation!=System::WorkspaceBoundary::NearestInterior))
            throw std::runtime_error("Affine output read-region contract differs from its STATE declaration: "+call_.target.symbol);
        pending_.resize(mesh_.TotalSize());
        if(workspace_) {
            if(instance)throw std::runtime_error("Duplicate resource authority for affine workspace: "+call_.target.symbol);
            materializedValues_.resize(mesh_.TotalSize());
            materialized_=State::workspaceView(realized.at(call_.target.symbol).descriptor->storageKey,0,mesh_,materializedValues_,1);
            materialized_.read=[this](int cell,int){requireRegion(cell);return materializedValues_.at(cell);};
            materialized_.requireReadable=[this]{requirePublication();};
            realized.bindView(call_.target.symbol,System::StateViewKind::Physical,materialized_);
            if(realized.requestsView(call_.target.symbol,System::StateViewKind::Frozen)) {
                frozen_=materialized_;
                frozen_.requireReadable=[this]{
                    if(!physicalReady_ || publishedStep_!=state_.step)throw std::runtime_error("Unpublished Frozen relation: "+call_.target.symbol);
                };
                frozen_.revision=[this]{return realized_.revision(call_.target.symbol);};
                frozen_.write=[](int,int,double){throw std::runtime_error("Frozen published relation is read-only");};
                realized.bindView(call_.target.symbol,System::StateViewKind::Frozen,frozen_);
            }
        } else {
            if(!instance)throw std::runtime_error("Missing affine physical resource port: "+call_.target.symbol);
            port_=instance->data;
        }
        output_=call.target.kind==System::TargetKind::Physical?realized.at(call_.target.symbol).fields.at(0)
            :realized.view(call_.target.symbol,call.target.kind==System::TargetKind::Working?System::StateViewKind::Working:System::StateViewKind::Correction).fields.at(0);
        const auto port=port_.lock();if((!workspace_ && (!port || port->target!=call_.target.symbol)) || output_->geometry!=&mesh_ || output_->components!=1 || !output_->write)throw std::runtime_error("Invalid affine STATE resource/target binding");
        if(publicationRequired_ && !workspace_) {
            // Keep the original write port while consumers see the published
            // view of the same owner array.
            materialized_=*output_;
            output_->requireReadable=[this,guard=materialized_.requireReadable] {
                if(guard)guard();
                requirePublication();
            };
            output_->read=[this,read=materialized_.read,guard=output_->requireReadable](int cell,int component) {
                guard();
                requireRegion(cell);
                return read(cell,component);
            };
            output_=&materialized_;
        }
        if(call_.stageLocal){stage_.resize(mesh_.TotalSize());views_.reserve(recipe_.stageCount());for(int stage=0;stage<recipe_.stageCount();++stage){views_.push_back(State::workspaceView(call_.stageWorkspace,0,mesh_,stage_,1));views_.back().read=[this,stage](int cell,int){double time=state_.time+recipe_.stage(stage).abscissa*state_.dt;realized_.requireStageRead(stage,time);if(readyStage_!=stage || readyStep_!=state_.step || readyTime_!=time)throw std::runtime_error("Unpublished algebraic Stage: "+call_.target.symbol);requireRegion(cell);return stage_.at(cell);};realized_.bindView(call_.target.symbol,System::StateViewKind::Stage,views_.back(),stage);}}
    }
    void bindReads(){
        if(inputsBound_)throw std::runtime_error("Affine input readers were already bound");
        for(const auto& read:call_.stateUses) {
            auto value=realized_.reader(read,recipe_.stageCount());
            if(call_.stageLocal) {
                auto committed=read;
                if(committed.version==System::StateVersion::Stage)
                    committed.version=System::StateVersion::Current;
                physicalValues_.boundReads.push_back(realized_.reader(committed,recipe_.stageCount()));
            }
            values_.boundReads.push_back(std::move(value));
        }
        inputsBound_=true;
    }
    void solve(const Run::ExecutionContext& context){if(call_.stageLocal){if(context.stageCount!=recipe_.stageCount())throw std::runtime_error("Affine Stage recipe/context mismatch");double time=state_.time+recipe_.stage(context.stageIndex).abscissa*state_.dt;realized_.requireStageRead(context.stageIndex,time);readyStage_=-1;calculate(values_,stage_);readyTime_=time;readyStep_=state_.step;readyStage_=context.stageIndex;}else{calculate(values_,pending_);write();}}
    /// Final relation evaluation is the selected LocalAffine lifecycle, not a COPY of its last stage.
    void publish(){if(readyStep_!=state_.step || readyStage_!=recipe_.stageCount()-1)throw std::runtime_error("Algebraic physical publication before complete stages");calculate(physicalValues_,pending_);write();readyStage_=-1;}
    bool sampleAvailable(System::ResidualKind kind,const Run::ExecutionContext& context) const {
        if(call_.stageLocal) {
            if(stageSampleReady(context))return true;
            // 只有状态增量可以用已就绪的物理初值建立首轮比较基准。
            if(kind!=System::ResidualKind::StateChange)return false;
        }
        return !publicationRequired_ || (physicalReady_ && publishedStep_==state_.step);
    }
    std::vector<double> samples(System::ResidualKind kind,const Run::ExecutionContext& context){
        if(!workspace_ && port_.expired())throw std::runtime_error("Expired residual STATE resource");
        if(kind!=System::ResidualKind::StateChange && kind!=System::ResidualKind::DiscreteEquation)throw std::runtime_error("LocalAffine has no linear-solver residual sampler");
        const bool stageReady=call_.stageLocal && stageSampleReady(context);
        if(call_.stageLocal && !stageReady && kind!=System::ResidualKind::StateChange)
            throw std::runtime_error("Residual before algebraic Stage publication");
        if(!stageReady) {
            if(publicationRequired_)requirePublication();
            else if(output_->requireReadable)output_->requireReadable();
        }
        std::vector<double> result;
        owned([&](int cell){
            // An unpublished stage has the physical initial guess, never a prior stage's workspace.
            double x=stageReady?stage_.at(cell):output_->read(cell,0);
            double value=kind==System::ResidualKind::StateChange?x:contract_.coefficient(values_,cell,0)*x+contract_.remainder(values_,cell,0);
            if(!std::isfinite(value))throw std::runtime_error("Nonfinite LocalAffine residual sample");
            result.push_back(value);
        });return result;
    }
};
} // namespace

BoundEquation bindAffine(const EquationBindingInput& input) {
    const auto& call=input.call;
    const auto& numerical=input.numerical;
    auto& state=input.state;
    const auto& services=input.services;
    auto& realized=input.views;
    const auto& residuals=input.residuals;
    if(state.patches.size()!=1 || (services.executionRuntime && services.executionRuntime->distributed()))
        throw std::runtime_error("Unsupported LocalAffine layout: one serial patch required: "+call.source.occurrence);
    const auto* instance=call.physicalResources.empty()?nullptr:&equationData(services,fieldPort(call));
    auto owner=std::make_shared<AffineOperations>(call,numerical.time.recipe,state,realized,instance);
    const auto checked=[label="LocalAffine step="+call.source.occurrence+" equation="+call.source.equation+" target="+call.target.symbol+": "](auto&& action) {
        try{action();}catch(const std::exception& e){throw std::runtime_error(label+e.what());}
    };
    BoundEquation bound;
    bound.connect=[owner,checked](const FluxReaders&){checked([&]{owner->bindReads();});};
    bound.install=[owner,checked,step=&call,residuals](Run::OpRegistry& ops) {
        ops.bind(step->backendOperation,step->backendProvider,[owner,checked](const Run::ExecutionContext& c){checked([&]{owner->solve(c);});});
        if(step->stageLocal)ops.bind(step->temporalPublish,step->backendProvider,[owner,checked]{checked([&]{owner->publish();});});
        for(const auto* residual:residuals)
            ops.bindResidual(residual->id,residual->provider,[owner,kind=residual->kind](const Run::ExecutionContext& c){return owner->samples(kind,c);},
                [owner,kind=residual->kind](const Run::ExecutionContext& c){return owner->sampleAvailable(kind,c);});
    };
    return bound;
}

} // namespace SF::SolverAlgorithm
