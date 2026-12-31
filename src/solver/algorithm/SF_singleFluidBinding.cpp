/// @file SF_singleFluidBinding.cpp
/// @brief 将已编译的单流体调用、区间和状态端口绑定到运行操作表。

#include "SF_singleFluidBinding.h"
#include "SF_flowOperations.h"
#include "SF_equationBinding.h"
#include "SF_faceBinding.h"
#include "transport/SF_transportBinding.h"
#include "interface/SF_levelSetBinding.h"

#include "core/system/SF_operationIds.h"
#include "solver/algorithm/time/SF_time.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <limits>
#include <map>
#include <set>
namespace SF::SolverAlgorithm {
namespace {
void bindInterval(Run::OpRegistry& ops,const System::RuntimeRequirements& requirements,
        State::StateBundle& state,System::StateRealization& views,const Time::StepEvent& event,
        Time::StepAlignment alignment,std::vector<IntervalBinding> calls) {
    const auto action=[&](std::string_view id)->const System::ResolvedOperationBinding& {
        const auto found=std::find_if(requirements.operationBindings.begin(),requirements.operationBindings.end(),
            [&](const auto& binding){return binding.operation==id && binding.status==System::BindingStatus::Resolved;});
        if(found==requirements.operationBindings.end())
            throw std::runtime_error("Missing interval operation binding: "+std::string(id));
        return *found;
    };
    const auto& prepare=action(System::OpIds::CellPrepare);
    const auto& accept=action(System::OpIds::CellAccept);
    // Prepared calls establish the interval's geometry/velocity state before
    // proposal-only clients. Keep that order for the private base snapshot,
    // OldTime publication and acceptance, and preserve HOW order in each set.
    std::stable_partition(calls.begin(),calls.end(),[](const auto& call){return bool(call.prepare);});
    const bool publishesOldTime=std::any_of(calls.begin(),calls.end(),[](const auto& call){return call.publishesOldTime;});
    ops.bind(prepare.operation,prepare.provider,[calls,&state,&event,&views,publishesOldTime,alignment] {
        double dt=event.time-state.time;
        double endpoint=std::numeric_limits<double>::infinity();
        for(const auto& call:calls) {
            if(call.prepare)call.prepare();
            const double proposal=call.stepSize();
            if(!std::isfinite(proposal) || proposal<=0.)throw std::runtime_error("Invalid equation interval proposal");
            dt=std::min(dt,proposal);
            if(call.endpointPeriod)
                endpoint=std::min(endpoint,Time::nextPeriodicEndpoint(state.time,*call.endpointPeriod));
        }
        state.dt=Time::stepToEvent(state.time,event,dt,alignment,endpoint);
        if(publishesOldTime)views.beginOldTime();
        for(const auto& call:calls)if(call.snapshot)call.snapshot();
        if(publishesOldTime)views.publishOldTime();
    });
    ops.bind(accept.operation,accept.provider,[calls=std::move(calls)] {
        for(const auto& call:calls)if(call.accept)call.accept();
    });
}
}
void bindSingleFluidOperations(Run::OpRegistry& operations,const System::Program& inputs,
    State::StateBundle& state,const FDM::SolverServices& services,
    System::StateRealization& realized,const Time::StepEvent& nextEvent) {
    const auto& equations=inputs.equations;
    const auto& numerics=inputs.numerics;
    const auto& plan=inputs.solve;
    const auto& requirements=inputs.runtime;
    const auto& program=plan.compiledProgram;
    const bool stages=!program.temporalParticipants.empty();
    std::map<std::string,std::vector<const System::ResidualDefinition*>> residuals;
    for(const auto& definition:program.residuals)residuals[definition.occurrence].push_back(&definition);

    EquationBindingPorts ports;
    std::set<std::string> scalarPorts;
    std::vector<BoundEquation> bindings;
    std::vector<IntervalBinding> interval;
    std::map<std::string,Time::TemporalCallbacks> participants;
    // Attach every output before any consumer resolves a reader.
    for(const auto& call:program.steps) {
        for(const auto& resource:call.physicalResources)
            if(resource.fields)
                scalarPorts.insert(resource.id);
        if(!call.bindRuntime)continue; // Shared operation owners bind their declared leaves below.
        auto bound=call.bindRuntime({call,numerics,equations.boundaryClosures,state,services,realized,requirements,ports,
            residuals[call.source.occurrence]});
        if(!bound.stage.identity.empty()) {
            auto identity=bound.stage.identity;
            if(!participants.emplace(std::move(identity),std::move(bound.stage)).second)
                throw std::runtime_error("Repeated temporal equation binding: "+call.source.occurrence);
        }
        if(bound.interval.stepSize)interval.push_back(std::move(bound.interval));
        bindings.push_back(std::move(bound));
    }
    for(const auto& item:services.scalarInstances)
        if(item.data.expired() || !scalarPorts.erase(item.occurrence))
            throw std::runtime_error("Invalid, duplicate or expired scalar instance data key: "+item.occurrence);

    for(auto& bound:bindings)if(bound.attach)bound.attach();
    if(!ports.momentumResponses.empty())
        throw std::runtime_error("Unconsumed momentum response: "+ports.momentumResponses.begin()->first);

    std::shared_ptr<FlowOperations> flow;
    if (System::requiresOperation(requirements,System::OpIds::FlowStepPrepare) || System::requiresOperation(requirements,System::OpIds::PressurePrepare)) {
        flow=std::make_shared<FlowOperations>(inputs,state,services,realized,nextEvent);
        flow->prepare(ports.faces);
        if(stages) {
            auto callbacks=flow->temporalParticipant();
            auto identity=callbacks.identity;
            if(!participants.emplace(std::move(identity),std::move(callbacks)).second)
                throw std::runtime_error("Repeated fused temporal owner binding");
        }
    }

    auto& fluxes=ports.readers;
    if(stages && flow)fluxes.mass=[flow](auto stamp){return flow->stageMassFlux(stamp);};
    if(ports.faces)fluxes.volume=[faces=ports.faces](std::string_view symbol,int axis,int lower){return faces->published(symbol,axis,lower);};
    if(stages || !bindings.empty())realized.bindDerivedViews();
    for(auto& bound:bindings)if(bound.connect)bound.connect(fluxes);
    if(flow)flow->bindFieldSources();

    for(auto& bound:bindings)if(bound.install)bound.install(operations);
    bindVariableCommits(operations,program.root,state,realized);
    if(flow)flow->bindOperations(operations);
    if(stages) {
        std::vector<Time::TemporalCallbacks> ordered;
        for(const auto& participant:program.temporalParticipants) {
            const auto found=participants.find(participant.identity);
            if(found==participants.end())throw std::runtime_error("Missing temporal numerical owner: "+participant.identity);
            ordered.push_back(std::move(found->second));participants.erase(found);
        }
        if(!participants.empty())throw std::runtime_error("Unconsumed temporal numerical owner: "+participants.begin()->first);
        Time::bindStageGroup(operations,plan,numerics,state,realized,nextEvent,std::move(ordered));
    }
    if(System::requiresOperation(requirements,System::OpIds::CellPrepare))
        bindInterval(operations,requirements,state,realized,nextEvent,numerics.dt.stepAlignment,std::move(interval));

    // Increment samplers borrow the declared output. Equation-defect/linear
    // samplers remain numerical-method responsibilities, never guessed here.
    for(const auto& residual:program.residuals)if(!stages && !operations.containsResidual(residual.id,residual.provider)
            && residual.kind==System::ResidualKind::StateChange) {
        System::StateUse use{residual.target,System::StateVersion::Current};use.kind=residual.view;
        auto read=realized.reader(use,numerics.time.recipe.stageCount());
        auto* mesh=&state.singlePatch();const int components=equations.state.at(residual.target).components;
        operations.bindResidual(residual.id,residual.provider,[read=std::move(read),mesh,components](const auto&) {
            std::vector<double> result;const int g=mesh->NG();
            for(int k=g;k<g+mesh->NZ();++k)for(int j=g;j<g+mesh->NY();++j)for(int i=g;i<g+mesh->NX();++i)
                for(int c=0;c<components;++c)result.push_back(read(mesh->getIdx(i,j,k),c));
            return result;
        });
    }
    if(!flow || stages)return;
    bindTransportOperations(operations,requirements,numerics.eddyHaloWidth,state,services);
    bindLevelSetOperations(operations,plan,state,services,realized);

}
}
