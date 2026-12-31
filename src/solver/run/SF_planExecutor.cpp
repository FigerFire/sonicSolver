/// @file SF_planExecutor.cpp
/// @brief 解释 CompiledSolvePlan 的结构化 control flow。
///
/// Data flow:
///   CompiledSolvePlan -> Sequence / Loop / StageLoop
///       -> ExecutionContext -> OpRegistry callback
///
/// 本文件不解释 physics、time scheme 或 numerical formula。

#include "solver/run/SF_planExecutor.h"
#include "SF_residual.h"

#include <algorithm>
#include <cstdlib>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <map>

namespace SF::Run {
namespace {
using LoopFrame = std::pair<std::string,std::pair<int,int>>;

bool traceEnabled() {
    const char* value = std::getenv("SF_PLAN_TRACE");
    return value && *value && std::string(value) != "0";
}

void traceOperation(
        const System::OpId& operation,
        const PlanTraceContext* context,
        const std::vector<LoopFrame>& loops,
        const ExecutionContext& execution) {
    if (!traceEnabled()) return;
    std::cout << std::setprecision(17) << "[SF PLAN]";
    if (context) {
        std::cout << " step=" << context->step
                  << " time=" << context->time
                  << " dt=" << (context->dt ? *context->dt : 0.0);
    }
    for (const auto& loop : loops) {
        std::cout << " " << loop.first << "="
                  << loop.second.first << "/" << loop.second.second;
    }
    if (execution.stageIndex >= 0) {
        std::cout << " stage=" << execution.stageIndex + 1
                  << "/" << execution.stageCount;
    }
    std::cout << " op=" << operation << '\n';
}

void executeNode(
        const System::SolvePlanNode& node,
        const OpRegistry& operations,
        const PlanTraceContext* trace,
        std::vector<LoopFrame>& loops,
        ExecutionContext& execution,
        std::map<System::OpId,std::size_t>& revisions) {
    if (node.repetitions <= 0) throw std::runtime_error("Compiled solve-plan node '"+node.id+"' has a non-positive repetition count.");
    if (node.kind == System::PlanNodeKind::Sequence || node.kind == System::PlanNodeKind::Loop) {
        if (node.kind == System::PlanNodeKind::Loop && node.children.empty()) throw std::runtime_error("Compiled solve-plan loop '"+node.id+"' is empty.");
        if (!node.terminationSignal.empty()) {
            if (node.kind != System::PlanNodeKind::Loop
                || node.minimumIterations < 1
                || node.minimumIterations > node.repetitions)
                throw std::runtime_error("Invalid loop termination contract for '"+node.id+"'.");
            execution.signals->reset(node.terminationSignal);
        }
        ResidualEvaluation residuals(node,operations,execution);
        int completed=0;
        bool converged=node.residuals.empty() && node.terminationSignal.empty();
        const bool pending=node.residuals.empty() || residuals.enter(revisions);
        if(!pending && node.minimumIterations==0) {
            residuals.finish(0,true);
            return;
        }
        for (int repeat = 0; repeat < node.repetitions; ++repeat) {
            // 只有残差停止判据会比较本轮前后的操作代次。外层仍能观察所有叶子的发布。
            const auto before=node.residuals.empty()?ResidualEvaluation::Revisions{}:revisions;
            if(!node.terminationSignal.empty()) execution.signals->reset(node.terminationSignal);
            const auto outer=execution.continuingLoop;
            if (node.kind == System::PlanNodeKind::Loop) {
                // 不向被嵌套的循环泄露外层承诺，带停止条件的循环必须逐轮完整发布。
                execution.continuingLoop=node.terminationSignal.empty() && node.residuals.empty() &&
                    repeat+1<node.repetitions ? std::string_view(node.id) : std::string_view{};
                loops.push_back({node.id,{repeat+1,node.repetitions}});
            }
            for (const auto& child : node.children) {
                executeNode(child,operations,trace,loops,execution,revisions);
            }
            if (node.kind == System::PlanNodeKind::Loop) loops.pop_back();
            execution.continuingLoop=outer;
            completed=repeat+1;
            if(!node.residuals.empty())converged=!residuals.continueIteration(before,revisions,completed);
            if(!node.terminationSignal.empty()) {
                const bool signal=execution.signals->value(node.terminationSignal);
                converged=node.residuals.empty()?signal:converged && signal;
            }
            if(repeat+1>=node.minimumIterations && converged
                && (!node.residuals.empty() || !node.terminationSignal.empty()))break;
        }
        if(!node.residuals.empty() || !node.terminationSignal.empty())residuals.finish(completed,converged);
        return;
    }
    if (node.kind == System::PlanNodeKind::StageLoop) {
        if (node.children.empty()) {
            throw std::runtime_error(
                "Compiled solve-plan StageLoop '"+node.id+"' is empty.");
        }
        const ExecutionContext previous = execution;
        execution.stageCount = node.repetitions;
        for (int stage = 0; stage < node.repetitions; ++stage) {
            execution.stageIndex = stage;
            for (const auto& child : node.children) {
                executeNode(child,operations,trace,loops,execution,revisions);
            }
        }
        execution = previous;
        return;
    }
    if (node.kind == System::PlanNodeKind::Subcycle)
        throw std::runtime_error("PlanExecutor does not implement control node '"+std::string(System::toString(node.kind))+"'.");
    if (!node.children.empty()) throw std::runtime_error("Leaf solve-plan node '"+node.id+"' has child nodes.");
    if (node.operation.empty()) throw std::runtime_error("Executable solve-plan leaf '"+node.id+"' has no operation ID.");
    traceOperation(node.operation,trace,loops,execution);
    const auto* previousTarget=execution.target;
    execution.target=node.target ? &*node.target : nullptr;
    operations.invoke(node.operation,execution,node.provider);
    ++revisions[node.operation];
    execution.target=previousTarget;
}

void validateNode(
        const System::SolvePlanNode& node,
        const OpRegistry& operations) {
    if (node.repetitions<1 || (node.children.empty() && node.repetitions!=1))
        throw std::runtime_error("Invalid repetition count for compiled operation or scope '"+node.id+"'.");
    if(!node.residuals.empty()) {
        if(node.kind!=System::PlanNodeKind::Loop || !node.terminationSignal.empty()
            || node.minimumIterations<(node.checkAtEntry?0:1) || node.minimumIterations>node.repetitions)
            throw std::runtime_error("Typed residual control requires one ordinary Loop without a second termination signal: "+node.id);
        for(const auto& residual:node.residuals)
            if(!operations.containsResidual(residual.id,residual.provider))
                throw std::runtime_error("Residual '"+residual.id+"' has no sampler from its frozen numerical provider.");
    }
    if (node.children.empty()) {
        if (node.operation.empty()) {
            throw std::runtime_error(
                "CompiledSolvePlan leaf '"+node.id
                +"' has no runtime operation ID.");
        }
        if (!operations.contains(node.operation)) {
            throw std::runtime_error(
                "CompiledSolvePlan requires runtime operation '"
                +node.operation+"', but no numerical provider is bound.");
        }
        if (!operations.contains(node.operation,node.provider))
            throw std::runtime_error("CompiledSolvePlan operation '"+node.operation
                +"' requires frozen provider '"+node.provider+"', but its runtime owner differs.");
        return;
    }
    for (const auto& child : node.children) {
        validateNode(child,operations);
    }
}

}
void LoopSignalState::reset(const System::LoopSignalId& id) {
    if (id.empty()) throw std::runtime_error("Loop signal ID is empty.");
    values_.erase(id);
}
void LoopSignalState::publish(const System::LoopSignalId& id, bool value) {
    if (id.empty()) throw std::runtime_error("Loop signal ID is empty.");
    values_[id]=value;
}
bool LoopSignalState::value(const System::LoopSignalId& id) const {
    const auto found=values_.find(id);
    if (found==values_.end())
        throw std::runtime_error("Loop termination signal '"+id
            +"' was not published by its operation.");
    return found->second;
}
void OpRegistry::requireMutable() const {
    if(sealedPlan_)throw std::runtime_error("Cannot modify sealed plan operation bindings.");
}
void OpRegistry::bind(System::OpId id, Operation operation) {
    bind(std::move(id),{},std::move(operation));
}
void OpRegistry::bind(System::OpId id, ContextOperation operation) {
    bind(std::move(id),{},std::move(operation));
}
void OpRegistry::bind(System::OpId id,std::string provider,Operation operation) {
    if (id.empty() || !operation) throw std::runtime_error("Cannot bind an empty plan operation.");
    bind(std::move(id),std::move(provider),
         [operation=std::move(operation)](const ExecutionContext&) {
             operation();
         });
}
void OpRegistry::bind(System::OpId id,std::string provider,ContextOperation operation) {
    requireMutable();
    if (id.empty() || !operation) throw std::runtime_error("Cannot bind an empty plan operation.");
    if (contains(id)) throw std::runtime_error("Duplicate plan operation binding '"+id+"'.");
    entries_.push_back({std::move(id),std::move(provider),std::move(operation)});
}
bool OpRegistry::contains(const System::OpId& id) const { return std::any_of(entries_.begin(),entries_.end(),[&](const Entry& entry) { return entry.id == id; }); }
bool OpRegistry::contains(const System::OpId& id,std::string_view provider) const {
    return std::any_of(entries_.begin(),entries_.end(),[&](const Entry& entry) {
        return entry.id==id && (provider.empty() || entry.provider==provider);
    });
}
void OpRegistry::bindResidual(std::string id,std::string provider,ResidualOperation operation,ResidualAvailability available) {
    requireMutable();
    if(id.empty() || !operation || std::any_of(residuals_.begin(),residuals_.end(),[&](const auto& r){return r.id==id;}))
        throw std::runtime_error("Empty or duplicate residual sampler: "+id);
    residuals_.push_back({std::move(id),std::move(provider),std::move(operation),std::move(available)});
}
bool OpRegistry::residualAvailable(std::string_view id,std::string_view provider,const ExecutionContext& context) const {
    const auto at=std::find_if(residuals_.begin(),residuals_.end(),[&](const auto& r){return r.id==id && r.provider==provider;});
    if(at==residuals_.end())throw std::runtime_error("Missing frozen residual sampler: "+std::string(id));
    return !at->available || at->available(context);
}
bool OpRegistry::containsResidual(std::string_view id,std::string_view provider) const {
    return std::any_of(residuals_.begin(),residuals_.end(),[&](const auto& r){return r.id==id && r.provider==provider;});
}
std::vector<double> OpRegistry::sampleResidual(std::string_view id,std::string_view provider,const ExecutionContext& context) const {
    const auto at=std::find_if(residuals_.begin(),residuals_.end(),[&](const auto& r){return r.id==id && r.provider==provider;});
    if(at==residuals_.end())throw std::runtime_error("Missing frozen residual sampler: "+std::string(id));
    return at->operation(context);
}
void OpRegistry::retain(const std::vector<System::OpId>& assigned) {
    requireMutable();
    entries_.erase(std::remove_if(entries_.begin(),entries_.end(),
        [&](const Entry& entry) {
            return std::find(assigned.begin(),assigned.end(),entry.id)
                == assigned.end();
        }),entries_.end());
}
void OpRegistry::invoke(
        const System::OpId& id,
        const ExecutionContext& context,std::string_view provider) const {
    if (id.empty()) throw std::runtime_error("Executable solve-plan leaf has no operation binding.");
    const auto found = std::find_if(entries_.begin(),entries_.end(),[&](const Entry& entry) { return entry.id == id; });
    if (found == entries_.end()) throw std::runtime_error("No runtime implementation is bound for plan operation '"+id+"'.");
    if (!provider.empty() && found->provider!=provider)
        throw std::runtime_error("Runtime provider differs from frozen operation owner: "+id);
    found->operation(context);
}
void PlanExecutor::execute(
        const System::CompiledSolvePlan& plan,
        const OpRegistry& operations,
        const PlanTraceContext* trace) {
    if(!operations.sealedPlan_)validateBindings(plan,operations);
    else if(operations.sealedPlan_!=&plan)
        throw std::runtime_error("Sealed operation table belongs to a different solve plan.");
    std::vector<LoopFrame> loops;
    ExecutionContext execution;
    LoopSignalState signals;
    execution.signals=&signals;
    std::map<System::OpId,std::size_t> revisions;
    executeNode(plan.root,operations,trace,loops,execution,revisions);
}

void PlanExecutor::sealBindings(const System::CompiledSolvePlan& plan,OpRegistry& operations) {
    operations.requireMutable();
    validateBindings(plan,operations);
    operations.sealedPlan_=&plan;
}
void PlanExecutor::validateBindings(
        const System::CompiledSolvePlan& plan,
        const OpRegistry& operations) {
    validateNode(plan.root,operations);
}

} // namespace SF::Run
