/// @file
/// @brief 编译多相平衡方程的数值实现与绑定条件。

#include "SF_multiphaseMethods.h"
#include "core/system/SF_operationIds.h"
#include <stdexcept>
namespace SF::System {
namespace {
class MultiphaseBalance final {
    std::string id_,provider_;
public:
    MultiphaseBalance(const char* id,const char* provider):id_(id),provider_(provider) {}
    std::string_view id() const {return id_;}
    std::string_view runtimeProvider() const {return provider_;}
    CompiledEquationCall compile(const ExecutableEquationSystem& system,const EquationCall& call,
            const NumericalBinding&) const {
        const auto& formula=system.registry.at(call.equation);
        const auto& target=system.state.at(call.target.symbol);
        if (call.target.kind!=TargetKind::Physical || !dependsOn(formula.lhs,call.target.symbol)
            || (target.storageBinding!=StorageBinding::PackedDistributed && target.storageBinding!=StorageBinding::NamedDistributed))
            throw std::runtime_error("Invalid native multiphase balance/state contract.");
        CompiledEquationCall result;
        result.backendProvider=runtimeProvider();
        result.modelPublishesFields=true;
        result.temporalCapabilities={FDM::TimeRecipeId::ForwardEuler,FDM::TimeRecipeId::SSPRK3,FDM::TimeRecipeId::ClassicalRK4};
        result.source=call;result.equationMethod=id_;
        result.temporalPreparation={OpIds::FlowStepPrepare};
        result.temporalStepSize=OpIds::FlowDtCompute;
        result.temporalSnapshot=OpIds::FlowStepBegin;
        result.target.symbol=call.target.symbol;result.target.kind=call.target.kind;
        result.calls={{call.equation,call.target.symbol}};result.writes={call.target.symbol};
        if (id_=="HomogeneousBalance") {
            result.physicalPublication={OpIds::FlowStepCommit,provider_};
            result.temporalResidual=true;result.publishesStageToPhysicalTarget=true;
            result.oldTimeWorkspace="explicit.homogeneous.q0";
            result.backendOperation=OpIds::ExplicitStageExecute;
            result.operatorBindings={"generic component flux implementation pending"};
            for (const auto* op:{OpIds::FlowStepPrepare,OpIds::FlowDtCompute,OpIds::FlowStepBegin,
                                OpIds::ExplicitStageExecute,OpIds::FlowStepCommit})
                result.operations.push_back({op,"homogeneous component execution",OperationStage::Prepare,
                    {OperationCapability::ConservativeExplicit},{OriginKind::Generated,id_}});
        } else {
            result.temporalResidual=true;result.publishesStageToPhysicalTarget=true;
            result.oldTimeWorkspace="explicit.scalar."+call.target.symbol+".q0";
            result.backendOperation=OpIds::ExplicitStageExecute;
            result.operatorBindings={"scalar transport kernel; native thermodynamic/closure binding pending"};
        }
        return result;
    }
};
}
std::optional<CompiledEquationCall> compileMultiphaseMethod(const ExecutableEquationSystem& system,
        const EquationCall& call,const NumericalBinding& binding) {
    static const MultiphaseBalance homogeneous("HomogeneousBalance","flow.homogeneous");
    static const MultiphaseBalance mixture("MixtureBalance","flow.conservative");
    for(const auto* method:{&homogeneous,&mixture})
        if(binding.method==method->id())return method->compile(system,call,binding);
    return std::nullopt;
}
}
