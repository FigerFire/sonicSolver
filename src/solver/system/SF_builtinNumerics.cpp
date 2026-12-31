/// @file
/// @brief 按方程调用和实际算子位置合并 WHICH 选择、默认参数及所需输入。

#include "SF_numericalSelection.h"
#include "SF_cell.h"
#include "SF_runtimeRequirements.h"
#include "core/system/SF_operationIds.h"
#include <array>
#include <cmath>
#include <algorithm>
#include <set>
#include "SF_formulaCompiler.h"
namespace SF::System {
namespace {

using OperatorSite = std::pair<std::string,std::string>;

OperatorSite operatorSite(const FormulaOperatorBinding& binding) {
    return {binding.formula,binding.occurrence};
}

void overlay(NumericalBinding& destination,const NumericalBinding& source) {
    if(!source.method.empty())destination.method=source.method;
    if(source.inputsDeclared || !source.inputs.empty()){destination.inputs=source.inputs;destination.inputsDeclared=true;}
    for(const auto& parameter:source.parameters)destination.parameters[parameter.first]=parameter.second;
    if(source.time)destination.time=source.time;
    if(source.responseDeclared || !source.response.empty()){destination.response=source.response;destination.responseDeclared=true;}
    for(const auto& op:source.operators) {
        const auto previous=std::find_if(destination.operators.begin(),destination.operators.end(),
            [&](const auto& item){return operatorSite(item)==operatorSite(op);});
        if(previous==destination.operators.end())destination.operators.push_back(op);
        else *previous=op;
    }
    destination.origin=source.origin;
}

class OperatorReferences {
public:
    explicit OperatorReferences(const Equation& equation) {
        const auto visit=[&](const auto& self,const FormulaExpr& expression)->void {
            if(expression.kind()==FormulaExpr::Kind::Operator) {
                exact_[expression.occurrence()].push_back(&expression);
                named_[Math::name(expression.operation())].push_back(&expression);
            }
            for(const auto& child:expression.arguments())self(self,child);
        };
        visit(visit,equation.lhs);visit(visit,equation.rhs);
    }

    const FormulaExpr& resolve(const std::string& reference,const std::string& context) const {
        const auto exact=exact_.find(reference);
        const auto named=named_.find(reference);
        const auto* matches=exact!=exact_.end()?&exact->second:named!=named_.end()?&named->second:nullptr;
        if(!matches || matches->size()!=1)
            throw std::runtime_error("Missing/ambiguous operator occurrence: "+context+" / "+reference+"; select a unique AST occurrence.");
        const auto& expression=*matches->front();
        const auto site=exact_.find(expression.occurrence());
        if(expression.occurrence().empty() || site->second.size()!=1)
            throw std::runtime_error("Unnamed/duplicate AST operator occurrence: "+context+" / "+reference);
        return expression;
    }

private:
    std::map<std::string,std::vector<const FormulaExpr*>> exact_,named_;
};

void resolveOperatorReferences(const EquationCall& call,NumericalBinding& binding,
        const OperatorReferences* references) {
    std::set<OperatorSite> used;
    for(auto& op:binding.operators) {
        if(op.formula.empty() || op.formula=="*")op.formula=call.equation;
        const auto context=call.occurrence+" / "+op.formula;
        if(op.formula!=call.equation)throw std::runtime_error("WHICH operator belongs to another equation at Step "+context);
        if(op.provider.empty() || op.occurrence.empty())throw std::runtime_error("WHICH operator needs an occurrence and implementation: "+context);
        if(references) {
            const auto& expression=references->resolve(op.occurrence,context);
            if(op.operation && *op.operation!=expression.operation())
                throw std::runtime_error("WHICH operator kind disagrees with AST occurrence: "+context+" / "+op.occurrence);
            op.occurrence=expression.occurrence();
            op.operation=expression.operation();
        }
        if(!used.emplace(operatorSite(op)).second)
            throw std::runtime_error("Duplicate numerical operator selection in one WHICH declaration: "+context+" / "+op.occurrence);
    }
}

bool conflictingDefaults(const NumericalBinding& a,const NumericalBinding& b,const NumericalBinding& covering) {
    if(!a.method.empty() && !b.method.empty() && covering.method.empty())return true;
    if((a.inputsDeclared || !a.inputs.empty()) && (b.inputsDeclared || !b.inputs.empty())
        && a.inputs!=b.inputs && !covering.inputsDeclared)return true;
    if(a.time && b.time && a.time!=b.time && !covering.time)return true;
    if((a.responseDeclared || !a.response.empty()) && (b.responseDeclared || !b.response.empty())
        && a.response!=b.response && !covering.responseDeclared)return true;
    for(const auto& [name,value]:a.parameters) {
        const auto other=b.parameters.find(name);
        if(other!=b.parameters.end() && value!=other->second && !covering.parameters.count(name))return true;
    }
    for(const auto& op:a.operators) {
        const auto sameSite=[&](const auto& item){return operatorSite(item)==operatorSite(op);};
        const auto other=std::find_if(b.operators.begin(),b.operators.end(),sameSite);
        if(other!=b.operators.end() && op.provider!=other->provider
            && std::none_of(covering.operators.begin(),covering.operators.end(),sameSite))return true;
    }
    return false;
}

int specificity(const NumericalBinding& binding) {
    return !binding.occurrence.empty()?2:binding.equation!="*"?1:0;
}

}

bool appliesToCall(const NumericalBinding& binding,const EquationCall& call,bool block) {
    return (binding.equation=="*" || binding.equation==call.equation)
        && (binding.occurrence.empty() ? !block : binding.occurrence==call.occurrence);
}

ResolvedBinding resolveNumerics(const EquationCall& call,const std::vector<NumericalBinding>& bindings,bool block,const ExecutableEquationSystem* system) {
    struct Layer {
        std::vector<NumericalBinding> defaults;
        std::optional<NumericalBinding> authored;
    };
    std::array<Layer,3> layers;
    std::optional<OperatorReferences> references;
    for(const auto& binding:bindings) {
        if(!appliesToCall(binding,call,block))continue;
        auto normalized=binding;
        if(!binding.operators.empty() && system && !references)
            references.emplace(system->registry.at(call.equation));
        resolveOperatorReferences(call,normalized,references?&*references:nullptr);
        auto& layer=layers[specificity(binding)];
        if(!binding.explicitChoice)layer.defaults.push_back(std::move(normalized));
        else {
            if(layer.authored)throw std::runtime_error("Conflicting highest-priority numerical bindings for occurrence: "+call.occurrence);
            layer.authored=std::move(normalized);
        }
    }

    // Higher layers can resolve conflicts at an exact site without dropping
    // default selections for other sites or parameters of this call.
    NumericalBinding covering;
    for(auto layer=layers.rbegin();layer!=layers.rend();++layer) {
        if(layer->authored)overlay(covering,*layer->authored);
        for(std::size_t i=0;i<layer->defaults.size();++i)
            for(std::size_t j=0;j<i;++j)
                if(conflictingDefaults(layer->defaults[j],layer->defaults[i],covering))
                    throw std::runtime_error("Ambiguous default WHICH for occurrence: "+call.occurrence+" from "
                        +layer->defaults[j].origin.source+" and "+layer->defaults[i].origin.source);
        for(const auto& binding:layer->defaults)overlay(covering,binding);
    }

    ResolvedBinding result;
    for(const auto& layer:layers) {
        for(const auto& binding:layer.defaults) {
            overlay(result.value,binding);result.origins.push_back(binding.origin);
        }
        if(layer.authored) {
            overlay(result.value,*layer.authored);result.origins.push_back(layer.authored->origin);
        }
    }
    if(result.value.method.empty())throw std::runtime_error("Implementation capability missing: no provider for equation occurrence "+call.equation+" / "+call.occurrence+(block?"; whole block requires an explicit Step binding":""));
    if((result.value.responseDeclared || !result.value.response.empty()) && result.value.method!="RhieChow")throw std::runtime_error("Selected method has no response-reference input: "+result.value.method+" / "+call.occurrence);
    result.value.equation=call.equation;result.value.occurrence=call.occurrence;
    return result;
}

const PressureNumericalConfig* requiredPressureInputs(const Program& program) {
    if(!std::any_of(program.solve.compiledProgram.steps.begin(),program.solve.compiledProgram.steps.end(),
        [](const auto& call){return call.equationMethod=="PressureCorrection";}))return nullptr;
    if(!program.numerics.facePrediction || program.numerics.facePrediction->response.empty())
        throw std::runtime_error("Pressure correction needs an explicit predictor response occurrence");
    const auto& response=program.numerics.facePrediction->response;
    const auto predictor=std::find_if(program.solve.compiledProgram.steps.begin(),program.solve.compiledProgram.steps.end(),
        [&](const auto& call){return call.source.occurrence==response;});
    if(predictor==program.solve.compiledProgram.steps.end() || !cellEquation(*predictor))
        throw std::runtime_error("Unbound pressure response occurrence: "+response);
    const auto& cell=*cellEquation(*predictor);
    const auto context="Pressure resources step="+response+" equation="+predictor->source.equation+": ";
    if(!program.numerics.pressureOperator)throw std::runtime_error(context+"missing pressure numerical inputs");
    if(cell.potential!="p" || cell.capacity!="rho")
        throw std::runtime_error(context+"correction needs an explicit grad(p)/rho response");
    for(const char* symbol:{"U","p","rho","phi"})if(!program.state.contains(symbol))
        throw std::runtime_error(context+"missing required STATE: "+symbol);
    const auto& velocity=program.state.at("U");const auto& pressure=program.state.at("p");
    const auto& density=program.state.at("rho");const auto& flux=program.state.at("phi");
    if(predictor->target.symbol!=velocity.id || velocity.storageBinding!=StorageBinding::PackedDistributed
        || velocity.storageKey!="velocity" || velocity.components!=3 || velocity.componentOffset!=0 || velocity.readOnly()
        || pressure.storageBinding!=StorageBinding::NamedDistributed || pressure.storageKey!="pressure"
        || pressure.components!=1 || pressure.componentOffset!=0 || pressure.readOnly()
        || density.storageKey!="rhoConst" || !density.constantValue
        || !std::isfinite(*density.constantValue) || *density.constantValue<=0.0)
        throw std::runtime_error(context+"requires writable U[3]/velocity and p[1]/pressure, and positive declared rhoConst; conservative Q and phase layouts are distinct.");
    if(flux.location!=VariableLocation::EulerianFace || flux.ownership!=OwnershipKind::CanonicalFace
        || flux.storageKey!="pressureFaceFlux")
        throw std::runtime_error(context+"requires canonical pressureFaceFlux supplied by the bound face numerical resource.");
    const auto hasView=[&](std::string_view symbol,StateViewKind kind) {
        return std::any_of(program.solve.compiledProgram.stateViews.begin(),program.solve.compiledProgram.stateViews.end(),
            [&](const auto& view){return view.symbol==symbol && view.kind==kind && view.owner==StateViewOwner::NumericalProvider;});
    };
    if(!hasView("deltaP",StateViewKind::Correction) || !hasView(flux.id,StateViewKind::Physical) || !hasView(flux.id,StateViewKind::Working))
        throw std::runtime_error(context+"requires numerical-owner deltaP Correction, predicted Working and persistent physical face-flux views.");
    for(const char* id:{OpIds::PressurePrepare,OpIds::CellPrepare,OpIds::CellAccept,OpIds::FaceFluxPredict,
            OpIds::PressureBoundaryPrepare,OpIds::PressureAssemble,OpIds::PressureSolve,OpIds::PressureUpdatePrepare,
            OpIds::VelocityCorrect,OpIds::FluxCorrect,OpIds::PressureCorrectionCommit,OpIds::PressureStepCommit,OpIds::TimeCommit}) {
        const auto binding=std::find_if(program.runtime.operationBindings.begin(),program.runtime.operationBindings.end(),
            [&](const auto& item){return item.operation==id;});
        if(!requiresOperation(program.runtime,id) || binding==program.runtime.operationBindings.end())
            throw std::runtime_error(context+"missing pressure operation requirement/binding: "+id);
        // Labels verify the frozen implementation, never select an application family.
        const auto expected=(std::string_view(id)==OpIds::FluxCorrect || std::string_view(id)==OpIds::FaceFluxPredict)?"flow.rhie-chow"
            :(std::string_view(id)==OpIds::CellPrepare || std::string_view(id)==OpIds::CellAccept)?"equation.cell-explicit":"flow.pressure-operators";
        if(binding->status==BindingStatus::Resolved && binding->provider!=expected && !(std::string_view(id)==OpIds::TimeCommit && binding->provider==TemporalOps::Provider))
            throw std::runtime_error(context+"conflicting operation/face-flux owner: "+id);
    }
    return &*program.numerics.pressureOperator;
}

NumericalSelection selectNumerics(const FDM::SolverConfig& config,
        std::vector<NumericalBinding> bindings,std::vector<SourceTermProviderDescriptor> termProviders) {
    NumericalSelection selection;
    selection.bindings=std::move(bindings);
    selection.timeRecipe=config.numerics.timeRecipe;
    selection.recipes=config.numerics.recipes;
    if (!selection.recipes.diffusion && !config.numerics.termRecipesDeclared)
        selection.defaultDiffusion=FDM::builtInDiffusionRecipe(config.numerics.viscous);
    selection.dt.cfl=config.numerics.cfl;
    selection.dt.maxDeltaT=config.numerics.maxDeltaT;
    selection.dt.stepAlignment=config.numerics.stepAlignment;
    selection.phaseTransport.convection=config.pressure.phaseTransport.convection;
    selection.phaseTransport.sourceCfl=config.pressure.phaseTransport.sourceCfl;
    selection.termProviders=std::move(termProviders);
    if (std::any_of(selection.bindings.begin(),selection.bindings.end(),[](const auto& binding) {
            return binding.method=="PressureCorrection";
        })) {

        selection.pressureOperator=PressureNumericalConfig::from(config.pressure);
    }
    if(std::any_of(selection.bindings.begin(),selection.bindings.end(),[](const auto& binding) {
        return binding.method=="EulerianPhaseContinuity";
    })) {
        selection.phaseOperator=PhaseNumericalConfig{config.pressure.coupling.momentumRelaxation,
            config.pressure.coupling.pressureRelaxation,config.pressure.reference,config.pressure.linear,
            config.boundaries.pressure};
    }
    return selection;
}
} // namespace SF::System
