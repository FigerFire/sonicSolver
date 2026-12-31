/// @file SF_stateConfig.cpp
/// @brief 解读 STATE 选择、视图和字段存储要求。

#include "app/application/model/SF_bindingParts.h"
#include "models/turbulence/SF_transportMathematics.h"
#include "app/application/model/SF_model.h"
#include <algorithm>
#include "solver/system/SF_builtinState.h"

namespace SF::Binding {
using P = Model::Parameters;

namespace {
std::pair<System::Target,bool> stateInputTarget(std::string symbol) {
    const bool oldTime=!symbol.empty() && symbol.back()=='\'';
    if(oldTime)symbol.pop_back();
    return {System::targetFromSyntax(std::move(symbol)),oldTime};
}
using FieldIndex = std::map<std::string, const Model::FieldDescriptor*>;

FieldIndex fieldsBySymbol(const Model::Description& model) {
    FieldIndex index;
    for (const auto& field : model.fields) index.emplace(field.symbol, &field);
    return index;
}

template<class Add>
void fieldReferences(const System::FormulaExpr& expression, const FieldIndex& index, const Add& add) {
    if (expression.kind() == System::FormulaExpr::Kind::Symbol && index.count(expression.name()))
        add(expression.name());
    for (const auto& child : expression.arguments()) fieldReferences(child, index, add);
}

void declareBuiltinSymbol(Input& input, std::string id) {
    const System::BuiltinStateCatalog builtin;
    id = stateInputTarget(std::move(id)).first.symbol;
    if (builtin.contains(id) && input.mathematicalSymbols.insert(id).second)
        input.symbols.add(id, builtin.at(id).signature);
}
} // namespace

void registerState(Factory& factories) {
    factories.add("stateRegistry",{{{"use","array",true},{"calls","array"}},false},
        [](const Model::ObjectDescriptor& object, Input& input) {
    auto& composition = input.composition;
    auto& nativeContribution = input.nativeContribution;

            if (composition.stateDeclared) throw std::runtime_error("Multiple solution STATE selections.");
            composition.stateDeclared=true;
            composition.solutionVariables=object.parameters.at("use").get<std::vector<std::string>>();
            std::set<std::string> selected;
            for (const auto& id:composition.solutionVariables) {
                if (id.empty()) throw std::runtime_error("Empty solution STATE symbol.");
                if (!selected.insert(id).second) throw std::runtime_error("Duplicate solution STATE: "+id);
            }
            composition.stateSelectionOrigin="native stateRegistry";
            if(object.parameters.contains("calls"))for(const auto& entry:object.parameters.at("calls")) {
                Model::Schema{{{"call","string"},{"equation","string"},{"reads","array",true}},false}.validate(entry,"STATE call inputs");
                if(entry.contains("call")==entry.contains("equation"))throw std::runtime_error("STATE input reference requires exactly one call (Step) or equation (unique Equation).");
                System::CallInputs inputs;inputs.reference=entry.contains("call")?System::ReferenceKind::Step:System::ReferenceKind::Equation;
                inputs.call=entry.at(entry.contains("call")?"call":"equation").get<std::string>();
                inputs.origin={System::OriginKind::User,object.source+"/calls/"+inputs.call};
                for(const auto& read:entry.at("reads")) {
                    Model::Schema{{{"symbol","string",true},{"version","string",true},
                        {"halo","boolean"},{"snapshot","string"},{"perIteration","boolean"}},false}.validate(read,"STATE input read");
                    const auto [target,oldTime]=stateInputTarget(read.at("symbol").get<std::string>());
                    if(oldTime && input.model.formatVersion<2)throw std::runtime_error("Legacy prime-as-Correction input is retired; migrate to a delta symbol or explicitly select formatVersion: 2 for OldTime reads.");
                    System::StateUse use;use.symbol=target.symbol;use.kind=target.kind;
                    const auto version=read.at("version").get<std::string>();
                    if(version=="Current")use.version=System::StateVersion::Current;
                    else if(version=="Stage")use.version=System::StateVersion::Stage;
                    else if(version=="OldTime")use.version=System::StateVersion::OldTime;
                    else if(version=="Frozen")use.version=System::StateVersion::Frozen;
                    else if(version=="Lagged")use.version=System::StateVersion::Lagged;
                    else throw std::runtime_error("Unknown STATE input version: "+version);
                    if(oldTime && (use.kind!=System::TargetKind::Physical || use.version!=System::StateVersion::OldTime))
                        throw std::runtime_error("STATE prime requires the explicit OldTime version; correction uses its own registered symbol.");
                    use.halo=read.value("halo",false);use.snapshot=read.value("snapshot",std::string());
                    use.perIteration=read.value("perIteration",false);inputs.reads.push_back(std::move(use));
                }
                nativeContribution.bindInputs(std::move(inputs));
            }
        });
}

void collectFieldSignatures(Input& input) {
    const auto& m = input.model;
    auto& symbols = input.symbols;
    auto& mathematicalSymbols = input.mathematicalSymbols;
    Turbulence::declareClosureOperators(symbols);
    for(const auto& field:m.fields) {
        if(!field.dimensions.is_array() || field.dimensions.size()!=7)continue;
        const int rank=field.type==Model::ValueType::Scalar?0:field.type==Model::ValueType::Vector?1:2;
        auto signature=Math::signature(rank,field.dimensions.get<std::array<double,7>>());
        if(field.type==Model::ValueType::SymmetricTensor)signature.structure=Math::TensorStructure::Symmetric;
        symbols.add(field.symbol,signature);mathematicalSymbols.insert(field.symbol);
    }
    // 守恒通量是散度的数学操作数。只引入目录中的形状与单位，不生成 STATE、读版本或可写格场。
    for(const auto* flux:{"massFlux","momentumFlux","energyFlux"})declareBuiltinSymbol(input,flux);
    // Explicit STATE references may name packed unknowns without a redundant
    // fields file. This supplies signatures only, never storage or execution.
    for(const auto& object:m.objects)if(object.type=="stateRegistry") {
        for(const auto& id:object.parameters.at("use"))declareBuiltinSymbol(input, id.get<std::string>());
        if(object.parameters.contains("calls"))for(const auto& call:object.parameters.at("calls"))
            for(const auto& read:call.at("reads"))declareBuiltinSymbol(input, read.at("symbol").get<std::string>());
    }
}

void collectModelSignatures(Input& input, const CaseConfig& config) {
    auto& symbols = input.symbols;
    auto& mathematicalSymbols = input.mathematicalSymbols;
    auto& modelSymbols = input.modelSymbols;
    auto& modelFields = input.modelFields;
    const auto fieldIndex = fieldsBySymbol(input.model);
    if(config.solver.thermophysical && config.solver.thermophysical->selection.equationOfState=="rhoConst")
        declareBuiltinSymbol(input, "rho");

    const auto declarations=Application::ModelLoader::modelDeclarations(config);
    if(config.electric && config.electric->conductor) {
        // 给定导体没有流体调用，但可以显式选择本次启用的电荷、安培、导热及成员式。
        // 和公式解析共用这一份模型声明，停用的方程不能靠写入 use 重新生效。
        for(const auto& id:config.composition.equations) {
            const auto declares=[&](const auto& model) {
                return std::any_of(model.registeredEquations.begin(),model.registeredEquations.end(),
                                   [&](const auto& eq){return eq.id==id;});
            };
            if(std::none_of(declarations.begin(),declarations.end(),declares))
                throw std::invalid_argument("Prescribed 3-D current has no registered steady equation for WHAT "+id+
                                            ". Only enabled conductor constraints and their member equations can be selected");
        }
    }
    for(const auto& contribution:declarations) {
        for(const auto& equation:contribution.registeredEquations) {
            symbols.declareOperators(equation.lhs);
            symbols.declareOperators(equation.rhs);
            fieldReferences(equation.lhs, fieldIndex, [&](const auto& name) { modelFields.insert(name); });
            fieldReferences(equation.rhs, fieldIndex, [&](const auto& name) { modelFields.insert(name); });
        }
        for(const auto& state:contribution.states) {
            const auto signature=state.expression().signature();
            if(mathematicalSymbols.insert(state.id).second)symbols.add(state.id,signature);
            else Math::requireCompatible(symbols.at(state.id).signature(),signature,
                "native/model signature conflict for "+state.id);
            modelSymbols.insert(state.id);
        }
    }
}

void bindState(Input& input, const CaseConfig& config) {
    auto& symbols = input.symbols;
    auto& nativeContribution = input.nativeContribution;
    auto& modelSymbols = input.modelSymbols;
    auto& modelFields = input.modelFields;
    auto& defaultExecution = input.defaultExecution;
    const auto& m = input.model;
    const auto fieldIndex = fieldsBySymbol(m);
    const bool builtinWhat = input.what && input.what->parameters.contains("preset");
    const bool fluidOwnsBuiltins=builtinWhat || std::any_of(config.composition.equations.begin(),config.composition.equations.end(),[](const auto& id){
        return id=="Momentum" || id=="Continuity" || id=="Energy" || id=="PressureConstraint";
    });
    // 全手写的守恒式可由 WHICH 直接选择已有五分量残差核，复用其存储契约。
    // 仅作用于已选的守恒量，不从方程名、物性或压力耦合猜测用户意图。
    const bool nativePacked=!fluidOwnsBuiltins &&
        std::any_of(config.authoredNumerics.begin(),config.authoredNumerics.end(),[](const auto& binding) {
            return binding.method=="ConservativeResidual" || binding.method=="ConservativePressureMomentum";
        });
    if(!nativeContribution.registeredEquations.empty() || !modelFields.empty() || (!fluidOwnsBuiltins && !m.fields.empty())) {
        if(!config.authoredExecution && !defaultExecution) {
            const auto& turbulence=config.solver.turbulence;
            for(const auto& equation:nativeContribution.registeredEquations) {
                const bool presetCall=equation.id==config.composition.predictorEquation
                    || (turbulence.enabled && equation.id==turbulence.viscosityEquation);
                if(!presetCall)
                    throw std::runtime_error("Native equation="+equation.id+
                        " requires authored HOW, an explicit placement, or a declared preset call reference.");
            }
        }
        const bool stationaryConductor=config.electric && config.electric->conductor && nativeContribution.registeredEquations.empty();
        if(!stationaryConductor && !config.solver.numerics.timeRecipeDeclared)throw std::runtime_error("Native equations require an explicit time recipe in registered numerics.");
        const System::BuiltinStateCatalog builtinStates;
        auto physicalInputs=config.composition.solutionVariables;
        for(const auto& id:modelFields)if(!modelSymbols.count(id) && std::find(physicalInputs.begin(),physicalInputs.end(),id)==physicalInputs.end())physicalInputs.push_back(id);
        for(const auto& binding:nativeContribution.callInputs)for(const auto& read:binding.reads)
            if(std::find(physicalInputs.begin(),physicalInputs.end(),read.symbol)==physicalInputs.end())physicalInputs.push_back(read.symbol);
        const auto addInput = [&](const auto& name) {
            if (std::find(physicalInputs.begin(), physicalInputs.end(), name) == physicalInputs.end())
                physicalInputs.push_back(name);
        };
        for (const auto& equation : nativeContribution.registeredEquations) {
            fieldReferences(equation.lhs, fieldIndex, addInput);
            fieldReferences(equation.rhs, fieldIndex, addInput);
        }
        for (const auto& extension : nativeContribution.terms)
            fieldReferences(extension.expression, fieldIndex, addInput);
        for(const auto& id:physicalInputs) {
            // 已由相方程注册物理场，字段文件只提供初值和物理面。
            if((config.immiscible || stationaryConductor) && modelSymbols.count(id))continue;
            // A selected fluid bundle owns its packed aliases. Without that
            // bundle an explicitly registered field owns its ordinary storage;
            // recognizing its mathematical symbol does not imply a flow layout.
            if(nativePacked && (id=="rho" || id=="rhoU" || id=="rhoE") &&
               std::find(config.composition.solutionVariables.begin(),config.composition.solutionVariables.end(),id)
                  !=config.composition.solutionVariables.end()) {
                nativeContribution.addState(builtinStates.solution(id));
                continue;
            }
            if((fluidOwnsBuiltins || nativePacked) && (id=="massFlux" || id=="momentumFlux" || id=="energyFlux"))
                throw std::invalid_argument(id+": a packed flux is an operand of div, not a stored field or a STATE.calls read");
            if (fluidOwnsBuiltins && builtinStates.contains(id)) {
                if(builtinWhat && std::find(config.composition.solutionVariables.begin(),config.composition.solutionVariables.end(),id)!=config.composition.solutionVariables.end())
                    nativeContribution.addState(builtinStates.solution(id));
                continue;
            }
            const auto found = fieldIndex.find(id);
            if (found == fieldIndex.end()) {
                if(modelSymbols.count(id))continue; // Storage remains owned by the model's actual STATE declaration.
                if(nativeContribution.registeredEquations.empty())continue; // The builder validates unresolved STATE selections.
                throw std::runtime_error("Native solution STATE lacks registered field metadata: "+id);
            }
            const auto* field = found->second;
            if(field->storage=="derived" && field->location=="face") {
                if(field->type!=Model::ValueType::Scalar || !field->initial.is_null() || !field->boundaries.empty()
                    || field->output || field->restart || std::find(config.composition.solutionVariables.begin(),config.composition.solutionVariables.end(),id)!=config.composition.solutionVariables.end())
                    throw std::runtime_error("Numerical face output requires scalar derived metadata, no initial/boundary/output/restart or integrated STATE: "+id);
                System::StateSymbol value;value.id=value.name=id;value.signature=symbols.at(id).signature();
                value.location=System::VariableLocation::EulerianFace;value.ownership=System::OwnershipKind::CanonicalFace;
                value.storageBinding=System::StorageBinding::SpecializedExecutor;value.storageKey="face."+id;
                value.role=System::StateRole::Algebraic;value.evaluation=System::StateEvaluation::Materialized;
                value.initializationRequired=value.boundaryRequired=value.outputEligible=value.restartEligible=value.runtimeStorageRequired=false;
                value.origin={System::OriginKind::User,"fields registry/"+field->name};
                nativeContribution.addState(std::move(value));continue;
            }
            if(field->storage=="derived") {
                if(field->type!=Model::ValueType::Scalar || field->location!="point" || !field->initial.is_null()
                    || !field->boundaries.empty() || field->output || field->restart
                    || std::find(config.composition.solutionVariables.begin(),config.composition.solutionVariables.end(),id)!=config.composition.solutionVariables.end())
                    throw std::runtime_error("Materialized workspace requires scalar point metadata, no initial/boundary/output/restart or integrated STATE: "+id);
                System::StateSymbol value;value.id=value.name=id;value.signature=symbols.at(id).signature();
                value.storageBinding=System::StorageBinding::TransientWorkspace;value.storageKey="relation."+id;
                value.role=System::StateRole::Algebraic;value.evaluation=System::StateEvaluation::Materialized;
                value.initializationRequired=value.boundaryRequired=value.outputEligible=value.restartEligible=value.runtimeStorageRequired=false;
                nativeContribution.addState(std::move(value));continue;
            }
            if(field->initial.is_null())throw std::runtime_error("Native STATE missing initialization backing in registered internalField: "+id);
            if((field->type!=Model::ValueType::Scalar && field->type!=Model::ValueType::Vector) || field->location!="point" || field->storage!="primary")
                throw std::runtime_error("Unsupported native STATE layout for '"+id+"': scalar/vector primary point storage required.");
            if(field->restart)throw std::runtime_error("Native scalar restart persistence is Unsupported: "+id);
            System::StateSymbol symbol;symbol.id=symbol.name=id;symbol.storageKey=id;
            symbol.storageBinding=System::StorageBinding::NamedDistributed;symbol.restartEligible=false;symbol.outputEligible=field->output;
            if(std::find(config.composition.solutionVariables.begin(),config.composition.solutionVariables.end(),id)==config.composition.solutionVariables.end())symbol.role=System::StateRole::Algebraic;
            symbol.signature=symbols.at(id).signature();
            symbol.shape=field->type==Model::ValueType::Vector?System::ValueShape::Vector:System::ValueShape::Scalar;symbol.components=field->type==Model::ValueType::Vector?3:1;
            symbol.origin={System::OriginKind::User,"fields registry/"+field->name};
            nativeContribution.addState(std::move(symbol));
        }
        const auto references=[&](const auto& self,const System::FormulaExpr& expression)->void {
            if(expression.kind()==System::FormulaExpr::Kind::Symbol && !builtinStates.contains(expression.name()) && !modelSymbols.count(expression.name()) && std::none_of(nativeContribution.states.begin(),nativeContribution.states.end(),[&](const auto& s){return s.id==expression.name();}))
                throw std::runtime_error(expression.occurrence()+": unknown declared STATE symbol '"+expression.name()+"'.");
            for(const auto& child:expression.arguments())self(self,child);
        };
        for(const auto& equation:nativeContribution.registeredEquations){references(references,equation.lhs);references(references,equation.rhs);}
    }
}

} // namespace SF::Binding
