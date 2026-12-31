/// @file SF_declarations.cpp
/// @brief 把原生方程表达式、执行树、残差和离散选择解码为编译声明。

#include "SF_declarations.h"
#include "core/system/SF_how.h"
#include "core/config/types/SF_timeRecipe.h"
#include <cmath>
#include <sstream>
namespace SF::System::Declarations {
using P=Model::Parameters;
FormulaExpr formula(const P& node,const std::string& source,const FormulaSymbols& symbols,int depth) {
    using E=FormulaExpr;
    if(depth>64)throw std::runtime_error(source+": formula nesting exceeds 64.");
    if(!node.is_object())throw std::runtime_error(source+": typed formula node must be a mapping.");
    if(node.contains("symbol")) {
        Model::Schema{{{"symbol","string",true}},false}.validate(node,source);
        const auto name=node.at("symbol").get<std::string>();
        if(name.empty())throw std::runtime_error(source+": empty formula symbol.");
        return symbols.at(name).atOccurrence(source);
    }
    if(node.contains("constant")) {
        Model::Schema{{{"constant","number",true},{"dimensions","array"}},false}.validate(node,source);
        const auto value=node.at("constant").get<double>();
        if(!std::isfinite(value))throw std::runtime_error(source+": formula constant must be finite.");
        if(node.contains("dimensions")) {
            if(node.at("dimensions").size()!=7)throw std::runtime_error(source+": constant requires 7 dimension exponents");
            return E::constantValue(value,Math::signature(0,node.at("dimensions").get<std::array<double,7>>())).atOccurrence(source);
        }
        return E::constantValue(value).atOccurrence(source);
    }
    Model::Schema{{{"op","string",true},{"args","array",true},{"occurrence","string"}},false}.validate(node,source);
    const auto name=node.at("op").get<std::string>();
    std::vector<E> args;for(std::size_t i=0;i<node.at("args").size();++i)args.push_back(formula(node.at("args")[i],source+"/args/"+std::to_string(i),symbols,depth+1));
    return symbols.operation(name,std::move(args)).atOccurrence(node.value("occurrence",source));
}

int iterationCount(const P& controls,const char* key,int minimum,int maximum) {
    const auto it=controls.find(key);
    if(it==controls.end())return minimum;
    // JSON 也能保存无符号大整数。先按原类型排除过大值，再做有符号转换。
    if(it->is_number_integer() && (!it->is_number_unsigned()
            || it->get<P::number_unsigned_t>()<=static_cast<unsigned>(maximum))) {
        const auto count=it->get<P::number_integer_t>();
        if(count>=minimum && count<=maximum)return static_cast<int>(count);
    }
    throw std::invalid_argument("HOW "+std::string(key)+" must be an integer in ["
        +std::to_string(minimum)+", "+std::to_string(maximum)+"], got "+it->dump());
}

ExecutionProgram execution(const P& parameters,int formatVersion,Provenance origin) {
    if(parameters.contains("residuals"))throw std::runtime_error("HOW residual definitions moved to registered residualDefinitions; use While condition: res(id)");
    Model::Schema{{{"root","any",true},{"placement","array"}},false}.validate(parameters,origin.source);
    const auto parse=[&](const auto& self,const P& value)->ExecutionScope {
        if(value.is_array()) {
            std::vector<ExecutionScope> children;
            for(const auto& child:value)children.push_back(self(self,child));
            return How::scope(ExecutionKind::Sequence,"",std::move(children));
        }
        if(value.is_string()) {
            const auto text=value.get<std::string>();
            const auto trim=[](const std::string& token) {
                const auto first=token.find_first_not_of(" \t\r\n");
                if(first==std::string::npos)return std::string{};
                return token.substr(first,token.find_last_not_of(" \t\r\n")-first+1);
            };
            const bool block=text.find("=>")!=std::string::npos;
            const std::string arrow=block?"=>":"->";
            const auto pos=text.find(arrow);
            if(pos==std::string::npos || text.find(arrow,pos+2)!=std::string::npos)
                throw std::runtime_error("HOW binding requires one equation -> target or [equations] => [unknowns]");
            const auto left=trim(text.substr(0,pos)),right=trim(text.substr(pos+2));
            if(!block)return How::call({left,targetFromSyntax(right)},0,origin);
            const auto list=[&](const std::string& part) {
                if(part.size()<2 || part.front()!='[' || part.back()!=']')
                    throw std::runtime_error("Implicit block binding requires two explicit lists");
                const auto body=trim(part.substr(1,part.size()-2));
                if(body.empty() || body.front()==',' || body.back()==',')
                    throw std::runtime_error("Empty implicit block member");
                std::vector<std::string> result;
                std::istringstream input(body);
                for(std::string token;std::getline(input,token,',');) {
                    auto id=trim(token);
                    if(id.empty())throw std::runtime_error("Empty implicit block member");
                    result.push_back(std::move(id));
                }
                return result;
            };
            auto node=How::scope(ExecutionKind::BlockSolve,"",{},0,origin);
            node.equations=list(left);
            node.unknowns=list(right);
            return node;
        }
        Model::Schema{{{"kind","string"},{"id","string"},{"order","integer"},
            {"equation","string"},{"target","string"},{"targetKind","string"},{"occurrence","string"},
            {"children","array"},{"repetitions","integer"},{"minimumIterations","integer"},
            {"terminationSignal","string"},{"equations","array"},{"unknowns","array"},
            {"residuals","array"},{"residualAll","boolean"},{"failOnMaximum","boolean"},
            {"sources","array"},{"targets","array"},{"frequency","string"},{"condition","string"}},false}.validate(value,"HOW node");
        ExecutionKind kind;
        const auto name=value.value("kind",std::string(value.contains("equations")?"BlockSolve":value.contains("equation")?"EquationCall":"Sequence"));
        if (name=="Push") kind=ExecutionKind::Push;
        else if (name=="While") kind=ExecutionKind::While;
        else if (name=="Sequence") kind=ExecutionKind::Sequence;
        else if (name=="Loop") kind=ExecutionKind::Loop;
        else if (name=="StageLoop") {
            if(formatVersion>=2)throw std::runtime_error("Public HOW StageLoop is retired in formatVersion: 2; use an ordered body and select the time recipe in WHICH/numerics.");
            kind=ExecutionKind::StageLoop;
        }
        else if (name=="Commit") kind=ExecutionKind::Commit;
        else if (name=="EquationCall") kind=ExecutionKind::EquationCall;
        else if (name=="BlockSolve") kind=ExecutionKind::BlockSolve;
        else throw std::runtime_error("Unknown HOW node kind: "+name);
        auto node=How::scope(kind,value.value("id",std::string()),{},value.value("order",0),origin);
        if(value.contains("frequency")) {
            if(formatVersion<2)throw std::runtime_error("HOW frequency requires formatVersion: 2; historical version 1 declares StageLoop explicitly");
            const auto frequency=value.at("frequency").get<std::string>();
            if(node.kind!=ExecutionKind::Sequence && node.kind!=ExecutionKind::Loop && node.kind!=ExecutionKind::While && node.kind!=ExecutionKind::EquationCall && node.kind!=ExecutionKind::BlockSolve)
                throw std::runtime_error("HOW frequency applies to a mathematical call/group, not a technical/Commit node");
            if(frequency=="Step")node.frequency=ExecutionFrequency::Step;
            else if(frequency=="Stage")node.frequency=ExecutionFrequency::Stage;
            else throw std::runtime_error("Unknown HOW frequency: "+frequency+"; select Step or Stage");
        }
        node.repetitions=iterationCount(value,"repetitions",1);
        node.minimumIterations=iterationCount(value,"minimumIterations",
            node.kind==ExecutionKind::While?0:1,node.repetitions);
        if(value.contains("terminationSignal"))throw std::runtime_error("Native HOW terminationSignal is an internal provider contract; use typed residuals for convergence.");
        if(value.contains("residuals") || value.contains("residualAll"))
            throw std::runtime_error("HOW selects While condition: res(id); residual definitions/thresholds belong to residualDefinitions");
        if(node.kind==ExecutionKind::While) {
            if(!value.contains("condition") || !value.contains("repetitions"))
                throw std::runtime_error("While requires condition: res(id) and an explicit maximum repetitions");
            node.condition=value.at("condition").get<std::string>();node.checkAtEntry=true;
            node.failOnMaximum=value.value("failOnMaximum",true);
        } else if(value.contains("condition") || value.contains("failOnMaximum"))
            throw std::runtime_error("Residual condition/failure policy require While");
        if(value.contains("sources") || value.contains("targets")) {
            if(node.kind!=ExecutionKind::Commit || !value.contains("sources") || !value.contains("targets")
                || value.contains("children"))throw std::runtime_error("HOW variable Commit requires explicit sources/targets and no child scope.");
            for(const auto& source:value.at("sources"))node.commitSources.push_back(targetFromSyntax(source.get<std::string>()));
            for(const auto& target:value.at("targets"))node.commitTargets.push_back(targetFromSyntax(target.get<std::string>()));
            if(node.commitSources.empty() || node.commitSources.size()!=node.commitTargets.size())
                throw std::runtime_error("HOW variable Commit requires equally sized nonempty source/target lists.");
        }
        if (node.kind==ExecutionKind::BlockSolve) {
            if(!value.contains("equations") || !value.contains("unknowns") || value.contains("equation") || value.contains("target") || value.contains("children"))throw std::runtime_error("HOW BlockSolve requires equation/unknown sets, not sequential children");
            node.equations=value.at("equations").get<std::vector<std::string>>();node.unknowns=value.at("unknowns").get<std::vector<std::string>>();
        } else if(value.contains("equations") || value.contains("unknowns"))throw std::runtime_error("Block sets require a BlockSolve scope");
        if (node.kind==ExecutionKind::EquationCall) {
            if (!value.contains("equation") || !value.contains("target") || value.contains("children"))
                throw std::runtime_error("HOW EquationCall requires equation/target and no child scope.");
            node.step={value.at("equation").get<std::string>(),
                targetFromSyntax(value.at("target").get<std::string>()),value.value("occurrence",std::string())};
            if(!node.id.empty() && !node.step.occurrence.empty() && node.id!=node.step.occurrence)
                throw std::runtime_error("HOW has two different Step IDs: id and occurrence.");
            if(node.step.occurrence.empty())node.step.occurrence=node.id;
            if (value.contains("targetKind")) {
                if (node.step.target.kind!=TargetKind::Physical)
                    throw std::runtime_error("HOW targetKind cannot override a qualified target.");
                const auto targetKind=value.at("targetKind").get<std::string>();
                if (targetKind=="Physical") node.step.target.kind=TargetKind::Physical;
                else if (targetKind=="Working") node.step.target.kind=TargetKind::Working;
                else if (targetKind=="Correction") node.step.target.kind=TargetKind::Correction;
                else if (targetKind=="Workspace") node.step.target.kind=TargetKind::Workspace;
                else throw std::runtime_error("Unknown HOW target kind: "+targetKind);
            }
        } else {
            if (value.contains("equation") || value.contains("target") || value.contains("targetKind") || value.contains("occurrence"))
                throw std::runtime_error("HOW control scope cannot carry an equation target.");
            if (value.contains("children")) for (const auto& child:value.at("children")) {
                node.children.push_back(self(self,child));
            }
        }
        if(formatVersion>=2 && node.kind==ExecutionKind::Commit && node.commitSources.empty())
            throw std::runtime_error("Public physical Commit is retired; use one Push body (state sources/targets acceptance is unchanged)");
        // 贡献中的叶子可能被融合进预测器，之后不再以原调用进入编译。
        How::requireRepetitions(node);
        return node;
    };
    ExecutionProgram program;program.root=parse(parse,parameters.at("root"));
    program.recipeScopes=formatVersion>=2;
    if(parameters.contains("placement"))for(const auto& value:parameters.at("placement")) {
        Model::Schema{{{"scope","string"},{"occurrence","string",true},{"after","array"},{"before","array"},{"priority","any"}},false}.validate(value,origin.source+"/placement");
        PlacementRequirement requirement;requirement.scope=value.value("scope",std::string());
        requirement.occurrence=value.at("occurrence").get<std::string>();
        if(value.contains("priority")) {
            const auto& p=value.at("priority");
            if(!p.is_number_integer() || p.get<double>() < -32768 || p.get<double>() > 32767)
                throw std::runtime_error(origin.source+": placement priority must be a signed 16-bit integer: "+requirement.occurrence);
            requirement.priority=p.get<std::int16_t>();
        }
        requirement.after=value.value("after",std::vector<std::string>{});requirement.before=value.value("before",std::vector<std::string>{});
        if(requirement.occurrence.empty() || (requirement.after.empty() && requirement.before.empty()))
            throw std::runtime_error(origin.source+": default placement must name its occurrence and explicit relative position");
        program.requirements.push_back(std::move(requirement));
    }
    if ((program.root.kind!=ExecutionKind::Sequence && program.root.kind!=ExecutionKind::Push) || program.root.children.empty())
        throw std::runtime_error("Authored HOW root requires a nonempty Push or static Sequence.");
    return program;
}

std::vector<ResidualDefinition> residuals(const P& parameters,const std::string& source) {
    Model::Schema{{{"definitions","array",true}},false}.validate(parameters,source);
    std::vector<ResidualDefinition> result;
    for(const auto& entry:parameters.at("definitions")) {
        if(entry.contains("members")) {
            Model::Schema{{{"id","string",true},{"members","array",true},{"all","boolean"}},false}.validate(entry,source);
            ResidualDefinition group;group.id=entry.at("id").get<std::string>();
            group.members=entry.at("members").get<std::vector<std::string>>();group.all=entry.value("all",true);
            if(group.members.empty())throw std::runtime_error("Empty residual group: "+group.id);
            group.origin={OriginKind::User,source+"/"+group.id};result.push_back(std::move(group));continue;
        }
        Model::Schema{{{"id","string",true},{"occurrence","string",true},{"kind","string"},{"norm","string"},
            {"normalization","string"},{"absoluteTolerance","number"},{"relativeTolerance","number"},{"scale","number"},{"target","string",true},{"view","string"},{"component","integer"}},false}.validate(entry,"Residual definition");
        ResidualDefinition residual;residual.id=entry.at("id").get<std::string>();
        residual.origin={OriginKind::User,source+"/"+residual.id};
        residual.occurrence=entry.at("occurrence").get<std::string>();
        residual.target=entry.at("target").get<std::string>();
        residual.component=entry.value("component",-1);
        const auto view=entry.value("view",std::string("Physical"));
        if(view=="Working")residual.view=TargetKind::Working;
        else if(view=="Correction")residual.view=TargetKind::Correction;
        else if(view!="Physical")throw std::runtime_error("Unsupported residual view: "+view);
        const auto kind=entry.value("kind",std::string("StateChange"));
        if(kind=="StateChange")residual.kind=ResidualKind::StateChange;
        else if(kind=="DiscreteEquation")residual.kind=ResidualKind::DiscreteEquation;
        else if(kind=="LinearSolver")residual.kind=ResidualKind::LinearSolver;
        else throw std::runtime_error("Unknown residual metric kind: "+kind);
        const auto norm=entry.value("norm",std::string("Maximum"));
        if(norm=="Maximum")residual.norm=ResidualNorm::Maximum;
        else if(norm=="L2")residual.norm=ResidualNorm::L2;
        else throw std::runtime_error("Unknown residual norm: "+norm);
        const auto normalization=entry.value("normalization",std::string("Initial"));
        if(normalization=="Initial")residual.normalization=ResidualNormalization::Initial;
        else if(normalization=="Scale")residual.normalization=ResidualNormalization::Scale;
        else if(normalization=="None")residual.normalization=ResidualNormalization::None;
        else throw std::runtime_error("Unknown residual normalization: "+normalization);
        residual.absoluteTolerance=entry.value("absoluteTolerance",1e-10);residual.relativeTolerance=entry.value("relativeTolerance",1e-8);
        residual.scale=entry.value("scale",1.0);result.push_back(std::move(residual));
    }
    return result;
}

std::vector<NumericalBinding> numerics(const P& parameters,Provenance origin) {
    Model::Schema{{{"bindings","array",true}},false}.validate(parameters,origin.source);
    std::vector<NumericalBinding> result;
    for (const auto& value:parameters.at("bindings")) {
        if(value.contains("reads"))throw std::runtime_error("WHICH input versions were retired; declare STATE calls/reads for the execution occurrence.");
        Model::Schema{{{"equation","string"},{"step","string"},{"method","string"},{"inputs","array"},
            {"occurrence","string"},{"parameters","object"},{"operators","array"},{"time","string"},{"response","string"}},false}.validate(value,"WHICH binding");
        if(!value.contains("equation") && !value.contains("step"))throw std::runtime_error("WHICH requires an explicit Equation or Step reference.");
        if(value.contains("step") && value.contains("occurrence"))throw std::runtime_error("WHICH duplicate Step reference: step and occurrence.");
        NumericalBinding binding;
        binding.origin=origin;
        binding.equation=value.value("equation",std::string("*"));binding.method=value.value("method",std::string());
        binding.occurrence=value.value(value.contains("step")?"step":"occurrence",std::string());
        binding.inputsDeclared=value.contains("inputs");
        binding.response=value.value("response",std::string());binding.responseDeclared=value.contains("response");
        if(value.contains("operators"))for(const auto& op:value.at("operators")) {
            Model::Schema{{{"occurrence","string",true},{"provider","string",true},{"equation","string"}},false}.validate(op,"WHICH operator binding");
            binding.operators.emplace_back(op.value("equation",binding.equation),op.at("occurrence").get<std::string>(),op.at("provider").get<std::string>());
        }
        if(value.contains("time")) {
            bool known=false;
            for(auto id:{FDM::TimeRecipeId::ForwardEuler,FDM::TimeRecipeId::SSPRK3,FDM::TimeRecipeId::ClassicalRK4,FDM::TimeRecipeId::PartitionedFixedEuler})
                if(value.at("time").get<std::string>()==FDM::toString(id)){binding.time=id;known=true;break;}
            if(!known)throw std::runtime_error("Unknown WHICH time recipe: "+value.at("time").get<std::string>());
        }
        if (value.contains("inputs")) binding.inputs=value.at("inputs").get<std::vector<std::string>>();
        if (value.contains("parameters")) for (const auto& entry:value.at("parameters").items()) {
            if (!entry.value().is_number()) throw std::runtime_error("WHICH parameters must be numeric: "+entry.key());
            binding.parameters.emplace(entry.key(),entry.value().get<double>());
        }
        result.push_back(std::move(binding));
    }
    return result;
}

}
