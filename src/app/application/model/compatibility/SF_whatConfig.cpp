/// @file SF_whatConfig.cpp
/// @brief 选择并解析 WHAT 的方程与附加数学项。

#include "app/application/model/SF_bindingParts.h"
#include "solver/system/SF_singleFluidPreset.h"
#include <algorithm>

namespace SF::Binding {
using P = Model::Parameters;

namespace {

void beginSelection(const Model::ObjectDescriptor& object, Input& input) {
    if (input.what) throw std::runtime_error("Multiple WHAT equation selections.");
    input.what = &object;
}

void selectEquation(const std::string& id, Input& input) {
    auto& equations = input.composition.equations;
    if (id.empty() || std::find(equations.begin(), equations.end(), id) != equations.end())
        throw std::runtime_error(input.what->source + ": duplicate/empty WHAT equation: " + id);
    equations.push_back(id);
}

void readEquationDict(const Model::ObjectDescriptor& object, Input& input) {
    beginSelection(object, input);
    for (const auto& [id, value] : object.parameters.items()) {
        if (value != "default" && !value.is_object())
            throw std::runtime_error(object.source + ": expected default or a typed equation for " + id);
        selectEquation(id, input);
    }
}

void addEquation(const std::string& id, const P& definition, const std::string& source,
                 Input& input) {
    if (id == "Momentum" || id == "Continuity" || id == "Energy" || id == "PressureConstraint")
        throw std::runtime_error(source + ": add cannot redefine a built-in equation; replace remains Unsupported.");
    Model::Schema{{{"lhs", "object", true}, {"rhs", "object", true}, {"sourceBalance","string"}}, false}
        .validate(definition, source);
    using Balance=System::SourceBalance;
    auto balance=Balance::None;
    if(definition.contains("sourceBalance")) {
        const auto choice=definition.at("sourceBalance").get<std::string>();
        for(const auto candidate:{Balance::Velocity,Balance::Momentum,Balance::TotalEnergy})
            if(choice==System::toString(candidate))balance=candidate;
        if(balance==Balance::None)
            throw std::runtime_error(source+": sourceBalance requires velocity, momentum or totalEnergy");
    }
    input.nativeContribution.addEquation({
        id,
        System::Declarations::formula(definition.at("lhs"), source + "/lhs", input.symbols),
        System::Declarations::formula(definition.at("rhs"), source + "/rhs", input.symbols),
        {System::OriginKind::User, source},balance
    });
}

} // namespace

void registerWhat(Factory& factories) {
    factories.add("equationRegistry", {{{"use","array",true},{"add","object"},
        {"preset","string"},{"parameters","object"},{"extend","object"},{"replace","object"},
        {"disable","array"}},false}, [](const Model::ObjectDescriptor& object, Input& input) {
            beginSelection(object, input);
            for (const auto& id : object.parameters.at("use"))
                selectEquation(id.get<std::string>(), input);
        });

    const auto readSystem = [](const Model::ObjectDescriptor& object, Input& input) {
        if (!object.expression.empty())
            throw std::runtime_error(object.source + ": declare a custom expression in typed WHAT.");
        if (!input.equationSource.empty())
            throw std::runtime_error(object.source + ": conflicting equation package with "+input.equationSource);
        const auto preset=object.parameters.at("preset").get<std::string>();
        if (preset!="conservativeExplicit")
            throw std::runtime_error(object.source+": unknown equation package "+preset+
                "; use an explicit WHAT selection or the conservativeExplicit preset.");
        input.equationSource=object.source.empty()?object.name:object.source;
    };
    factories.add("equationSystem", {{}, true}, [readSystem](const Model::ObjectDescriptor& object, Input& input) {
        if (!object.parameters.contains("preset")) {
            readEquationDict(object, input);
            return;
        }
        Model::Schema{{{"preset", "string", true}}, false}
            .validate(object.parameters, object.source);
        readSystem(object, input);
    });
}

void applyWhatDefaults(Input& input, const Factory& factories) {
    auto& composition = input.composition;
    if (input.equationSource.empty()) return;
    const auto defaults = System::Preset::singleFluidDefaults();
    if (!composition.stateDeclared) {
        composition.stateDeclared = true;
        composition.solutionVariables = defaults.solutionVariables;
        composition.stateSelectionOrigin = "builtin conservativeExplicit/defaults/state";
    }
    if (!input.what) composition.equations = defaults.equations;
    if (composition.algorithm.empty() && !input.authoredExecution) {
        Model::ObjectDescriptor choice;
        choice.type = "algorithmRegistry";
        choice.parameters = {{defaults.algorithm, P::object()}};
        choice.source = "builtin conservativeExplicit/defaults/execution";
        factories.create(choice, input);
    }
    if (input.what && input.what->parameters.contains("preset"))
        throw std::runtime_error("Built-in package WHAT and equationRegistry preset are two sources.");
}

void parseMathematics(Input& input) {
    if (!input.what) return;
    const auto& object = *input.what;
    // Inline equations keep their original document identity and are parsed after model signatures.
    if (object.type == "equationSystem") {
        for (const auto& [id, definition] : object.parameters.items())
            if (definition.is_object())
                addEquation(id, definition, object.source + "/" + id, input);
        return;
    }
    auto& composition = input.composition;
    auto& symbols = input.symbols;
    auto& nativeContribution = input.nativeContribution;
    if(object.parameters.contains("preset")) {
        if(object.parameters.at("preset")!="conservativeNS")
            throw std::runtime_error(object.source+": unknown built-in equation selection; implemented: conservativeNS.");
        if(object.parameters.contains("add") || object.parameters.contains("extend")
            || object.parameters.contains("replace") || object.parameters.contains("disable"))
            throw std::runtime_error(object.source+": built-in selection and inline modifications require a single explicit declaration.");
        const auto parameters=object.parameters.value("parameters",P::object());
        Model::Schema{{{"diffusion","boolean",true}},false}.validate(parameters,object.source+"/parameters");
        auto contribution=System::Preset::singleFluidEquations(parameters.at("diffusion").get<bool>());
        if(composition.equations.empty())throw std::runtime_error(object.source+": select built-in equations explicitly in use.");
        std::set<std::string> selected;
        for(const auto& id:composition.equations) {
            if(!selected.insert(id).second || std::none_of(contribution.registeredEquations.begin(),contribution.registeredEquations.end(),
                [&](const auto& equation){return equation.id==id;}))
                throw std::runtime_error(object.source+": duplicate or unknown built-in equation identity "+id);
        }
        for(auto& entry:contribution.registeredEquations)if(selected.count(entry.id)) {
            entry.origin={System::OriginKind::User,object.source+" [builtin conservativeNS]/"+entry.id};
            nativeContribution.addEquation(std::move(entry));
        }
        for(auto& entry:contribution.requiredStates)nativeContribution.requireState(std::move(entry));
        for(auto& entry:contribution.records)nativeContribution.records.push_back(std::move(entry));
        return;
    }
    if(object.parameters.contains("parameters"))throw std::runtime_error(object.source+": equation parameters require an explicit built-in preset.");
    if (object.parameters.contains("replace") || object.parameters.contains("disable")) {
        throw std::runtime_error(
            "Equation modifications are declared by the input contract, "
            "but lowering custom modifications is not implemented.");
    }
    if(object.parameters.contains("extend"))for(const auto& item:object.parameters.at("extend").items()) {
        const auto source=object.source+"/extend/"+item.key();
        Model::Schema{{{"rhs","object",true}},false}.validate(item.value(),source);
        nativeContribution.appendTerm(item.key(),System::Declarations::formula(item.value().at("rhs"),source+"/rhs",symbols));
    }
    if (object.parameters.contains("add"))
        for (const auto& [id, definition] : object.parameters.at("add").items()) {
            const auto source = object.source + "/add/" + id;
            if (std::find(composition.equations.begin(), composition.equations.end(), id)
                    == composition.equations.end())
                throw std::runtime_error(source + ": add equation must be explicitly selected in use.");
            addEquation(id, definition, source, input);
        }
}

} // namespace SF::Binding
