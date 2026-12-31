/// @file SF_binding.cpp
/// @brief 由 application 按已读对象的角色组织四轴和模型配置。

#include <cmath>
#include "SF_bindingParts.h"
#include "SF_model.h"
#include "compatibility/private/SF_decodeTools.h"
#include "mesh/SF_meshParameters.h"
#include "SF_meshGen.h"

#include <filesystem>

namespace SF {
namespace {

using P = Model::Parameters;

void registerModels(Binding::Factory& factories, NativeCaseSections& sections,
                    std::optional<ThermophysicalContract>& thermophysical) {
    struct Slot {
        const char* name;
        const char* alias;
        P NativeCaseSections::*parameters;
        bool NativeCaseSections::*present;
    };
    constexpr Slot slots[] = {
        {"thermophysical", "Thermophysical", &NativeCaseSections::thermoDynamics, &NativeCaseSections::hasThermoDynamics},
        {"turbulence", "Turbulence", &NativeCaseSections::turbulence, &NativeCaseSections::hasTurbulence},
        {"ILW", nullptr, &NativeCaseSections::ilw, &NativeCaseSections::hasIlw},
        {"IBM", "ImmersedBoundary", &NativeCaseSections::ibm, &NativeCaseSections::hasIbm},
        {"gravity", "Gravity", &NativeCaseSections::gravity, &NativeCaseSections::hasGravity},
        {"MRF", nullptr, &NativeCaseSections::mrf, &NativeCaseSections::hasMrf},
        {"wallHeat", "WallHeat", &NativeCaseSections::wallHeat, &NativeCaseSections::hasWallHeat},
    };
    // 每个角色直接映射到消费它的参数块，别名共享同一个槽位。
    for (const auto& slot : slots) {
        const auto load = [&, slot](const Model::ObjectDescriptor& object, Binding::Input& input) {
            if (sections.*slot.present)
                throw std::runtime_error(object.source + ": conflicting explicit model role " + slot.name);
            const auto& parameters = object.parameters;
            if (slot.parameters == &NativeCaseSections::thermoDynamics) {
                if (!parameters.value("enabled", true)) {
                    sections.*slot.present = true;
                    sections.*slot.parameters = P::object();
                    return;
                }
                if (parameters.contains("thermoDynamics") || parameters.contains("properties")) {
                    thermophysical = Binding::parseThermophysical(object);
                    // The native EOS/transport switch belongs to the typed contract.
                    // The legacy slot feeds independent temperature transport.
                    sections.*slot.present = true;
                    return;
                } else if (object.type == "thermoDynamics") {
                    throw std::runtime_error(object.source + ": thermoDynamics requires selection and properties.");
                }
            }
            if (slot.parameters == &NativeCaseSections::ibm) sections.ibmSource = object.source;
            sections.*slot.parameters = parameters;
            sections.*slot.present = true;
        };
        factories.add(slot.name, {{}, true}, load);
        if (slot.alias) factories.add(slot.alias, {{}, true}, load);
        if (slot.parameters == &NativeCaseSections::thermoDynamics)
            factories.add("thermoDynamics", {{}, true}, load);
    }

    factories.add("axialMagnetics",{{{"enabled","boolean"},{"electricFieldZ","number"},
        {"conductivity","object"},{"permeability","number"}},false},
        [&](const Model::ObjectDescriptor& object,Binding::Input&) {
            if(sections.axialMagnetics)throw std::invalid_argument(object.source+": duplicate axialMagnetics model");
            sections.axialMagnetics=object.parameters;
        });

    factories.add("electromagnetics",{{{"enabled","boolean"},{"ohmLaw","string"},
        {"conductivity","object"},{"magneticFluxDensity","array"},{"magneticZGradient","array"},{"prescribedVelocity","array"},
        {"selfField","object"},{"heatConduction","object"}},false},
        [&](const Model::ObjectDescriptor& object,Binding::Input&) {
            if(sections.electromagnetics)throw std::invalid_argument(object.source+": duplicate electromagnetic model");
            sections.electromagnetics=object.parameters;
        });

    factories.add("particles",{{{"enabled","boolean"},{"motion","string"},{"diameter","number"},
        {"density","number"},{"initial","array"},{"intervalSteps","integer"},
        {"coupling","string"},{"particlesPerMetre","number"},{"particlesPerParcel","number"},{"maximumFraction","number"},{"gasTransfer","object"},{"coalescence","object"},{"faceSamples","object"},{"fluidInertia","object"},{"material","string"}},false},
        [&](const Model::ObjectDescriptor& object,Binding::Input&) {
            if(sections.particles)throw std::invalid_argument(object.source+": duplicate particle model");
            sections.particles=object.parameters;
        });

    // 仅为已接入的相系统创建数据。未接入的活动选择明确报错。
    const auto deferred = [](const Model::ObjectDescriptor& object, Binding::Input&) {
        const auto& parameters = object.parameters;
        if (!parameters.is_object()
                || IOPrivate::modelEnabled(&parameters, {"multiPhase", "phaseChange"}))
            throw std::runtime_error(object.source + ": native " + object.type
                                     + " input is temporarily unsupported.");
    };
    const auto phase = [&, deferred](const Model::ObjectDescriptor& object, Binding::Input& input) {
        using namespace IOPrivate;
        const auto* body = &object.parameters;
        const auto* block = optionBlock(body, "multiPhase");
        if (!block) block = body;
        std::string kind = object.selection;
        readOption(block, {"phaseSystem", "type", "model"}, kind);
        if (kind=="immiscible") {
            if(!modelEnabled(body, {"multiPhase"})) return;
            if(sections.thermal || sections.immiscible)
                throw std::invalid_argument(object.source+": conflicting phase systems");
            sections.immiscible=*block;
            return;
        }
        if (!Physics::Multiphase::isThermalType(kind)) {
            deferred(object, input);
            return;
        }
        if (!modelEnabled(body, {"multiPhase"})) return;
        for (const auto* parent : {body, block}) {
            if (const auto* change = optionBlock(parent, "phaseChange"); modelEnabled(change))
                throw std::runtime_error(object.source + ": native phaseChange input is temporarily unsupported.");
        }
        if (sections.thermal)
            throw std::runtime_error(object.source + ": duplicate temperature transport model.");
        sections.thermal = *body;
    };
    for (const auto* type : {"multiPhase", "PhaseSystem"})
        factories.add(type, {{}, true}, phase);
    for (const auto* type : {"levelSet", "LevelSet", "phaseChange", "PhaseChange"})
        factories.add(type, {{}, true}, deferred);
}

} // namespace

CaseConfig CaseAdapter::build(const Model::Description& model) {
    sections_ = {};
    Binding::Input input{model};
    Binding::loadCaseSettings(sections_, model);
    if (const auto source = model.selectionOrigins.find("solver/numerics");
        source != model.selectionOrigins.end()) sections_.numericsSource = source->second;
    sections_.wallDistance=model.wallDistance;
    Binding::prepareNumerics(sections_, model.numerics);
    meshFiles_ = model.mesh.at("files").get<std::vector<std::string>>();
    if(model.mesh.contains("planarFaces")) {
        if(model.runtime.value("createMesh",false))
            throw std::invalid_argument("mesh.planarFaces describes the centres of an existing mesh and is not a mesh generator");
        sections_.planarFaces=model.mesh.at("planarFaces");
    }
    meshParameters_.reset();
    if (!model.meshGeneration.empty()) {
        // CaseIO 保留文档正文，Application 解码供网格生成器使用的参数。
        auto parameters = std::make_shared<MeshParameters>();
        MeshIO::decodeParameters(model.meshGeneration, *parameters);
        meshParameters_ = std::move(parameters);
    }
    if (model.runtime.value("createMesh", false) && !meshParameters_)
        throw std::runtime_error("createMesh requires registered mesh/generation.yaml (structuredMesh)");

    Binding::collectFieldSignatures(input);
    std::optional<ThermophysicalContract> thermophysical;
    Binding::Factory factories;
    Binding::registerState(factories);
    Binding::registerWhat(factories);
    Binding::registerHow(factories);
    Binding::registerWhich(factories);
    registerModels(factories, sections_, thermophysical);
    const auto checkGeometry = [&](const Model::ObjectDescriptor& object, Binding::Input&) {
        const auto file = object.parameters.at("file").get<std::string>();
        if (!std::filesystem::exists(std::filesystem::path(caseDir_) / file))
            throw std::runtime_error("Missing geometry: " + object.name);
    };
    for (const auto* type : {"File", "geometry"})
        factories.add(type, {{{"file", "string", true}}, false}, checkGeometry);

    for (const auto& object : model.objects)
        factories.create(object, input);
    Binding::selectHow(input, factories);
    Binding::applyWhatDefaults(input, factories);
    Binding::prepareHow(sections_, input);
    if (!model.runtime.value("createMesh", false))
        prepareFields(model.fields);
    auto result = decodeNativeCase();
    if (!result) throw std::runtime_error("Cannot bind model " + model.name);
    if(model.mesh.contains("periodic")) {
        const auto& spec=model.mesh.at("periodic");
        const auto axis=spec.at("axis").get<std::string>();
        const int d=axis=="x"?0:axis=="y"?1:axis=="z"?2:-1;
        if(d<0) throw std::invalid_argument("Expected periodic axis x, y or z");
        FDM::TranslationPair pair{spec.at("lower").get<std::string>(),spec.at("upper").get<std::string>(),
                                  d,spec.at("length").get<double>()};
        if(!(pair.length>0.) || !std::isfinite(pair.length) || pair.lower.empty() ||
           pair.upper.empty() || pair.lower==pair.upper)
            throw std::invalid_argument("Periodic translation needs distinct patches and a finite positive length");
        for(const auto& field:sections_.fields)
            for(const auto& name:{pair.lower,pair.upper})
                if(field.boundaries.contains(name))
                    throw std::invalid_argument("Periodic patch "+name+" cannot also prescribe "+field.name);
        if(result->parallel.enabled || meshFiles_.size()!=1)
            throw std::invalid_argument("Translation requires one serial structured block");
        result->solver.boundaries.periodic=pair;
    }
    result->caseName = model.name;
    result->modelDescription = std::make_shared<const Model::Description>(model);

    result->composition = input.composition;
    Binding::applyThermophysical(*result, std::move(thermophysical), model.numerics);
    // 先取活动模型的算子和符号签名，再编译用户写的公式。
    if(!result->createMesh) Binding::bindImmiscible(*result,sections_);
    Binding::collectModelSignatures(input, *result);
    Binding::parseMathematics(input);
    if (input.defaultExecution) {
        auto& program = *input.defaultExecution;
        auto& contribution = input.nativeContribution;
        contribution.execution = std::move(program.root.children);
        contribution.residuals.insert(contribution.residuals.end(),
                                      program.residuals.begin(), program.residuals.end());
        contribution.placement = std::move(program.requirements);
    }
    result->authoredExecution = std::move(input.authoredExecution);
    result->authoredNumerics = std::move(input.authoredNumerics);
    Binding::bindState(input, *result);
    auto& contribution = input.nativeContribution;
    if (!contribution.states.empty() || !contribution.registeredEquations.empty()
            || !contribution.terms.empty() || !contribution.callInputs.empty()
            || !contribution.execution.empty() || !contribution.placement.empty()
            || !contribution.residuals.empty())
        result->userContributions.push_back(std::move(contribution));
    return std::move(*result);
}

} // namespace SF
