/// @file SF_ruler.cpp
/// @brief 登记 native case 各类文档的 IO 角色和读取规则。

#include "SF_caseDetail.h"
#include "SF_boundaryInput.h"

#include <algorithm>

namespace SF::CaseIO::Detail {
namespace {

using P = Model::Parameters;
using Sonic = Serialization::SonicDocument;

void readRegistry(IO::LoadContext& context, const Sonic& document) {
    if (!document.body.is_object())
        throw std::runtime_error(document.source + ": registry body must be a mapping");
    for (auto entry = document.body.begin(); entry != document.body.end(); ++entry)
        loadRegisteredEntry(context, document, entry.key());
}

void readModule(IO::LoadContext& context, const Sonic& document) {
    if (context.entryName.empty())
        throw std::runtime_error(document.source + ": a " + document.object
                                 + " module requires a registry name");
    auto parameters = document.body;
    const auto expression = parameters.value("expression", std::string());
    if (!expression.empty()) {
        if (parameters.contains("parameters")) parameters = document.body.at("parameters");
        else parameters.erase("expression");
    }
    Model::ObjectDescriptor module{context.entryName, document.object, context.entryType,
                                   expression, std::move(parameters), context.selection,
                                   document.source};
    const bool singleton = std::any_of(std::begin(solverRegistryRoles), std::end(solverRegistryRoles),
        [&](const auto& role) { return module.type == role.type; });
    for (const auto& current : context.model.objects) {
        if ((current.name == module.name && current.category == module.category)
                || (singleton && current.type == module.type))
            throw std::runtime_error(document.source + ": duplicate " + module.category
                                     + " object " + module.name);
    }
    context.model.objects.push_back(std::move(module));
}

void readMesh(IO::LoadContext& context, const Sonic& document) {
    if (!context.model.mesh.empty())
        throw std::runtime_error(document.source + ": mesh is already loaded");
    Model::validateMeshRegistry(document.body,document.source);
    context.model.mesh = document.body;
    if (document.body.contains("generation")) loadRegisteredEntry(context, document, "generation");
}

void readMeshGeneration(IO::LoadContext& context, const Sonic& document) {
    if (!context.model.meshGeneration.empty())
        throw std::runtime_error("Duplicate mesh generation authority");
    // 编辑与写回使用正文。生成参数由 application 在消费时解码。
    if (!document.body.is_object() || document.body.empty())
        throw std::runtime_error(document.source + ": mesh generation body must be a nonempty mapping");
    context.model.meshGeneration = document.body;
}

} // namespace

void loadRegisteredEntry(IO::LoadContext& context, const Sonic& document, const std::string& name) {
    const auto entry = context.registry.parseEntry(document.object, name, document.body.at(name),
                                                   document.source);
    if (document.object == "solver" && (name == "ILW" || entry.type == "ILW"))
        BoundaryInput::rejectOldExterior(document.source + "/" + name);
    const auto file = context.registry.resolveFile(document.object, entry, document.source);
    context.loadFile(file, entry.name, document.object, entry.type, entry.selection);
}

IO::IORegistry nativeRegistry() {
    IO::IORegistry registry;
    registerFieldReaders(registry);

    for (const auto& role : solverRegistryRoles)
        registry.reserveEntry("solver", role.name, role.type, true);
    registry.reserveEntry("solver", "equations", "equationSystem");
    for (const auto& setting : solverSettings) {
        registry.reserveEntry("solver", setting.name, setting.name, true);
        registry.add("solver", setting.name, [setting](IO::LoadContext& context, const Sonic& document) {
            auto& data = context.model.*setting.member;
            if (!data.empty()) throw std::runtime_error(document.source + ": "
                                                      + setting.name + " is already loaded");
            if(setting.member==&Model::Description::wallDistance && document.body.empty())
                throw std::runtime_error(document.source+": wallDistance requires method and sources");
            data = document.body;
            if (setting.member == &Model::Description::numerics)
                context.model.selectionOrigins["solver/numerics"] = document.source;
        });
    }
    for (const auto* object : {"solver", "models"}) {
        registry.add(object, "registry", readRegistry);
        registry.add(object, "*", readModule);
    }

    registry.reserveEntry("mesh", "generation", "structuredMesh", true);
    registry.add("mesh", "registry", readMesh);
    registry.add("mesh", "structuredMesh", readMeshGeneration);

    // 默认位置只用于已注册的条目。读取器不扫描目录启用模块。
    registry.addDefaultFile("models", "multiPhase", "models/multiPhase.yaml");
    registry.addDefaultFile("models", "turbulence", "models/turbulence.yaml");
    registry.addDefaultFile("models", "thermoDynamics", "models/thermoDynamics.yaml");
    return registry;
}

} // namespace SF::CaseIO::Detail
