/// @file SF_write.cpp
/// @brief 规划 native case 的配置文件集合并写出。

#include "SF_case.h"
#include "SF_caseDetail.h"
#include "SF_boundaryInput.h"
#include "infrastructure/io/field/SF_field.h"

#include <algorithm>
#include <cctype>
#include <filesystem>

namespace SF::CaseIO {
namespace {

using P = Model::Parameters;
namespace fs = std::filesystem;

std::string safeFileName(std::string value) {
    for (char& c : value)
        if (!std::isalnum(static_cast<unsigned char>(c)) && c != '-' && c != '_') c = '_';
    return value.empty() ? "module" : value;
}

P fileEntry(const std::string& type, const std::string& relative) {
    return {{"type", type}, {"file", relative}};
}

} // namespace

void write(const Model::Description& model, const std::string& directory) {
    const fs::path dir(directory);
    std::vector<Serialization::SonicDocument> pending;
    std::map<std::string, std::string> destinations;

    // 先确认文件集合和目标路径，再打开任何输出文件。
    auto queueFile = [&](const std::string& relative, const std::string& object,
                         const std::string& type, P body, const std::string& origin = {},
                         const std::string& source = {}) {
        const auto destination = (dir / relative).lexically_normal();
        auto identity = fs::weakly_canonical(destination).string();
        std::transform(identity.begin(), identity.end(), identity.begin(), [](unsigned char c) {
            return static_cast<char>(std::tolower(c));
        });
        const auto owner = object + "/" + type + " (" + relative + ")"
            + (origin.empty() ? "" : " " + origin);
        const auto [previous, inserted] = destinations.emplace(identity, owner);
        if (!inserted)
            throw std::runtime_error("Output path collision: " + owner + " conflicts with " + previous->second);
        if (fs::is_directory(destination))
            throw std::runtime_error("Output file path is a directory: " + destination.string());
        for (auto parent = destination.parent_path(); !parent.empty(); parent = parent.parent_path()) {
            if (fs::exists(parent) && !fs::is_directory(parent))
                throw std::runtime_error("Output parent is not a directory: " + parent.string());
            if (parent == parent.root_path()) break;
        }

        auto comments = model.comments.find(relative);
        if ((comments == model.comments.end() || comments->second.empty()) && !source.empty()) {
            const auto old = fs::path(source).lexically_relative(model.caseDir).string();
            comments = model.comments.find(old);
        }
        pending.push_back({object, type, (dir / relative).string(), std::move(body),
                           comments == model.comments.end() ? std::vector<std::string>{} : comments->second});
    };

    queueFile("case.yaml", "case", "registry",
              {{"formatVersion", model.formatVersion}, {"name", model.name}});
    auto mesh = model.mesh;
    if (!model.meshGeneration.empty()) {
        mesh["generation"] = fileEntry("structuredMesh", "mesh/generation.yaml");
        queueFile("mesh/generation.yaml", "mesh", "generation", model.meshGeneration);
    }
    queueFile("mesh/mesh.yaml", "mesh", "registry", std::move(mesh));

    P fieldRegistry = {
        {"internalField", fileEntry("internalField", "fields/internalField.yaml")},
        {"boundaries", fileEntry("boundary", "fields/boundaries.yaml")},
    };
    P internal = P::object();
    P boundaries = P::object();
    for (const auto& field : model.fields) {
        if (fieldRegistry.contains(field.name))
            throw std::runtime_error("Duplicate field registry name: " + field.name);
        fieldRegistry[field.name] = FieldIO::encodeRegistry(field);
        boundaries[field.name] = Detail::encodeBoundaries(field.boundaries);

        if (field.initial.is_null()) continue;
        if (field.sets.empty()) {
            internal[field.name] = {{"uniform", field.initial}};
        } else {
            P initial = {{"default", field.initial}};
            for (const auto& [region, value] : field.sets.items())
                initial[region] = value.value("value", value);
            internal[field.name] = std::move(initial);
        }
    }
    queueFile("fields/fields.yaml", "fields", "registry", std::move(fieldRegistry));
    queueFile("fields/internalField.yaml", "fields", "internalField", std::move(internal));
    // 保留字段和 patch 的 YAML 层级，即使一个字段只配置了一个 patch。
    queueFile("fields/boundaries.yaml", "fields", "boundaries", std::move(boundaries));

    P solverRegistry = P::object();
    P modelRegistry = P::object();
    std::map<std::string, std::string> usedSolverNames, usedModelNames;
    for (const auto& setting : Detail::solverSettings) {
        const std::string relative = std::string("solvers/") + setting.name + ".yaml";
        usedSolverNames.emplace(setting.name, "reserved " + relative);
        if (setting.member==&Model::Description::wallDistance && model.wallDistance.empty()) continue;
        solverRegistry[setting.name] = fileEntry(setting.name, relative);
        auto body = model.*setting.member;
        if (setting.member == &Model::Description::numerics) {
            for (const auto* old : {"ILW", "ilw", "ilwOrder"})
                if (body.contains(old)) BoundaryInput::rejectOldExterior(relative + "/" + old);
            const auto selection = body.find("boundaryReconstruction");
            const auto* raw=selection==body.end()?nullptr:&*selection;
            const auto source=relative+"/boundaryReconstruction";
            auto encoded=BoundaryInput::encode(BoundaryInput::exterior(raw,source));
            for (const auto& [patch,method]:BoundaryInput::exteriorPatches(raw,source))
                encoded["patches"][patch]=BoundaryInput::encode(method);
            body["boundaryReconstruction"]=std::move(encoded);
        }
        queueFile(relative, "solver", setting.name, std::move(body));
    }

    for (const auto& module : model.objects) {
        const auto* role = std::find_if(std::begin(Detail::solverRegistryRoles),
            std::end(Detail::solverRegistryRoles), [&](const auto& rule) { return module.type == rule.type; });
        const bool registry = role != std::end(Detail::solverRegistryRoles);
        const std::string name = registry ? role->name : module.name;
        const auto type = Detail::semanticType(module.type);
        if (module.category == "solver" && (type == "ILW" || name == "ILW"))
            BoundaryInput::rejectOldExterior(module.source.empty() ? name : module.source);
        const auto category = registry ? std::string("solver") : Detail::canonicalCategory(module, type);
        if (registry && module.category != category && module.category != role->oldCategory)
            throw std::runtime_error("Registry category mismatch: " + module.name + " expected solver");

        // 固定注册表与普通模块只在身份和正文的编码上不同。
        const auto origin = "name=" + module.name + " category=" + module.category + " source="
            + (module.source.empty() ? "in-memory description" : module.source);
        const bool solver = category == "solver";
        auto& used = solver ? usedSolverNames : usedModelNames;
        const auto [previous, inserted] = used.emplace(name, origin);
        if (!inserted)
            throw std::runtime_error("Duplicate/reserved " + category + " registry object: "
                                     + origin + " conflicts with " + previous->second);
        const auto relative = std::string(Detail::objectDirectory(category)) + "/"
            + safeFileName(name) + ".yaml";
        P body = module.parameters;
        if (!registry) {
            if (body.is_null()) body = P::object();
            if (type == "IBM") {
                auto& ibm = BoundaryInput::ibmBody(body, relative);
                if (auto selected = ibm.find("boundaryReconstruction"); selected != ibm.end())
                    *selected = BoundaryInput::encode(BoundaryInput::ghost(*selected, relative + "/IBM.boundaryReconstruction"));
            }
            if (!module.expression.empty())
                body = {{"expression", module.expression}, {"parameters", body}};
        }
        queueFile(relative, category, name, std::move(body), origin, module.source);
        auto entry = fileEntry(type, relative);
        if (!registry && !module.selection.empty()) entry["selection"] = module.selection;
        (solver ? solverRegistry : modelRegistry)[name] = std::move(entry);
    }

    const auto registry = Detail::nativeRegistry();
    for (const auto* object : {"solver", "models"}) {
        const auto& entries = std::string_view(object) == "solver" ? solverRegistry : modelRegistry;
        for (const auto& [name, entry] : entries.items())
            registry.parseEntry(object, name, entry, "output registry");
        const std::string folder(Detail::objectDirectory(object));
        queueFile(folder + "/" + folder + ".yaml", object, "registry", entries);
    }
    for (const auto& document : pending)
        Serialization::writeSonicFile(document, document.source);
}

} // namespace SF::CaseIO
