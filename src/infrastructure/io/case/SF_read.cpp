/// @file SF_read.cpp
/// @brief 读取 native case 入口，校验文档身份并分派给相应的读取规则。

#include "SF_case.h"
#include "SF_caseDetail.h"

#include <filesystem>
#include <set>

namespace SF::CaseIO {

Model::Description read(const std::string& path, ReadPurpose purpose,
                        const CreateMissingDocument& createMissing) {
    namespace fs = std::filesystem;
    const auto directory = fs::is_directory(path) ? fs::path(path) : fs::path(path).parent_path();
    Model::Description model;
    model.caseDir = directory.string();
    model.name = directory.filename().string();

    const auto caseFile = directory / "case.yaml";
    if (createMissing && purpose == ReadPurpose::Edit && !fs::exists(caseFile))
        createMissing(caseFile.string(), "case", "registry");
    const auto meta = Serialization::readSonicFile(caseFile.string());
    if (meta.object != "case" || meta.type != "registry")
        throw std::runtime_error("case.yaml: expected object case type registry");
    Model::Schema{{{"formatVersion", "integer", true}, {"name", "string", true}}, false}
        .validate(meta.body, "case.yaml");
    model.formatVersion = meta.body.at("formatVersion");
    model.name = meta.body.at("name");
    if (model.formatVersion != 1 && model.formatVersion != 2)
        throw std::runtime_error("case.yaml: unsupported formatVersion "
                                 + std::to_string(model.formatVersion));
    model.comments["case.yaml"] = meta.comments;

    const auto registry = Detail::nativeRegistry();
    std::set<fs::path> loadedFiles;
    decltype(IO::LoadContext::loadFile) dispatch;
    dispatch = [&](const std::string& relative, const std::string& entryName,
                   const std::string& expectedObject, const std::string& expectedType,
                   const std::string& selection) {
        const fs::path folder(Detail::objectDirectory(expectedObject));
        const auto reference = fs::path(relative).lexically_normal();
        if (reference.is_absolute() || reference.parent_path() != folder)
            throw std::runtime_error(relative + ": registered object " + expectedObject
                                     + " must stay in " + folder.string() + "/");
        const auto full = (directory / relative).lexically_normal();
        const auto identity = fs::weakly_canonical(full);
        if (identity.parent_path() != fs::weakly_canonical(directory / folder))
            throw std::runtime_error(relative + ": referenced file leaves its object directory "
                                     + folder.string() + "/");
        if (!loadedFiles.insert(identity).second)
            throw std::runtime_error(relative + ": duplicate referenced file (object "
                                     + entryName + ").");

        // 已有网格的求解路径只需要生成配置存在，无需解码它。
        if (purpose == ReadPurpose::Solve && expectedObject == "mesh"
                && expectedType == "structuredMesh" && !model.runtime.value("createMesh", false)
                && !model.mesh.value("files", Model::Parameters::array()).empty()) {
            if (!fs::is_regular_file(full))
                throw std::runtime_error(full.string() + ": missing registered mesh generation file");
            return;
        }

        // 节点身份用于校验文件头。内部角色用于查找读取规则。
        const auto& fileType = entryName.empty() ? expectedType : entryName;
        if (createMissing && purpose == ReadPurpose::Edit && !fs::exists(full))
            createMissing(full.string(), expectedObject, fileType);
        const auto document = Serialization::readSonicFile(full.string());
        const auto shown = fs::relative(full, directory).string();
        if (document.object != expectedObject || document.type != fileType)
            throw std::runtime_error(shown + ": expected object " + expectedObject + " type "
                                     + fileType + " (registry role " + expectedType + "), got object "
                                     + document.object + " type " + document.type);
        model.comments[shown] = document.comments;
        IO::LoadContext context{model, registry, directory, entryName, expectedType, selection, dispatch};
        registry.find(expectedObject, expectedType).load(context, document);
    };

    // runtime.createMesh 必须先于网格生成文档的读取判断。
    for (const auto* object : {"solver", "mesh", "fields", "models"}) {
        const std::string folder(Detail::objectDirectory(object));
        dispatch(folder + "/" + folder + ".yaml", "", object, "registry", "");
    }
    return model;
}

} // namespace SF::CaseIO
