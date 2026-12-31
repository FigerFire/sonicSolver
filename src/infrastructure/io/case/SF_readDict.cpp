/// @file SF_readDict.cpp
/// @brief 读取字段定义、初始值与边界条件字典。

#include "SF_caseDetail.h"
#include "infrastructure/io/field/SF_field.h"

#include <array>
#include <optional>
#include <set>

namespace SF::CaseIO::Detail {
namespace {

using P = Model::Parameters;
using Sonic = Serialization::SonicDocument;

std::optional<Model::FieldDescriptor> builtinField(const std::string& name) {
    using Type = Model::ValueType;
    struct Entry {
        const char* name;
        Type type;
        std::array<double, 7> dimensions;
    };
    static constexpr Entry catalog[] = {
        {"rho", Type::Scalar, {1,-3,0,0,0,0,0}},
        {"U", Type::Vector, {0,1,-1,0,0,0,0}},
        {"p", Type::Scalar, {1,-1,-2,0,0,0,0}},
        {"T", Type::Scalar, {0,0,0,1,0,0,0}},
        {"h", Type::Scalar, {0,2,-2,0,0,0,0}},
        {"e", Type::Scalar, {0,2,-2,0,0,0,0}},
        {"alpha", Type::Scalar, {}},
        {"electricPotential", Type::Scalar, {1,2,-3,0,0,-1,0}},
        {"magneticPotentialZ", Type::Scalar, {1,1,-2,0,0,-1,0}},
        {"magneticVectorPotential", Type::Vector, {1,1,-2,0,0,-1,0}},
        {"k", Type::Scalar, {0,2,-2,0,0,0,0}},
        {"omega", Type::Scalar, {0,0,-1,0,0,0,0}},
        {"epsilon", Type::Scalar, {0,2,-3,0,0,0,0}},
    };
    for (const auto& entry : catalog) {
        if (name != entry.name) continue;
        Model::FieldDescriptor result;
        result.name = result.symbol = result.outputName = name;
        result.type = entry.type;
        result.dimensions = entry.dimensions;
        return result;
    }
    return std::nullopt;
}

Model::FieldDescriptor& registeredField(Model::Description& model, const std::string& name,
                                        const std::string& source) {
    for (auto& field : model.fields)
        if (field.name == name) return field;
    // 字典中显式引用的内置量可以使用默认类型与量纲。
    auto builtin = builtinField(name);
    if (!builtin) throw std::runtime_error(source + ": unknown field " + name);
    for (const auto& field : model.fields)
        if (field.symbol == builtin->symbol)
            throw std::runtime_error(source + ": duplicate field symbol " + builtin->symbol);
    model.fields.push_back(std::move(*builtin));
    return model.fields.back();
}

void readFields(IO::LoadContext& context, const Sonic& document) {
    if (!document.body.is_object())
        throw std::runtime_error(document.source + ": fields registry body must be a mapping");
    const auto defaultValue = document.body.value("default", P());
    std::set<std::string> symbols;
    for (const auto& [name, entry] : document.body.items()) {
        if (name == "default" || name == "internalField" || name == "boundaries") continue;
        const auto& value = entry.is_null() && !defaultValue.is_null() ? defaultValue : entry;
        Model::FieldDescriptor field;
        if (value.is_object() && !value.contains("type")) {
            auto builtin = builtinField(name);
            if (!builtin)
                throw std::runtime_error(document.source + ": custom field '" + name
                                         + "' must declare new: true and its type.");
            for (const auto& [property, ignored] : value.items()) {
                if (property != "output" && property != "outputName" && property != "restart")
                    throw std::runtime_error(document.source + ": built-in field '" + name
                                             + "' only accepts IO metadata overrides.");
            }
            field = std::move(*builtin);
            field.output = value.value("output", field.output);
            field.outputDeclared = value.contains("output");
            field.outputName = value.value("outputName", field.outputName);
            field.restart = value.value("restart", field.restart);
        } else {
            if (value.is_object() && value.contains("new") && !value.at("new").get<bool>())
                throw std::runtime_error(document.source + ": custom field '" + name
                                         + "' must set new: true.");
            field = FieldIO::decodeRegistry(name, value);
        }
        if (!symbols.insert(field.symbol).second)
            throw std::runtime_error(document.source + ": duplicate field symbol " + field.symbol);
        context.model.fields.push_back(std::move(field));
    }
    // 先读定义，再读引用，避免 YAML 键顺序影响字段身份。
    for (const auto* name : {"internalField", "boundaries"})
        if (document.body.contains(name)) loadRegisteredEntry(context, document, name);
}

void readInitial(IO::LoadContext& context, const Sonic& document) {
    if (!document.body.is_object())
        throw std::runtime_error(document.source + ": internalField body must be a mapping");
    for (const auto& [name, value] : document.body.items()) {
        auto& field = registeredField(context.model, name, document.source);
        if (value.is_object() && value.contains("uniform")) {
            field.initial = value.at("uniform");
        } else if (value.is_object() && value.contains("default")) {
            field.initial = value.at("default");
            field.sets = P::object();
            for (const auto& [region, initial] : value.items()) {
                if (region == "default") continue;
                field.sets[region] = initial.is_object() && initial.contains("type")
                    ? initial : P{{"type", "fixedValue"}, {"value", initial}};
            }
        } else {
            field.initial = value;
        }
    }
}

void readBoundaries(IO::LoadContext& context, const Sonic& document) {
    if (!document.body.is_object())
        throw std::runtime_error(document.source + ": boundary body must be a mapping");
    const auto defaultValue = document.body.contains("default")
        ? decodeBoundary(document.body.at("default")) : P();
    for (const auto& [name, patches] : document.body.items()) {
        if (name == "default") continue;
        auto& field = registeredField(context.model, name, document.source);
        if (!field.boundaries.empty())
            throw std::runtime_error(document.source + ": duplicate boundaries for " + name);
        if (!patches.is_null() && !patches.is_object())
            throw std::runtime_error("Field boundaries must be a mapping");
        field.boundaries = P::object();
        if (patches.is_object())
            for (const auto& [patch, condition] : patches.items())
                field.boundaries[patch] = decodeBoundary(condition);
        if (!defaultValue.is_null() && !field.boundaries.contains("default"))
            field.boundaries["default"] = defaultValue;
    }
}

} // namespace

void registerFieldReaders(IO::IORegistry& registry) {
    registry.reserveEntry("fields", "internalField", "internalField", true);
    registry.reserveEntry("fields", "boundaries", "boundary", true);
    registry.add("fields", "registry", readFields);
    registry.add("fields", "internalField", readInitial);
    registry.add("fields", "boundary", readBoundaries);
}

} // namespace SF::CaseIO::Detail
