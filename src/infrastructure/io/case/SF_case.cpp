/// @file SF_case.cpp
/// @brief native case 的配置表示转换与对象归属规则。

#include "SF_caseDetail.h"

namespace SF::CaseIO::Detail {

std::string_view objectDirectory(std::string_view object) {
    return object == "solver" ? "solvers" : object;
}

Model::Parameters decodeBoundary(const Model::Parameters& value) {
    if (value.is_string()) return {{"type", value}};
    if (!value.is_object())
        throw std::runtime_error("Boundary value must be a condition name or mapping");
    if (value.contains("type")) return value;
    if (value.size() != 1)
        throw std::runtime_error("Boundary condition must contain exactly one condition type");
    const auto item = value.begin();
    Model::Parameters condition = {{"type", item.key()}};
    if (!item.value().is_null()) condition["value"] = item.value();
    return condition;
}

Model::Parameters encodeBoundaries(const Model::Parameters& patches) {
    if (!patches.is_object()) return patches;
    auto result = Model::Parameters::object();
    // 输入已经是单个字段的 patch 映射。带额外参数的条件保留完整描述。
    for (const auto& [patch, condition] : patches.items()) {
        if (!condition.is_object() || !condition.contains("type")
                || !condition.at("type").is_string()) {
            result[patch] = condition;
            continue;
        }
        const auto& type = condition.at("type");
        const auto value = condition.find("value");
        if (condition.size() == 1) {
            result[patch] = type;
        } else if (condition.size() == 2 && value != condition.end()
                && !value->is_null() && type != "type") {
            result[patch] = {{type.get<std::string>(), *value}};
        } else {
            result[patch] = condition;
        }
    }
    return result;
}

std::string semanticType(const std::string& type) {
    static const std::map<std::string, std::string> legacy{
        {"ImmersedBoundary", "IBM"},
        {"PhaseSystem", "multiPhase"}, {"Thermophysical", "thermophysical"},
        {"PhaseChange", "phaseChange"}, {"Turbulence", "turbulence"},
        {"Gravity", "gravity"}, {"WallHeat", "wallHeat"}, {"File", "geometry"},
    };
    const auto found = legacy.find(type);
    return found == legacy.end() ? type : found->second;
}

std::string canonicalCategory(const Model::ObjectDescriptor& object, const std::string& type) {
    if (type == "IBM") return "models";
    if (type == "equationSystem") return "solver";
    if (object.category != "models" && object.category != "solver")
        throw std::runtime_error("Unsupported object category '" + object.category + "' for " + object.name);
    return object.category;
}

} // namespace SF::CaseIO::Detail
