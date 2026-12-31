#pragma once

/// @file SF_caseDetail.h
/// @brief 供同目录的 native case 读写实现共用的格式规则。

#include "infrastructure/io/registry/SF_IORegistry.h"

#include <string_view>

namespace SF::CaseIO::Detail {

struct SolverRegistryRole {
    const char* name;
    const char* type;
    const char* oldCategory;
};

inline constexpr SolverRegistryRole solverRegistryRoles[] = {
    {"state", "stateRegistry", "state"},
    {"equationRegistry", "equationRegistry", "equations"},
    {"execution", "algorithmRegistry", "algorithms"},
};

struct SolverSetting {
    const char* name;
    Model::Parameters Model::Description::*member;
};

inline constexpr SolverSetting solverSettings[] = {
    {"wallDistance", &Model::Description::wallDistance},
    {"runtime", &Model::Description::runtime},
    {"numerics", &Model::Description::numerics},
    {"algorithm", &Model::Description::solver},
};

/// @brief 将 SonicFile 对象名映射到实际目录名。
std::string_view objectDirectory(std::string_view object);

/// @brief 将边界条件简写解码为内部描述。
Model::Parameters decodeBoundary(const Model::Parameters& value);

/// @brief 在单个字段的 patch 映射上转换适合简写的条件。
Model::Parameters encodeBoundaries(const Model::Parameters& patches);

/// @brief 将历史模块类型名转换为当前 IO 角色。
std::string semanticType(const std::string& type);

/// @brief 根据角色和声明类别确定普通模块的文件归属。
std::string canonicalCategory(const Model::ObjectDescriptor& object, const std::string& type);

/// @brief 按母 registry 中显式声明的条目加载子文件。
void loadRegisteredEntry(IO::LoadContext& context,
                         const Serialization::SonicDocument& document, const std::string& name);

/// @brief 注册字段目录、初始值和边界文档的读取规则。
void registerFieldReaders(IO::IORegistry& registry);

/// @brief 创建 native case 的文档分派与保留角色规则。
IO::IORegistry nativeRegistry();

} // namespace SF::CaseIO::Detail
