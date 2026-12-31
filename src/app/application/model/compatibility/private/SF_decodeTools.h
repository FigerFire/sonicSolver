#pragma once

/// @file
/// @brief 公共配置取值。native 调用按当前文档层级读取，历史兼容仅在显式入口启用。
///
/// @par 接口约定
/// 这些接口用于兼容输入。文本、读取位置及默认值由调用者提供；解析结果交还配置层。能读入某个名称不能证明相应的数值方法已经接通。
#include "core/model/SF_model.h"
#include "private/SF_valueParser.h"

#include <initializer_list>

namespace SF::IOPrivate {

using Parameters = Model::Parameters;

const Parameters* option(const Parameters* block, const char* name);
const Parameters* optionBlock(const Parameters* block, const char* name);
std::string optionText(const Parameters* block, const char* name);
std::string optionToken(const Parameters* block, const char* name);
bool modelEnabled(const Parameters* block, std::initializer_list<const char*> wrappers = {});

bool readFieldValue(const Parameters& value, double& target);
bool readFieldValue(const Parameters& value, int& target);
bool readFieldValue(const Parameters& value, bool& target);
bool readFieldValue(const Parameters& value, std::string& target);
bool readFieldValue(const Parameters& value, Vector3& target);

template<class T>
bool readOption(const Parameters* block, const char* name, T& target) {
    const auto* item = option(block, name);
    return item && readFieldValue(*item, target);
}

template<class T>
bool readOption(const Parameters* block, std::initializer_list<const char*> names, T& target) {
    for (const auto* name : names) {
        if (const auto* item = option(block, name); item && !item->is_object())
            return readFieldValue(*item, target);
    }
    return false;
}

/// @brief 已有模型支持嵌套字典时可使用这个兼容查询。
const Parameters* legacyValue(const Parameters* block, const std::string& name);
std::string token(const Parameters& value);
std::string jsonValueAfterKey(const Parameters* block, const std::string& name);
const Parameters* jsonBlockAfterKey(const Parameters* block, const std::string& name);
std::vector<std::pair<std::string, const Parameters*>> jsonChildBlocks(const Parameters* block);

template<class T>
bool readLegacy(const Parameters* block, const char* name, T& target) {
    const auto* item = legacyValue(block, name);
    return item && readFieldValue(*item, target);
}

} // namespace SF::IOPrivate
