/// @file
/// @brief 解析现役 Ghost 边界方法。
///
/// @par 接口约定
/// 输入为用户配置名称和参数，返回有类型的算法选择。这里只做解码；数值运行需要后续的方法绑定。

#pragma once

#include "SF_parserCommon.h"
#include "core/config/SF_configTypes.h"
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace SF::FDM {
inline IBMMethod parseIBMMethod(const std::string& value) {
    const std::string token = normalizeToken(value);
    if (token.empty() || token == "ghost" || token == "ghostcell") {
        return IBMMethod::Ghost;
    }
    throw std::invalid_argument("Unsupported IBM type '"+value+"'. Only Ghost is available.");
}
} // namespace SF::FDM
