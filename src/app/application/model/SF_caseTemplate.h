/// @file
/// @brief 构造原生算例模板并通过 case writer 写出其注册文件。

#pragma once
#include "core/model/SF_model.h"
#include <string>
namespace SF::Application {
/// @brief 构造现有的默认设置，不写磁盘或生成网格。
Model::Description nativeCaseTemplate(const std::string& directory);

/// @brief CLI/GUI 共用的原生工程创建；只支持真实实现的 recipe，拒绝非空目录。
void createNativeCase(const std::string& directory,const std::string& recipe="compressibleSingleFluid");
}
