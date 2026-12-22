/// @file
/// @brief 使用已声明的重启字段读写检查点。
///
/// @par 接口约定
/// 重启使用检查点已记录的字段标识和布局。读写方须使用相容的资源，不能只凭文件名认定可续算。

#pragma once
#include "infrastructure/io/field/SF_field.h"
namespace SF::CheckpointIO {
/// @brief checkpoint 仅消费 restart 字段，不包含任何物理量白名单。
inline void write(const Model::FieldRegistry& registry,const std::string& path) { FieldIO::write(registry,path,true); }
/// @brief 按已登记的 restart 字段读回存储，调用方提供能写入这些字段的 registry。
inline void read(Model::FieldRegistry& registry,const std::string& path) { FieldIO::read(registry,path,true); }
}
