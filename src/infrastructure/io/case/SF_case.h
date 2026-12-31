/// @file
/// @brief 按注册入口读取和写出原生算例的描述文档。

#pragma once
#include "core/model/SF_model.h"
#include <functional>
namespace SF::CaseIO {
/// @brief 通过 object/type IORegistry 反序列化 SonicFile case，不创建任何物理模型。
enum class ReadPurpose { Edit, Solve };
/// @brief GUI 可显式提供缺失文档的创建操作，默认读取保持严格。
using CreateMissingDocument = std::function<void(const std::string& path,
                                                  const std::string& object,
                                                  const std::string& identity)>;
/// @brief 按 registry 读取算例描述；Edit 与 Solve 沿用各自的读取需求。数据返回给组合或编辑层，读取本身不运行求解器。
Model::Description read(const std::string& path, ReadPurpose purpose=ReadPurpose::Edit,
                        const CreateMissingDocument& createMissing = {});
/// @brief 写出独立的规范 case 元数据；网格与大数组由各自 IO 管理。
void write(const Model::Description& model, const std::string& directory);
}
