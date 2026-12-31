/// @file
/// @brief 在受支持的 blockMeshDict 子集与原生网格生成描述之间显式转换。

#pragma once
#include <QString>
namespace SF::GUI {
/// @brief 显式转换 blockMeshDict 子集与已注册 native generation；不扫描或替换生产 reader。
QString importBlockMesh(const QString& dictionary,const QString& generation);
QString exportBlockMesh(const QString& generation);
}
