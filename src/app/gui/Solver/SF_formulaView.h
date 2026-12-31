/// @file
/// @brief 把 WHAT 表达式投影为显示公式，并将支持的 LaTeX 子集解析回声明。

#pragma once
#include "core/system/SF_formula.h"
#include <QString>
#include <yaml-cpp/yaml.h>
namespace SF::GUI {
/// @brief WHAT AST 的无状态显示投影；LaTeX 子集转换为现有 typed 声明，不执行数学。
QString formulaLatex(const System::FormulaExpr& expression);
QString formulaMathML(const System::FormulaExpr& expression);
YAML::Node equationFromLatex(const QString& text);
}
