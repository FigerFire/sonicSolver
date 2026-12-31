#pragma once
/// @file SF_declarations.h
/// @brief 普通 native 输入解码为现役四轴 IR，不解释数值算法。
#include "core/model/SF_model.h"
#include "core/system/SF_systemContribution.h"
#include <limits>
namespace SF::System::Declarations {
/// @brief 与 native WHAT 共用的 typed AST 解码；symbols 必须已声明。
FormulaExpr formula(const Model::Parameters&,const std::string&,const FormulaSymbols&,int depth=0);
/// @brief 在转换为 int 前核对 HOW 次数的整数类型和闭区间。缺省时取该项允许的最小值。
/// @param[in] minimum 非负下限。普通重复至少一次，额外校正或入口判停可取零。
/// @param[in] maximum 循环计数器或当前作用域允许的上限。
int iterationCount(const Model::Parameters& controls,const char* key,int minimum,
                   int maximum=std::numeric_limits<int>::max());
/// @brief 普通 native HOW 解码；内部算法直接构造 typed IR，不经过此入口。
ExecutionProgram execution(const Model::Parameters&,int formatVersion,Provenance);
/// @brief 独立残差配置；复用原ResidualDefinition并由过程编译绑定实际occurrence。
std::vector<ResidualDefinition> residuals(const Model::Parameters&,const std::string&);
/// @brief 解码方法选择；默认/显式优先级由调用方按来源冻结。
std::vector<NumericalBinding> numerics(const Model::Parameters&,Provenance);
}
