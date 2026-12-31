/// @file
/// @brief 以作用域、循环与方程调用构建有序 HOW 声明树。

#pragma once

#include "SF_solveProgram.h"

#include <stdexcept>
#include <utility>

namespace SF::System::How {

/// @brief 在组合或展开会替换节点前核对次数。叶子只表示一次调用，重复由显式作用域承载。
inline void requireRepetitions(const ExecutionScope& node) {
    const auto& id=!node.id.empty()?node.id:!node.step.occurrence.empty()?node.step.occurrence:node.step.equation;
    if(node.repetitions<1)
        throw std::invalid_argument("HOW requires positive repetitions at "+id);
    if(node.repetitions!=1 && (node.kind==ExecutionKind::EquationCall
            || node.kind==ExecutionKind::BlockSolve || node.kind==ExecutionKind::Commit))
        throw std::invalid_argument("HOW "+std::string(toString(node.kind))+" "+id+
            " requires repetitions=1. Repeat a supported enclosing scope instead.");
}

/// @brief 构造一棵按书写顺序声明的 HOW 作用域。数值操作由编译器生成。
inline ExecutionScope scope(ExecutionKind kind,std::string id,std::vector<ExecutionScope> children={},
        Order order=0,Provenance origin={}) {
    ExecutionScope result;
    result.kind=kind;
    result.id=std::move(id);
    result.children=std::move(children);
    result.order=order;
    result.origin=std::move(origin);
    return result;
}

/// @brief 调用实际方程及目标。匿名节点的地址在组合完成后确定。
inline ExecutionScope call(EquationCall reference,Order order=0,Provenance origin={},
        ExecutionFrequency frequency=ExecutionFrequency::Inherit) {
    auto result=scope(ExecutionKind::EquationCall,reference.occurrence,{},order,std::move(origin));
    result.step=std::move(reference);
    result.frequency=frequency;
    return result;
}

/// @brief 循环次数属于过程声明，阶段次数由时间 recipe 提供。
inline ExecutionScope loop(std::string id,int count,std::vector<ExecutionScope> children,
        Order order=0,Provenance origin={}) {
    auto result=scope(ExecutionKind::Loop,std::move(id),std::move(children),order,std::move(origin));
    result.repetitions=count;
    return result;
}

/// @brief 引用 residualDefinitions 中的判据；未有样本时执行首轮。
inline ExecutionScope whileResidual(std::string id,std::string residual,int maximum,
        std::vector<ExecutionScope> children,int minimum=0,Order order=0,Provenance origin={}) {
    auto result=scope(ExecutionKind::While,std::move(id),std::move(children),order,std::move(origin));
    result.condition="res("+residual+")";
    result.repetitions=maximum;
    result.minimumIterations=minimum;
    result.checkAtEntry=true;
    return result;
}

} // namespace SF::System::How
