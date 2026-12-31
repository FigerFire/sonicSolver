#pragma once
/// @file SF_strainRate.h
/// @brief 以速度的完整对称梯度构成应变率模。非牛顿流体与亚格子黏度共用同一数学定义。
#include "core/system/SF_formula.h"

namespace SF::Physics {
/// @param[in] velocity 三分量速度 [m/s] 的表达式。梯度的空间模板由实际消费方选择。
/// @return sqrt(2 D:D) [1/s] 的 WHAT 表达式，D = symm(grad U)。保留膨胀部分，不求值或分配格场。
inline System::FormulaExpr strainMagnitude(System::FormulaExpr velocity) {
    using Expr=System::FormulaExpr;
    const Math::OperatorRule symm{"symmetricPart",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=1 || args.front().rank!=2)
            throw std::invalid_argument("symmetricPart needs one second-rank tensor");
        return args.front();
    }};
    const auto d=Expr::op(symm,{Expr::op(Math::Op::Grad,{std::move(velocity)})});
    return Expr::power(Expr::constantValue(2.)*Expr::op(Math::Op::DoubleDot,{d,d}),.5);
}
}
