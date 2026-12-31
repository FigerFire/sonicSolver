#pragma once
/// @file SF_newtonianBalance.h
/// @brief 守恒动量和总能量中同一牛顿应力的两个通量，以及与之配对的傅里叶热流。

#include "core/system/SF_formula.h"

namespace SF::Physics {

/// @brief 由 WHAT 的两个真实系数表达式生成右端散度，供方程组合、模型替换和空间编译核对。
/// @details 速度和温度的空间求值留给 WHICH。这里只保存公式，不分配物性或场数组。
struct NewtonianBalance {
    using Expr=System::FormulaExpr;
    Expr viscosity;     ///< μ_eff [Pa s]，动量牵引与能量中的应力功必须共用。
    Expr conductivity;  ///< κ_eff [W/(m K)]，进入右端的负热流为 κ_eff grad T。

    /// @return 压缩牛顿应力 τ=μ_eff(∇U+∇Uᵀ−2 div(U) I/3) [Pa]。
    Expr stress(const Expr& velocity) const {
        return viscosity*Expr::op(Math::Op::DevSymmGrad,{velocity});
    }
    /// @return 动量体积源 div τ [N/m³]。保留调用方指定的离散位置。
    Expr momentum(const Expr& velocity,std::string occurrence={}) const {
        return Expr::op(Math::Op::Div,{stress(velocity)},std::move(occurrence));
    }
    /// @return 总能量右端 div(τ·U + κ_eff grad T) [W/m³]。
    Expr energy(const Expr& velocity,const Expr& temperature,std::string occurrence={}) const {
        const auto work=Expr::op(Math::Op::Dot,{stress(velocity),velocity});
        const auto heat=conductivity*Expr::op(Math::Op::Grad,{temperature});
        return Expr::op(Math::Op::Div,{work+heat},std::move(occurrence));
    }
    /// @brief 将湍流热扩散项加入当前热导率，Pr_t 无量纲，c_p 的单位为 J/(kg K)。
    void addEddyHeat(const Expr& eddy,const Expr& cp,const Expr& prandtl) {
        conductivity=conductivity+eddy*(cp/prandtl);
    }
};
} // namespace SF::Physics
