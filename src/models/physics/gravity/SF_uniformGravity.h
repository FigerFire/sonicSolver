#pragma once
/// @file SF_uniformGravity.h
/// @brief 载流体与粒子同一惯性系中的全域定加速度。三分量均为只读 SI 常量，无格场副本。
#include "core/system/SF_systemContribution.h"
#include <array>
#include <cmath>

namespace SF::Physics::Gravity {
inline constexpr std::array<const char*,3> components{"gravityX","gravityY","gravityZ"};
inline Math::Signature units() {return Math::signature(0,{0,1,-2,0,0,0,0});}

/// @brief 登记全域加速度 [m/s²] 的三个分量。非均匀分区重力不能套用此式。
inline void uniformParameters(System::SystemContribution& c,const std::array<double,3>& g) {
    for(std::size_t d=0;d<components.size();++d) {
        if(!std::isfinite(g[d]))throw std::invalid_argument("Nonfinite uniform gravitational acceleration");
        System::StateSymbol s;
        s.id=s.name=components[d];
        s.signature=units();
        s.constantValue=g[d];
        s.role=System::StateRole::Derived;
        s.runtimeStorageRequired=s.outputEligible=s.initializationRequired=s.boundaryRequired=s.restartEligible=false;
        c.addState(std::move(s));
    }
}
/// @return g 的有量纲向量式。点相取样后直接乘密度比，避免把力密度当成加速度。
inline System::FormulaExpr uniformAcceleration() {
    using E=System::FormulaExpr;
    return E::op(Math::Op::Vector,{E::symbol(components[0],units()),E::symbol(components[1],units()),
                                  E::symbol(components[2],units())});
}
/// @return 载流体单位总体积的重力 [N/m³]。有排液时 rho 已经扣除被占据的液体。
inline System::FormulaExpr carrierSource() {
    using E=System::FormulaExpr;
    const auto rho=E::symbol("rho",Math::signature(0,{1,-3,0,0,0,0,0}));
    return E::op(Math::Op::Source,{rho*uniformAcceleration()},"gravity");
}
} // namespace SF::Physics::Gravity
