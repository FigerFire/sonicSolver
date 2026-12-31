#pragma once
/// @file SF_thermalEquations.h
/// @brief 以共享温度 T 表示气液显热守恒。可选热扩散和步首焦耳热，物性无温度反馈。
#include "core/config/types/SF_immiscible.h"
#include "core/system/SF_systemContribution.h"

namespace SF::Physics::Thermal {
using Expr=System::FormulaExpr;
using Math::Op;
inline Math::Signature kelvin(){return Math::signature(0,{0,0,0,1,0,0,0});}
inline Math::Signature capacity(){return Math::signature(0,{1,-1,-2,-1,0,0,0});}
inline Math::Signature conduction(){return Math::signature(0,{1,1,-3,-1,0,0,0});}

/// @return 共同温度下的显热守恒。载液与解析气体随 U，排液点相用已声明的点体积速度 j。
/// @param[in] pointFlux 来自点方程的 j [m/s]，已含占位因子。不存在时物理体积全由载流体占据。
inline System::Equation balance(bool conducts,bool joule,const std::optional<Expr>& pointFlux) {
    const auto a=Expr::symbol("alpha",Math::signature(0,{}));
    const auto b=Expr::symbol("particleFraction",Math::signature(0,{}));
    const auto carrier=[&](const char* l,const char* g,Math::Signature units) {
        const auto one=Expr::constantValue(1.),liquid=Expr::symbol(l,units),gas=Expr::symbol(g,units);
        return pointFlux?Math::phaseBlend(one,a,liquid,gas,b):Math::phaseBlend(one,a,liquid,gas);
    };
    const auto t=Expr::symbol("T",kelvin());
    const auto u=Expr::symbol("U",Math::signature(1,{0,1,-1,0,0,0,0}));
    auto energy=carrier("liquidVolumetricCapacity","gasVolumetricCapacity",capacity())*t;
    auto flux=energy*u;
    if(pointFlux) {
        const auto point=Expr::symbol("particleDensity",Math::signature(0,{1,-3,0,0,0,0,0}))*
                         Expr::symbol("particleSpecificHeat",Math::signature(0,{0,2,-2,-1,0,0,0}))*t;
        energy=energy+b*point;
        flux=flux+point*(*pointFlux);
    }
    auto rhs=Expr::constantValue(0.);
    if(conducts) {
        auto k=carrier("liquidConductivity","gasConductivity",conduction());
        if(pointFlux)k=k+b*Expr::symbol("particleConductivity",conduction());
        rhs=Expr::op(Op::Div,{k*Expr::op(Op::Grad,{t})});
    }
    if(joule) {
        const auto q=Expr::symbol("jouleHeating",Math::signature(0,{1,-1,-3,0,0,0,0}));
        rhs=conducts?rhs+q:q;
    }
    return {"heatTransport",Expr::op(Op::Ddt,{energy})+Expr::op(Op::Div,{flux}),rhs};
}

/// @brief 向组合或编译核对用的 STATE 添加温度及材料常量。两者共用相同的量纲与存储约定。
/// @param[in,out] c 接收声明，不分配物理数组。displaced 为真时点相热容与点密度分别注册。
inline void thermalState(System::SystemContribution& c,const FDM::ImmiscibleInput& phases,bool displaced) {
    using namespace System;
    const auto& input=phases.thermal.value();
    StateSymbol t;
    t.id=t.name=t.storageKey="T";
    t.role=StateRole::Transported;t.signature=kelvin();
    t.storageBinding=StorageBinding::NamedDistributed;
    t.initializationRequired=t.boundaryRequired=true;t.restartEligible=false;
    c.addState(std::move(t));
    const auto constant=[&](const char* id,Math::Signature units,double value) {
        StateSymbol s;
        s.id=s.name=id;s.signature=units;s.constantValue=value;s.role=StateRole::Derived;
        s.runtimeStorageRequired=s.outputEligible=s.initializationRequired=s.boundaryRequired=s.restartEligible=false;
        c.addState(std::move(s));
    };
    constant("liquidVolumetricCapacity",capacity(),phases.liquid.rho*input.heatCapacity.liquid);
    constant("gasVolumetricCapacity",capacity(),phases.gas.rho*input.heatCapacity.gas);
    if(input.conductivity) {
        constant("liquidConductivity",conduction(),input.conductivity->liquid);
        constant("gasConductivity",conduction(),input.conductivity->gas);
    }
    if(displaced) {
        constant("particleSpecificHeat",Math::signature(0,{0,2,-2,-1,0,0,0}),input.heatCapacity.dispersed.value());
        if(input.conductivity)constant("particleConductivity",conduction(),input.conductivity->dispersed.value());
    }
}

/// @brief 生成一次显热方程预制。用户更新 WHAT 后，由编译器确定最终热源。
inline System::SystemContribution equations(const FDM::ImmiscibleInput& phases,const std::optional<Expr>& pointFlux) {
    const auto& input=phases.thermal.value();
    System::SystemContribution c;
    c.recordContribution("model.thermal","shared temperature in K, phase heat capacities and conservative sensible heat");
    thermalState(c,phases,pointFlux.has_value());
    if(pointFlux) {
        c.addClosure("local thermal equilibrium: point occupancy stores heat, oriented particle sweeps advect it",
                     {"heatTransport","particleOccupancy"},{"particleFraction","particleDensity","particleSpecificHeat","T"});
    }
    c.addEquation(balance(input.conductivity.has_value(),input.jouleHeating,pointFlux));
    return c;
}
} // namespace SF::Physics::Thermal
