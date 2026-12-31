#pragma once
/// @file SF_interfaceProperties.h
/// @brief 由材料常量和相分数构成的单元代数关系，给载流体和电荷操作提供同一套 WHAT/STATE。
#include "core/config/types/SF_immiscible.h"
#include "core/system/SF_systemContribution.h"
#include "methods/math/SF_phaseMixture.h"
#include "models/physics/SF_strainRate.h"
#include <algorithm>

namespace SF::Physics::InterfaceProperties {
using Expr=System::FormulaExpr;
using System::SystemContribution;

/// @brief 登记只读材料常量，返回指向该声明的带量纲符号。常量不占用格场、初边值或重启列。
inline Expr material(SystemContribution& c,std::string id,Math::Signature units,double value) {
    System::StateSymbol s;
    s.id=s.name=std::move(id);
    s.signature=units;
    s.constantValue=value;
    s.role=System::StateRole::Derived;
    s.runtimeStorageRequired=s.outputEligible=s.initializationRequired=s.boundaryRequired=s.restartEligible=false;
    const auto symbol=s.expression();
    c.addState(std::move(s));
    return symbol;
}

/// @brief 格心代数关系只物化一次。直接从右式收集依赖，使公式和 STATE 不会遗漏不同的组分。
/// @param[in] support 数值方法另需的同代几何量。与右式中的符号去重，不改写连续关系。
/// @return 可在同一模型的下一条关系中复用的输出符号，不在这里写场或注册新时间步。
inline Expr cellRelation(SystemContribution& c,const char* equation,const char* output,Expr rhs,
                         const std::vector<std::string>& support={}) {
    using namespace System;
    StateSymbol s;
    s.id=s.name=s.storageKey=output;
    s.signature=rhs.signature();
    s.shape=s.signature.rank?ValueShape::Vector:ValueShape::Scalar;
    s.components=s.signature.rank?s.signature.extent:1;
    s.storageBinding=StorageBinding::NamedDistributed;
    s.initializationRequired=s.boundaryRequired=s.restartEligible=false;
    s.role=StateRole::Derived;
    s.evaluation=StateEvaluation::Materialized;
    const auto collect=[&](const auto& self,const Expr& e)->void {
        if(e.kind()==Expr::Kind::Symbol &&
           std::find(s.dependencies.begin(),s.dependencies.end(),e.name())==s.dependencies.end())
            s.dependencies.push_back(e.name());
        for(const auto& child:e.arguments())self(self,child);
    };
    collect(collect,rhs);
    for(const auto& id:support)
        if(std::find(s.dependencies.begin(),s.dependencies.end(),id)==s.dependencies.end())s.dependencies.push_back(id);
    const auto lhs=s.expression();
    c.addState(std::move(s));
    c.addEquation({equation,lhs,std::move(rhs)});
    return lhs;
}

/// @brief 液气密度按总体积加和，点质量由 DPM 单独记账。黏度只描述连续载体。
/// @param[in] displaced 为真时排液体积不携带载液质量；当前排液限定在纯液支撑。
/// @param[in,out] c 接收数学式与恒定材料参数。旧、候选、接受态的选择由调用方的 HOW 确定。
inline void carrier(SystemContribution& c,const FDM::ImmiscibleInput& input,bool displaced) {
    using Math::Op;
    const auto density=Math::signature(0,{1,-3,0,0,0,0,0});
    const auto viscosity=Math::signature(0,{1,-1,-1,0,0,0,0});
    const auto frequency=Math::signature(0,{0,0,-1,0,0,0,0});
    const auto u=Expr::symbol("U",Math::signature(1,{0,1,-1,0,0,0,0}));
    const auto a=Expr::symbol("alpha",Math::signature(0,{}));
    const auto one=Expr::constantValue(1.);
    const auto liquid=material(c,"liquidDensity",density,input.liquid.rho);
    const auto gas=material(c,"gasDensity",density,input.gas.rho);
    const auto rho=cellRelation(c,"carrierDensity","rho",displaced?
        Math::phaseBlend(one,a,liquid,gas,Expr::symbol("particleFraction",a.signature())):
        Math::phaseBlend(one,a,liquid,gas));
    if(input.usesShearRate()) {
        // 用完整对称部分。去迹会改变尚未满足无散约束的试算速度对应的剪切率。
        cellRelation(c,"strainRateMagnitude","shearRate",Physics::strainMagnitude(u));
    }
    const auto phase=[&](const std::string& id,const FDM::ImmiscibleInput::Material& m) {
        const auto mu=material(c,id+"ReferenceViscosity",viscosity,m.mu);
        if(!m.variable())return mu;
        const auto rate=material(c,id+"TransitionRate",frequency,m.rheology->transitionRate);
        const auto x=Expr::symbol("shearRate",frequency)/rate;
        return mu*Expr::power(one+Expr::power(x,2.),.5*(m.rheology->index-1.));
    };
    const auto muL=phase("liquid",input.liquid);
    const auto muG=phase("gas",input.gas);
    cellRelation(c,"carrierViscosity","mu",Math::phaseBlend(one,a,muL,muG));
    cellRelation(c,"carrierMomentumDensity","rhoU",rho*u);
}

} // namespace SF::Physics::InterfaceProperties
