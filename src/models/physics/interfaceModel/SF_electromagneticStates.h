#pragma once
/// @file SF_electromagneticStates.h
/// @brief 电势与轴向磁矢势两种闭合共用的物理量和分布式存储声明。
#include "core/system/SF_systemContribution.h"
#include "SF_interfaceProperties.h"

namespace SF::Physics::Electromagnetics {
inline Math::Signature conductivityUnits(){return Math::signature(0,{-1,-3,3,0,0,2,0});}
inline Math::Signature currentUnits(){return Math::signature(1,{0,-2,0,0,0,1,0});}

/// @brief 在组合期声明一个单元场。势需要初值和边界。闭合量可从输入场或材料、坐标等已给数据派生。
/// @param[in] inputs 已注册的依赖。无依赖时为需要初猜和边界的未知量。给定格心关系另由 cellRelation 登记。
inline void addField(System::SystemContribution& c,const char* name,Math::Signature units,
                     std::vector<std::string> inputs={}) {
    using namespace System;
    StateSymbol s;
    s.id=s.name=s.storageKey=name;s.signature=units;
    s.shape=units.rank?ValueShape::Vector:ValueShape::Scalar;
    s.components=units.rank?units.extent:1;
    s.storageBinding=StorageBinding::NamedDistributed;
    s.initializationRequired=s.boundaryRequired=inputs.empty();
    s.role=s.initializationRequired?StateRole::Algebraic:StateRole::Derived;
    s.restartEligible=false;
    if(!inputs.empty()) {s.evaluation=StateEvaluation::Materialized;s.dependencies=std::move(inputs);}
    c.addState(std::move(s));
}
/// @brief 电势与轴向磁矢势共用的格心电导率 [S/m]。散粒相存在时必须提供它的材料系数。
/// @param[in,out] c 接收分相常量和格心场的声明。面电导的半格串联仍归空间离散。
inline void conductivity(System::SystemContribution& c,double liquid,double gas,const std::optional<double>& dispersed) {
    using namespace InterfaceProperties;
    const auto units=conductivityUnits();
    const auto l=material(c,"liquidElectricalConductivity",units,liquid);
    const auto g=material(c,"gasElectricalConductivity",units,gas);
    const auto a=Expr::symbol("alpha",Math::signature(0,{}));
    const auto one=Expr::constantValue(1.);
    cellRelation(c,"phaseConductivity","electricalConductivity",dispersed?
        Math::phaseBlend(one,a,l,g,Expr::symbol("particleFraction",a.signature()),
                         material(c,"particleElectricalConductivity",units,*dispersed)):
        Math::phaseBlend(one,a,l,g));
}
} // namespace SF::Physics::Electromagnetics
