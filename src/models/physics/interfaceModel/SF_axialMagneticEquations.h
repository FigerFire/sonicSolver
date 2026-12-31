#pragma once
/// @file SF_axialMagneticEquations.h
/// @brief 轴向欧姆电流驱动的截面磁静力约束，向已有动量方程追加载流力密度。
#include "core/config/types/SF_axialMagnetics.h"
#include "SF_electromagneticStates.h"

namespace SF::Physics::AxialMagnetics {
using Expr=System::FormulaExpr;
using Math::Op;
inline Math::Signature potentialUnits(){return Math::signature(0,{1,1,-2,0,0,-1,0});}
inline Math::Signature permeabilityUnits(){return Math::signature(0,{1,1,-2,0,0,-2,0});}
inline Math::Signature fieldUnits(){return Math::signature(0,{1,1,-3,0,0,-1,0});}
inline Math::Signature inductionUnits(){return Math::signature(1,{1,0,-2,0,0,-1,0});}

/// @brief 以有量纲的两个零补成纯轴向三分量。输入是标量场，不引入额外面内自由度。
inline Expr axialVector(const Expr& z) {
    const auto zero=Expr::zeroLike(z);
    return Expr::op(Op::Vector,{zero,zero,z});
}

/// @return 截面上的安培定律。左端是面通量 −∇A_z/μ 的散度，右端是轴向体电流密度 [A/m²]。
inline System::Equation balance() {
    const auto a=Expr::symbol("magneticPotentialZ",potentialUnits());
    const auto mu=Expr::symbol("magneticPermeability",permeabilityUnits());
    const auto sigma=Expr::symbol("electricalConductivity",Electromagnetics::conductivityUnits());
    const auto ez=Expr::symbol("electricFieldZ",fieldUnits());
    return {"axialAmpere",-Expr::op(Op::Div,{Expr::op(Op::Grad,{a})/mu}),sigma*ez};
}

/// @return 三维叉积 [N/m³]。纯轴向 J 和纯平面 B 的叉积没有遗漏的 z 动量。
inline Expr force() {
    return Expr::op(Op::Cross,{Expr::symbol("currentDensity",Electromagnetics::currentUnits()),
                               Expr::symbol("magneticInduction",inductionUnits())});
}

/// @return J=(0,0,σ E_z)。源与输出均取自同一安培方程右端。
inline System::Equation current() {
    return {"axialCurrent",Expr::symbol("currentDensity",Electromagnetics::currentUnits()),axialVector(balance().rhs)};
}
/// @return 轴向工作 J·E [W/m³]。绝缘处电流为零，不用电导率做分母。
inline System::Equation dissipation() {
    return {"axialDissipation",Expr::symbol("jouleHeating",Math::signature(0,{1,-1,-3,0,0,0,0})),
            Expr::op(Op::Dot,{Expr::symbol("currentDensity",Electromagnetics::currentUnits()),
                     axialVector(Expr::symbol("electricFieldZ",fieldUnits()))})};
}
/// @return B = curl(0,0,Az)，x 分量取正 y 导数，y 分量取负 x 导数。
inline System::Equation induction() {
    return {"axialInduction",Expr::symbol("magneticInduction",inductionUnits()),
            Expr::op(Op::Curl,{axialVector(Expr::symbol("magneticPotentialZ",potentialUnits()))})};
}
/// @return 与动量方程同一份 J × B。
inline System::Equation lorentz() {
    return {"axialForce",Expr::symbol("lorentzForce",Math::signature(1,{1,-2,-2,0,0,0,0})),force()};
}

/// @brief 组合期登记一个代数未知量及其端点闭合。焦耳热是否进入热方程由热模型选择。
inline System::SystemContribution equations(const FDM::AxialMagneticsInput& input) {
    using namespace System;
    using Electromagnetics::addField;
    SystemContribution c;
    c.recordContribution("model.axialMagnetics","axial Ohmic current, planar magnetostatic self-field");
    const auto constant=[&](const char* id,Math::Signature units,double value) {
        StateSymbol s;
        s.id=s.name=id;s.signature=units;s.constantValue=value;s.role=StateRole::Derived;
        s.runtimeStorageRequired=s.outputEligible=s.initializationRequired=s.boundaryRequired=s.restartEligible=false;
        c.addState(std::move(s));
    };
    constant("electricFieldZ",fieldUnits(),input.electricFieldZ);
    constant("magneticPermeability",permeabilityUnits(),input.permeability);
    addField(c,"magneticPotentialZ",potentialUnits());
    Electromagnetics::conductivity(c,input.liquid,input.gas,input.dispersed);
    addField(c,"currentDensity",Electromagnetics::currentUnits(),{"electricalConductivity","electricFieldZ"});
    addField(c,"magneticInduction",inductionUnits(),{"magneticPotentialZ","magneticPermeability"});
    addField(c,"lorentzForce",Math::signature(1,{1,-2,-2,0,0,0,0}),{"currentDensity","magneticInduction"});
    addField(c,"jouleHeating",Math::signature(0,{1,-1,-3,0,0,0,0}),{"currentDensity","electricFieldZ"});
    c.addEquation(balance());
    c.appendTerm("momentum",force());
    c.addConstraint({"C_AXIAL_AMPERE","magnetostatic Ampere balance","-div(grad(Az)/mu) = Jz",
                     "magneticPotentialZ",{},{"axialAmpere"}});
    c.addEquation(current());
    c.addEquation(dissipation());
    c.addEquation(induction());
    c.addEquation(lorentz());
    c.addClosure("old J cross B acts on the carrier before pressure projection",{"axialForce","momentum"},
                 {"currentDensity","magneticInduction"},{"lorentzForce"});
    return c;
}
} // namespace SF::Physics::AxialMagnetics
