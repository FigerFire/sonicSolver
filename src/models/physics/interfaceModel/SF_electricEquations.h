#pragma once
/// @file SF_electricEquations.h
/// @brief 声明电流连续性及其下游约束。给定导体可选自场或焦耳导热，载流体向动量追加 J × B。
#include "core/config/types/SF_electric.h"
#include "SF_electromagneticStates.h"
#include "SF_electrodeEquations.h"
#include "core/system/SF_how.h"

namespace SF::Physics::Electric {
using Expr=System::FormulaExpr;
using Math::Op;
using Electromagnetics::conductivityUnits;
using Electromagnetics::currentUnits;
inline Math::Signature tesla(){return Math::signature(0,{1,0,-2,0,0,-1,0});}
inline Math::Signature jouleUnits(){return Math::signature(0,{1,-1,-3,0,0,0,0});}
inline Math::Signature kelvin(){return Math::signature(0,{0,0,0,1,0,0,0});}
inline Math::Signature thermalConductivity(){return Math::signature(0,{1,1,-3,-1,0,0,0});}

/// @return 三维矢量 B [T] 或标量 Bz 对应的矢量 (0,0,Bz)，用于三分量叉积。
/// @param[in] total 外加场与同代安培自场相加，适用于三维流体。
inline Expr magneticField(bool spatial,bool total) {
    if(spatial) {
        const auto units=Math::signature(1,{1,0,-2,0,0,-1,0});
        const auto b=Expr::symbol("magneticInduction",units);
        return total?b+Expr::symbol("selfMagneticInduction",units):b;
    }
    const Math::OperatorRule axial{"axialZ",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=1)throw std::invalid_argument("An axial magnetic field requires one scalar flux density");
        Math::requireCompatible(args[0],tesla(),"axial magnetic flux density");
        return Math::signature(1,{1,0,-2,0,0,-1,0});
    }};
    return Expr::op(axial,{Expr::symbol("magneticZ",tesla())});
}
/// @return 连续欧姆电流密度 [A/m²]。电荷守恒与面迹共用此式，不能从格心平均值反推规范面。
/// @param[in] motional 仅有动生电压时，速度和磁感应强度才进入电流方程。
/// @param[in] prescribed 三维固定导体使用给定的矢量速度和磁感应强度。平面动量使用载流速度和轴向磁场。
/// @param[in] paired 流体从投影后的相对两张面还原速度，此时载流速度是派生场 electricVelocity。
/// @param[in] spatial 三维电流使用完整矢量 B，平面使用标量 Bz。
/// @param[in] total 当欧姆定律含速度时，显式声明同代自场依赖。
inline Expr ohm(bool motional,bool prescribed,bool paired,bool spatial,bool total) {
    auto field=-Expr::op(Op::Grad,{Expr::symbol("electricPotential",potentialUnits())});
    if(motional) {
        const auto u=Expr::symbol(prescribed || paired?"electricVelocity":"U",Math::signature(1,{0,1,-1,0,0,0,0}));
        const auto b=magneticField(spatial,total);
        field=field+Expr::op(Op::Cross,{u,b});
    }
    return Expr::symbol("electricalConductivity",conductivityUnits())*field;
}

/// @return 电势的体积分约束 div(J)=0。电荷投影直接对同一欧姆电流取有向面差。
inline System::Equation continuity(bool motional,bool prescribed,bool paired,bool spatial,bool total=false) {
    return {"currentContinuity",Expr::op(Op::Div,{ohm(motional,prescribed,paired,spatial,total)}),Expr::constantValue(0)};
}

/// @brief 数学上的有向分量与重组。各轴分量仍在对应的面或棱上，只有显式的均值运算才移到格心。
inline Math::Signature directedComponent(const std::vector<Math::Signature>& args) {
    if(args.size()!=1 || args[0].rank!=1 || args[0].extent!=3 || args[0].tupleSize)
        throw std::invalid_argument("Oriented trace requires one Cartesian vector");
    auto result=args[0];result.rank=0;return result;
}
inline Math::Signature directedVector(const std::vector<Math::Signature>& args) {
    if(args.size()!=1 || args[0].rank || args[0].tupleSize)
        throw std::invalid_argument("Reconstructing Cartesian components needs a directed scalar");
    auto result=args[0];result.rank=1;return result;
}
inline Expr axisTrace(const Expr& field) {
    return Expr::op(Math::OperatorRule{"positiveAxisTrace",directedComponent},{field});
}
inline Expr fromTraces(const Expr& trace) {
    return Expr::op(Math::OperatorRule{"vectorFromNormalTraces",directedVector},{trace});
}

/// @return J_f = J · e_d。取规范面的正轴迹，边界给定的法流优先作为该迹的边界条件。
inline System::Equation faceLaw(bool motional,bool prescribed,bool paired,bool spatial,bool total=false) {
    return {"ohmicCurrent",orientedCurrent(),axisTrace(ohm(motional,prescribed,paired,spatial,total))};
}

/// @return 每个正交分量在单元内的体积均值 [A/m²]。离散方法决定如何积分。
inline System::Equation currentMoment() {
    const Math::OperatorRule average{"vectorFromNormalMeans",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=1)throw std::invalid_argument("Cell current needs the oriented electric trace");
        Math::requireCompatible(args[0],orientedCurrent().signature(),"normal current");
        return currentUnits();
    }};
    return {"currentMoment",Expr::symbol("currentDensity",currentUnits()),Expr::op(average,{orientedCurrent()})};
}

/// @return 体焦耳热为各向 J_d E'_d 的体平均之和 [W/m³]。导电支撑上 E'_d = J_d/σ，
///          绝缘处只要求 J_d 为零，此积为零，不对绝缘区电场作延拓。
inline System::Equation dissipation() {
    const Math::OperatorRule field{"fieldOnConductor",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=2)throw std::invalid_argument("Resistive field needs current and conductivity");
        Math::requireCompatible(args[0],orientedCurrent().signature(),"normal current");
        Math::requireCompatible(args[1],conductivityUnits(),"electric conductivity");
        return Math::resultSignature(Op::Divide,args);
    }};
    const Math::OperatorRule sum{"sumOfNormalMeans",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=1)throw std::invalid_argument("Joule power density needs the work of normal currents");
        Math::requireCompatible(args[0],jouleUnits(),"normal Joule power density");
        return jouleUnits();
    }};
    const auto j=orientedCurrent(),sigma=Expr::symbol("electricalConductivity",conductivityUnits());
    return {"bulkDissipation",Expr::symbol("jouleHeating",jouleUnits()),Expr::op(sum,{Expr::op(field,{j,sigma})*j})};
}
/// @brief 面磁矢势和棱磁感应强度是同一次安培求解中的工作量，只由既有磁场工作区持有。
inline Expr vectorPotential() {
    return Expr::symbol("magneticVectorPotential",Math::signature(1,{1,1,-2,0,0,-1,0}));
}
inline Expr permeability() {
    return Expr::symbol("magneticPermeability",Math::signature(0,{1,1,-2,0,0,-2,0}));
}
inline Expr facePotential() {
    return Expr::symbol("orientedMagneticPotential",Math::signature(0,{1,1,-2,0,0,-1,0}));
}
inline Expr edgeInduction() {
    return Expr::symbol("edgeInduction",tesla());
}
inline Expr meanInduction() {
    return Expr::symbol("selfMagneticInduction",Math::signature(1,{1,0,-2,0,0,-1,0}));
}

/// @return -∇·(∇A/μ)=J 的分量式。右端保留两个面迹，单独的格心电流缺少奇对称分量。
inline System::Equation vectorAmpere() {
    return {"vectorAmpere",-Expr::op(Op::Div,{Expr::op(Op::Grad,{vectorPotential()})/permeability()}),
            fromTraces(orientedCurrent())};
}
/// @return 各分量求解得到的正轴面迹。在输出均值前取迹，不能从均值反演。
inline System::Equation magneticTrace() {
    return {"magneticTrace",facePotential(),axisTrace(vectorPotential())};
}
/// @return 棱上的切向分量 t · curl(A)，由围绕该棱的规范面势求得。
inline System::Equation magneticCurl() {
    return {"magneticCurl",edgeInduction(),Expr::op(Math::OperatorRule{"positiveTangentTrace",directedComponent},
            {Expr::op(Op::Curl,{fromTraces(facePotential())})})};
}
/// @return 各向棱分量的一阶矩 [T]，供自场力、选用的动生电压和输出使用。
inline System::Equation inductionMoment() {
    return {"inductionMoment",meanInduction(),Expr::op(Math::OperatorRule{"vectorFromEdgeMeans",directedVector},
            {edgeInduction()})};
}
/// @return J 的格心平均与自场一阶矩之叉积 [N/m³]。
inline System::Equation selfForce() {
    return {"selfForce",Expr::symbol("selfLorentzForce",Math::signature(1,{1,-2,-2,0,0,0,0})),
            Expr::op(Op::Cross,{Expr::symbol("currentDensity",currentUnits()),meanInduction()})};
}
/// @return 常磁导率自场能量密度 [J/m³]。对各向磁场的二阶矩求和，避免把一阶矩的平方当作平均能。
inline System::Equation selfEnergy() {
    const auto b=edgeInduction();
    const auto energy=Expr::symbol("magneticEnergyDensity",Math::signature(0,{1,-1,-2,0,0,0,0}));
    const Math::OperatorRule sum{"sumOfEdgeMeans",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=1)throw std::invalid_argument("Magnetic energy density needs one scalar contribution per edge");
        Math::requireCompatible(args[0],Math::signature(0,{1,-1,-2,0,0,0,0}),"magnetic energy density");
        return args[0];
    }};
    return {"selfEnergy",energy,Expr::op(sum,{(Expr::constantValue(.5)*(b/permeability()))*b})};
}

/// @return 导体内的稳态傅里叶导热。体源 [W/m³] 只读电荷方程发布的半格耗散。
inline System::Equation jouleConduction() {
    const auto t=Expr::symbol("T",kelvin());
    const auto k=Expr::symbol("thermalConductivity",thermalConductivity());
    return {"jouleConduction",-Expr::op(Op::Div,{k*Expr::op(Op::Grad,{t})}),Expr::symbol("jouleHeating",jouleUnits())};
}

/// @return Fourier 热流密度 [W/m²]。稳态导热的矩阵与输出使用同一份有向热流。
inline System::Equation fourierFlux() {
    const auto t=Expr::symbol("T",kelvin()),k=Expr::symbol("thermalConductivity",thermalConductivity());
    return {"fourierFlux",Expr::symbol("heatFlux",Math::signature(1,{1,0,-3,0,0,0,0})),
            -k*Expr::op(Op::Grad,{t})};
}

/// @return 载流动量方程单位总体积的力 [N/m³]。格心 J 来自相对两张规范面的半格积分。
inline Expr force(bool spatial,bool total=false) {
    return Expr::op(Op::Cross,{Expr::symbol("currentDensity",currentUnits()),magneticField(spatial,total)});
}

/// @return 与动量方程中显式力使用相同的 J × B，固定导体也可独立输出该体力密度。
inline System::Equation lorentz(bool spatial,bool total=false) {
    return {"electricForce",Expr::symbol("lorentzForce",Math::signature(1,{1,-2,-2,0,0,0,0})),force(spatial,total)};
}

/// @brief 由 SI 常量和物理格心坐标构造外场等式。平面均匀 Bz 直接作为全域只读标量。
/// @param[in,out] c 接收常量、网格坐标的只读数学引用及电荷操作实际求值的格心关系。
/// @param[in] input 已解析的导体或流动载体。两者互斥。自场由安培方程另行求解。
/// @details 坐标从网格借用，不注册第二份坐标数组。仿射项按 x、y、z 顺序累加，
///          格心离散仍由现有逐项融合乘加实现。没有流体速度时才可给定电学载流速度。
inline void imposedFields(System::SystemContribution& c,const FDM::ElectricInput& input) {
    using namespace InterfaceProperties;
    const auto uniform=[&](const std::string& prefix,Math::Signature units,const std::array<double,3>& v) {
        return Expr::op(Op::Vector,{material(c,prefix+"X",units,v[0]),material(c,prefix+"Y",units,v[1]),
                                    material(c,prefix+"Z",units,v[2])});
    };
    const auto affine=[&](const std::string& prefix,Math::Signature units,Math::Signature slope,
                           double origin,const auto& gradient) {
        auto value=material(c,prefix+"Origin",units,origin);
        for(std::size_t d=0;d<gradient.size();++d) {
            const char axis="XYZ"[d];
            System::StateSymbol x;
            x.id=x.name=std::string("cellCentre")+axis;
            x.signature=Math::signature(0,{0,1,0,0,0,0,0});
            x.role=System::StateRole::Derived;
            x.runtimeStorageRequired=x.outputEligible=x.initializationRequired=x.boundaryRequired=x.restartEligible=false;
            value=value+material(c,prefix+"Gradient"+axis,slope,gradient[d])*x.expression();
            c.addState(std::move(x));
        }
        return value;
    };
    if(const auto& model=input.conductor) {
        cellRelation(c,"prescribedConductivity","electricalConductivity",
            affine("conductivity",conductivityUnits(),Math::signature(0,{-1,-4,3,0,0,2,0}),
                   model->conductivity,model->conductivityGradient));
        if(input.law==FDM::ElectricInput::Law::Inductionless)
            cellRelation(c,"prescribedVelocity","electricVelocity",
                uniform("imposedVelocity",Math::signature(0,{0,1,-1,0,0,0,0}),model->velocity));
    }
    if(input.conductor || input.spatialField) {
        const auto& b=input.conductor?input.conductor->magneticField:*input.spatialField;
        cellRelation(c,"imposedInduction","magneticInduction",uniform("imposedMagnetic",tesla(),b));
    } else if(input.magneticZGradient) {
        cellRelation(c,"imposedInduction","magneticZ",
            affine("magneticZ",tesla(),Math::signature(0,{1,-1,-2,0,0,-1,0}),input.magneticZ,*input.magneticZGradient));
    } else material(c,"magneticZ",tesla(),input.magneticZ);
}

/// @brief 一份电流约束及其派生场。无独立时钟，电势初值仅作为第一次迭代初猜。
inline System::SystemContribution equations(const FDM::ElectricInput& input) {
    using namespace System;
    const bool motional=input.law==FDM::ElectricInput::Law::Inductionless;
    const bool paired=input.carrierVelocity==FDM::ElectricInput::Velocity::OppositeFaces;
    SystemContribution c;
    using Electromagnetics::addField;
    addField(c,"electricPotential",potentialUnits());
    const bool spatial=input.spatialField.has_value();
    const bool total=input.totalField();
    const bool prescribed=input.conductor.has_value();
    c.addEquation(continuity(motional,prescribed,paired,spatial || prescribed,total));
    c.addEquation(faceLaw(motional,prescribed,paired,spatial || prescribed,total));
    c.addEquation(currentMoment());
    c.addEquation(dissipation());
    c.addEquation(lorentz(spatial || prescribed,total));
    c.addConstraint({"C_CURRENT_CONTINUITY","steady electric current","div(J) = 0","electricPotential",{},{"currentContinuity"}});
    imposedFields(c,input);
    std::vector<std::string> drivers{"electricPotential","electricalConductivity"};
    const auto material=[&](const char* name,Math::Signature units,double value) {
        StateSymbol s;
        s.id=s.name=name;
        s.signature=units;
        s.constantValue=value;
        s.role=StateRole::Derived;
        s.runtimeStorageRequired=s.outputEligible=s.initializationRequired=s.boundaryRequired=s.restartEligible=false;
        c.addState(std::move(s));
    };
    const auto appendSelf=[&] {
        if(const auto& self=input.selfField) {
            c.recordContribution("model.electromagnetics.selfField","steady Coulomb gauge self-field from the three oriented face currents");
            material("magneticPermeability",Math::signature(0,{1,1,-2,0,0,-2,0}),self->permeability);
            addField(c,"magneticVectorPotential",Math::signature(1,{1,1,-2,0,0,-1,0}));
            faceScalar(c,facePotential(),std::nullopt,{vectorPotential().name()});
            StateSymbol edge;
            edge.id=edge.name=edgeInduction().name();
            edge.signature=edgeInduction().signature();
            edge.location=VariableLocation::EulerianEdge;
            edge.ownership=OwnershipKind::CanonicalEdge;
            edge.role=StateRole::Derived;
            edge.dependencies={facePotential().name()};
            edge.runtimeStorageRequired=edge.outputEligible=edge.initializationRequired=
                edge.boundaryRequired=edge.restartEligible=false;
            c.addState(std::move(edge));
            // 发布版本仍以物理势为根。棱及面工作量的寿命短于发布的均值场。
            addField(c,"selfMagneticInduction",meanInduction().signature(),{"magneticVectorPotential"});
            addField(c,"selfLorentzForce",Math::signature(1,{1,-2,-2,0,0,0,0}),{"currentDensity","selfMagneticInduction"});
            addField(c,"magneticEnergyDensity",Math::signature(0,{1,-1,-2,0,0,0,0}),{"magneticVectorPotential","magneticPermeability"});
            c.addEquation(vectorAmpere());
            c.addConstraint({"C_VECTOR_AMPERE","magnetostatic Ampere balance","-div(grad(A)/mu) = J, div(A) = 0 for solenoidal J",
                             "magneticVectorPotential",{},{"vectorAmpere"}});
            c.addEquation(magneticTrace());
            c.addEquation(magneticCurl());
            c.addEquation(inductionMoment());
            c.addEquation(selfForce());
            c.addEquation(selfEnergy());
            if(input.conductor) {
                c.addExecution(How::call({"vectorAmpere",{"magneticVectorPotential"}},20,{OriginKind::Model,"electromagnetics.selfField"}));
                c.bindNumerics({"vectorAmpere","StaggeredAmpere"});
            }
        }
    };
    if(input.conductor) {
        c.recordContribution("model.electromagnetics",motional?
            "inductionless conduction with prescribed velocity and magnetic field":"static conductor in a prescribed magnetic field");
        if(motional)drivers.insert(drivers.end(),{"electricVelocity","magneticInduction"});
        addField(c,"currentDensity",currentUnits(),drivers);
        addField(c,"jouleHeating",jouleUnits(),drivers);
        addField(c,"lorentzForce",Math::signature(1,{1,-2,-2,0,0,0,0}),{"currentDensity","magneticInduction"});
        electricContacts(c,input,drivers);
        c.addExecution(How::call({"currentContinuity",{"electricPotential"}},10,{OriginKind::Model,"electromagnetics"}));
        c.bindNumerics({"currentContinuity","HarmonicCurrent"});
        appendSelf();
        if(const auto& heat=input.conductor->heatConduction) {
            c.recordContribution("model.electromagnetics.heatConduction","steady heat conduction driven by bulk Joule power only");
            material("thermalConductivity",thermalConductivity(),heat->thermalConductivity);
            addField(c,"T",kelvin());
            addField(c,"heatFlux",Math::signature(1,{1,0,-3,0,0,0,0}),{"T","thermalConductivity"});
            c.addEquation(jouleConduction());
            c.addConstraint({"C_JOULE_CONDUCTION","steady conductor temperature","-div(k grad(T)) = jouleHeating",
                             "T",{},{"jouleConduction"}});
            c.addEquation(fourierFlux());
            c.addExecution(How::call({"jouleConduction",{"T"}},30,{OriginKind::Model,"electromagnetics.heatConduction"}));
            c.bindNumerics({"jouleConduction","HalfCellConduction"});
        }
        return c;
    }
    const char* magnetic=spatial?"magneticInduction":"magneticZ";
    c.recordContribution("model.electromagnetics",std::string(motional?
        "inductionless current with motional EMF, imposed ":"electrostatic conduction, imposed ")+(spatial?"vector B":"Bz"));
    Electromagnetics::conductivity(c,input.liquid,input.gas,input.dispersed);
    if(paired) {
        std::vector<std::string> sources{"U","p"};
        if(input.dispersed)sources.push_back("particleFraction");
        addField(c,"electricVelocity",Math::signature(1,{0,1,-1,0,0,0,0}),sources);
        c.addClosure(motional?"velocity for EMF and Lorentz power from opposite projected intrinsic faces":
                              "velocity for Lorentz power only from opposite projected intrinsic faces",
                     {"continuity","currentContinuity"},sources,{"electricVelocity"});
    }
    if(motional)drivers.insert(drivers.end(),{paired?"electricVelocity":"U",magnetic});
    std::vector<std::string> forceInputs{"currentDensity",magnetic};
    if(total) {
        forceInputs.push_back("selfMagneticInduction");
        if(motional)drivers.push_back("selfMagneticInduction");
    }
    addField(c,"currentDensity",currentUnits(),drivers);
    addField(c,"lorentzForce",Math::signature(1,{1,-2,-2,0,0,0,0}),forceInputs);
    addField(c,"jouleHeating",jouleUnits(),drivers);
    appendSelf();
    c.appendTerm("momentum",force(spatial,total));
    if(input.insulatingPhase())c.addClosure(
        input.weightedReference()?
        "sigma = 0 blocks incident currents. Insulators use the datum. Pin each floating conductor by explicit reference or maximum unconstrained diagonal then lowest cell":
        "sigma = 0 blocks incident currents. Insulators use the datum. Pin each floating conductor by explicit reference or lowest cell",
        {"currentContinuity"},{"electricalConductivity"});
    electricContacts(c,input,drivers);
    c.addClosure(total?(paired?"old J cross (B_imposed + B_self) applied by opposite face impulse":
                                 "old J cross (B_imposed + B_self) applied as a cell impulse"):
        spatial && !paired?"old J cross B applied as a cell impulse before interpolating provisional face velocity":
        "J cross B acts on carrier, old force applied as a pressure-compatible face impulse",
        {"electricForce","momentum"},forceInputs,{"lorentzForce"});
    return c;
}
} // namespace SF::Physics::Electric
