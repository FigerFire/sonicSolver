#pragma once
/// @file SF_particleEquations.h
/// @brief 点相运动方程与可选的稀相阻力反作用。流体动量源与点相加速度共用阻力表达式。
#include "core/config/types/SF_particles.h"
#include "core/system/SF_systemContribution.h"
#include "models/physics/gravity/SF_uniformGravity.h"
#include "methods/math/SF_phaseMixture.h"

namespace SF::Physics::Particles {
using Expr=System::FormulaExpr;
inline Math::Signature positionUnits() {return Math::signature(1,{0,1,0,0,0,0,0});}
inline Math::Signature velocityUnits() {return Math::signature(1,{0,1,-1,0,0,0,0});}
inline Math::Signature densityUnits() {return Math::signature(0,{1,-3,0,0,0,0,0});}
inline Math::Signature lengthUnits() {return Math::signature(0,{0,1,0,0,0,0,0});}

inline Expr position() {return Expr::symbol("particlePosition",positionUnits());}
inline Expr velocity() {return Expr::symbol("particleVelocity",velocityUnits());}
inline Expr carrier() {
    const Math::OperatorRule sample{"sampleVelocity",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=2)throw std::invalid_argument("Carrier velocity requires X and U");
        Math::requireCompatible(args[0],positionUnits(),"sample position");
        Math::requireCompatible(args[1],velocityUnits(),"carrier U");
        return velocityUnits();
    }};
    return Expr::op(sample,{position(),Expr::symbol("U",velocityUnits())});
}

/// @brief 质点使用独立速度；无惯性示踪点直接跟随位置处的流体。
inline System::Equation kinematics(bool inertial) {
    return {"particleMotion",Expr::op(Math::Op::Ddt,{position()}),inertial?velocity():carrier()};
}

/// @return 以实际位置处的插值支撑取样气率。此量无量纲，并非点占位或扣除排液后的格心密度。
inline Expr sampledFraction() {
    const Math::OperatorRule sample{"sampleGasFraction",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=2)throw std::invalid_argument("Particle sampling requires X and alpha");
        Math::requireCompatible(args[0],positionUnits(),"sample position");
        Math::requireCompatible(args[1],Math::signature(0,{}),"gas fraction");
        return Math::signature(0,{});
    }};
    return Expr::op(sample,{position(),Expr::symbol("alpha",Math::signature(0,{}))});
}
/// @return 点处本征流体密度 [kg/m³]。液相和气相参数与连续相共用同一份 STATE。
inline Expr carrierDensity() {
    return Math::phaseBlend(Expr::constantValue(1.),sampledFraction(),
        Expr::symbol("liquidDensity",densityUnits()),Expr::symbol("gasDensity",densityUnits()));
}
/// @return 点处牛顿黏度 [Pa s]，惯性球目前不支持剪切相关黏度。
inline Expr carrierViscosity() {
    const auto units=Math::signature(0,{1,-1,-1,0,0,0,0});
    return Math::phaseBlend(Expr::constantValue(1.),sampledFraction(),
        Expr::symbol("liquidReferenceViscosity",units),Expr::symbol("gasReferenceViscosity",units));
}

/// @brief 小球阻力加速度。双向选项从此表达式生成载流体所受反力。
inline Expr drag(bool finiteRe) {
    const auto diameter=Expr::symbol("particleDiameter",lengthUnits());
    const auto density=Expr::symbol("particleDensity",densityUnits());
    const auto mu=carrierViscosity();
    const auto rate=Expr::constantValue(18)*mu/(density*diameter*diameter);
    const auto slip=carrier()-velocity();
    if(!finiteRe)return rate*slip;
    const Math::OperatorRule norm{"slipSpeed",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=1)throw std::invalid_argument("Particle slip norm needs one velocity difference");
        Math::requireCompatible(args[0],velocityUnits(),"particle slip vector");
        return Math::signature(0,{0,1,-1,0,0,0,0});
    }};
    const Math::OperatorRule correction{"schillerNaumann",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=1)throw std::invalid_argument("Schiller-Naumann requires one slip Reynolds number");
        Math::requireCompatible(args[0],Math::signature(0,{}),"particle Reynolds number");
        return Math::signature(0,{});
    }};
    const auto re=Expr::op(norm,{slip})*diameter*carrierDensity()/mu;
    return rate*Expr::op(correction,{re})*slip;
}

/// @return 每条记录代表的球体积。平面按单位跨距 [m²]，空间按实体 [m³]。
inline Expr representedVolume(bool spatial) {
    const auto d=Expr::symbol("particleDiameter",lengthUnits());
    const auto count=spatial?Expr::symbol("particlesPerParcel",Math::signature(0,{})):
        Expr::symbol("particlesPerMetre",Math::signature(0,{0,-1,0,0,0,0,0}));
    return count*Expr::constantValue(3.14159265358979323846/6.)*d*d*d;
}

/// @brief 同一形状函数的格心占位与面导数，核对空间量纲及依赖后给出实际算子签名。
template<int D,bool Rate>
inline Math::Signature depositUnits(const std::vector<Math::Signature>& args) {
    if(args.size()!=(Rate?3:2))throw std::invalid_argument("Point deposition requires position, represented volume and velocity for flux");
    Math::requireCompatible(args[0],positionUnits(),"sphere position");
    if(Rate)Math::requireCompatible(args[1],velocityUnits(),"sphere velocity");
    Math::requireCompatible(args.back(),Math::signature(0,{0,D,0,0,0,0,0}),"represented volume in carrier dimension");
    return Rate?velocityUnits():Math::signature(0,{});
}

/// @brief 格心占位约束 beta = sum B J(X)/V。B 与 V 的量纲要同时按相系统的空间维度确定。
inline System::Equation occupancy(bool spatial) {
    const Math::OperatorRule spread{"spreadParticleVolume",spatial?depositUnits<3,false>:depositUnits<2,false>};
    return {"particleOccupancy",Expr::symbol("particleFraction",Math::signature(0,{})),
            Expr::op(spread,{position(),representedVolume(spatial)})};
}

/// @brief 排液点仅能占据无欧拉气体的格。对同一几何时刻的气率和点占位施加无乘子互补条件。
/// @details 位于 [0,1] 内的两项必须至少有一项为零。离散检查按因子判零，不能让乘积下溢掩盖相交。
inline System::Equation exclusion() {
    const auto scalar=Math::signature(0,{});
    return {"particleExclusion",Expr::symbol("alpha",scalar)*Expr::symbol("particleFraction",scalar),
            Expr::constantValue(0.)};
}

/// @return 面上瞬时体积速度 j [m/s]。对同一占位基函数沿 V 求单侧时间导数并积分到面。
inline Expr volumeVelocity(bool spatial) {
    const Math::OperatorRule rate{"particleVolumeVelocity",spatial?depositUnits<3,true>:depositUnits<2,true>};
    return Expr::op(rate,{position(),velocity(),representedVolume(spatial)});
}

/// @brief 经插值转置分配反力。三维用球数和格体积，平面用每米球数和格面积。排液另传回浮力。
inline Expr reaction(bool displacement,bool spatial,bool finiteRe,bool gravity) {
    const auto d=Expr::symbol("particleDiameter",lengthUnits());
    const auto count=spatial?Expr::symbol("particlesPerParcel",Math::signature(0,{})):
        Expr::symbol("particlesPerMetre",Math::signature(0,{0,-1,0,0,0,0,0}));
    const auto density=Expr::symbol("particleDensity",densityUnits());
    const auto mass=count*density*Expr::constantValue(3.14159265358979323846/6.)*d*d*d;
    const Math::OperatorRule spread2{"spreadForcePerArea",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=2)throw std::invalid_argument("Drag reaction requires X and force per span");
        Math::requireCompatible(args[0],positionUnits(),"point position");
        Math::requireCompatible(args[1],Math::signature(1,{1,0,-2,0,0,0,0}),"point force per span");
        return Math::signature(1,{1,-2,-2,0,0,0,0});
    }};
    const Math::OperatorRule spread3{"spreadForcePerVolume",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=2)throw std::invalid_argument("Spatial drag reaction requires X and force");
        Math::requireCompatible(args[0],positionUnits(),"point position");
        Math::requireCompatible(args[1],Math::signature(1,{1,1,-2,0,0,0,0}),"point force");
        return Math::signature(1,{1,-2,-2,0,0,0,0});
    }};
    auto acceleration=drag(finiteRe);
    if(displacement && gravity)acceleration=acceleration-(carrierDensity()/density)*Gravity::uniformAcceleration();
    return Expr::op(spatial?spread3:spread2,{position(),-mass*acceleration});
}

/// @brief 等代表数、同材料的球接触后 D³ 相加，位置和速度取试算端点的质量平均。
/// @details 直径为存活 ID 的主结果。两条父记录在各自扫掠交付后才合并为一个规范实体。
inline System::Equation coalescence() {
    const auto d=Expr::symbol("particleDiameter",lengthUnits());
    const Math::OperatorRule merge{"binarySticking",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=3)throw std::invalid_argument("Binary sticking requires sphere positions, velocities and diameters");
        Math::requireCompatible(args[0],positionUnits(),"sphere position");
        Math::requireCompatible(args[1],velocityUnits(),"sphere velocity");
        Math::requireCompatible(args[2],lengthUnits(),"sphere diameter");
        return lengthUnits();
    }};
    return {"particleCoalescence",d,Expr::op(merge,{position(),velocity(),d})};
}

/// @brief 点相代表量必须与占位使用同一空间维数，平面用面积，三维用体积。
template<int D>
inline Math::Signature transferUnits(const std::vector<Math::Signature>& args) {
    if(args.size()!=6)throw std::invalid_argument("Gas handoff needs alpha, beta, U, X, V and represented gas volume");
    Math::requireCompatible(args[0],Math::signature(0,{}),"resolved gas");
    Math::requireCompatible(args[1],Math::signature(0,{}),"dispersed gas");
    Math::requireCompatible(args[2],velocityUnits(),"carrier velocity at gas handoff");
    Math::requireCompatible(args[3],positionUnits(),"gas point position");
    Math::requireCompatible(args[4],velocityUnits(),"gas point velocity");
    Math::requireCompatible(args[5],Math::signature(0,{0,D,0,0,0,0,0}),"gas volume in carrier dimension");
    return Math::signature(0,{});
}

/// @brief 端点气体交接约束。正号表示由点记录交还欧拉气体，负号表示用格心求积点接收。
/// @details 沉积交回逐格守恒。支撑圆盘交回和二次样条捕获还要计入液体等体积置换与动量转移。
/// HOW 选择预测或投影后的载流速度。交接瞬间守恒气体、液体和总线动量，交换场只记欧拉气量变化。
inline System::Equation gasTransfer(bool spatial) {
    const auto unit=Math::signature(0,{});
    const Math::OperatorRule change{"gasRepresentationChange",spatial?transferUnits<3>:transferUnits<2>};
    return {"particleGasTransfer",Expr::symbol("gasTransfer",unit),Expr::op(change,{
        Expr::symbol("alpha",unit),Expr::symbol("particleFraction",unit),Expr::symbol("U",velocityUnits()),
        position(),velocity(),representedVolume(spatial)})};
}

/// @brief dV/dt = 18 mu(X) f(Re) (U(X)-V)/(rhoP D²) + (1-rho(X)/rhoP)g。
/// @param[in] finiteRe 选择分段阻力修正，关闭时 f 恒为 1。
/// @param[in] fluidInertia 增加未扰动载液加速度和附加质量。惯性项移到左侧后除以有效质量。
/// @details 两个流体物性从同一位置的气相体积分数计算。重力取已声明的均匀重力。
inline System::Equation sphereMomentum(bool fluidInertia,bool finiteRe,bool gravity) {
    const auto density=Expr::symbol("particleDensity",densityUnits());
    auto rhs=drag(finiteRe);
    if(gravity)rhs=rhs+(Expr::constantValue(1.)-carrierDensity()/density)*Gravity::uniformAcceleration();
    if(fluidInertia) {
        const Math::OperatorRule accel{"sampleMaterialAcceleration",[](const std::vector<Math::Signature>& args) {
            if(args.size()!=2)throw std::invalid_argument("Carrier material derivative requires X and U");
            Math::requireCompatible(args[0],positionUnits(),"sample position");
            Math::requireCompatible(args[1],velocityUnits(),"carrier U");
            return Math::signature(1,{0,1,-2,0,0,0,0});
        }};
        const auto ratio=carrierDensity()/density;
        const auto cv=Expr::symbol("particleAddedMassCoefficient",Math::signature(0,{}));
        const auto one=Expr::constantValue(1.);
        const auto af=Expr::op(accel,{position(),Expr::symbol("U",velocityUnits())});
        rhs=(rhs+(one+cv)*ratio*af)/(one+cv*ratio);
    }
    return {"particleMomentum",Expr::op(Math::Op::Ddt,{velocity()}),rhs};
}

/// @brief 登记按 ID 持有的物理状态与方程。初态和记录输出由点相负责，不能按单元场分配。
inline System::SystemContribution equations(const FDM::ParticleInput& input,bool spatial,bool gravity) {
    using namespace System;
    SystemContribution c;
    const bool finiteVolume=bool(input.maximumFraction);
    const std::string law=input.finiteRe()?"Schiller-Naumann":"Stokes";
    c.recordContribution("model.particles",finiteVolume?law+(gravity?" spheres, finite volume, drag and buoyancy reaction":" spheres, finite volume, drag reaction"):
        input.representativeCount?"dilute "+law+" spheres with drag reaction":input.sphere?"one-way "+law+" spheres":"one-way material tracers");
    if(input.faceSampleInterval)
        c.recordContribution("output.particles.faceSamples","canonical displaced faces on the first interval and every "+
            std::to_string(*input.faceSampleInterval)+" steps; physical particle sweeps, momentum and volume velocities at the final pressure projection");
    if(input.plicBoundary)
        c.recordContribution("output.particles.plicBoundary","host evaluation of the signed distance to the accepted PLIC phase boundary");
    if(input.proximityNormal)
        c.recordContribution("output.particles.proximityNormal","signed gradient of the minimum path to the PLIC boundary, evaluated at the accepted host only for separated directions");
    const auto add=[&](const char* id,Math::Signature units,std::optional<double> value={}) {
        StateSymbol s;
        s.id=s.name=id;
        s.signature=units;
        s.location=VariableLocation::LagrangianParticle;
        s.ownership=OwnershipKind::HostCell;
        s.initializationRequired=s.boundaryRequired=s.restartEligible=s.outputEligible=false;
        if(value) {
            s.role=StateRole::Derived;s.constantValue=value;s.runtimeStorageRequired=false;
        } else {
            s.role=StateRole::Transported;s.storageKey=id;
            s.shape=units.rank?ValueShape::Vector:ValueShape::Scalar;
            s.components=units.rank?units.extent:1;
            s.storageBinding=StorageBinding::SpecializedExecutor;
        }
        c.addState(std::move(s));
    };
    add("particlePosition",positionUnits());
    c.addEquation(kinematics(bool(input.sphere)));
    if(input.sphere) {
        add("particleVelocity",velocityUnits());
        if(input.binarySticking)add("particleDiameter",lengthUnits());
        else add("particleDiameter",lengthUnits(),input.sphere->diameter);
        add("particleDensity",densityUnits(),input.sphere->density);
        if(input.addedMassCoefficient) {
            add("particleAddedMassCoefficient",Math::signature(0,{}),*input.addedMassCoefficient);
            c.addClosure("undisturbed carrier DU/Dt in pure liquid plus virtual mass of the displaced liquid",
                {"particleMomentum"},{"U","alpha","particlePosition","particleAddedMassCoefficient"});
        }
        c.addEquation(sphereMomentum(bool(input.addedMassCoefficient),input.finiteRe(),gravity));
        if(input.finiteRe())c.addClosure("schillerNaumann(Re) = 1 for Re < 0.1, 1 + 0.15 Re^0.687 through 1000, 0.44 Re/24 above 1000",
            {"particleMomentum"},{"U","alpha","particlePosition","particleVelocity","particleDiameter"});
        c.addClosure("sampleGasFraction = sum(w*alpha)/sum(w) and sampleVelocity use the same host position and selected interpolation support",
            {"particleMomentum"},{"alpha","U","particlePosition"});
    }
    const auto* count=spatial?"particlesPerParcel":"particlesPerMetre";
    if(input.representativeCount) {
        add(count,spatial?Math::signature(0,{}):Math::signature(0,{0,-1,0,0,0,0,0}),
            input.gasTransfer && !input.binarySticking?std::nullopt:input.representativeCount);
        c.appendTerm("momentum",reaction(finiteVolume,spatial,input.finiteRe(),gravity));
        const std::string spread=spatial?"spreadForcePerVolume = transpose(J) / cell volume":
                                         "spreadForcePerArea = transpose(J) / cell area";
        c.addClosure(spread+(!finiteVolume?"; drag only, no displaced volume":
            gravity?"; return drag and hydrostatic buoyancy":"; return drag with displaced volume"),
            {"momentum","particleMomentum"},{"particlePosition","particleVelocity","U","alpha",count});
    }
    if(input.binarySticking) {
        c.addEquation(coalescence());
        c.addClosure("equal counts, D_new^3=D_i^3+D_j^3, mass-weighted position and velocity at endpoint; smaller ID survives",
            {"particleCoalescence","particleMotion","particleMomentum","particleOccupancy"},
            {"particlePosition","particleVelocity","particleDiameter",count},{"particleDiameter"});
    }
    if(finiteVolume) {
        StateSymbol beta;
        beta.id=beta.name=beta.storageKey="particleFraction";
        beta.signature=Math::signature(0,{});
        beta.role=StateRole::Algebraic;beta.shape=ValueShape::Scalar;beta.components=1;
        beta.storageBinding=StorageBinding::NamedDistributed;
        beta.initializationRequired=beta.boundaryRequired=beta.restartEligible=false;
        c.addState(std::move(beta));
        c.addEquation(occupancy(spatial));
        auto separated=exclusion();
        std::vector<std::string> realization{separated.id,"particleOccupancy","volumeFraction"};
        if(input.gasTransfer)realization.push_back("particleGasTransfer");
        c.addConstraint({"C_PARTICLE_EXCLUSION","pure-liquid support of displaced particles",
                         formulaText(separated),"",{},std::move(realization)});
        c.addEquation(std::move(separated));
        c.addClosure(input.cellMoments()?
            "exact cumulative sweeps; at the projection endpoint interpolate cell beta and sum beta_p V_p to each inner face":
            input.quadratic()?
            "splitQuadraticSpline: cumulative differences, matching C1 derivative for endpoint flux and face occupancy":
            input.derivativeOpening()?
            (spatial?"splitTrilinear: three cumulative sweeps, matching directional derivative for endpoint flux and face occupancy":
                "splitBilinear: two cumulative sweeps, matching directional derivative for endpoint flux and face occupancy"):
            spatial?"splitTrilinear: deposit both endpoints and rotate three exact cumulative face sweeps":
            "splitBilinear: deposit at both ends, exact oriented swept volume from the difference of cumulative weights",
            {"particleOccupancy","continuity"},{"particlePosition","particleVelocity","particleDiameter",count},{"particleFraction"});
    }
    if(input.gasTransfer) {
        StateSymbol transfer;
        transfer.id=transfer.name=transfer.storageKey="gasTransfer";
        transfer.signature=Math::signature(0,{});
        transfer.role=StateRole::Algebraic;transfer.shape=ValueShape::Scalar;transfer.components=1;
        transfer.storageBinding=StorageBinding::NamedDistributed;
        transfer.initializationRequired=transfer.boundaryRequired=transfer.restartEligible=false;
        c.addState(std::move(transfer));
        c.addEquation(gasTransfer(spatial));
        if(input.gasTransfer->captureCells)
            c.recordContribution("particleGasTransfer.captureConnectivity",input.gasTransfer->captureByAperture?
                "size and origin by positive intersection of gas traces on each shared PLIC face, displacement eligibility jointly over face-connected positive cells":
                "size, origin and displacement eligibility over face-connected positive gas cells");
        c.addClosure(input.gasTransfer->supportDisk() && input.gasTransfer->byCapture?
            "one equal-area disk per captured component or seed; transport gas per component and remap liquid by net occupied-cell changes":
            input.gasTransfer->symmetricPairing?
            "one equal-area disk per returned positive support; symmetric short-range gas/liquid pairing, donor velocities":
            input.gasTransfer->byCapture?
            "one sphere per captured gas group or seed; transported identity, disjoint target cells, radial cuts and distance, gas per origin and liquid by net changes":
            input.gasTransfer->supportSphere()?
            "one sphere per returned support from volume and centroid; radial cuts and distance, pooled gas and liquid counterflow":
            input.gasTransfer->supportDisk()?
            "one equal-area disk per returned positive support with radius >= h inside that support; group gas, liquid and momentum conserved":
            input.quadratic()?
            "spline quadrature preserves integrated gas and momentum; equal liquid counterflow with donor velocity at capture":
            "endpoint cell quadrature preserves alpha + particleFraction and total momentum",
            {"particleGasTransfer","particleOccupancy","volumeFraction","momentum"},
            {"alpha","U","particleFraction","particlePosition","particleVelocity",count},{"gasTransfer"});
    }
    c.addClosure(finiteVolume?"sampleVelocity=J(U) in pure liquid at particlePosition":
        "sampleVelocity=J(U) at particlePosition; no displaced volume",
        {input.sphere?"particleMomentum":"particleMotion"},{"particlePosition","U"});
    return c;
}
}
