/// @file
/// @brief 向四轴贡献水平集输运、曲率及其表面作用的声明。

#include "SF_levelSetSystemContribution.h"
#include "core/system/SF_how.h"
#include <utility>

namespace SF::Physics::InterfaceModels::LevelSetContribution {
namespace Mathematics {
using E=System::FormulaExpr;
using System::Equation;
Equation advection() {
    const auto phi=symbol("phi");
    return {"levelSetAdvection",E::op(Math::Op::Ddt,{phi})+op("advect",{symbol("U"),phi}),E::constantValue(0)};
}
Equation reference() {
    return {"levelSetReference",symbol("phi0"),symbol("phi")};
}
Equation reinitialization() {
    const auto phi=symbol("phi");
    return {"levelSetReinitialization",op("ddtau",{phi}),
        -(op("smoothedSign",{symbol("phi0")})*(op("gradientNorm",{phi})-E::constantValue(1)))};
}
Equation normal() {
    return {"interfaceNormal",symbol("interfaceNormal"),op("normalizedGradient",{symbol("phi")})};
}
Equation curvature() {
    return {"interfaceGeometry",symbol("interfaceCurvature"),op("meanCurvature",{symbol("phi")})};
}
std::array<Equation,2> surfaceSources(double tension,double width) {
    const auto negativeTension=E::constantValue(-tension,Math::signature(0,{1,0,-2,0,0,0,0}));
    const auto thickness=E::constantValue(width,signature("phi"));
    const auto delta=op("regularizedDelta",{symbol("phi"),thickness});
    const auto force=(negativeTension*symbol("interfaceCurvature"))*(delta*symbol("interfaceNormal"));
    return {Equation{"interfaceMomentumSource",symbol("interfaceForce"),force},
            Equation{"interfaceEnergySource",symbol("interfacePower"),E::op(Math::Op::Dot,{symbol("U"),force})}};
}
Equation pressureJump(double tension) {
    const auto negativeTension=E::constantValue(-tension,Math::signature(0,{1,0,-2,0,0,0,0}));
    return {"interfacePressureJump",symbol("pLiquidMinusGas"),negativeTension*symbol("interfaceCurvature")};
}
} // namespace Mathematics

void contribute(System::SystemContribution& system,const Spec& spec) {
    using namespace System;
    system.recordContribution("model.levelSet","Hamilton-Jacobi transport and interface geometry");
    system.requireProvider("equation.level-set","bind phi, geometry and stage assembly ports");
    system.requireState("U");
    for (const auto& item:std::vector<std::pair<std::string,std::string>>{
            {"phi","phi"},{"interfaceCurvature","levelSetCurvature"},{"interfaceNormal","levelSetNormal"}}) {
        StateSymbol state;state.id=state.name=item.first;state.storageKey=item.second;
        state.nameSpace="interface";state.storageBinding=StorageBinding::NamedDistributed;
        state.role=item.first=="phi" ? StateRole::Transported : StateRole::Derived;
        if (item.first!="phi") {state.evaluation=StateEvaluation::Materialized;state.dependencies={"phi"};}
        if (item.first=="interfaceNormal") {state.components=3;state.shape=ValueShape::Vector;}
        state.initializationRequired=state.boundaryRequired=item.first=="phi";
        state.restartEligible=false;
        state.signature=Mathematics::signature(state.id);system.addState(std::move(state));
    }
    system.addEquation(Mathematics::advection());
    system.addExecution(How::call({"levelSetAdvection",{"phi"}}));
    NumericalBinding transport{"levelSetAdvection","LevelSetAdvection"};
    transport.parameters={{"order",spec.advectionOrder},{"epsilon",spec.wenoEpsilon},{"power",spec.wenoPower}};
    transport.parameters.emplace("csf",spec.continuousSurfaceForce ? 1.0 : 0.0);
    transport.parameters.emplace("ghostFluid",spec.ghostFluid ? 1.0 : 0.0);
    transport.parameters.emplace("sigma",spec.surfaceTension);
    transport.parameters.emplace("width",spec.interfaceThickness);
    if (spec.continuousSurfaceForce)
        for(auto& equation:Mathematics::surfaceSources(spec.surfaceTension,spec.interfaceThickness))
            system.addEquation(std::move(equation));
    if (spec.ghostFluid)system.addEquation(Mathematics::pressureJump(spec.surfaceTension));
    system.bindNumerics(std::move(transport));
    auto tail=How::scope(ExecutionKind::Sequence,"interface.finalize");
    if (spec.reinitializationSteps>0) {
        system.addEquation(Mathematics::reference());
        system.addEquation(Mathematics::reinitialization());
        tail.children.push_back(How::call({"levelSetReference",{"phi0",TargetKind::Workspace}}));
        NumericalBinding reference{"levelSetReference","LevelSetReference"};
        reference.parameters={{"order",spec.reinitializationOrder},{"epsilon",spec.wenoEpsilon},
            {"power",spec.wenoPower},{"pseudoDt",spec.pseudoTimeStep},{"signFactor",spec.signSmoothingFactor}};
        system.bindNumerics(std::move(reference));
        tail.children.push_back(How::loop("interface.pseudoTime",spec.reinitializationSteps,
            {How::call({"levelSetReinitialization",{"phi"}})}));
        NumericalBinding reinit{"levelSetReinitialization","LevelSetReinitialization"};
        reinit.inputs={"levelSet.phi0"};
        system.bindNumerics(std::move(reinit));
    }
    system.addEquation(Mathematics::normal());
    system.addEquation(Mathematics::curvature());
    tail.children.push_back(How::call({"interfaceGeometry",{"interfaceCurvature"}}));
    system.placement.push_back({{},"equation:levelSetAdvection",{"equation:energy"},{"equation:interfaceGeometry"}});
    system.placement.push_back({{},"equation:interfaceGeometry",{"equation:levelSetAdvection"},{"kind:Commit"}});
    system.addExecution(std::move(tail));
    system.bindNumerics({"interfaceGeometry","LevelSetGeometry"});
    system.addClosure("normal = normalized gradient(phi); curvature and material properties from phi",{"interfaceNormal","interfaceGeometry"});
    if (spec.ghostFluid) system.addClosure("ghost-fluid interface pressure jump from phi/curvature",{"interfaceGeometry"});
}
}
