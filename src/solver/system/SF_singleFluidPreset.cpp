/// @file SF_singleFluidPreset.cpp
/// @brief 可读的内置守恒 NS 声明及显式默认调用；不执行数值操作。
#include "SF_singleFluidPreset.h"
#include "core/system/SF_how.h"
#include "SF_builtinState.h"
#include "models/physics/SF_newtonianBalance.h"
#include "SF_pressureCoupling.h"
#include <algorithm>

namespace SF::System::Preset {
EquationCompositionConfig singleFluidDefaults() {
    EquationCompositionConfig defaults;
    defaults.stateDeclared=true;
    defaults.solutionVariables={"rho","rhoU","rhoE"};
    defaults.equations={"Continuity","Momentum","Energy"};
    defaults.algorithm="Explicit";
    return defaults;
}

SystemContribution singleFluidEquations(bool includeDiffusion) {
    const BuiltinStateCatalog symbols;
    const auto transient=[&](const char* symbol,const char* occurrence) {
        return FormulaExpr::op(Math::Op::Ddt,{symbols.expression(symbol)},occurrence);
    };
    const auto divergence=[&](const char* symbol,const char* occurrence) {
        return FormulaExpr::op(Math::Op::Div,{symbols.expression(symbol)},occurrence);
    };
    const auto mass=transient("rho","mass.time")+divergence("massFlux","mass.convection");
    auto momentum=transient("rhoU","momentum.time")+divergence("momentumFlux","momentum.convection");
    auto energy=transient("rhoE","energy.time")+divergence("energyFlux","energy.convection");
    auto traction=FormulaExpr::constantValue(0),work=FormulaExpr::constantValue(0);
    if(includeDiffusion) {
        const Physics::NewtonianBalance material{symbols.expression("mu"),symbols.expression("conductivity")};
        traction=material.momentum(symbols.expression("U"),"momentum.diffusion");
        work=material.energy(symbols.expression("U"),symbols.expression("T"),"energy.diffusion");
    }
    const Provenance origin{OriginKind::BuiltinPreset,"builtin conservativeNS"};
    SystemContribution result;
    result.recordContribution("builtin.conservativeNS","single-fluid conservative balances");
    for(const auto* id:{"U","p","T"})result.requireState(id);
    if(includeDiffusion)for(const auto* id:{"mu","conductivity"})result.requireState(id);
    result.addEquation({"continuity",mass,FormulaExpr::constantValue(0),origin});
    result.addEquation({"momentum",momentum,std::move(traction),origin,SourceBalance::Momentum});
    result.addEquation({"energy",energy,std::move(work),origin,SourceBalance::TotalEnergy});
    return result;
}

Equation velocityMomentum(std::string id,FormulaExpr velocity,FormulaExpr pressure,
        FormulaExpr density,std::optional<FormulaExpr> viscous) {
    using E=FormulaExpr;
    auto spatial=-E::op(Math::Op::Div,{E::op(Math::Op::Outer,{velocity,velocity})},"momentum.convection");
    if(viscous)spatial=std::move(spatial)+std::move(*viscous);
    const auto pressureForce=-(E::op(Math::Op::Grad,{std::move(pressure)},"momentum.pressureGradient")/std::move(density));
    return {std::move(id),E::op(Math::Op::Ddt,{std::move(velocity)},"momentum.time"),std::move(spatial)+pressureForce,{},SourceBalance::Velocity};
}

Equation velocityContinuity(std::string id,FormulaExpr velocity) {
    return {std::move(id),FormulaExpr::op(Math::Op::Div,{std::move(velocity)},"continuity.constraint"),
        FormulaExpr::constantValue(0)};
}

void installSingleFluid(SystemCompositionBuilder& system,bool diffusion,
                       const EquationCompositionConfig& composition, bool defaultHow) {
    auto balances=singleFluidEquations(diffusion);
    const auto selected=[&](const char* id) {
        return std::find(composition.equations.begin(),
            composition.equations.end(),id)!=composition.equations.end();
    };
    const char* choices[]={"Continuity","Momentum","Energy"};
    for(std::size_t i=balances.registeredEquations.size();i-- > 0;) {
        const auto& id=balances.registeredEquations[i].id;
        if(std::count(composition.equations.begin(),composition.equations.end(),choices[i])
            +std::count(composition.equations.begin(),composition.equations.end(),id)>1)
            throw std::runtime_error("Duplicate WHAT reference to built-in equation: "+id);
        if(!selected(choices[i]) && !selected(id.c_str()))
            balances.registeredEquations.erase(balances.registeredEquations.begin()+i);
    }
    system.applyContribution(std::move(balances));
    if (system.rawSystem().registry.contains("momentum"))
        system.pressureInputs=pressureCouplingInputs({"momentum",{"rhoU"}},PressurePredictorKind::ConservativeMomentum);
    if (!defaultHow) return;
    system.recordContribution("builtin.conservativeExplicit","conservative equations + explicit execution");
    std::vector<ExecutionScope> calls;
    const auto addCall=[&](const char* equation,const char* target,Order order) {
        if(!system.rawSystem().registry.contains(equation))return;
        if(!system.rawSystem().state.isSolution(target))
            throw std::runtime_error(std::string("No selected solution STATE target for equation ")+equation+": "+target);
        auto call=How::call({equation,{target}},order,{OriginKind::BuiltinPreset,"builtin conservativeExplicit"});
        calls.push_back(std::move(call));
        NumericalBinding method{equation,"ConservativeResidual"};
        method.origin={OriginKind::BuiltinPreset,"builtin conservativeExplicit"};
        system.bindNumerics(std::move(method));
    };
    addCall("continuity","rho",10);
    addCall("momentum","rhoU",20);
    addCall("energy","rhoE",60);
    for(const auto& equation:system.rawSystem().registry.entries())
        if(std::none_of(calls.begin(),calls.end(),[&](const auto& call){return call.step.equation==equation.id;}))
            throw std::runtime_error("Selected equation has no built-in default call: "+equation.id);
    system.defaultPhysicalInterval=true;
    for(auto& node:calls)system.addExecution(std::move(node));
}
} // namespace SF::System::Preset
