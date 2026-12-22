#include "SF_builtinState.h"
#include "core/system/SF_how.h"
/// @file SF_presets.cpp
/// @brief COMPOSE — built-in 物理方程 bundle 的四模块贡献。
///
/// 默认 equation calls 与 numerical bindings 随数学贡献声明；全局 coupling/time
/// 仍来自独立显式请求，Equation pack 不选择 loop topology。

#include "SF_presets.h"
#include "SF_equationContribution.h"
#include "SF_singleFluidPreset.h"
#include "SF_systemQuery.h"
#include "SF_eulerianRelations.h"

#include "SF_config.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <tuple>
#include <vector>

namespace SF::System {
namespace Compose {
namespace {

void addState(
        SystemCompositionBuilder& system,
        std::string id,
        std::string name,
        int components = 1,
        StateRole role = StateRole::Primary,
        StorageBinding binding = StorageBinding::SpecializedExecutor,
        std::string storageKey = {},
        int componentOffset = 0,
        std::string nameSpace = {}) {
    StateSymbol unknown;
    unknown.id = std::move(id);
    unknown.name = std::move(name);
    unknown.components = components;
    unknown.shape = components == 1 ? ValueShape::Scalar : ValueShape::Vector;
    unknown.role = role;
    unknown.storageBinding = binding;
    unknown.storageKey = std::move(storageKey);
    unknown.componentOffset = componentOffset;
    unknown.nameSpace = std::move(nameSpace);
    if(binding==StorageBinding::TransientWorkspace)
        unknown.initializationRequired=unknown.boundaryRequired=unknown.outputEligible=unknown.runtimeStorageRequired=unknown.restartEligible=false;
    unknown.signature=EulerianMathematics::signature(unknown.id);
    system.addState(std::move(unknown));
}

} // namespace

void addPlaneWalls(SystemCompositionBuilder& declarations,const FDM::SolverConfig& solver,const StateRegistry& state) {
    const auto& bc=solver.boundaries;
    if(bc.reconstruction.usesViscousCompatibility())
        throw std::invalid_argument("Select ViscousCompatibility per exterior patch");
    for (const auto& [name,method]:bc.patchReconstruction) {
        if(!method.usesViscousCompatibility()) continue;
        const auto error="ViscousCompatibility patch "+name+": ";
        if(method.order<1 || method.order>5 || !(method.projectionCoefficient>=0.)
           || !std::isfinite(method.projectionCoefficient))
            throw std::invalid_argument(error+"requires order 1..5 and a finite nonnegative projection coefficient");
        const auto named=[&patch=name](const auto& b){return b.name==patch;};
        const auto u=std::find_if(bc.velocity.begin(),bc.velocity.end(),named);
        const auto p=std::find_if(bc.pressure.begin(),bc.pressure.end(),named);
        const bool opening=p!=bc.pressure.end();
        if(opening) {
            if(u==bc.velocity.end() || u->type!=ZERO_GRADIENT || p->type!=FIXED_VALUE || !std::isfinite(p->value))
                throw std::invalid_argument(error+"pressure opening requires zeroGradient U and a finite fixedValue p");
        } else if(u==bc.velocity.end() || u->type!=FIXED_VALUE || !std::isfinite(u->value.x) ||
                  !std::isfinite(u->value.y) || !std::isfinite(u->value.z))
            throw std::invalid_argument(error+"finite constant velocity or zeroGradient U with fixedValue p required");
        if(std::any_of(bc.density.begin(),bc.density.end(),named)
            || std::any_of(bc.characteristics.begin(),bc.characteristics.end(),named))
            throw std::invalid_argument(error+"conflicting density or characteristic writer");
        if(solver.turbulence.enabled && solver.turbulence.family!=FDM::TurbulenceFamily::DNS)
            throw std::invalid_argument(error+"turbulent wall stress is not bound");
        if(solver.ibm.enabled && solver.ibm.boundaryReconstruction.motion.moving())
            throw std::invalid_argument(error+"requires fixed interior support");
        if(solver.ibm.enabled && solver.ibm.method==FDM::IBMMethod::Ghost && bc.periodic)
            throw std::invalid_argument(error+"no visibility test through a periodic seam with Ghost IBM");
        BoundaryClosureContract closure;
        closure.id="wall."+name;
        closure.provider="boundary.viscousCompatibility";
        closure.order={BoundaryStep::Physical};
        auto& wall=closure.viscousWall.emplace();
        wall.exteriorPatch=name;
        if(opening) wall.prescribed=p->value;
        else wall.prescribed=ViscousWallLaw::Velocity{u->value.x,u->value.y,u->value.z};
        wall.method.order=method.order;
        wall.method.coefficient=method.projectionCoefficient;
        const auto t=std::find_if(bc.thermal.begin(),bc.thermal.end(),named);
        if(state.isSolution("rhoU") && state.isSolution("rhoE")) {
            if(opening) throw std::invalid_argument(error+"zeroGradient U with fixedValue p needs a constant-density continuity constraint");
            const auto* material=solver.thermophysical.get();
            if(!material || material->selection.equationOfState!="perfectGas" || material->selection.thermo!="hConst"
               || material->selection.transport!="const" || !(material->dynamicViscosity>0.)
               || !std::isfinite(material->dynamicViscosity) || !(material->conductivity()>0.)
               || !std::isfinite(material->conductivity()))
                throw std::invalid_argument(error+"requires perfectGas, hConst and constant positive viscosity and conductivity");
            if(t==bc.thermal.end() || t->type==ThermalBCType::Empty)
                throw std::invalid_argument(error+"supply an explicit T boundary condition");
            auto& law=wall.method.thermal.emplace();
            if(t->type==ThermalBCType::FixedTemperature) {
                if(!(t->value>0.) || !std::isfinite(t->value)) throw std::invalid_argument(error+"invalid wall temperature");
                law={FDM::WallTemperature::Law::FixedValue,t->value};
            } else if(t->type==ThermalBCType::HeatFlux) {
                // q is positive into the fluid, local Y points inward and q = -k dT/dY.
                law={FDM::WallTemperature::Law::FixedGradient,-t->value/material->conductivity()};
                if(!std::isfinite(law.value)) throw std::invalid_argument(error+"nonfinite thermal gradient");
            }
            wall.mu=material->dynamicViscosity;
            closure.packedState=PackedBoundaryState{"conservative",5,true,FDM::ViscousScheme::Central6};
            closure.reads={"conservative(stage)","geometry","mu","conductivity"};
            closure.writes={name+".Q",name+".ghost"};
        } else {
            if(!state.isSolution("U") || !state.isSolution("p") || t!=bc.thermal.end())
                throw std::invalid_argument(error+"requires a five-component balance with T or an independent U,p response without T");
            // 实际预测器可能显式给出黏性常量，编译后由该项确定 μ，无需额外的热物性端口。
            closure.reads={"U(Physical/Working)","p(Current)","geometry"};
            if(opening) closure.writes={name+".U",name+".p(exterior layer 1)"};
            else closure.writes={name+".p"};
        }
        SystemContribution contribution;
        contribution.addBoundaryClosure(std::move(closure));
        declarations.applyContribution(std::move(contribution));
    }
}

void addFluidDeclarations(SystemCompositionBuilder& declarations, const EquationCompositionConfig& what,
        const FDM::SolverConfig& solver, bool defaultHow, StateRegistry& state) {
    const BuiltinStateCatalog catalog;
    const auto thermo = solver.thermophysical ? solver.thermophysical->selection : ThermoDynamicsSelection{};
    const bool continuity=usesEquation(what,"Continuity");
    const bool momentum=usesEquation(what,"Momentum");
    const bool energy=usesEquation(what,"Energy");
    const bool pressureConstraint=usesEquation(what,"PressureConstraint");
    if (!continuity && !momentum && !energy && !pressureConstraint) return;

    for (const auto& id:what.solutionVariables)
        if (catalog.contains(id)) {
            declarations.addState(catalog.solution(id));
            state.selectSolution(id);
        }

    if (momentum && state.isSolution("U") && state.isSolution("rhoU"))
        throw std::runtime_error("Momentum: default requires an unambiguous target. Declare the U and rhoU balances explicitly.");
    const bool diffusion=solver.numerics.viscousEnabled || solver.turbulence.enabled;
    if (state.isSolution("U") && (momentum || continuity || pressureConstraint)) {
        if (thermo.equationOfState!="rhoConst")
            throw std::runtime_error("The built-in velocity balance and continuity require a rhoConst thermodynamic relation.");
        if (energy)
            throw std::runtime_error("The built-in Energy balance transports rhoE. Declare a compatible energy relation and method for the U formulation.");
        if (state.isSolution("rho"))
            throw std::runtime_error("The rhoConst built-in velocity balance requires read-only density.");
        auto density=catalog.at("rho");
        density.name="constant density closure";
        density.storageBinding=StorageBinding::SpecializedExecutor;
        density.storageKey="rhoConst";
        density.constantValue=thermo.constantDensity;
        density.restartEligible=false;
        declarations.addState(std::move(density));
        Compose::addConstantDensityFluid(declarations,what,thermo,diffusion,solver.numerics.dynamicViscosity);
        return;
    }

    if (continuity || momentum || energy) {
        if (thermo.equationOfState!="perfectGas" || (energy && thermo.thermo!="hConst"))
            throw std::runtime_error("The built-in conservative balances require a perfectGas model, with hConst for Energy.");
        Preset::installSingleFluid(declarations,diffusion && !pressureConstraint,what,
            defaultHow && !what.algorithm.empty());
    }
    if (pressureConstraint)
        declarations.addConstraint({"C_INCOMPRESSIBILITY","pressure/continuity constraint",
            "pressureVelocityConsistency = 0","p",{},{"pSimple","correctU","correctFluxp"}});
}

void declareThermodynamics(SystemCompositionBuilder& builtin,
        const std::shared_ptr<const ThermophysicalContract>& selected, CaseClassification& classification) {
    if (!selected) return;
    const auto& thermo = selected->selection;
    if (thermo.equationOfState=="rhoConst") {
        classification.densityBehavior="constant";
        classification.thermodynamicCompressibility="zero";
        if (builtin.rawSystem().state.contains("rho"))
            builtin.addClosure("rho = rho0 (rhoConst)",{},{"rho"},{"rho"});
    } else if (thermo.equationOfState=="perfectGas") {
        classification.densityBehavior="variable";
        classification.thermodynamicCompressibility="available";
        if (builtin.rawSystem().registry.contains("energy"))
            builtin.addClosure("p = p(rho,T) (perfectGas)",{},{"p","rho","T"},{"p"});
    }
}

/// @brief Raw U/p composition for rho=rho0.  It intentionally does not
/// fabricate rhoE or a PerfectGas closure: execution is enabled only after a
/// dedicated constant-density predictor/corrector operator is bound.
///
/// STATE already supplies U/p; WHAT uses rho=rho0 to divide momentum and reduce continuity.
/// It never substitutes ddt(U) for variable-density ddt(rhoU).
/// Coupling preset 与 plan 由
/// pressure-coupling 模型贡献。
void addConstantDensityFluid(
        SystemCompositionBuilder& system,
        const EquationCompositionConfig& composition, const ThermoDynamicsSelection& thermo,
        bool includeDiffusion,double dynamicViscosity) {
    system.recordContribution("builtin.continuity","builtin incompressibility constraint");
    system.recordContribution("model.rhoConst","constant-density EOS closure");
    using E=FormulaExpr;
    const auto u=BuiltinStateCatalog().expression("U");
    const auto p=BuiltinStateCatalog().expression("p");
    const auto rho=BuiltinStateCatalog().expression("rho");
    const auto& predictor=composition.predictorEquation;
    if (!predictor.empty() && usesEquation(composition,"Momentum"))
        throw std::runtime_error("Choose either built-in Momentum or the explicit pressure predictor equation.");
    if (usesEquation(composition,"Momentum")) {
        system.recordContribution("builtin.PressureMomentum","typed constant-density momentum declaration");
        std::optional<E> viscous;
        if(includeDiffusion) {
            if(thermo.transport!="const")throw std::runtime_error("Cell explicit constant-density preset needs a constant transport coefficient; no variable-property response is implemented");
            auto nu=BuiltinStateCatalog().at("nu");nu.producer.reset();nu.evaluation=StateEvaluation::Direct;
            nu.constantValue=dynamicViscosity/thermo.constantDensity;
            nu.storageBinding=StorageBinding::SpecializedExecutor;nu.storageKey="nuConst";
            nu.runtimeStorageRequired=nu.initializationRequired=nu.boundaryRequired=nu.outputEligible=nu.restartEligible=false;
            system.addState(nu);
            viscous=E::op(Math::Op::Diffusion,{nu.expression(),u},pressureMomentumDiffusion);
        }
        system.addEquation(Preset::velocityMomentum(pressureMomentumEquation,u,p,rho,std::move(viscous)));
    }
    if (usesEquation(composition,"Momentum") || !predictor.empty()) {
        auto call=How::call({predictor.empty()?pressureMomentumEquation:predictor,{"U"}},20,
            {OriginKind::BuiltinPreset,"NavierStokes"});
        system.pressureInputs=pressureCouplingInputs(call.step,PressurePredictorKind::Velocity);
        system.addExecution(std::move(call));
    }
    if (usesEquation(composition,"Continuity") || usesEquation(composition,"PressureConstraint")) {
        system.addEquation(Preset::velocityContinuity("continuity",u));
        system.addConstraint({"C_INCOMPRESSIBILITY","constant-density continuity",
                              "div(U) = 0","p",{},{"continuity","pSimple","correctU","correctFluxp"}});
    }
}

void addPhaseEquationPack(
        SystemCompositionBuilder& system,
        const std::string& phase,
        std::size_t phaseIndex, bool reference) {
    const std::string suffix = "."+phase;
    const std::string storage = "phase"+std::to_string(phaseIndex)+".";
    addState(system,"phaseMass"+suffix,"phase mass "+phase,1,
               StateRole::Transported,StorageBinding::ProviderDistributed,
               storage+"mass",0,phase);
    addState(system,"momentum"+suffix,"phase momentum "+phase,3,
               StateRole::Transported,StorageBinding::ProviderDistributed,
               storage+"momentum",0,phase);
    addState(system,"enthalpy"+suffix,"phase total enthalpy "+phase,1,
               StateRole::Transported,StorageBinding::ProviderDistributed,
               storage+"enthalpy",0,phase);
    const auto relations=eulerianPhaseRelations(phase,reference);
    for (const auto& equation:relations) system.addEquation(equation);
    for (const auto& item:std::vector<std::tuple<std::string,std::string,std::string,int>>{
            {"E_CONTINUITY"+suffix,"phaseMass"+suffix,"EulerianPhaseContinuity",10},
            {"momentum"+suffix,"momentum"+suffix,"EulerianPhaseMomentum",20},
            {"E_ENTHALPY"+suffix,"enthalpy"+suffix,"EulerianPhaseEnthalpy",60}}) {
        system.addExecution(How::call({std::get<0>(item),{std::get<1>(item)}},std::get<3>(item),
            {OriginKind::Model,"Eulerian phase equations"}));
        system.bindNumerics({std::get<0>(item),std::get<2>(item)});
    }

}

void addSharedPressureConstraint(SystemCompositionBuilder& system) {
    system.addConstraint({
        "C_SHARED_PRESSURE","shared pressure relationship",
        "p.phase = p","",{},{"E_SHARED_PRESSURE","correctSharedP"}});
    std::vector<std::string> phaseBalances;
    for (const auto& equation:system.rawSystem().registry.entries())
        if (equation.id.rfind("E_CONTINUITY.",0)==0) phaseBalances.push_back(equation.id);
    system.addConstraint({"C_VOLUME_FRACTION","volume-fraction closure",
        "sum(alpha.phase) = 1","",{},std::move(phaseBalances)});
    system.requestTransformation({
        "sharedPressureConstraint","PIMPLE shared-pressure transformation",
        110,true,{}});
}

void addEulerianEulerianTemplate(
        SystemCompositionBuilder& system,
        ResolvedSimulationSystem& resolved,
        const std::vector<std::string>& names,const std::string& referencePhase) {
    if (names.size() < 2) {
        throw std::runtime_error(
            "Resolved Eulerian-Eulerian system requires at least two phases.");
    }
    if (std::find(names.begin(),names.end(),referencePhase)==names.end())
        throw std::runtime_error("Eulerian reference phase must be explicitly declared in PhaseSystem.");
    system.recordContribution(
        "preset.eulerianEulerian","Eulerian-Eulerian equation preset");
    addState(system,"p","shared pressure",1,StateRole::Algebraic,
               StorageBinding::ProviderDistributed,"pressure",0,"pressure");
    addState(system,"deltaP","shared pressure increment",1,StateRole::Algebraic,StorageBinding::TransientWorkspace,"pressureCorrection");
    for (std::size_t phase = 0; phase < names.size(); ++phase) {
        addPhaseEquationPack(system,names[phase],phase,names[phase]==referencePhase);
        for (const auto& item:std::vector<std::tuple<std::string,std::string,int>>{
                {"alpha","alpha",1},{"rho","density",1},{"U","velocity",3},
                {"h","primitiveEnthalpy",1},{"T","temperature",1}}) {
            addState(system,std::get<0>(item)+"."+names[phase],"recovered phase state",std::get<2>(item),
                StateRole::Derived,StorageBinding::ProviderDistributed,
                "phase"+std::to_string(phase)+"."+std::get<1>(item),0,names[phase]);
        }
        const std::string prefix = "phase"+std::to_string(phase)+".";
        resolved.runtime.workspaceRequirements.push_back({
            prefix+"momentumDiagonal",1,VariableLocation::EulerianCell,
            OwnershipKind::EulerianGlobalDof});
        resolved.runtime.workspaceRequirements.push_back({
            prefix+"volumeFaceFlux",3,VariableLocation::EulerianFace,
            OwnershipKind::CanonicalFace});
        resolved.runtime.workspaceRequirements.push_back({
            prefix+"massFaceFlux",3,VariableLocation::EulerianFace,
            OwnershipKind::CanonicalFace});
    }
    resolved.runtime.workspaceRequirements.push_back({
        "pressureCorrection",1,VariableLocation::EulerianCell,
        OwnershipKind::EulerianGlobalDof});
    std::vector<std::string> phaseBalances,phaseStressAndHeat,phaseHeat;
    for (const auto& name:names) {
        phaseBalances.push_back("E_CONTINUITY."+name);
        phaseStressAndHeat.push_back("momentum."+name);
        phaseStressAndHeat.push_back("E_ENTHALPY."+name);
        phaseHeat.push_back("E_ENTHALPY."+name);
    }
    system.addClosure("pressure reference row: deltaP(referenceCell)=0; homogeneous correction boundary closure follows existing pressure matrix",{"E_SHARED_PRESSURE"});
    system.addClosure("referencePhaseRemainder = 1 - sum(non-reference alpha); existing recovery guards and EOS remain unchanged",phaseBalances);
    system.addClosure("sumFaceAlphaSquaredOverDiagonal = sum_phase faceAverage(alpha^2 / momentumDiagonal)",{"E_SHARED_PRESSURE"});
    system.addClosure("mixtureCompressibilityOverDt = sum(perfectGas alpha/p) / dt; pressureHistory = sum(perfectGas alpha/p)*(p-pOld)/dt",{"E_SHARED_PRESSURE"});
    system.addClosure("effectivePhaseViscosity = alpha*(mu+mu_t); effectivePhaseConductivity = alpha*(k/Cp+eddyEnergyDiffusivity)",phaseStressAndHeat);
    system.addClosure("materialPressureRate.phase = (p-pOld)/dt + U.phase dot gradient(p)",phaseHeat);
    addSharedPressureConstraint(system);
}


} // namespace Compose
} // namespace SF::System
