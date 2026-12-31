/// @file
/// @brief 向求解系统声明均质、混合及热平衡所需的场和方程。

#include "SF_multiphaseSystemContribution.h"
#include "core/interfaces/SF_scalarEquationData.h"
#include "core/system/SF_how.h"
#include <stdexcept>
#include <algorithm>
#include <map>
#include <optional>
#include <utility>
namespace SF::Physics::Multiphase {
namespace {
using E=System::FormulaExpr;
Math::Signature signature(const std::string& name) {
    if(name=="U")return Math::signature(1,{0,1,-1,0,0,0,0});
    if(name=="thermal.T")return Math::signature(0,{0,0,0,1,0,0,0});
    if(name=="rhoU")return Math::signature(1,{1,-2,-1,0,0,0,0});
    if(name=="rhoE")return Math::signature(0,{1,-1,-2,0,0,0,0});
    if(name=="momentumFlux")return Math::signature(2,{1,-1,-2,0,0,0,0});
    if(name=="energyFlux")return Math::signature(1,{1,0,-3,0,0,0,0});
    if(name.rfind("componentFlux.",0)==0 || name.rfind("phaseMassFlux.",0)==0)return Math::signature(1,{1,-2,-1,0,0,0,0});
    if(name.rfind("partialDensity.",0)==0 || name.rfind("phaseMass.",0)==0)return Math::signature(0,{1,-3,0,0,0,0,0});
    if(name=="phaseChangeMdot" || name=="phaseMassTransfer")return Math::signature(0,{1,-3,-1,0,0,0,0});
    if(name=="phaseMassDiffusivity")return Math::signature(0,{0,2,-1,0,0,0,0});
    throw std::runtime_error("Unknown multiphase mathematical symbol: "+name);
}
E symbol(const std::string& name) {return E::symbol(name,signature(name));}

void addState(System::SystemContribution& system,const std::string& name,
        const std::string& storage,int offset,int components,bool primary) {
    System::StateSymbol state;state.id=state.name=name;state.storageKey=storage;state.componentOffset=offset;
    state.components=components;state.shape=components==1 ? System::ValueShape::Scalar : System::ValueShape::Vector;
    state.role=primary ? System::StateRole::Primary : System::StateRole::Transported;
    state.storageBinding=storage=="conservative" ? System::StorageBinding::PackedDistributed : System::StorageBinding::NamedDistributed;
    state.signature=signature(name);state.restartEligible=false;system.addState(std::move(state));
}
System::Equation conservativeBalance(std::string id,E quantity,E flux,E source,
        System::SourceBalance balance=System::SourceBalance::None) {
    return {std::move(id),E::op(Math::Op::Ddt,{std::move(quantity)})+E::op(Math::Op::Div,{std::move(flux)}),
        std::move(source),{},balance};
}

System::Equation thermalBalance(E temperature,std::optional<E> velocity,std::optional<E> diffusivity) {
    auto lhs=E::op(Math::Op::Ddt,{temperature});
    if(velocity)lhs=std::move(lhs)+E::op(Math::Op::Div,{std::move(*velocity),temperature});
    auto rhs=diffusivity?E::op(Math::Op::Diffusion,{std::move(*diffusivity),temperature}):E::constantValue(0);
    return {"thermalTemperature",std::move(lhs),std::move(rhs)};
}

System::Equation mixtureBalance(E mass,std::optional<E> flux,std::optional<E> diffusivity,E source) {
    auto lhs=E::op(Math::Op::Ddt,{mass});
    if(flux)lhs=std::move(lhs)+E::op(Math::Op::Div,{std::move(*flux)});
    if(diffusivity)lhs=std::move(lhs)+E::op(Math::Op::Diffusion,{std::move(*diffusivity),mass});
    return {mass.name(),std::move(lhs),std::move(source)};
}

void bindHomogeneousBalance(System::SystemContribution& system,const std::string& id,
        const std::string& unknown,const std::vector<std::string>& members,int order) {
    system.addExecution(System::How::call({id,{unknown}},order));
    system.bindNumerics({id,"HomogeneousBalance",members});
}

}
void contributeHomogeneous(System::SystemContribution& system,const MultiPhaseConfig& config) {
    system.recordContribution("model.homogeneousMultiphase","partial-density conservative equation bundle");
    system.requireProvider("thermodynamics.homogeneous","one authoritative component EOS and packed state layout");
    std::vector<std::string> components;
    for (const auto& phase:config.phases) {
        if (phase.species.empty()) components.push_back("partialDensity."+phase.name+".bulk");
        else for (const auto& species:phase.species) components.push_back("partialDensity."+phase.name+"."+species.name);
    }
    if (components.empty()) throw std::runtime_error("Homogeneous contribution requires explicit components.");
    std::map<std::string,double> transferSigns;
    if (config.phaseChange.enabled) {
        const auto route=[&](PhaseRole role,const std::string& key,double sign) {
            for (const auto& phase:config.phases) if (phase.role==role) {
                const auto selection=config.phaseChange.selections.find(key);
                const auto species=selection==config.phaseChange.selections.end() ? std::string() : selection->second;
                if (species.empty() && phase.species.size()>1)
                    throw std::runtime_error("Homogeneous phase transfer requires an explicit species for "+phase.name);
                const auto name="partialDensity."+phase.name+"."+(species.empty() ?
                    (phase.species.empty() ? "bulk" : phase.species.front().name) : species);
                if (std::find(components.begin(),components.end(),name)==components.end())
                    throw std::runtime_error("Homogeneous transfer species is not registered: "+name);
                transferSigns[name]=sign;return;
            }
            throw std::runtime_error("Homogeneous phase transfer requires explicit liquid and gas roles.");
        };
        route(PhaseRole::Liquid,"liquidSpecies",-1.0);route(PhaseRole::Gas,"vaporSpecies",1.0);
    }
    auto members=components;members.push_back("rhoU");members.push_back("rhoE");
    for (std::size_t index=0;index<components.size();++index) {
        addState(system,components[index],"conservative",(int)index,1,true);
        const auto& component=components[index];
        auto source=transferSigns.count(component)
            ? E::constantValue(transferSigns.at(component))*E::op(Math::Op::Source,{symbol("phaseChangeMdot")})
            : E::constantValue(0);
        system.addEquation(conservativeBalance(component,symbol(component),symbol("componentFlux."+component),std::move(source)));
        bindHomogeneousBalance(system,component,component,members,10+(int)index);
    }
    addState(system,"rhoU","conservative",(int)components.size(),3,true);
    addState(system,"rhoE","conservative",(int)components.size()+3,1,true);
    system.addEquation(conservativeBalance("momentum",symbol("rhoU"),symbol("momentumFlux"),
        E::constantValue(0),System::SourceBalance::Momentum));
    bindHomogeneousBalance(system,"momentum","rhoU",members,1000);
    system.addEquation(conservativeBalance("energy",symbol("rhoE"),symbol("energyFlux"),
        E::constantValue(0),System::SourceBalance::TotalEnergy));
    bindHomogeneousBalance(system,"energy","rhoE",members,1001);
    system.requireState("U");system.requireState("p");system.requireState("T");
    system.addClosure("rho is the sum of partialDensity components; phase masses and alpha are derived, not independently transported");
    system.addClosure("shared p/T/U from the configured component equations of state");
    if (config.phaseChange.enabled) system.addClosure("phase-transfer ledger contributes opposite component mass sources and conservative energy mapping; native source lowering pending");
}
void contributeThermal(System::SystemContribution& system,const MultiPhaseConfig& config,FDM::ExteriorReconstruction reconstruction) {
    const auto& t=config.temperature;
    if (!t.enabled) throw std::runtime_error("Thermal equation requires an enabled transported temperature.");
    system.recordContribution("model.thermal","independent transported temperature; does not replace EOS T");
    System::StateSymbol temperature;temperature.id="thermal.T";temperature.name=t.fieldName;
    temperature.signature=signature("thermal.T");temperature.role=System::StateRole::Transported;
    temperature.storageBinding=System::StorageBinding::NamedDistributed;temperature.storageKey=t.fieldName;temperature.restartEligible=false;
    auto input=std::make_shared<FDM::ScalarFieldInput>();input->initial=t.defaultValue;input->positiveInitial=true;
    input->initialConditions=t.initialConditions;input->boundaries=t.boundaryConditions;temperature.fieldInput=std::move(input);
    system.addState(std::move(temperature));
    if(t.transportEnabled)system.requireState("U");
    std::optional<E> velocity,diffusivity;
    if(t.transportEnabled)velocity=symbol("U");
    if(t.diffusionEnabled)diffusivity=E::constantValue(t.diffusivity,Math::signature(0,{0,2,-1,0,0,0,0}));
    system.addEquation(thermalBalance(symbol("thermal.T"),std::move(velocity),std::move(diffusivity)));
    system.addExecution(System::How::call({"thermalTemperature",{"thermal.T"}},20));
    const auto mode=normalizeModelType(t.boundMode);
    const double boundMode=(mode=="none" || mode=="off") ? 0. :
        (mode=="diagnose" || mode=="warn" || mode.empty()) ? 1. :
        (mode=="project" || mode=="clip" || mode=="bounded") ? 2. : -1.;
    if(boundMode<0)throw std::runtime_error("Unknown thermal boundMode: "+t.boundMode);
    System::NumericalBinding binding{"thermalTemperature","ScalarMetricUpwindCentral2"};
    binding.parameters={{"bounded",t.bounded?1.:0.},{"lower",t.lowerBound},{"upper",t.upperBound},
        {"boundMode",boundMode},
        {"ilw",reconstruction.usesTaylor()?1.:0.},{"ilwOrder",(double)reconstruction.accuracy()}};
    system.bindNumerics(std::move(binding));
    System::CallInputs inputs;inputs.call="thermalTemperature";inputs.reads={{"thermal.T",System::StateVersion::Stage}};
    if(t.transportEnabled)inputs.reads.push_back({"U",System::StateVersion::Current});
    system.bindInputs(std::move(inputs));
}
void contributeMixture(System::SystemContribution& system,const MultiPhaseConfig& config) {
    if (config.alpha.phaseName.empty()) throw std::runtime_error("Mixture contribution requires a tracked phase.");
    const auto mass="phaseMass."+config.alpha.phaseName;
    system.recordContribution("model.mixture","tracked conservative phase mass, derived alpha and thermal closure");
    system.requireProvider("equation.mixture","bind tracked phase-mass state and closure ports");
    addState(system,mass,mass,0,1,false);
    std::optional<E> flux,diffusivity;
    if(config.alpha.transportEnabled)flux=symbol("phaseMassFlux."+config.alpha.phaseName);
    if(config.alpha.diffusionEnabled)diffusivity=symbol("phaseMassDiffusivity");
    auto source=config.phaseChange.enabled?E::op(Math::Op::Source,{symbol("phaseMassTransfer")}):E::constantValue(0);
    system.addEquation(mixtureBalance(symbol(mass),std::move(flux),std::move(diffusivity),std::move(source)));
    system.addExecution(System::How::call({mass,{mass}},70));
    system.bindNumerics({mass,"MixtureBalance"});
    system.addClosure("alpha = phaseMass/rho_tracked; alpha is a derived cache, never a second integrated quantity");
    if (config.temperature.enabled) system.addClosure("T is refreshed from conservative energy and phaseMass after stage/commit; no independent temperature advancement for mixture");
}
}
