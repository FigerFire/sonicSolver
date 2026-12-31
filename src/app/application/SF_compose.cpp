/// @file SF_compose.cpp
/// @brief Expand selected presets and models into the four axes before compilation.

#include "SF_compose.h"
#include "SF_hostCapabilities.h"
#include "infrastructure/io/SF_caseConfig.h"
#include "app/application/model/SF_model.h"
#include "core/system/SF_how.h"
#include "models/physics/SF_sourceContribution.h"
#include "models/turbulence/SF_turbulenceSystemContribution.h"
#include "models/physics/gravity/SF_accelerationProvider.h"
#include "models/physics/heat/SF_wallFluxProvider.h"
#include "models/physics/mrf/SF_frameProvider.h"
#include "solver/system/SF_builtinState.h"
#include "solver/system/SF_eulerianCoupling.h"
#include "solver/system/SF_eulerianAssembly.h"
#include "solver/system/SF_presets.h"
#include "solver/system/SF_numericalCompiler.h"
#include "solver/system/SF_singleFluidPreset.h"
#include "solver/system/SF_systemBuilder.h"
#include "solver/system/SF_volumeProjection.h"
#include "solver/system/SF_systemQuery.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace SF::Application {
namespace {
using namespace System;

void expandPressureHow(ExecutionProgram& how, std::vector<NumericalBinding>& which,
        const CouplingPresetRequest& preset, const PressureCouplingInputs& inputs) {
    applyPressureExecution(how,preset,inputs);
    which.erase(std::remove_if(which.begin(),which.end(),[&](const auto& binding) {
        if (binding.method!="ConservativeResidual") return false;
        const auto matches=[&](const EquationCall& call) {
            return binding.equation==call.equation && binding.occurrence==call.occurrence;
        };
        return matches(inputs.predictor)
            || std::any_of(inputs.fusedBalances.begin(),inputs.fusedBalances.end(),matches);
    }),which.end());
    auto pressure=pressureNumerics(preset,inputs);
    which.insert(which.end(),pressure.begin(),pressure.end());
}


} // namespace

System::ResolvedSimulationSystem composeSystem(const CaseConfig& config, System::PhysicsTemplateKind physics) {
    using namespace System;
    const auto& what=config.composition;
    const auto& solver=config.solver;
    solver.validateThermophysicalProjection();
    ResolvedSimulationSystem result;
    result.classification.templateOrigin=physics;

    auto& raw=result.rawSystem;
    std::vector<TransformationDescriptor> transformations;
    SystemCompositionBuilder builtin(raw,transformations,{OriginKind::BuiltinPreset,"selected built-in equations"});
    SystemCompositionBuilder models(raw,transformations,{OriginKind::Model,"configured models"});
    SystemCompositionBuilder users(raw,transformations,{OriginKind::User,"authored declarations"});
    const BuiltinStateCatalog catalog;
    raw.state.setSelectionOrigin(what.stateSelectionOrigin);
    Compose::addFluidDeclarations(builtin, what, solver, !config.authoredExecution, raw.state);
    if (physics==PhysicsTemplateKind::EulerianEulerian) {
        const auto& phase=config.multiPhase.eulerianEulerian;
        Compose::addEulerianEulerianTemplate(models,result,phase.phaseNames,phase.referencePhase);
    }
    Compose::declareThermodynamics(builtin, solver.thermophysical, result.classification);
    const auto modelContributions=ModelLoader::modelDeclarations(config);
    for (const auto& contribution:modelContributions) models.applyContribution(contribution);
    for (const auto& contribution:config.userContributions) users.applyContribution(contribution);
    const auto& turbulent=solver.turbulence;
    if(turbulent.enabled && !turbulent.fixedVolumeTransport && turbulent.family!=FDM::TurbulenceFamily::DNS
       && physics!=PhysicsTemplateKind::EulerianEulerian) {
        SystemContribution feedback;
        std::optional<double> cp;
        if(solver.thermophysical && solver.thermophysical->selection.thermo=="hConst")
            cp=solver.thermophysical->cp();
        Turbulence::coupleConservative(feedback,raw.registry,turbulent,cp);
        models.applyContribution(std::move(feedback));
    }
    auto* pressureInputs=builtin.pressureInputs ? &*builtin.pressureInputs : nullptr;
    // 用户显式选定的预测式同样承担对应的力平衡。绝不由方程名或主变量名推测。
    if(pressureInputs) {
        const auto balance=pressureInputs->representation==PressurePredictorKind::Velocity
            ?SourceBalance::Velocity:SourceBalance::Momentum;
        auto predictor=raw.registry.at(pressureInputs->predictor.equation);
        if(predictor.sourceBalance==SourceBalance::None) {
            predictor.sourceBalance=balance;
            raw.registry.replace(std::move(predictor));
        } else if(predictor.sourceBalance!=balance)
            throw std::runtime_error(predictor.id+": sourceBalance conflicts with the selected pressure predictor");
    }
    SystemCompositionBuilder sources(raw,transformations,{OriginKind::Model,"configured source targets"});
    if (!solver.sources.enabled.empty()) {
        SystemContribution contribution;
        Physics::SourceContribution::contribute(contribution,solver.sources,raw.registry);
        sources.applyContribution(std::move(contribution));
    }
    for (auto* module:{&builtin,&sources,&models,&users}) module->finalizeMathematics();
    Physics::SourceContribution::validate(solver.sources,raw.registry);
    for (const auto* module:{&builtin,&models,&users})
        for (const auto& id:module->requiredStates) catalog.require(raw.state,id);
    const bool conductor=config.electric && config.electric->conductor;
    for (const auto& id:what.solutionVariables) {
        if(what.algorithm=="Projection" || conductor) {
            const std::string context=conductor?"Prescribed 3-D current":"Projection";
            if(!raw.state.contains(id))
                throw std::invalid_argument(context+" has no declared STATE for "+id);
            const auto& field=raw.state.at(id);
            if(field.readOnly() || field.role==StateRole::Derived)
                throw std::invalid_argument(context+" cannot promote the prescribed or derived STATE "+id+
                                            " to an independent unknown");
        }
        if (!raw.state.contains(id) && catalog.contains(id)) raw.state.add(catalog.solution(id));
        if (!raw.state.isSolution(id)) raw.state.selectSolution(id);
    }
    for (const auto& id:what.equations) {
        if (id=="Continuity" || id=="Momentum" || id=="Energy" || id=="PressureConstraint") continue;
        if (!raw.registry.contains(id))
            throw std::runtime_error("Selected WHAT equation has no definition: "+id);
    }
    for (const auto& equation:raw.registry.entries()) {
        raw.state.validateSymbols(equation.lhs);
        raw.state.validateSymbols(equation.rhs);
    }
    for (const auto& closure:raw.closures)
        for (const auto& output:closure.outputs)
            if (!raw.state.contains(output))
                throw std::runtime_error("Closure output has no declared STATE: "+output+" from "+closure.origin.source);

    Compose::addPlaneWalls(builtin,solver,raw.state);
    ExecutionProgram how;
    std::vector<NumericalBinding> which;
    if (config.authoredExecution) {
        how=*config.authoredExecution;
        how.explicitOrder=true;
    } else if (builtin.defaultPhysicalInterval || physics==PhysicsTemplateKind::HomogeneousMixture
            || (what.algorithm=="Explicit" && !users.execution.empty() && builtin.execution.empty())) {
        how.root=How::scope(ExecutionKind::Push,"");
    }

    for (const auto* module:{&builtin,&models,&users}) {
        for (const auto& requirement:module->placement)
            if (!how.explicitOrder || requirement.scope.rfind("slot:",0)!=0)
                how.requirements.push_back(requirement);
        if (!how.explicitOrder) {
            how.root.children.insert(how.root.children.end(),module->execution.begin(),module->execution.end());
            which.insert(which.end(),module->numerics.begin(),module->numerics.end());
        }
        for (const auto& residual:module->residuals) {
            auto prior=std::find_if(how.residuals.begin(),how.residuals.end(),
                [&](const auto& value){return value.id==residual.id;});
            if (prior==how.residuals.end()) how.residuals.push_back(residual);
            else if (prior->origin.kind!=OriginKind::User && residual.origin.kind==OriginKind::User) *prior=residual;
            else if (prior->origin.kind!=OriginKind::User || residual.origin.kind==OriginKind::User)
                throw std::runtime_error("Conflicting residual definitions: "+residual.id+" from "+prior->origin.source+" and "+residual.origin.source);
        }
    }

    const bool sharedPressure=hasConstraint(raw,"C_SHARED_PRESSURE");
    if(what.algorithm=="Projection") {
        if(!config.immiscible)throw std::invalid_argument("Projection needs a registered gas-liquid phase transport");
        if(what.gasTransferStage && !raw.registry.contains("particleGasTransfer"))
            throw std::invalid_argument("Projection.gasTransferStage needs an active particleGasTransfer equation");
        appendVolumeProjection(how,which,raw,*config.immiscible,config.particles.get(),what.pressureCorrectors,
                               what.gasTransferStage==GasTransferStage::PredictedMomentum);
    } else if (!how.explicitOrder && !what.algorithm.empty() && what.algorithm!="Explicit") {
        const auto kind=what.algorithm=="PISO" ? FDM::PressureCouplingPreset::PISO
            : what.algorithm=="SIMPLE" ? FDM::PressureCouplingPreset::SIMPLE
            : FDM::PressureCouplingPreset::PIMPLE;
        if (what.algorithm!=FDM::toString(kind))
            throw std::runtime_error("Unknown HOW preset: "+what.algorithm);
        const CouplingPresetRequest preset{what.algorithm,kind,what.outerCorrectors,what.pressureCorrectors,
            what.nonOrthogonalCorrectors,solver.pressure.relativeTolerance,solver.pressure.absoluteTolerance,
            {OriginKind::BuiltinPreset,what.algorithm}};
        if (sharedPressure) {
            if (preset.presetKind!=FDM::PressureCouplingPreset::PIMPLE)
                throw std::runtime_error("The built-in shared-pressure HOW is available as PIMPLE.");
            applyEulerianExecution(how,which,preset);
        } else {
            if (!pressureInputs || !hasConstraint(raw,pressureInputs->constraint)
                || !raw.registry.contains(pressureInputs->predictor.equation))
                throw std::runtime_error(preset.preset+": missing the declared predictor or continuity constraint for this HOW preset.");
            expandPressureHow(how,which,preset,*pressureInputs);
        }
    }

    for (auto binding:config.authoredNumerics) {
        binding.origin.kind=OriginKind::User;
        binding.explicitChoice=true;
        if (binding.origin.source.empty()) binding.origin.source="explicit WHICH";
        which.push_back(std::move(binding));
    }
    bool correction=false;
    bool fixedTimeIteration=false;
    const auto correctionMethod=[](std::string_view method) {
        return method=="PressureCorrection" || method=="ConservativePressureCorrection";
    };
    const auto iterationMethod=[](std::string_view method) {
        return method=="FixedTimeRelaxation" || method=="ConservativeFixedTimeRelaxation"
            || method=="FluxConsistency" || method=="ConservativeFluxConsistency"
            || method=="ResidualConvergence" || method=="ConservativeResidualConvergence";
    };
    const auto inspectMethods=[&](const auto& self, const ExecutionScope& scope)->void {
        if (scope.kind==ExecutionKind::EquationCall && std::any_of(which.begin(),which.end(),[&](const auto& binding){
                return appliesToCall(binding,scope.step,false)
                    && (correctionMethod(binding.method) || iterationMethod(binding.method));
            })) {
            const auto selected=resolveNumerics(scope.step,which);
            const auto& method=selected.value.method;
            correction |= correctionMethod(method);
            fixedTimeIteration |= iterationMethod(method);
        }
        for (const auto& child:scope.children) self(self,child);
    };
    if (pressureInputs && hasConstraint(raw,pressureInputs->constraint))
        inspectMethods(inspectMethods,how.root);
    TransformerRegistry transformers;
    if (correction) {
        transformers.registerTransformer(makePressureConstraintTransformer(*pressureInputs,fixedTimeIteration));
        if (!models.requestsTransformation("pressureConstraint"))
            models.requestTransformation({"pressureConstraint","selected pressure correction",100,true,{}});
    }
    transformers.registerTransformer(makeSharedPressureTransformer());
    result.executableSystem=TransformationPipeline::apply(raw,transformations,transformers,result.transformations);
    Physics::SourceContribution::validate(solver.sources,result.executableSystem.registry);
    if (how.root.children.empty() && how.root.step.equation.empty())
        throw std::runtime_error("No HOW calls declared. Select an algorithm preset or provide an execution program.");

    for (const auto* contributions:{&modelContributions,&config.userContributions})
        for (const auto& contribution:*contributions)
            for (const auto& requirement:contribution.providerRequirements)
                if (!requiresProvider(result,requirement.id))
                    result.runtime.providerRequirements.push_back({requirement.id, requirement.responsibility});

    std::vector<SourceTermProviderDescriptor> termProviders;
    for(const auto kind:solver.sources.enabled) {
        if(kind==FDM::SourceKind::WallHeat)
            termProviders.push_back(Physics::WallHeat::termProvider(solver.sources.wallHeat));
        else {
            auto providers=kind==FDM::SourceKind::Gravity?Physics::Gravity::termProviders(solver.sources.gravity)
                                                        :Physics::MRF::termProviders(solver.sources.rotating);
            termProviders.insert(termProviders.end(),providers.begin(),providers.end());
        }
    }
    auto numerical=selectNumerics(solver,std::move(which),std::move(termProviders));
    numerical.immiscible=config.immiscible;
    numerical.particles=config.particles;
    numerical.electric=config.electric;
    numerical.axialMagnetics=config.axialMagnetics;
    auto compiled=System::build(std::move(result),std::move(how),std::move(numerical),
        config.parallel.enabled,detectBuildCapabilities(),
        physics==PhysicsTemplateKind::SingleFluid && config.meshFiles.size()<=1);
    if (requiredPhaseInputs(programOf(compiled))) FDM::validatePressureCorrectionConfig(solver.pressure);
    NumericalCompiler::resolveSpatialInputs(solver,compiled.numericalSystem,
        config.parallel.enabled,config.meshFiles.size(),compiled.runtime,compiled.solvePlan.compiledProgram);
    for (const auto& closure:compiled.executableSystem.boundaryClosures) {
        if (!closure.packedState || !closure.packedState->requiredDiffusion) continue;
        const auto mu=NumericalCompiler::requireConservativeInputs(compiled.numericalSystem).molecularViscosity;
        if (!(mu>0) || !std::isfinite(mu))
            throw std::runtime_error(closure.id+": boundary requires finite positive molecular viscosity.");
        if(closure.viscousWall && closure.viscousWall->mu!=mu)
            throw std::runtime_error(closure.id+": wall law and compiled viscous transport have different viscosities.");
    }
    return compiled;
}
} // namespace SF::Application
