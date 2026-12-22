/// @file SF_systemBuilder.cpp
/// @brief Compile the composed WHAT, STATE, HOW and WHICH.

#include "SF_systemBuilder.h"
#include "SF_systemQuery.h"
#include "SF_solvePlan.h"
#include "SF_builtinState.h"
#include "SF_cell.h"

#include "SF_providerResolver.h"
#include "SF_lowering.h"
#include "SF_numericalCompiler.h"
#include "SF_stateRealization.h"
#include "core/system/SF_operationIds.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace SF::System {
namespace {

// 物理压力由动量相容确定。修正量及其响应仍由压力校正调用持有。
void bindWallMomentum(BoundaryClosureContract& closure,const Program& program) {
    auto& wall=*closure.viscousWall;
    const auto& numerical=program.numerics;
    const auto error=closure.id+": ";
    if(closure.packedState) {
        if(requiredPressureInputs(program))
            throw std::invalid_argument(error+"a thermal immersed wall needs a conservative energy balance. For a U,p response select stationaryNoSlip without temperature.");
        if(!wall.method.thermal || !NumericalCompiler::findUniqueRecipe(numerical,FDM::TermRole::Convection) ||
           std::any_of(numerical.operators.begin(),numerical.operators.end(),
                       [](const auto& op){return op.operation==Math::Op::Source;}))
            throw std::invalid_argument(error+"requires a source-free convective balance with thermal closure");
        return;
    }
    if(wall.method.thermal || !requiredPressureInputs(program))
        throw std::invalid_argument(error+"a mechanical wall needs an independent U,p response. For a conservative energy balance supply an explicit wall temperature law.");
    wall.response=numerical.facePrediction->response;
    const auto& steps=program.solve.compiledProgram.steps;
    const auto call=std::find_if(steps.begin(),steps.end(),[&](const auto& c){return c.source.occurrence==wall.response;});
    // requiredPressureInputs already checked the response and grad(p)/rho. The wall also
    // needs a physical p port, not a frozen scalar or a temporary pressure correction.
    const auto& cell=*cellEquation(*call);
    if(std::none_of(call->physicalResources.begin(),call->physicalResources.end(),[&](const auto& resource) {
           return resource.fields && resource.fields->cellVolumeBoundary && resource.fields->target==cell.potential;
       }))
        throw std::invalid_argument(error+wall.response+" requires a physical p boundary port");
    if(closure.publishesSamples()) {
        // Other spatial readers need their own cut support; they cannot borrow unclassified scalar neighbours.
        for(const auto& step:steps)
            if(step.source.occurrence!=wall.response && (cellEquation(step) || step.temporalResidual ||
                    ((step.spatialTerms || step.requiredHaloWidth>0) && !step.faceFlux && step.equationMethod!="PressureCorrection")))
                throw std::invalid_argument(error+"no immersed spatial samples bound for "+step.source.occurrence);
    }
    bool viscous=false;
    for(auto index:cell.terms) {
        const auto& term=numerical.operators.at(index);
        if(term.operation==Math::Op::Source) {
            const auto* acceleration=term.primitiveSource.uniform();
            if(!acceleration || term.fieldSource.bind || !term.coefficientState.empty())
                throw std::invalid_argument(error+wall.response+" needs a uniform acceleration or an explicit source boundary law at "+term.occurrence);
            for(int c=0;c<3;++c) {
                wall.forceDensity[c]+=cell.capacityValue*(term.coefficient*(*acceleration)[c]);
                if(!std::isfinite(wall.forceDensity[c]))
                    throw std::invalid_argument(error+"nonfinite force density at "+term.occurrence);
            }
            closure.reads.push_back(wall.response+"/"+term.formulaId+"@"+term.occurrence);
            continue;
        }
        // 在匀速平面上仅有法向穿流可输运动量。按已编译 RHS 的符号移到左端。
        if(term.operation==Math::Op::Div && term.recipe && term.recipe->role()==FDM::TermRole::Convection) {
            if(closure.isPlaneWall()) {
                wall.advectionDensity-=cell.capacityValue*term.coefficient;
                if(!std::isfinite(wall.advectionDensity))
                    throw std::invalid_argument(error+"nonfinite self-advection coefficient for the velocity boundary");
                closure.reads.push_back(wall.response+"/"+term.formulaId+"@"+term.occurrence);
            }
            continue;
        }
        if(viscous || !term.coefficientState.empty() || !term.viscousForm)
            throw std::invalid_argument(error+wall.response+" needs a single constant viscous term: "+term.occurrence);
        closure.reads.push_back(wall.response+"/"+term.formulaId+"@"+term.occurrence);
        wall.method.momentum=*term.viscousForm;
        if(closure.publishesSamples() && wall.method.momentum==FDM::ViscousForm::DeviatoricStress)
            closure.reads.push_back("visible tangential velocity support on each wall side");
        const double factor=*term.viscousForm==FDM::ViscousForm::DeviatoricStress?term.constantCoefficient:1.;
        wall.mu=cell.capacityValue*term.coefficient*factor;
        viscous=true;
    }
    if(!viscous || !(wall.mu>0.) || !std::isfinite(wall.mu))
        throw std::invalid_argument(error+wall.response+" needs positive finite viscosity in the selected momentum equation");
}

void requireProvider(
        ResolvedSimulationSystem& system, std::string id,
        std::string responsibility) {
    const auto found = std::find_if(
        system.runtime.providerRequirements.begin(),system.runtime.providerRequirements.end(),
        [&](const ProviderRequirement& value) { return value.id == id; });
    if (found == system.runtime.providerRequirements.end()) {
        system.runtime.providerRequirements.push_back(
            {std::move(id),std::move(responsibility)});
    }
}

void requireRuntimeService(
        ResolvedSimulationSystem& system, std::string id,
        std::string reason) {
    const auto found = std::find_if(
        system.runtime.runtimeServiceRequirements.begin(),
        system.runtime.runtimeServiceRequirements.end(),
        [&](const RuntimeServiceRequirement& value) { return value.id == id; });
    if (found == system.runtime.runtimeServiceRequirements.end()) {
        system.runtime.runtimeServiceRequirements.push_back(
            {std::move(id),std::move(reason)});
    }
}

void deriveExecutionComposition(
        ResolvedSimulationSystem& system, bool parallel) {
    const bool eulerianOperations = std::any_of(
        system.runtime.operationBindings.begin(),
        system.runtime.operationBindings.end(),
        [](const ResolvedOperationBinding& binding) {
            return binding.provider == "flow.eulerian-pressure";
        });
    for (const auto& binding : system.runtime.operationBindings) {
        if (binding.status == BindingStatus::Resolved) {
            requireProvider(system,binding.provider,
                            "execute compiled operation '"+binding.operation+"'");
        }
    }

    if (requiresProvider(system,"equation.level-set")
        || (requiresProvider(system,"flow.conservative") && !requiredPressureInputs(programOf(system))
            && !requiresProvider(system,"thermodynamics.homogeneous") && !requiresProvider(system,"equation.mixture")))
        requireProvider(system,"thermodynamics.single-fluid","bind the conservative single-fluid equation set");

    requireRuntimeService(system,"execution.contract",
                          "honor halo, canonical COPY, and SUM contracts");
    if (parallel) {
        requireRuntimeService(system,"mpi.distributed",
                              "execute distributed ownership contracts");
    }
    const bool needsHypre = eulerianOperations
        || std::any_of(
            system.executableSystem.operations.begin(),
            system.executableSystem.operations.end(),
            [&](const ExecutableOperation& operation) {
                return hasOperation(system.runtime.report,operation.operation)
                    && (std::find(operation.requirements.begin(),
                                 operation.requirements.end(),
                                 OperationCapability::PressureLinearSolve)
                        != operation.requirements.end()
                        || std::find(operation.requirements.begin(),operation.requirements.end(),OperationCapability::SparseLinearSolve)!=operation.requirements.end());
            })
        || hasOperation(system.runtime.report,OpIds::IbmKktSolve);
    if (needsHypre) {
        requireProvider(system,"linear.hypre",
                        "bind selected sparse linear solve");
        requireRuntimeService(system,"mpi.initialized",
                              "HYPRE requires an initialized MPI context");
    }
}

} // namespace

ResolvedSimulationSystem build(
        ResolvedSimulationSystem result,
        ExecutionProgram execution, NumericalSelection which,
        bool parallel, const BuildCapabilities& capabilities,bool singleFluidPatch) {
    result.timeRecipe=which.recipes.time;

    requireTargetStates(result.executableSystem.state,execution.root);
    result.numericalSelection=std::move(which);
    auto& boundaries=result.executableSystem.boundaryClosures;
    const bool standaloneStages=singleFluidPatch && !parallel
        && std::all_of(boundaries.begin(),boundaries.end(),[](const auto& closure) {
            return closure.packedState && closure.packedState->stationaryStageReady;
        });
    Lowering::compileSystem(result,execution,result.numericalSelection,standaloneStages);
    const auto& program=programOf(result);
    if(program.numerics.projectedStages() && (!singleFluidPatch || parallel))
        throw std::invalid_argument("Stage pressure projection needs a single serial patch; distributed stage response publication is unavailable");
    for (auto& closure:boundaries) {
        if(closure.viscousWall) {
            if(!singleFluidPatch || parallel || requiredPhaseInputs(program))
                throw std::invalid_argument(closure.id+": viscous compatibility requires a serial single patch");
            bindWallMomentum(closure,program);
        }
        if (!closure.packedState) continue;
        auto& backing=*closure.packedState;
        const int executed=requiredPackedComponents(result.executableSystem.state,result.solvePlan.compiledProgram,backing.storage);
        if (!backing.components) backing.components=executed;
        if (executed<=0 || executed!=backing.components)
            throw std::runtime_error(closure.id+": boundary requires the executed packed STATE "+backing.storage
                +" with "+std::to_string(backing.components)+" components.");
        if (backing.requiredDiffusion) {
            const auto* diffusion=NumericalCompiler::findUniqueRecipe(result.numericalSystem,FDM::TermRole::Diffusion);
            if (!diffusion || diffusion->diffusion()!=*backing.requiredDiffusion)
                throw std::runtime_error(closure.id+": boundary requires active "+std::string(FDM::toString(*backing.requiredDiffusion))
                    +" viscous diffusion in the compiled balance.");
            if (!singleFluidPatch || parallel || requiredPhaseInputs(program) || requiredPressureInputs(program))
                throw std::runtime_error(closure.id+": fixed-geometry viscous boundary requires a serial single-fluid conservative patch.");
        }
    }
    for (const auto& provider:result.numericalSystem.providerRequirements)
        requireProvider(result,provider,"execute a compiled mathematical term binding");
    // A declared equation without HOW lowering is an explicit capability gap;
    // it must never inherit the Flow timestep merely for report ownership.
    const bool nativeTurbulence=std::any_of(result.runtime.operationBindings.begin(),
        result.runtime.operationBindings.end(),[](const auto& binding) {
            return binding.operation==OpIds::TurbulenceAdvance;
        });
    result.runtime.requirements.push_back({"SingleFluidTurbulenceScope",nativeTurbulence,
        !nativeTurbulence || (!parallel && !requiredPhaseInputs(programOf(result))),
        "native RAS transport is single-fluid, serial, single patch; pressure/MPI remain unsupported; immersed boundary requires matching viscous wall capability"});
    if (requiredPhaseInputs(programOf(result))
        && (!std::isfinite(result.numericalSelection.dt.maxDeltaT) || result.numericalSelection.dt.maxDeltaT<=0))
        throw std::runtime_error("Shared-pressure phase execution requires finite positive maxDeltaT.");
    const bool eulerianTurbulence=std::any_of(result.runtime.operationBindings.begin(),result.runtime.operationBindings.end(),
        [](const auto& binding) {return binding.provider=="flow.eulerian-turbulence";});
    result.runtime.requirements.push_back({"EulerianTurbulenceScope",eulerianTurbulence,
        !eulerianTurbulence || !parallel,
        "native Eulerian turbulence uses the existing serial single-block phase transport backend; distributed/multi-patch execution is unavailable"});
    if (eulerianTurbulence && parallel) {
        result.runtime.report.status=RuntimeStatus::Unsupported;
        result.runtime.report.reason+=" Native Eulerian turbulence has no distributed/multi-patch phase transport provider.";
    }
    result.runtime.requirements.push_back({
        "EulerianGlobalDof",true,true,"canonical cell ownership"});
    // 共享面的 canonical flux identity 需要真实的 rank-to-rank 通信；
    // serial stub 不构成并行能力。
    result.runtime.requirements.push_back({
        "CanonicalFace",parallel,
        !parallel || capabilities.mpi,
        "one owner computes each shared face flux"});
    // Backend availability 是 host 事实（BuildCapabilities），case 只回答
    // “是否需要”。编译器把两者相比，得到 required/available/reason 三者一致
    // 的 RuntimeRequirement，并在 validation 阶段 fail-fast。
    const bool constraintDof = parallel && std::any_of(
        result.rawSystem.state.symbols().begin(),result.rawSystem.state.symbols().end(),
        [](const StateSymbol& unknown) {
            return unknown.location==VariableLocation::BodyConstraint
                || unknown.location==VariableLocation::SurfaceConstraint;
        });
    result.runtime.requirements.push_back({
        "ConstraintGlobalDof",constraintDof,
        !constraintDof || capabilities.canonicalConstraintDof,
        "unique owner for Lambda/lambda and sparse J/S edges"});
    const bool distributedSolve = hasOperation(result.runtime.report,OpIds::IbmKktSolve);
    result.runtime.requirements.push_back({
        "DistributedLinearSystem",distributedSolve,
        !distributedSolve || capabilities.distributedLinearSystem,
        "GlobalDofId is mapped to backend rows outside equation assembly"});
    const bool coupledPseudoTime=parallel && std::any_of(result.solvePlan.compiledProgram.steps.begin(),
        result.solvePlan.compiledProgram.steps.end(),[](const auto& call) {return call.equationMethod=="LevelSetReinitialization";});
    result.runtime.requirements.push_back({"LevelSetCoupledPseudoTime",coupledPseudoTime,!coupledPseudoTime,
        "multi-patch reinitialization requires an unimplemented coupled pseudo-time boundary/halo scheduler; physical advection remains supported"});
    if (coupledPseudoTime) {
        for (auto& binding:result.runtime.operationBindings) if (binding.operation==OpIds::LevelSetPseudoStage) {
            binding.status=BindingStatus::Unsupported;binding.provider.clear();
            binding.reason="multi-patch level-set reinitialization requires an implemented coupled pseudo-time boundary/halo scheduler";
        }
        result.runtime.report=reportOperationBindings(result.solvePlan,result.runtime.operationBindings);
    }
    deriveExecutionComposition(result,parallel);
    if (std::any_of(result.solvePlan.compiledProgram.steps.begin(),result.solvePlan.compiledProgram.steps.end(),
        [](const auto& call) {return call.backendProvider==ScalarOps::Provider || call.backendProvider==ScalarOps::TransportProvider || call.backendProvider==ScalarOps::SharedFluxProvider || call.backendProvider==ScalarOps::CapacityProvider;})) {
        if (parallel) throw std::runtime_error("Unsupported: scalar provider is serial single patch; MPI execution unavailable.");
        if (!std::isfinite(result.numericalSelection.dt.maxDeltaT) || result.numericalSelection.dt.maxDeltaT<=0)
            throw std::runtime_error("Scalar explicit fixed dt must be finite and positive.");
    }
    return result;
}

} // namespace SF::System
