#include "SF_sstMethod.h"
#include "SF_affine.h"
#include "SF_block.h"
#include "SF_cell.h"
#include "SF_scalarMethod.h"
/// @file SF_systemPrinter.cpp
/// @brief 打印 case 最终数学身份，不参与求解和状态修改。

#include "SF_systemPrinter.h"
#include "SF_numericalCompiler.h"
#include "core/system/SF_operationIds.h"
#include "SF_eulerianAssembly.h"
#include "SF_eulerianTurbulence.h"


#include "SF_config.h"
#include "SF_executionContract.h"
#include "SF_stateRealization.h"

#include <algorithm>
#include <string>
#include <sstream>
#include <vector>

namespace SF::System {
namespace {

const char* boundaryLaw(BCType type) {
    switch (type) {
        case FIXED_VALUE: return "fixedValue";
        case ZERO_GRADIENT: return "zeroGradient";
        case SYMMETRY: return "symmetry";
        case SLIP_WALL: return "slipWall";
        case EMPTY: return "empty";
    }
    return "unknown";
}

const char* boundaryLaw(ThermalBCType type) {
    switch (type) {
        case ThermalBCType::FixedTemperature: return "fixedTemperature";
        case ThermalBCType::ZeroGradient: return "zeroGradient";
        case ThermalBCType::Adiabatic: return "adiabatic";
        case ThermalBCType::HeatFlux: return "heatFlux";
        case ThermalBCType::Empty: return "empty";
    }
    return "unknown";
}

const char* roleName(StateRole role) {
    switch (role) {
        case StateRole::Primary: return "primary";
        case StateRole::Transported: return "transported";
        case StateRole::Algebraic: return "algebraic";
        case StateRole::Multiplier: return "multiplier";
        case StateRole::Derived: return "derived";
    }
    return "unknown";
}

const char* storageName(StorageBinding binding) {
    switch (binding) {
        case StorageBinding::PackedDistributed: return "packed-distributed";
        case StorageBinding::NamedDistributed: return "named-distributed";
        case StorageBinding::ProviderDistributed: return "provider-distributed";
        case StorageBinding::TransientWorkspace: return "transient-workspace";
        case StorageBinding::SpecializedExecutor: return "specialized-executor";
    }
    return "unknown";
}

bool isPressureConstraint(const std::string& id) {
    return id == "pSimple" || id == "E_SHARED_PRESSURE";
}

bool isAuxiliaryUnknown(const StateSymbol& unknown) {
    return unknown.id == "p" || unknown.id == "deltaP"
        || (unknown.id.size() >= 3
            && unknown.id.compare(unknown.id.size() - 3, 3, "Aux") == 0);
}

bool isConstraintUnknown(const StateSymbol& unknown) {
    return unknown.location == VariableLocation::BodyConstraint
        || unknown.location == VariableLocation::SurfaceConstraint;
}

bool isSolidUnknown(const StateSymbol& unknown) {
    return unknown.location == VariableLocation::SolidGlobal;
}

std::string unknownDescription(const StateSymbol& unknown) {
    std::ostringstream output;
    output << "  " << unknown.id << "  " << unknown.name
           << "  [" << toString(unknown.location) << ", "
           << toString(unknown.ownership) << ", components="
           << unknown.components << ", role=" << roleName(unknown.role)
           << ", storage=" << storageName(unknown.storageBinding);
    if (!unknown.storageKey.empty()) {
        output << ":" << unknown.storageKey;
        if (unknown.componentOffset != 0) {
            output << "@" << unknown.componentOffset;
        }
    }
    output << ", initial=" << unknown.initializationRequired << ", boundary=" << unknown.boundaryRequired
           << ", runtime-storage=" << unknown.runtimeStorageRequired << ", origin=" << toString(unknown.origin.kind) << ":" << unknown.origin.source;
    if (unknown.constantValue) output << ", value=" << *unknown.constantValue;
    output << "]\n";
    return output.str();
}

void printUnknownSection(
        std::ostringstream& output,
        const char* title,
        const ResolvedSimulationSystem& system,
        bool (*predicate)(const StateSymbol&)) {
    output << "\n" << title << "\n";
    bool printed = false;
    for (const auto& unknown : system.executableSystem.state.symbols()) {
        if (predicate(unknown)) {
            output << unknownDescription(unknown);
            printed = true;
        }
    }
    if (!printed) output << "  (none)\n";
}

bool isStateUnknown(const StateSymbol& unknown) {
    return !isAuxiliaryUnknown(unknown) && !isConstraintUnknown(unknown)
        && !isSolidUnknown(unknown);
}

std::string constraintId(const std::string& id) {
    if (isPressureConstraint(id)) return "C_INCOMPRESSIBILITY";
    return id;
}

void printMathematicalCoverage(std::ostringstream& out,const ResolvedSimulationSystem& system) {
    const auto& equations=system.executableSystem;
    const auto& program=system.solvePlan.compiledProgram;
    out << "\nTIME / CONFIGURED INTENT AND ACTUAL EXECUTION\n";
    const bool advances=requiresOperation(system.runtime,OpIds::TimeCommit);
    if(advances)
        out << "  configured recipe: " << FDM::toString(system.timeRecipe.id()) << "\n"
            << "  stepAlignment: " << Time::toString(system.numericalSystem.dt.stepAlignment) << "\n";
    else out << "  no physical clock commit, recipe and dt selection inactive\n";
    if (program.hasTemporalRoot) {
        out << "  actual treatment: compiled recipe stages, count=" << system.numericalSystem.time.recipe.stageCount()
            << "; common physical dt, one terminal clock commit\n";
        const auto& recipe=system.numericalSystem.time.recipe;
        for (int i=0;i<recipe.stageCount();++i) {
            out << "    stage " << i << " abscissa=" << recipe.stage(i).abscissa;
            if(system.numericalSystem.projectedStages())
                out << " output abscissa=" << recipe.outputAbscissa(i)
                    << " projection beta=" << recipe.responseWeight(i) << " rAU=beta*dt/rho";
            out << "\n";
        }
    } else out << "  actual treatment: authored fixed-time HOW with compiled numerical input/output operations; no recipe RK stages\n"
        << "  corrector/outer/pseudo-time loops do not advance the physical clock\n";
    out << "\nMATHEMATICAL EXECUTION COVERAGE\n";
    for (const auto& equation:equations.registry.entries()) {
        out << "  equation " << equation.id << " origin=" << toString(equation.origin.kind)
            << ":" << equation.origin.source << "\n    WHAT: " << formulaText(equation) << "\n"
            << "    mathematical signature: " << Math::text(equation.lhs.signature()) << "\n";
        if(equation.sourceBalance!=SourceBalance::None)
            out << "    sourceBalance: " << toString(equation.sourceBalance) << "\n";
        const auto consumers=equationConsumers(equations,program,equation.id);
        if (consumers.empty()) out << "    BLOCKED: no compiled consumer\n";
        for (const auto* call:consumers) {
            out << "    HOW: " << call->source.occurrence << " equation=" << call->source.equation
                << " target=" << targetText(call->source.target) << "\n    WHICH: " << call->equationMethod
                << " provider=" << call->backendProvider << "\n";
            for(const auto& part:call->calls)if(part.equation==equation.id && part.equation!=call->source.equation)
                out << "      mathematical member output: " << part.target << "\n";
            if(std::find(call->sourceMathInputs.begin(),call->sourceMathInputs.end(),equation.id)!=call->sourceMathInputs.end())
                out << "      compiled mathematical input to " << call->source.equation << "\n";
            if (!call->temporalMethod.empty()) out << "      actual treatment: " << call->temporalMethod << "\n";
            for (const auto& read:call->stateUses) out << "      STATE read " << targetText({read.symbol,read.kind})
                << " version=" << toString(read.version) << (read.halo ? " halo-required" : " owner/view") << "\n";
            for (const auto& resource:call->target.resources) out << "      STATE target storage=" << resource.storage
                << " slice=" << resource.componentOffset << "+" << resource.components << "\n";
            for (const auto& need:call->requirements) out << "      requires " << need << "\n";
        }
        out << "    actual compiled leaves (shared fusion/constraint leaves may have several mathematical members):\n";
        for (const auto* node:equationOperations(equations,system.solvePlan,equation.id))
            out << "      " << node->operation << " provider=" << node->provider << " occurrence=" << node->occurrence << "\n";
        for (const auto& change:system.rawSystem.modifications)
            if (change.kind==ModificationKind::Extend && change.targetId==equation.id)
                out << "    added term origin=" << toString(change.origin.kind) << ":" << change.origin.source
                    << " canonical contribution=" << change.detail << "\n";
    }
    for (const auto& constraint:equations.constraints) {
        out << "  constraint " << constraint.id << " origin=" << toString(constraint.origin.kind)
            << ":" << constraint.origin.source << "\n    WHAT: " << constraint.equation
            << "\n    STATE multiplier: " << (constraint.multiplierUnknown.empty()?"none":constraint.multiplierUnknown)
            << "\n    realized by mathematical members:";
        for (const auto& id:constraint.equations) out << " " << id;
        if (constraint.equations.empty()) out << " BLOCKED: no realization references";
        out << "\n";
    }
    for (const auto& closure:equations.closures) {
        out << "  closure: " << closure.description << " origin=" << toString(closure.origin.kind)
            << ":" << closure.origin.source << "\n    equation references:";
        for (const auto& id:closure.equations) out << " " << id;
        out << "\n    STATE references:";
        for (const auto& id:closure.states) out << " " << id;
        out << "\n";
        for (const auto& call:program.steps) {
            bool related=false;
            for (const auto& id:closure.equations) {
                const auto consumers=equationConsumers(equations,program,id);
                related=related || std::find(consumers.begin(),consumers.end(),&call)!=consumers.end();
            }
            for (const auto& id:closure.states)
                related=related || std::any_of(call.stateUses.begin(),call.stateUses.end(),[&](const auto& use){return use.symbol==id;})
                    || std::any_of(call.stateEffects.begin(),call.stateEffects.end(),[&](const auto& effect){return effect.symbol==id;});
            if (related) out << "    producer/consumer occurrence=" << call.source.occurrence
                << " method=" << call.equationMethod << " provider=" << call.backendProvider << "\n";
        }
        if (closure.equations.empty() && closure.states.empty()) out << "    BLOCKED: no realization reference\n";
        out << "    declaration only; no extra PDE, array, loop or refresh implied\n";
    }
    out << "  Boundary/halo/reduction/publication/commit operations are infrastructure or numerical lifecycle; not additional PDEs.\n"
        << "  Exact scopes, repetition limits, termination and operation order follow in COMPILED SOLVE PLAN.\n";
}

void printNumericalSystem(
        std::ostringstream& output,
        const CompiledNumericalSystem& numerical,const CompiledExecutionProgram& program,const EquationRegistry& equations) {
    output << "\nCOMPILED NUMERICAL SYSTEM\n"
           << "  required halo width : " << numerical.halo.storage() << "\n"
           << "  direct face layers  : " << numerical.halo.direct() << "\n"
           << "  source box layers   : " << numerical.halo.box << "\n";
    if (numerical.facePrediction)
        output << "  face prediction : surfaceFlux(" << numerical.facePrediction->velocity
               << (numerical.facePrediction->velocityView==TargetKind::Working?" Working":" Physical")
               << ") -> " << numerical.facePrediction->symbol << " Working; response=" << numerical.facePrediction->response << "; selected RhieChow; owner=FaceFluxExecution (no pressure solver required); oriented cofactor-weighted volume rate [0 3 -1 0 0 0 0]\n";
    for(const auto& call:program.steps)if(const auto* cell=cellEquation(call)) {
        const auto& momentum=*cell;
        const auto& time=equations.at(call.source.equation).lhs.occurrence();
        output << "  compiled cell equation : step=" << call.source.occurrence
               << " equation=" << call.source.equation << " target=" << call.target.symbol << " time=" << (time.empty()?"lhs":time)
               << " spatial/source occurrences=" << momentum.terms.size()
               << "; actual weighted spatial/point kernels; potential=" << momentum.potential << " capacity=" << momentum.capacity << " value=" << momentum.capacityValue << "\n";
    }
    if (numerical.pressureOperator) {
        if(numerical.projectedStages())
            output << "  pressure treatment: single serial patch, one explicit momentum evaluation per stage\n"
                   << "    freeze H_i, iterate U*=H_i-beta_i*dt*grad(p)/rho and RhieChow with the same rAU\n"
                   << "    publish corrected U, p and phi before the next stage. RK history uses projected velocity\n";
        else
            output << "  configured pressure treatment: one physical interval, first predictor R(U_n), "
                   << "repeated outer predictors use U_n + dt R(U_k)\n";
        if(!program.residuals.empty())
            output << "  pressure stopping: compiled residual definitions for the current iterate and continuity\n";
    }
    if (numerical.conservative && numerical.conservative->smoothFlux==FDM::SmoothFlux::Central6)
        output << "  Smooth Euler flux: central6 on six physical nodes when both TENO6 directions retain every substencil\n"
               << "    otherwise use the selected two-state flux. Uniform Cartesian support checked at mesh binding.\n";
    if (numerical.conservative && numerical.conservative->positivity) {
        output << "  Euler positivity: convexFlux, reserve=" << numerical.conservative->positivity->reserve
               << ", characteristic increments around the face mean, state and shared-flux limiting, local Lax-Friedrichs reference\n"
               << "    every Euler substep, directional CFL includes prescribed boundary states; "
                  "uniform Cartesian single patch and active endpoints checked at mesh binding\n";
    }
    if (numerical.operators.empty()) {
        output << "  bound Equation occurrences : (none)\n";
    } else {
        output << "  bound Equation occurrences\n";
        for (const auto& term : numerical.operators) {
            output << "    step=" << term.callOccurrence << " " << term.formulaId << "@" << term.occurrence
                   << " -> " << term.output << " " << term.operatorName()
                   << "(" << term.primary;
            if (!term.secondary.empty()) output << "," << term.secondary;
            output << ") -> " << (term.recipe
                ? FDM::toString(term.recipe->id()) : "provider-defined")
                   << " provider=" << term.provider
                   << " owner=" << term.providerOwner
                   << " compiledData="
                   << (term.compiledDataAvailable ? "available" : "none")
                   << " side="
                   << (term.side==CompiledSpatialBinding::Side::Right ? "right" : "left");
            if(term.equationMethod=="ConservativeResidual" && term.recipe && term.recipe->role()==FDM::TermRole::Diffusion && term.output=="rhoE")
                output<<" (stress work and heat conduction)";
            output << " coefficient=" << term.coefficient;
            if(term.primitiveSource) {
                if(const auto* g=term.primitiveSource.uniform())
                    output<<" uniform acceleration=("<<g->x<<","<<g->y<<","<<g->z<<") m/s^2";
                else output<<" pointwise acceleration";
                if(numerical.projectedStages()) output<<", once per explicit stage before pressure iterations";
            }
            if(!term.coefficientState.empty())output<<" field coefficient="<<term.coefficientState;
            if(term.viscousForm==FDM::ViscousForm::DeviatoricStress)
                output<<"; arithmetic face dynamic viscosity; full deviatoric symmetric gradient; one oriented traction per face; serial orthogonal cell geometry";
            if (term.executionEquationId!=term.formulaId)
                output << " execution=" << term.executionEquationId;
            if (term.recipe)
                output << " [" << FDM::toString(term.recipe->temporalRole())
                       << ", halo=" << term.recipe->haloWidth() << "]";
            if (term.recipe && term.recipe->fdWeno()) {
                output << " [FDWENO5: split nodal flux with " << FDM::toString(term.recipe->flux());
                if (term.recipe->waveSpeed()!=FDM::WaveSpeed::None)
                    output << ", waveSpeed=" << FDM::toString(term.recipe->waveSpeed());
                output << ", characteristic flux reconstruction]";
            } else if (term.recipe && term.recipe->role()==FDM::TermRole::Convection
                    && term.recipe->convection()!=FDM::ConvectionScheme::Upwind1) {
                const auto scheme=term.recipe->convection();
                output << " [StateWENO: reconstruct states, face flux=" << FDM::toString(term.recipe->flux())
                       << ", " << FDM::toString(scheme)
                       << ", scalar points per side=" << FDM::stateScalarWidth(scheme)
                       << ", face points=" << 2*term.recipe->haloWidth() << "]";
            }
            output << "\n";
            for(const auto& read:term.fieldSource.inputs) {
                output << "      bound source input " << read.symbol << " version=" << toString(read.version) << " (publication checked by STATE reader)\n";
                for(const auto& publisher:program.steps)if(publisher.target.symbol==read.symbol
                    && std::any_cast<CompiledAffineEquation>(&publisher.providerContract))
                    output << "        relation publisher step=" << publisher.source.occurrence << " equation=" << publisher.source.equation
                        << " operation=" << (read.version==StateVersion::Stage || !publisher.stageLocal ? publisher.backendOperation : publisher.temporalPublish) << "\n";
            }
            for(const auto& evaluation:term.fieldSource.evaluation)output << "      source evaluation " << evaluation << "\n";
        }
    }
    output << "  workspace requirements\n";
    if (numerical.workspaceRequirements.empty()) output << "    (none)\n";
    for (const auto& requirement : numerical.workspaceRequirements) {
        output << "    " << requirement << "\n";
    }
    output << "  provider requirements\n";
    if (numerical.providerRequirements.empty()) output << "    (none)\n";
    for (const auto& requirement : numerical.providerRequirements) {
        output << "    " << requirement << "\n";
    }
}

void printAlgebraicConstraints(
        std::ostringstream& output,
        const ResolvedSimulationSystem& system) {
    output << "\nALGEBRAIC CONSTRAINTS\n";
    bool printed = false;
    std::vector<std::string> emitted;
    const auto emit = [&](const std::string& id, const std::string& name) {
        const std::string displayId = constraintId(id);
        if (std::find(emitted.begin(), emitted.end(), displayId)
            != emitted.end()) return;
        emitted.push_back(displayId);
        output << "  " << displayId << "  " << name << "\n";
        printed = true;
    };
    for (const auto& constraint : system.executableSystem.constraints) {
        emit(constraint.id, constraint.name);
    }
    if (!printed) output << "  (none)\n";
}

bool contains(const std::vector<std::string>& values, const std::string& value) {
    return std::find(values.begin(), values.end(), value) != values.end();
}

bool hasConstraintVariables(const ResolvedSimulationSystem& system) {
    return std::any_of(
        system.executableSystem.state.symbols().begin(),
        system.executableSystem.state.symbols().end(),
        [](const StateSymbol& unknown) {
            return unknown.location == VariableLocation::BodyConstraint
                || unknown.location == VariableLocation::SurfaceConstraint;
        });
}

std::string requirementStatus(
        const ExecutionRequirement& requirement,
        const ResolvedSimulationSystem& system) {
    if (requirement.required) return requirement.available ? "OK" : "MISSING";
    if (requirement.name == "ConstraintGlobalDof"
        && hasConstraintVariables(system)) return "serial-only";
    return "not-required";
}

void printContributions(
        std::ostringstream& output,
        const ResolvedSimulationSystem& system) {
    output << "\nCONTRIBUTIONS\n";
    if (system.rawSystem.contributions.empty()) {
        output << "  (none)\n";
        return;
    }
    for (const auto& contribution : system.rawSystem.contributions) {
        output << "  " << toString(contribution.origin.kind) << ": "
               << contribution.id << " module=" << contribution.module;
        if (!contribution.name.empty()) output << "  " << contribution.name;
        output << "\n";
    }
    for (const auto& symbol:system.rawSystem.state.symbols())
        output << "  STATE " << symbol.id << " <- " << symbol.origin.source << "\n";
    for (const auto& closure:system.rawSystem.closures) if (!closure.outputs.empty()) {
        output << "  closure outputs:";
        for (const auto& id:closure.outputs) output << " " << id;
        output << " <- " << closure.origin.source << "\n";
    }
    for (const auto& modification : system.rawSystem.modifications) {
        output << "  modification: " << toString(modification.kind) << " "
               << modification.targetKind << " " << modification.targetId
               << "  origin=" << toString(modification.origin.kind) << ":" << modification.origin.source << "\n";
    }
}

void printRawSystem(
        std::ostringstream& output,
        const ResolvedSimulationSystem& system) {
    if (system.executableSystem.immersed) {
        const auto& d=*system.executableSystem.immersed;
        const bool ghost=d.enforcement==FDM::IBMEnforcement::GhostCell;
        output << "\nFROZEN IBM SELECTION\n  implementation=" << (ghost ? "ghostCellIBM" : FDM::toString(d.algorithm))
               << " enforcement=" << FDM::toString(d.enforcement) << " support=" << FDM::toString(d.support);
        if (ghost) {
            output << "\n  mathematical semantics: boundary closure before spatial operators"
                   << "\n  wall closure="
                << (d.wallClosure==FDM::ImmersedWallClosure::EulerSlip
                    ?"eulerSlip":"noSlip") << "\n";
            if (d.wallClosure==FDM::ImmersedWallClosure::StationaryNoSlip) {
                using Law=FDM::WallTemperature::Law;
                const auto& t=d.wallTemperature;
                if(!t) output<<"  mechanical samples, no thermal field\n";
                else if (t->law==Law::Adiabatic) output<<"  temperature=adiabatic\n";
                else if (t->law==Law::FixedValue) output<<"  temperature=fixedValue "<<t->value<<" K\n";
                else output<<"  temperature=fixedGradient "<<t->value<<" K/m into fluid\n";
            }
        } else {
            output << " normalization=" << FDM::toString(d.surfaceNormalization)
                << "\n  mathematical semantics: " << d.variational.stationaryFunctional
                << "\n  fluid port: rho / U -> rhoU / rhoE; conservative five-variable implementation only"
                << "\n  provider support and AST are validated independently of this selection.\n";
        }
    }
    output << "\nRAW EQUATION SYSTEM\n  constraints:\n";
    if (system.rawSystem.constraints.empty()) output << "    (none)\n";
    for (const auto& constraint : system.rawSystem.constraints) {
        output << "    " << constraint.id << "  " << constraint.name << "\n";
    }
}

void printTransformations(
        std::ostringstream& output,
        const ResolvedSimulationSystem& system) {
    output << "\nSYSTEM TRANSFORMATIONS\n";
    if (system.transformations.empty()) output << "  (none)\n";
    for (const auto& transformation : system.transformations) {
        output << "  " << transformation.descriptor.id
               << "  " << transformation.descriptor.name
               << "  status=" << toString(transformation.state) << "\n"
               << "    reason: " << transformation.reason << "\n";
        if (!transformation.generatedEquations.empty()) {
            output << "    generated equations:";
            for (const auto& id : transformation.generatedEquations) {
                output << " " << id;
            }
            output << "\n";
        }
        if (!transformation.generatedOperators.empty()) {
            output << "    generated operators:";
            for (const auto& id : transformation.generatedOperators) {
                output << " " << id;
            }
            output << "\n";
        }
    }
}

void printCompiledBindings(
        std::ostringstream& output,
        const ResolvedSimulationSystem& system) {
    output << "\nCOMPILED EQUATION BINDINGS\n";
    if (system.executableSystem.compiledEquations.empty()) {
        output << "  (none)\n";
        return;
    }
    for (const auto& equation : system.executableSystem.compiledEquations) {
        output << "  " << equation.equationId
               << "  operator=" << equation.operatorBinding
               << "  matrix=" << (equation.assemblesMatrix ? "yes" : "no")
               << "  rhs=" << (equation.assemblesRhs ? "yes" : "no") << "\n";
        for (const auto& resource : equation.resources) {
            output << "    " << resource.symbol << " -> " << resource.storage
                   << "[" << resource.componentOffset << ":"
                   << resource.components << "]"
                   << "  access=" << toString(resource.access)
                   << "  boundary="
                   << (resource.boundaryFreshnessRequired ? "fresh" : "not-required")
                   << "  sync=" << toString(resource.synchronization) << "\n";
        }
    }
}

void printPlanNode(
        std::ostringstream& output,
        const SolvePlanNode& node,
        int depth) {
    output << std::string(static_cast<std::size_t>(depth*2),' ')
           << toString(node.kind) << "  " << node.id;
    if (!node.name.empty()) output << "  " << node.name;
    if (node.repetitions != 1) output << "  repeat=" << node.repetitions;
    if (!node.terminationSignal.empty()) {
        output << "  maxIterations=" << node.repetitions
               << "  termination=" << node.terminationSignal;
    }
    if(!node.residuals.empty()) {
        output << (node.checkAtEntry?" while-res=":" res=") << (node.residualAll?"AND":"OR") << " min=" << node.minimumIterations
               << " max=" << node.repetitions << " onMaximum=" << (node.failOnMaximum?"fail":"continue-explicit");
        for(const auto& r:node.residuals)output << " [" << r.id << "@" << r.occurrence << " kind=" << toString(r.kind)
            << " component="<<r.component<<" norm=" << toString(r.norm) << " normalization=" << toString(r.normalization)
            << " atol=" << r.absoluteTolerance << " rtol=" << r.relativeTolerance << " scale=" << r.scale << "]";
    }
    if (!node.operation.empty()) {
        output << "  operation=" << node.operation << " provider=" << node.provider;
        if(node.operation==OpIds::TimeCommit)output << " role=physical-clock-advance";
        else if(node.kind==PlanNodeKind::Commit)output << " role=state/result-publication(no-clock)";
    }
    output << "\n";
    for (const CompiledMathRef& call:node.equationCalls) {
        output << std::string(static_cast<std::size_t>((depth+1)*2),' ')
               << call.equation << " -> " << call.target << "\n";
    }
    for (const auto& child : node.children) {
        printPlanNode(output,child,depth+1);
    }
}

void printCompiledPlan(
        std::ostringstream& output,
        const ResolvedSimulationSystem& system) {
    output << "\nCOMPILED SOLVE PLAN\n";
    if (system.runtime.report.status!=RuntimeStatus::Runnable)
        output << "  NOT EXECUTABLE: declared structure only; see blocking runtime requirements\n";
    printPlanNode(output,system.solvePlan.root,1);
    output << "\nRUNTIME STATUS\n"
           << "  " << (system.runtime.report.status == RuntimeStatus::Runnable
                ? "runnable" : system.runtime.report.status == RuntimeStatus::Invalid
                    ? "invalid" : "unsupported") << "\n";
    output << "\nREQUIRED OPERATIONS\n";
    if (system.runtime.report.requiredOperations.empty()) output << "  (none)\n";
    for (const auto& operation : system.runtime.report.requiredOperations) {
        output << "  " << operation << "\n";
    }
    output << "\nMISSING OPERATION PROVIDERS\n";
    if (system.runtime.report.missingOperations.empty()) output << "  (none)\n";
    for (const auto& operation : system.runtime.report.missingOperations) {
        output << "  " << operation << "\n";
    }
    if (!system.runtime.report.reason.empty()) {
        output << "\nRUNTIME CAPABILITY REASON\n"
               << "  " << system.runtime.report.reason << "\n";
    }
}

} // namespace

std::string describe(const ResolvedSimulationSystem& system) {
    std::ostringstream output;
    output << "\n============================================================\n"
           << "sonicSolver - Resolved Mathematical System\n"
           << "============================================================\n"
           ;
    if (system.numericalSystem.thermophysical) {
        const auto& t=*system.numericalSystem.thermophysical;
        output << "\nTHERMOPHYSICAL / FROZEN MODEL BINDING\n  source: " << t.source
               << "\n  equationOfState: " << t.selection.equationOfState
               << "\n  thermo: " << (t.selection.thermo.empty()?"not selected":t.selection.thermo)
               << "\n  transport: " << (t.selection.transport.empty()?"not selected":t.selection.transport) << "\n";
        if (t.selection.equationOfState=="perfectGas")
            output << "  gamma=" << t.gamma << " R=" << t.gasConstant << " cp=" << t.cp()
                   << " cv=" << t.cv() << (t.sutherland?" k(300 K)=":" k=") << t.conductivity() << "\n";
        else output << "  rho=" << t.selection.constantDensity << " (no PerfectGas caloric closure)\n";
        if(t.sutherland)output<<"  As="<<t.sutherland->As<<" Ts="<<t.sutherland->Ts<<" k(T)=mu(T)*cp/Pr\n";
        output << (t.sutherland?"  mu(300 K)=":"  mu=") << t.dynamicViscosity << " Pr=" << t.prandtl << "\n";
        for (const auto& [name,source]:t.provenance) output << "  " << name << " origin: " << source << "\n";
    }
    const auto packed=requiredPackedComponents(system.executableSystem.state,system.solvePlan.compiledProgram,"conservative");
    const auto* pressure=requiredPressureInputs(programOf(system));
    if(const auto& boundary=system.numericalSystem.boundary) {
        const auto& c=system.numericalSystem.conservative;
        const auto& exterior=boundary->exteriorBoundary;
        const auto& ghost=boundary->ghostReconstruction;
        for(const auto& bc:exterior.fixedStates) {
            output<<"\n  "<<bc.name<<" fixedState (rho,U,p), constant normal extension,"
                  <<" face coverage, segment support and edge compatibility pending mesh binding";
            for(std::size_t n=0;n<bc.states.size();++n) {
                const auto& s=bc.states[n];
                output<<"\n    ";
                if (bc.cuts.empty()) output<<"entire face";
                else {
                    if (n) output<<bc.cuts[n-1]<<" < ";
                    output<<"xyz"[bc.axis];
                    if (n<bc.cuts.size()) output<<" <= "<<bc.cuts[n];
                }
                output<<" rho="<<s.density<<" U=["<<s.velocity[0]<<","<<s.velocity[1]<<","<<s.velocity[2]
                      <<"] p="<<s.pressure;
            }
        }
        for(const auto& bc:exterior.characteristics) {
            using Kind=FDM::CharacteristicPatch::Kind;
            output<<"\n  "<<bc.name<<" characteristic ";
            if(bc.kind==Kind::TotalInlet)
                output<<"totalInlet p0="<<bc.pressure<<" T0="<<bc.temperature<<" direction="
                      <<bc.direction[0]<<","<<bc.direction[1]<<","<<bc.direction[2];
            else if(bc.kind==Kind::StaticOutlet)output<<"staticPressureOutlet p="<<bc.pressure;
            else output<<"nonReflectingOutlet Tref="<<bc.temperature<<" unRef="<<bc.normalVelocity;
            if(const auto& mean=bc.meanPressure)
                output<<" meanPressure="<<mean->target<<" Pa relaxationTime="<<mean->relaxationTime
                      <<" s, dJ-/dt=2 <p-pTarget>/(tau <rho c>), same RK stages, dt<=tau";
            const auto selected=exterior.reconstructionFor(bc.name);
            if(selected.usesILW())
                output<<" ILW order="<<selected.order<<" normalSamples="<<2*selected.order
                      <<" outgoing characteristics + tangential PDE"
                      <<(NumericalCompiler::findUniqueRecipe(system.numericalSystem,FDM::TermRole::Diffusion)
                        ? " + stress/heat" : "");
            else output<<" first-order trace";
        }
        if(const auto& p=exterior.periodic)
            output<<"\n  periodic translation "<<p->lower<<" -> "<<p->upper<<" axis="<<"xyz"[p->axis]
                  <<" length="<<p->length<<" m, owner nodes and canonical faces COPY";
        const auto& wd=exterior.wallDistance;
        if(wd.requested) {
            output<<"\n  wallDistance="<<(wd.sweep?"fastSweeping":"exact")<<" immersed="<<wd.immersed
                  <<" band="<<wd.band<<" tolerance="<<wd.tolerance<<" iterations="<<wd.iterations;
            for(const auto& patch:wd.patches) output<<" wall="<<patch;
        }
        const auto* convection = packed && c && c->ibmBoundary == FDM::IBMNearWallFlux::ClosedStencil
            ? NumericalCompiler::findUniqueRecipe(system.numericalSystem,FDM::TermRole::Convection)
            : nullptr;
        output<<(packed ? "\nCONSERVATIVE EXECUTION INPUTS" :
                  pressure ? "\nCELL VELOCITY / PRESSURE BOUNDARY INPUTS" : "\nEXTERIOR BOUNDARY INPUTS");
        if(c) output<<"\n  static origin: "<<c->origin;
        if(c && c->boxHaloWidth) output<<"\n  transverse support: Q owner BoxState COPY depth="<<system.numericalSystem.halo.box
              <<", Linear zeroGradient normal extension depth="<<c->boxHaloWidth<<", one Cartesian source and complete physical faces checked at mesh binding";
        if(c && system.numericalSystem.eddyTransport)
            output<<"\n  published mu_t axial halo depth="<<system.numericalSystem.eddyHaloWidth;
        output<<"\n  exterior boundary reconstruction="<<FDM::toString(exterior.reconstruction.method);
        if(exterior.reconstruction.usesDiffusionParity())
            output<<" layers=active stencil radius"
                  <<" origin="<<exterior.reconstructionOrigin
                  <<"\n  affine Dirichlet: odd extension after subtracting the heat-equation particular solution"
                  <<"\n  constant Neumann: evolved endpoint, even extension after subtracting the normal slope";
        else output<<" accuracy="<<exterior.reconstruction.accuracy()
                   <<" origin="<<exterior.reconstructionOrigin
                   <<"\n  Taylor projectionCoefficient="<<exterior.reconstruction.projectionCoefficient;
        if(ghost.usesViscousCompatibility())
            output<<"\n  immersed projectionCoefficient="<<ghost.projectionCoefficient;
        for(const auto& [patch,selected]:exterior.patchReconstruction)
            output<<"\n    patch "<<patch<<" selects "<<FDM::toString(selected.method)
                  <<(selected.usesViscousCompatibility() ? " derivativeOrder=" : " accuracy=")<<selected.order;
        const auto printConditions = [&](const char* field, const auto& conditions) {
            for (const auto& condition : conditions) {
                const auto method=exterior.reconstructionFor(condition.name);
                output<<"\n    "<<field<<" / "<<condition.name<<": "<<boundaryLaw(condition.type)
                      <<" -> "<<FDM::toString(method.method)
                      <<(method.usesViscousCompatibility() ? " derivativeOrder=" : " accuracy=")<<method.order;
                if (std::string_view(boundaryLaw(condition.type))=="empty")
                    output<<" (inactive direction storage)";
                else if (method.usesILW())
                    output<<" (planar Euler symmetry; normal momentum p_n=0; stage Q -> spatial RHS)";
            }
        };
        printConditions("rho",exterior.density);
        printConditions("U",exterior.velocity);
        printConditions("p",exterior.pressure);
        printConditions("T",exterior.thermal);
        if (ghost.method != FDM::GhostReconstruction::Method::None) {
            output<<"\n  IBM boundary reconstruction="<<FDM::toString(ghost.method)
                <<(ghost.usesViscousCompatibility()?" second derivative target=":" accuracy=")<<ghost.accuracy();
            if (pressure) output<<" flux=RhieChow on open links, zero on blocked links";
            if (c) output<<" near-wall strategy="<<FDM::toString(c->ibmBoundary)
                <<" flux="<<(c->nearWallFlux?FDM::toString(*c->nearWallFlux):convection?FDM::toString(convection->flux()):"none");
        }
        if (const auto& m=ghost.motion;m.moving())
            output<<"\n    prescribed rigid motion, deformation=none, rate(rad/s)="<<m.rate
                  <<" axis=("<<m.axis.x<<","<<m.axis.y<<","<<m.axis.z<<") motionCFL="<<ghost.motionCFL
                  <<" geometryUpdate="<<(ghost.stepGeometry?"step (first order, nonconservative migration)":"stage (fixed mask)");
        if (ghost.usesViscousCompatibility())
            output<<"\n    stationary no-slip, "<<(std::any_of(exterior.velocity.begin(),exterior.velocity.end(),
                [](const auto& bc){return bc.type==EMPTY;})?"2D ":"3D ")
                  <<(ghost.surface==FDM::GhostReconstruction::Surface::Sheet ? "sheet" : "closed")
                  <<", polynomial degree="<<ghost.order+1
                  <<", joint wall momentum constraints"
                  <<(pressure ? ", side-specific U,p samples, cut links closed for volume flux and correction"
                      : convection ? ", side-specific "+std::string(FDM::toString(convection->id()))+" + CENTRAL6 samples"
                                   : ", missing conservative convection binding");
        if (pressure)
            output<<"\n  physical BC: bound cell field ports for U and p, fixed-velocity flux or pressure reference for deltaP\n";
        if (packed && c) output<<"\n  interface flux policy="<<static_cast<int>(boundary->interfaceFlux)
            <<"\n  molecular compatibility mu="<<c->molecularViscosity<<" Pr="<<c->prandtl
            <<" gamma="<<c->caloricGamma<<" R="<<c->gasConstant
            <<"\n  actual convection gamma/EOS: bound FluidStateModel capability; no runtime config selection"
            <<"\n  actual T/mu/conductivity: bound Field thermodynamic state, plus selected transport resource"
            <<"\n  physical BC: bound boundary pipeline/applicator\n";
    }
    printMathematicalCoverage(output,system);
    output << "\nWHAT / EQUATIONS\n";
    for (const Equation& formula:system.executableSystem.registry.entries()) {
        output << "  " << formula.id << ": " << formulaText(formula) << " [" << formula.origin.source << "]\n";
    }
    output << "\nBOUNDARY / STENCIL CONTRACTS\n";
    for (const auto& boundary:system.executableSystem.boundaryClosures) {
        output << "  " << boundary.id << " -> " << boundary.provider
               << (boundary.packedState ? " [spatial evaluation]" : " [current predictor/correction]")
               << "\n    reads:";
        for (const auto& read:boundary.reads) output << " " << read;
        output << "\n    writes:";
        for (const auto& write:boundary.writes) output << " " << write;
        output << "\n    order:";
        for (const auto& step:boundary.order) output << " -> " << toString(step);
        output << " -> spatial operator";
        if (const auto& wall=boundary.viscousWall) {
            const auto& method=wall->method;
            output << "\n    local ILW:";
            for(auto step:method.steps) output << " -> " << FDM::toString(step);
            if(wall->pressureOpening()) {
                output << "\n    WHAT: p=" << std::get<double>(wall->prescribed)
                       << " Pa, dU/dn=0, d2(U_n)/dn2=0, d2p/dn2=mu*d3(U_n)/dn3, n=inward";
            } else {
                const auto& u=std::get<ViscousWallLaw::Velocity>(wall->prescribed);
                output << "\n    WHAT: U=(" << u[0] << "," << u[1] << "," << u[2] << ") m/s, grad(p)=mu*"
                       << (method.momentum==FDM::ViscousForm::DeviatoricStress
                           ? "(laplacian(U)+grad(div(U))/3)" : "laplacian(U)");
                const bool advected=boundary.isPlaneWall() && !method.thermal && wall->advectionDensity!=0.;
                if(advected) output << " - (rho*a) U_n dU/dn";
                if(wall->forceDensity!=std::array<double,3>{}) output<<" + F";
                if(advected) output << ", rho*a=" << wall->advectionDensity << " kg/m3, n=inward";
            }
            output << ", mu=" << wall->mu << " Pa.s";
            if(const auto& f=wall->forceDensity;f!=std::array<double,3>{})
                output << ", F=(" << f[0] << "," << f[1] << "," << f[2] << ") Pa/m"
                       << (wall->pressureOpening() ? ", dF/dn=0"
                           : ", hydrostatic pressure lift on active directions, 2D span force enters the viscous constraint");
            if(const auto& t=method.thermal) {
                if(boundary.isPlaneWall()) output << ", U.n=0 required at geometry binding";
                if(t->law==FDM::WallTemperature::Law::FixedValue) output << ", T=" << t->value << " K";
                else output << ", inward dT/dn=" << t->value << " K/m";
                output << (boundary.isPlaneWall()
                    ? "\n    HOW: stage Q -> wall and exterior Q before the spatial operator"
                    : "\n    HOW: boundary-ready Q -> side-specific samples without physical Q writes");
            } else if(wall->pressureOpening()) {
                output << "\n    HOW: response=" << wall->response
                       << ", interior U -> velocity trace, interior U_n,p -> exterior pressure layer 1 before Rhie-Chow"
                       << "\n         Fixed p, deltaP=0, open face with pressure response.";
            } else {
                output << "\n    HOW: response=" << wall->response
                       << ", current and predicted U,p -> "
                       << (boundary.publishesSamples() ? "side-specific U,p samples" : "physical boundary pressure")
                       << " before grad(p) and Rhie-Chow, refreshed after correction/relaxation"
                       << (boundary.publishesSamples()
                          ? "\n         blocked grid links: zero volume flux and response, zero same-side deltaP difference. No cut volumes."
                          : "\n         Pressure correction uses the fixed-velocity flux row. All-Neumann correction requires balanced boundary flux.");
                if(boundary.publishesSamples() && method.momentum==FDM::ViscousForm::DeviatoricStress)
                    output<<"\n         stress: central tangential samples from the same fluid side, "
                             "one traction per connected face or per disconnected wall side.";
            }
            output << "\n    WHICH: ViscousCompatibility, order=" << method.order << " (second derivative target)";
            if(wall->pressureOpening())
                output << ", velocity degree=" << method.order+2 << ", pressure degree=" << method.order+1
                       << ", normal donors=" << method.order+3;
            else output << ", degree=" << method.order+1;
            output << ", projectionCoefficient=" << method.coefficient
                   << (boundary.isPlaneWall() ? ", uniform Cartesian face" : ", immersed visible support")
                   << ", serial. Support and rank checked before use.";
        }
        if (boundary.packedState) {
            const auto& state=*boundary.packedState;
            output << (boundary.publishesSamples() ? "\n    packed read -> side-specific sample publication: "
                       : boundary.needsImmersedPort() ? "\n    packed read/write -> immersed Ghost: "
                       : "\n    packed read/write -> physical boundary: ")
                   << state.storage << " (" << state.components << " components)";
            if (state.stationaryStageReady) output << "; prepare before stage RHS";
            if (state.requiredDiffusion) output << "; requires diffusion " << FDM::toString(*state.requiredDiffusion);
        }
        for (const auto& item:boundary.boundCapabilities) output << "\n    bound capability: " << item.name
            << " equation=" << item.equation << " fluid-port=" << item.fluidPort << " boundary=" << item.boundary;
        output << "\n";
    }
    output << "\nSTATE — selected solution variables\n  origin : "
           << system.executableSystem.state.selectionOrigin() << "\n  use :";
    for (const auto& id:system.executableSystem.state.solutionVariables()) output << " " << id;
    output << "\nSTATE — model contributed transported variables\n  use :";
    for (const auto& symbol:system.executableSystem.state.symbols())
        if (symbol.role==StateRole::Transported
            && !system.executableSystem.state.isSolution(symbol.id)) output << " " << symbol.id;
    output << "\nSTATE — active dependencies\n  require :";
    for (const auto& symbol:system.executableSystem.state.symbols())
        if (!system.executableSystem.state.isSolution(symbol.id)) output << " " << symbol.id;
    output << "\n";
    output << "\nSTATE / BASE VARIABLES (active case symbols only)\n";
    for (const auto& symbol:system.executableSystem.state.symbols())
        output << unknownDescription(symbol);
    for (const auto& symbol:system.executableSystem.state.symbols()) if (!symbol.dependencies.empty()) {
        output << "    dependency " << symbol.id << (symbol.evaluation==StateEvaluation::Lazy ? " [lazy/versioned view]" : " [materialized]") << " <-";
        for (const auto& dependency:symbol.dependencies) output << " " << dependency;
        output << "\n";
    }
    for (const auto& placement:system.solvePlan.sourceProgram.requirements) {
        output << "    HOW placement: " << placement.occurrence << " scope=" << (placement.scope.empty() ? "root" : placement.scope);
        if(placement.priority)output<<" priority="<<*placement.priority;
        for (const auto& after:placement.after) output << " after=" << after;
        for (const auto& before:placement.before) output << " before=" << before;
        output << "\n";
    }
    output << "\nSTATE VIEWS / COMPILED DEMANDS\n"
           << "  requested views (storage authority; no execution order):\n";
    for (const auto& view:system.solvePlan.compiledProgram.stateViews) {
        output << "    " << toString(view.kind) << "(" << view.symbol;
        if (view.stage>=0) output << "," << view.stage;
        output << ") -> " << view.storage << " [" << view.components << "] "
               << (view.owner==StateViewOwner::PhysicalState ? "physical-state"
                   : view.owner==StateViewOwner::CompilerWorkspace ? "compiler-workspace" : "numerical-provider")
               << "\n";
    }
    for (const auto& symbol:system.executableSystem.state.symbols()) if (symbol.producer) {
        output << "    derived producer: " << symbol.id << " <- " << symbol.producer->id
               << " / " << (symbol.evaluation==StateEvaluation::Lazy ? "original versioned lazy closure" : "explicit HOW Update") << "\n";
        output << "      relation: " << formulaText(Equation{"derived."+symbol.id,symbol.expression(),symbol.producer->expression}) << "\n";
        for (const auto& input:symbol.dependencies) output << "      input: " << input << " [same requested view version]\n";
        output << "      supported views:";
        for (auto kind:symbol.producer->versions) output << " " << toString(kind);
        output << "\n";
    }
    output << "\nSTATE / CALL INPUTS (single authored version authority)\n";
    for(const auto& binding:system.executableSystem.state.callInputs()) {
        output<<"  "<<(binding.reference==ReferenceKind::Step?"Step ":"Equation ")<<binding.call<<" ["<<binding.origin.source<<"]";
        for(const auto& read:binding.reads)output<<" "<<targetText({read.symbol,read.kind})<<":"<<toString(read.version);
        output<<"\n";
    }
    for(const auto& residual:system.solvePlan.compiledProgram.residuals)output<<"  res("<<residual.id<<") occurrence="<<residual.occurrence<<" target="<<residual.target<<" component="<<residual.component<<" metric="<<toString(residual.kind)<<" norm="<<toString(residual.norm)<<" normalization="<<toString(residual.normalization)<<" provider="<<residual.provider<<"; pending until actual sample; checked by residual module; reference reset at loop entry\n";
    output << "\nHOW / EXECUTION\n";
    const auto printHow=[&](const auto& self,const ExecutionScope& node,int depth,ExecutionFrequency inherited,bool iteration)->void {
        auto frequency=node.frequency==ExecutionFrequency::Inherit?inherited:node.frequency;
        if(node.frequency==ExecutionFrequency::Inherit && node.kind==ExecutionKind::EquationCall) {
            const auto call=std::find_if(system.solvePlan.compiledProgram.steps.begin(),system.solvePlan.compiledProgram.steps.end(),[&](const auto& value){return value.source.occurrence==node.step.occurrence;});
            if(call!=system.solvePlan.compiledProgram.steps.end() && (call->temporalResidual || call->stageLocal))frequency=ExecutionFrequency::Stage;
        }
        if(node.kind==ExecutionKind::StageLoop)frequency=ExecutionFrequency::Stage;
        iteration=iteration || node.kind==ExecutionKind::Loop || node.kind==ExecutionKind::While;
        output << std::string(static_cast<std::size_t>(depth)*2,' ')
               << node.order << " " << toString(node.kind);
        if (node.kind==ExecutionKind::EquationCall) {
            output << " " << node.step.equation;
            if (!node.step.occurrence.empty()) output << "@" << node.step.occurrence;
            output << " -> " << targetText(node.step.target);
            if(node.priority)output << " priority=" << node.priority;
        } else if (!node.id.empty()) {
            output << " " << node.id;
        }
        if(node.kind==ExecutionKind::BlockSolve){output<<" [";for(const auto& e:node.equations)output<<" "<<e;output<<" ] => [";for(const auto& u:node.unknowns)output<<" "<<u;output<<" ]";}
        if (node.kind==ExecutionKind::Loop || node.kind==ExecutionKind::While)
            output << " limit=" << node.repetitions;
        if (node.kind==ExecutionKind::Sequence && node.repetitions!=1)
            output << " repeat=" << node.repetitions;
        if(!node.condition.empty())output << " while="<<node.condition;
        if(node.kind==ExecutionKind::Push)output<<" interval=configured dt; entry snapshots -> recipe body -> accept -> one clock";
        if (!node.terminationSignal.empty())
            output << " until=" << node.terminationSignal;
        if(!node.residuals.empty()){output<<" res="<<(node.residualAll?"AND":"OR");for(const auto& id:node.residuals)output<<" "<<id;output<<" minimum="<<node.minimumIterations<<" onMaximum="<<(node.failOnMaximum?"fail":"continue-explicit");}
        for(std::size_t i=0;i<node.commitSources.size();++i)output<<" COPY "<<targetText(node.commitSources[i])<<" -> "<<targetText(node.commitTargets[i])<<" (clock unchanged)";
        output << " frequency=" << (iteration?"Iteration within ":"") << toString(frequency) << " [" << node.origin.source << "]\n";
        for (const auto& child:node.children) self(self,child,depth+1,frequency,iteration);
    };
    printHow(printHow,system.solvePlan.compiledProgram.root,1,ExecutionFrequency::Step,false);
    if (system.solvePlan.compiledProgram.steps.empty())
        output << "  Legacy numerical backend / migration pending\n";
    output << "\nWHICH / NUMERICS\n";
    const bool advances=requiresOperation(system.runtime,OpIds::TimeCommit);
    if(advances)output << "  time: " << FDM::toString(system.timeRecipe.id()) << "\n";
    else output << "  time: inactive (no clock commit in the execution plan)\n";
    for (const auto& binding:system.configuredBindings) {
        for (const auto& parameter:binding.parameters)
            output << "    " << binding.equation << "." << parameter.first << "=" << parameter.second << "\n";
        output << "  " << binding.equation;
        if (!binding.occurrence.empty()) output << "@" << binding.occurrence;
        output << " -> " << binding.method << " response=" << binding.response << " origin=" << toString(binding.origin.kind) << ":" << binding.origin.source << "\n";
    }
    const auto printScalarBackend=[&](const FDM::LinearSolverConfig& linear,const char* name) {
        if (linear.backend==FDM::LinearBackend::EigenSimplicialLDLT) {
            output << "  linear: Eigen simplicialLDLT, schurPartitions=" << linear.schurPartitions;
            if (linear.schurPartitions>1)
                output << ", stable breadth-first graph split, distributed interior AMD/LDLT, rank-zero sparse separator, fixed block order";
            else output << ", rank-zero sparse reference, stable GlobalDof order then AMD";
            output << ", refinementSteps=" << linear.refinementSteps
                   << ", solutionPrecision=" << (linear.solutionPrecision==FDM::SolutionPrecision::Compensated
                       ? "compensated (both parts enter face jumps)" : "double")
                   << "\n    runtime requires a symmetric positive definite matrix, true residual ||Ax-b||2 <= max("
                   << linear.absoluteTolerance << ", " << linear.relativeTolerance << " * ||b||2)\n";
        } else if (linear.backend==FDM::LinearBackend::Native) {
            output << "  linear: native PCG (" << name << "), Jacobi, maxIterations=" << linear.maxIterations
                   << ", stable GlobalDof column order, neighbor COPY, binary64 integer-bin SUM\n"
                   << "    solutionPrecision=" << (linear.solutionPrecision==FDM::SolutionPrecision::Compensated?
                        "compensated (both parts enter face jumps)":"double")
                   << ", restart PCG from true residual at recursive tolerance under the same iteration cap\n"
                   << "    symmetric positive definite rows, true residual ||Ax-b||2 <= max("
                   << linear.absoluteTolerance << ", " << linear.relativeTolerance << " * ||b||2)\n";
        } else output << "  linear: HYPRE (frozen " << name << " linear configuration)\n";
    };
    const char* conductorSides[]={"left","right","bottom","top","front","back"};
    const auto printElectricBoundaries=[&](const FDM::ElectricInput& electric) {
        for(int i=0;i<(electric.conductor || electric.spatialField?6:4);++i) {
            output<<"    "<<conductorSides[i];
            if(electric.potential[i] || electric.normalCurrent[i]) {
                if(electric.potential[i])output<<" fixedValue "<<*electric.potential[i]<<" V";
                else output<<" fixedCurrentDensity J.n="<<*electric.normalCurrent[i]<<" A/m^2 outward, zero response";
                if(electric.contactResistance)
                    output<<", contactResistance="<<(*electric.contactResistance)[i]<<" ohm m^2";
                output<<'\n';
            }
            else output<<" insulating J.n=0\n";
        }
        if(electric.contactResistance)
            output<<"    voltage response 1/(halfWidth/sigma + contactResistance), contactPower SUM outside the "
                  <<(electric.conductor?"conductor":"fluid")<<", joulePower in conducting half-cells only\n";
        if(electric.drivenCurrent())output<<"    reconstruct current-terminal voltages face by face, require balanced prescribed current per floating component\n";
        if(electric.referenceCell>=0)output<<"    electric reference row "<<electric.referenceCell<<" at "<<electric.referenceValue<<" V\n";
    };
    const auto printSelf=[&](const FDM::ElectricInput& c) {
        if(c.selfField) {
            output<<"    selfField: "<<(c.totalField()?"totalField":"one-way")<<" from canonical face J, permeability [H/m]="<<c.selfField->permeability
                  <<", constant initial A [T m] = ("<<c.selfField->initial[0]<<", "<<c.selfField->initial[1]<<", "<<c.selfField->initial[2]<<")\n"
                  <<"    magneticInsulation on all sides: tangential A=0 and normal derivative of normal A=0\n"
                  <<"    magneticVectorPotential: three mean and three half-difference seven-point systems, no extra gauge row\n"
                  <<"    canonical face A and unique edge curl COPY, cell output by opposite faces and four edges, energy SUM\n"
                  <<(c.totalField()?"    lorentzForce = J cross (imposed B + selfMagneticInduction), separate selfLorentzForce diagnostic\n":
                      "    selfMagneticInduction and selfLorentzForce are separate from imposed B and its force. No feedback into U cross B\n");
            if(const auto& it=c.selfField->iteration)
                output<<"    motional EMF with total B, fixed-endpoint Picard iteration on B_self: maxIterations="<<it->maxIterations
                      <<" relaxation="<<it->relaxation<<" relativeTolerance="<<it->relativeTolerance
                      <<" absoluteTolerance [T]="<<it->absoluteTolerance<<", unrelaxed component infinity norm\n";
            if(c.selfField->staggeredSamples)output<<"    StaggeredMagnetic: six oriented faces and twelve edges per owned cell\n";
            printScalarBackend(c.selfField->linear,"magneticVectorPotential");
        }
    };
    if(const auto& current=system.numericalSystem.electric;current && current->conductor) {
        const auto& c=*current->conductor;
        output<<"  steady 3-D current constraint, "<<(current->selfField?"electric potential followed by magnetostatic balance":
            c.heatConduction?"electric potential":"one algebraic solve")
              <<(c.heatConduction?", then steady heat conduction":"")<<", no physical time increment\n"
              <<"    conductivity [S/m] = "<<c.conductivity<<" + grad dot x, grad [S/m^2] = ("
              <<c.conductivityGradient[0]<<", "<<c.conductivityGradient[1]<<", "<<c.conductivityGradient[2]<<")\n"
              <<"    prescribed B [T] = ("<<c.magneticField[0]<<", "<<c.magneticField[1]<<", "<<c.magneticField[2]<<")\n";
        if(current->law==FDM::ElectricInput::Law::Inductionless)
            output<<"    motional EMF, prescribed U [m/s] = ("<<c.velocity[0]<<", "<<c.velocity[1]<<", "<<c.velocity[2]<<")\n";
        else output<<"    electrostatic conduction\n";
        printElectricBoundaries(*current);
        output<<"    check orthogonal spacing per axis and positive cell conductivity at binding\n"
              <<"    canonical current COPY, integrated power SUM, J cross B and Joule heat are outputs\n";
        printScalarBackend(current->linear,"electricPotential");
        printSelf(*current);
        if(const auto& heat=c.heatConduction) {
            output<<"    heatConduction: steady -div(k grad T) = jouleHeating, bulk only, no contact loss or temperature feedback\n"
                  <<"    thermalConductivity [W/(m K)]="<<heat->thermalConductivity<<", initial T [K]="<<heat->initial<<"\n";
            for(int i=0;i<6;++i) {
                const auto& bath=heat->boundary[i];
                output<<"    T / "<<conductorSides[i];
                if(!bath)output<<" adiabatic, zero normal heat flux\n";
                else if(bath->heatTransferCoefficient)
                    output<<" convective, ambientTemperature="<<bath->temperature<<" K, heatTransferCoefficient="
                          <<*bath->heatTransferCoefficient<<" W/(m^2 K), in series with the half-cell resistance\n";
                else output<<" fixedValue "<<bath->temperature<<" K on the physical face\n";
            }
            output<<"    one seven-point temperature row per owned cell, canonical face heat flux COPY, outward power SUM\n"
                  <<"    T [K] and opposite-face mean heatFlux [W/m^2] at cells, positive flux along each coordinate axis\n";
            printScalarBackend(heat->linear,"T");
        }
    }
    if (const auto& interface=system.numericalSystem.immiscible) {
        using Choices=FDM::ImmiscibleInput;
        if(interface->spatial()) {
            output << "  3D Cartesian volume: uniform cubes, cellSet=" << interface->cellSet;
            if(interface->internalWall)output << ", internalWall patch index " << *interface->internalWall
                << " (noSlip, contact angle and any electric/temperature patch data), pending SFM activity, ownership and connectivity checks";
            else output << ", complete box pending SFM checks";
            output << ". Box COPY incl. edges and corners.\n"
                   << "  Pressure and any coupled electric potential: Box COPY shared cells if every active canonical face endpoint is local, one layer otherwise (mesh binding). Compensated pairs share one batch.\n"
                   << "  PLIC: plicNormal towards liquid, plicArea [m2], negative distance inside gas.\n"
                   << "  distancePath=" << (interface->distancePath==Choices::DistancePath::Fluid?
                       "fluid, 3.5h band, check each active 7x7x7 mask for a box or one extruded L/T junction at mesh binding":
                       "euclidean, 3.5h band, direct distance to cuts even across a masked solid") << '\n';
            if(!interface->cosine)output << "  " << interface->spheres.size()
                << " initial spheres, background alpha=" << interface->alpha0 << ".\n";
        } else if(const auto& faces=interface->planarFaces)
            output << "  planarFaces: Cartesian " << (*faces)[0].size()-1 << " x " << (*faces)[1].size()-1
                   << " cells, metres; pending SFM centre / mask / ownership checks. PLIC normals use unit cell coordinates.\n";
        else output << "  planar grid: pending uniform square centre and mask checks.\n";
        if(!interface->spatial() && interface->internalWall)
            output << "  planar fluid distance: 3.5h centre band (h = minimum width), check each active 7x7 mask for a rectangle or one L/T junction at mesh binding.\n";
        if(const auto& wave=interface->cosine) {
            output << "  initial alpha: gas above cosine [m], meanY=" << wave->meanY << " amplitude=" << wave->amplitude
                   << " wavelength=" << wave->wavelength << " originX=" << wave->originX;
            if(const auto& z=wave->zModulation)output<<" times z cosine, wavelength="<<z->wavelength<<" originZ="<<z->originZ;
            output << ", integrated per cell, at least two cells per active wavelength pending mesh checks.\n";
        }
        output << "  interfaceDistance: distanceSurface="
               << (interface->distanceSurface==Choices::DistanceSurface::PhaseBoundary?"phaseBoundary":"plicCuts")
               << " curvature=" << (interface->curvature==Choices::Curvature::TurnWeightedHeight?
                   "turnWeightedHeight (3x7 monotone columns, positive turn cosine^4, published heightWeight)":
                   interface->curvature==Choices::Curvature::HeightDistance?
                   (interface->heightBend==Choices::HeightBend::WaveCorrected?"heightDistance (13x7 monotone diamond, full coverage required in mixed cells)":
                    interface->spatial()?"heightDistance (3x3x7 monotone columns, two principal curvatures, published heightWeight)":
                    "heightDistance (3x7 monotone columns, published heightWeight)"):
                   interface->curvature==Choices::Curvature::FractionDivergence?
                   (interface->spatial()?"fractionDivergence (3D Gauss gradient, canonical face normal COPY)":
                   "fractionDivergence (Gauss grad of gas fraction, one two-component layer, face normal COPY)"):"distanceDivergence")
               << (!interface->usesHeight()?"":
                   interface->heightBend==Choices::HeightBend::WaveCorrected?" heightBend=waveCorrected (small-slope dispersion, capillary step / sqrt(2.5))":
                   interface->heightBend==Choices::HeightBend::DiagonalSphere?" heightBend=diagonalSphere":
                   interface->heightBend==Choices::HeightBend::IntegratedSphere?" heightBend=integratedSphere":
                   interface->heightBend==Choices::HeightBend::SphereCorrected?" heightBend=sphereCorrected":
                   interface->heightBend==Choices::HeightBend::IntegratedArc?" heightBend=integratedArc":
                   interface->heightBend==Choices::HeightBend::ArcCorrected?" heightBend=arcCorrected":" heightBend=central");
        if(interface->usesHeight())
            output<<" heightBoundary="<<(interface->heightBoundary==Choices::HeightBoundary::WettingTrace?
                (interface->spatial()?"wettingTrace (axial columns may end at pure wall traces, replace fitted flux at mixed wall traces by the prescribed angle)":
                 "wettingTrace (straight no-slip wall, common 0 or 180 degree liquid trace; otherwise full columns)"):
                interface->heightBoundary==Choices::HeightBoundary::OrthogonalWall?"orthogonalWall (even at a straight 90 degree wall)":"fullStencil")
                <<" heightSpan="<<(interface->heightSpan==Choices::HeightSpan::ShiftedBranch?
                    (interface->heightBend==Choices::HeightBend::DiagonalSphere?
                    "shiftedBranch (up to 24 offset centres, two seven-column graphs per centre in the 3-layer halo)":
                    interface->heightBend==Choices::HeightBend::WaveCorrected?"shiftedBranch (up to 24 offset 13-column patches in the 3-layer halo)":
                    "shiftedBranch (up to 24 offset nine-column patches in the 3-layer halo)"):
                    interface->heightSpan==Choices::HeightSpan::BoundedBranch?"boundedBranch":"fullColumn");
        if(interface->curvature!=Choices::Curvature::FractionDivergence)
            output << " curvatureFilter=" << (interface->curvatureFilter==Choices::CurvatureFilter::Symmetric?"symmetric":"normalized")
                   << " distanceNormal=" << (interface->distanceNormal==Choices::DistanceNormal::MeanResultant?
                       "meanResultant (paired interior faces, 2 distance layers)":"unit");
        if(interface->separatesPressure())
            output << " capillaryPressure=firstCircle (reference curvature " << interface->referenceBend()
                   << " 1/m, background alpha " << interface->alpha0 << ", solve reduced pressure and restore the specified physical gauge)";
        else if(!interface->spatial())output << " capillaryPressure=full";
        output << " curvatureProjection=";
        if(interface->circleResidual())
            output<<"circleResidual (analytic initial curvature plus integratedArc changes on original mixed cells, full initial height support checked at binding)";
        else if(interface->circularPockets())
            output<<"circularPockets (four-connected minority in <=3x3 cells, D<=min local width, detached or carrier-wet no-slip, alpha COPY 3)";
        else if(interface->normalizedPatch())
            output<<"normalizedPatch (height numerator and support COPY 3, normalize aligned PLIC areas within 3h including self, empty support is invalid)";
        else if(interface->tangentPatch())
            output<<"tangentPatch (height numerator and support COPY 2, one pass over aligned PLIC areas within 2h)";
        else if(interface->joinsCuts()) {
            using Projection=Choices::CurvatureProjection;
            if(interface->curvatureProjection==Projection::MatchedTrace)
                output<<"matchedTrace (product of harmonic-to-arithmetic trace ratios for gas and liquid";
            else if(interface->curvatureProjection==Projection::SharedTrace)
                output<<"sharedTrace (endpoint exchange weighted by 4 * common gas trace * common liquid trace";
            else output<<"joinedCuts (one endpoint projection on co-oriented two-phase traces";
            output<<", raw kappa COPY to face endpoints, signed face exchange COPY)";
        } else output<<"cellwise";
        if(interface->averagesCurvature())
            output << " curvatureAveraging=" << (interface->correctsAverage()?"patchCorrected (2P-P^2, four":"patchAverage (P, two")
                   << " one-layer COPY batches, measure-adjoint pairs of aligned PLIC cuts including corners)";
        if(interface->transport==Choices::Transport::UnsplitPLIC)
            output << " transport=unsplitPLIC (old PLIC, symmetric disjoint x-first/y-first donor partitions, outgoing areas COPY to face endpoints)";
        else if(interface->unsplit()) {
            output << " transport=unsplitFCT (";
            if(interface->twoSidedLimiter())
                output << (interface->mulesFCT()?"fctLimiter=mulesFCT, fctStencil=":"fctLimiter=localExtrema, fctStencil=")
                       << (interface->fctStencil==Choices::FCTStencil::FaceNeighbours?"faceNeighbours":"cellAndFaces")
                       << " plus low-order state, limiterPasses=" << interface->limiterPasses
                       << (interface->mulesFCT()?
                           " (decreasing MULES face trials, then one conservative two-phase inventory pass)":
                           " (loss/gain to face endpoints, unique accepted fraction COPY each pass)");
            else if(interface->netBudget())
                output << "fctLimiter=netDonorBudget (credit committed outflow reductions, no incoming credit, one factor COPY per donor"
                       << (interface->spatial()?", subnormal inventory apportioned in integer units, six quotas in same COPY when needed)":")");
            else output << (interface->spatial()?"fctLimiter=donorBudget (shared six-face inventory)":
                            "fctLimiter=donorBudget (donor inventory shared across both axes)");
            if(interface->twoSidedLimiter())
                output << ", fctBudget=" << (interface->faceOutflow()?"faceOutflow":"grouped")
                       << ", fctReference=" << (interface->fctReference==Choices::FCTReference::LimitedDonor?
                           "limitedDonor (common forward minority amount in upwind and requested flux)":"upwind");
            if(interface->fractionSlope())
                output << ", vanLeerEvaluation=" << (interface->endpointProfile()?"endpoint":"slope");
            if(interface->algebraicNormal())
                output << ", fctPrelimit=" << (interface->sweptSupport()?
                    "sweptSupport (positive PLIC intersection with the local carrier strip before budgets)":
                    interface->fctPrelimit==Choices::FCTPrelimit::PhaseSupport?
                    "phaseSupport (old gas and liquid on both sides, before budgets)":"none");
            output << ", fctReconstruction=";
            if(interface->fctReconstruction==Choices::FCTReconstruction::MovingPLIC)
                output << (interface->spatial()?
                    "movingPLIC (opposite projected faces at cut centroid, translating plane and exact face-time volume)":
                    "movingPLIC (old PLIC, opposite projected faces at chord midpoint, normal displacement COPY to face endpoints, exact face-time area)");
            else output << (interface->fctReconstruction==Choices::FCTReconstruction::VanLeerStrip?
                       "vanLeerStrip (donor axial slopes COPY to face endpoints, compression gradient when active)":
                       interface->fctReconstruction==Choices::FCTReconstruction::VanLeerFace?
                       "vanLeerFace (donor profile at face centre, COPY to face endpoints, compression gradient when active)":
                       "linearFace (centred, fraction gradient COPY for compression)")
                    << " compressionInterpolation=" << (interface->compressionInterpolation==Choices::CompressionInterpolation::Linear?
                       "linear":"advected");
            if(interface->spatial() || interface->tangentialExchange())
                output << (interface->pairedExchange()?
                    ", tangentialTransport=pairedCirculation (two signed donor budgets, upwind by net mass, velocity loop COPY 1, unlimited exchange paired with curvature work before face response when sigma > 0, cell circulation COPY 2)":
                    interface->tangentialExchange()?
                    ", tangentialTransport=circulation (mixed face pair, two signed donor budgets, upwind by net mass, face and cell COPY at depth 1)":
                    ", tangentialTransport=singleVelocity");
            if(interface->spatial() || interface->tangentialExchange())
                output << (interface->endpointIntegral()?
                    ", velocityRecovery=endpointIntegral (complete projected face circulation at each endpoint, internal impulse COPY at both times)":
                    interface->integrateInterface()?
                    ", velocityRecovery=interfaceIntegral (face increment loops and cell circulation COPY 1, common internal impulse COPY before corrected cells)":
                    ", velocityRecovery=faceMean");
            output << ", compression=" << interface->compression << ", endpoint PLIC for distance)";
            if(interface->counterflow())
                output << "\n  explicit stress step: add compression * (inflow + outflow) / 4 to phase speed bound only, keep volume CFL";
        }
        else if(interface->linearTransport())
            output << " transport=splitVanLeer (axial mean-preserving slope COPY, endpoint PLIC for distance)";
        else output << " transport=splitPLIC intermediateNormal=" << (interface->intermediateNormal==Choices::IntermediateNormal::Refit?"refit":
                   interface->intermediateNormal==Choices::IntermediateNormal::FrozenCut?
                   "frozenCut (retain orientation across first sweep; refit new cuts)":
                   interface->intermediateNormal==Choices::IntermediateNormal::IsolatedCut?
                   "isolatedCut (departure map only for surviving cuts with eight equal pure neighbours; refit other cuts)":
                   "mappedCut (departure map on retained chord; refit new cuts)");
        if(!interface->spatial()) {
            output << " initialDistance=" << (interface->exactCircleDistance()?"exactCircle":"cutSurface")
                   << " normalUpdate=" << (interface->relativeFit()?
                       "relativeFit (step-start and predicted joint fits, rotate the surviving cut in physical coordinates)":"refit");
        }
        output << " normalFit=" << (interface->normalFit==Choices::NormalFit::PairedCrossing?
            "pairedCrossing (shared line on monotone two-cell crossings, cell stencil elsewhere, two fraction layers for fitting)":
            interface->normalFit==Choices::NormalFit::JointGradient?
            "jointGradient (three contiguous volume layers along axes, equal normalized weight for the distance predictor when present)":
            interface->normalFit==Choices::NormalFit::SeparatedSlabs?
            "separatedSlabs (two-layer one-sided integrals, mutual least tilt, minority trace constraint next to a full layer, same-side fits)":
            interface->normalFit==Choices::NormalFit::OpposingSlabs?
            "opposingSlabs (one-sided three-layer integrals, full central end, bilateral pure PLIC traces)":
            interface->normalFit==Choices::NormalFit::OpposingHeights?
            "opposingHeights (bilateral pure PLIC traces, five one-sided heights per cut, cell stencil elsewhere)":
            interface->spatial()?"cellStencil (3D phase stencil or transported distance gradient)":"cellStencil (3x3 volume fit)");
        if(interface->normalHistory>0.)
            output << " normalHistory=" << interface->normalHistory
                   << " (each subinterval, retained cut normal and signed minority inflow on actual faces, background fits only)";
        if(interface->volumeFitPasses)
            output << " volumeFitPasses=" << interface->volumeFitPasses
                   << " volumeFitShape=" << (interface->volumeFitShape==Choices::VolumeFitShape::Osculating?
                        "osculating (mixed cut offsets, profiled isotropic bend":"plane (fraction residual")
                   << (interface->spatial()?", 3x3x3":", 3x3")
                   << ", fixed centre fraction, local tangent least squares before wall constraints, excluding pairedCrossing, opposingHeights, opposingSlabs and prescribed radial cuts)";
        if(interface->unsplit())output << " sweepSubcycles=" << interface->sweepSubcycles
            << " momentumTime=" << (interface->projectedConvection()?
                "projected (net mass upwind, Jacobi with outward mass plus viscous diagonal, final conservative flux update)":
                interface->subcycleMomentum()?
                "subcycle (fixed face speed, same substep mass and velocity, one distance and force update)":
                "stepStart (fixed face speed, integrated masses and moments, one distance and momentum update)");
        output << " inletNormal=" << (interface->inletNormal==Choices::InletNormal::PureTrace?"pureTrace":"interior")
               << " wallSweep=" << (interface->wallSweep==Choices::WallSweep::LinearNoSlip?
                   "linearNoSlip (triangular sweep in donors with one tangential no-slip wall, disjoint strips required)":"uniform")
               << " wallMomentum=" << (interface->wallMomentum==Choices::WallMomentum::LinearNoSlip?
                   "linearNoSlip (tangential velocity linear in wall distance, normalized by the donor mass mean distance)":"uniform")
               << " wallTraction=" << (interface->wallTraction==Choices::WallTraction::LayeredShear?
                   "layeredShear (old PLIC, mass-mean velocity, normal layers for no-slip tangential stress and step bound)":
                   interface->wallTraction==Choices::WallTraction::ContactMixture?
                   "contactMixture (selected wetting trace for all no-slip traction components)":"cellMixture")
               << " fractionWall={" << interface->fractionWallChoices() << "}"
               << (interface->carriesGradient()?" (one bounded increment per solid face and phase subinterval)":"")
               << " wallNormal=" << (interface->wallNormal==Choices::WallNormal::ConstrainedPLIC?"constrainedPLIC":"face")
               << " distance band=3.5h, negative in gas\n"
               << "  momentum=" << (interface->linearUpwind()?
                   "linearUpwind (deferred interval-start centred derivative times donor half width, no slope limiter)":
                   interface->boundedMomentum()?
                   "boundedMinmod (shared donor slope factor bounds outgoing and retained first moments, COPY to face owner)":
                   interface->momentumFlux==Choices::MomentumFlux::SweptMinmod
                   ?(interface->signedPhaseSweeps()?"consistentMinmod (net mass donor at face centre on internal faces, no slope moment at openings)":
                       interface->transport==Choices::Transport::UnsplitFCT?"consistentMinmod (uniform corrected mass in outgoing strip, slope about cell centre)":
                       "consistentMinmod (swept mass first moment about donor mass centroid, zero slope on end cells)")
                   :"consistentUpwind")
               << " momentumForm=" << (interface->relativeMomentum()?
                   "relativeFlux (common momentum minus receiver speed times common mass, separate continuity impulse)":
                   "conservative (update momentum with canonical fluxes, divide by new density)") << "\n"
               << "  normalViscosity=" << (interface->normalViscosity==Choices::NormalViscosity::Linear?
                   "linear (face position)":"harmonic (half-cell resistances)") << "\n"
               << "  interiorShear=" << (interface->interiorShear==Choices::InteriorShear::LayeredShear?
                   "layeredShear (two old PLIC profiles, mass-centroid separation and reciprocal viscosity integrals. COPY step coefficients)":
                   interface->interiorShear==Choices::InteriorShear::Linear?"linear (face position)":"harmonic (half-cell resistances)") << "\n"
               << "  velocityTransfer=" << (interface->velocityTransfer==Choices::FaceWeight::FaceInertia?
                   "faceInertia (carrier half-cell masses for velocity, increment and face history)":"velocityMean (geometric weights)") << "\n"
               << "  stress=" << (interface->deferredTranspose()?
                   "laplacianTranspose (two-point normal diffusion, interpolate cell mu times step-start deviatoric transpose)":
                   "symmetricCentral (normal difference and tangential derivative on the same face)") << "\n"
               << "  viscosityTime=" << (interface->transportedViscosity()?
                   "transported (end fraction, step-start phase viscosities)":"stepStart") << "\n"
               << "  stressTime=" << (interface->projectedConvection()?
                   "projected (normal diffusion and donor velocity from the same diagonal iteration, frozen coefficients)":
                   interface->projectedStress()?
                   "projected (fixed correctors, previous projected velocity, frozen advection and coefficients)":"stepStart")
               << "  stressTransfer=" << (interface->stressTransfer==Choices::FaceWeight::FaceInertia?
                   "faceInertia":"velocityMean")
               << (interface->velocityTransfer!=interface->stressTransfer?
                   " (separate viscous increments, one layer COPY)":" (same weights as velocity)") << "\n"
               << (interface->viscousDiagonal()?"  D = dt times frozen component stress diagonal":"")
               << (interface->viscousDiagonal()?(interface->projectedConvection()? " + sum(outward net face mass) / cell volume\n":"\n"):"")
               << "  pressureResponse=" << (interface->pressureResponse==Choices::PressureResponse::ViscousDualMass?
                   "viscousDualMass (sum half-cell rho + D for the pressure row, physical half-masses for momentum)":
                   interface->viscousDiagonal()?
                   "viscousDiagonal (pressure row from dt * I(1/(rho + D)), conservative half-cell impulse)":
                   interface->inverseResponse()?
                   "interpolatedInverse (dt * I(1/rho) / centre spacing; distribute traction to cell half-widths)":
                   "dualMass (dt / mass per unit face area; distribute traction to cell half-masses)") << "\n"
               << "  facePredictor=" << (interface->facePredictor==Choices::FacePredictor::FluxLimitedTransient?
                   "fluxLimitedTransient (decay with history weight max(0, 1 - |mismatch|/|old face speed|), zero history at zero flux)":
                   interface->facePredictor==Choices::FacePredictor::MismatchCourant?
                   "mismatchCourant (decay times 1/(1+dt*|mismatch|/normal spacing))":
                   interface->facePredictor==Choices::FacePredictor::RelaxedTransient?
                   "relaxedTransient (decay of face mismatch)":"interpolated")
               << " historyStart=" << (interface->facePredictor==Choices::FacePredictor::Interpolated?"inactive":
                   interface->usesFaceHistory(0)?"projectedFaces (history starts at step 1 with projected initial faces)":
                                                 "cellPredictor (step 1 transfers the startup impulse, history starts at step 2)")
               << (interface->facePredictor==Choices::FacePredictor::Interpolated?"":
                   interface->historyStart?" [explicit]":" [default]")
               << " historyDecay=" << (interface->facePredictor==Choices::FacePredictor::Interpolated?"inactive":
                   interface->historyDecay==Choices::HistoryDecay::MomentumDiagonal?
                   "momentumDiagonal (I(rho/(rho+D)))":interface->spatial()?
                   "rateEstimate (accepted intrinsic face speed, two tangential directions, 6 mu/(rho h^2))":
                   "rateEstimate (advective and viscous time scales)")
               << " openingHistory=" << (interface->facePredictor==Choices::FacePredictor::Interpolated?"inactive":
                   interface->openingHistory==Choices::OpeningHistory::CellPredictor?
                   "cellPredictor (pressure opening uses adjacent velocity without face history)":"followFaces") << "\n"
               << (interface->surfaceTension==Choices::SurfaceTension::BalancedJump?
                   "  balancedJump (centre H, half on the cut): ":"  balancedCSF: ") << (interface->surfaceForce==Choices::SurfaceForce::DensityWeightedCSF?"densityWeightedCSF":"CSF")
               << " curvatureTransfer=" << (interface->curvatureTransfer==Choices::CurvatureTransfer::CutLength?"cutLength (physical PLIC chord lengths)":
                   interface->curvatureTransfer==Choices::CurvatureTransfer::CutArea?"cutArea (physical PLIC polygon areas)":
                   interface->curvatureTransfer==Choices::CurvatureTransfer::FaceTrace?"faceTrace (two signed pressure increments through a common PLIC face trace)":
                   interface->curvatureTransfer==Choices::CurvatureTransfer::TraceVariation?"traceVariation (curvature weighted by total variation via the PLIC face trace)":
                   interface->curvatureTransfer==Choices::CurvatureTransfer::VariationWeighted?"variationWeighted":"arithmetic")
               << " capillaryBalance=" << (interface->capillaryBalance==Choices::CapillaryBalance::ClosedSupport?
                   (interface->spatial()?
                   "closedSupport (zero net force and torque per interior 6-connected positive capillary indicator group including paired loop moments, boundary groups local, label COPY, exact moment SUM)":
                   "closedSupport (zero net force and torque per interior face-connected positive capillary indicator group, boundary groups local, label COPY, moment SUM in global face order and coefficient COPY)"):
                   interface->capillaryBalance==Choices::CapillaryBalance::SubcellCirculation?
                   (interface->spatial()?
                   "subcellCirculation (xy,yz,zx complete loops, 4 alpha (1-alpha) cell weights, capillary step factor 9/sqrt(273), face COPY then anchored cell COPY 1 and circulation COPY 2)":
                   "subcellCirculation (metric C^T P^T W 4 alpha (1-alpha) P C on complete loops, face COPY then anchored cell COPY 1 and circulation COPY 2)"):
                   interface->capillaryBalance==Choices::CapillaryBalance::Circulation?
                   (interface->spatial()?
                   "circulation (xy,yz,zx complete loops summed before face response, capillary step factor 9/sqrt(97), face COPY then anchored cell COPY 1 and circulation COPY 2)":
                   "circulation (metric C^T P^T W P C / 12 on complete loops, face COPY then anchored cell COPY 1 and circulation COPY 2)"):"local")
               << " sigma=" << interface->sigma << " N/m, liquid/gas rho=" << interface->liquid.rho << "/" << interface->gas.rho
               << (interface->usesShearRate()?" kg/m^3 mu0=":" kg/m^3 mu=")
               << interface->liquid.mu << "/" << interface->gas.mu << " Pa s\n";
        if(interface->usesShearRate()) {
            const auto describe=[&](const char* phase,const Choices::Material& m) {
                if(m.rheology)output<<"  "<<phase<<" regularizedPowerLaw, transitionRate="<<m.rheology->transitionRate
                    <<" 1/s, index="<<m.rheology->index<<", shearRate and mu at accepted U, phase viscosities frozen at step start\n";
            };
            describe("liquid",interface->liquid);
            describe("gas",interface->gas);
        }
        if(interface->openingSampleInterval)
            output<<"  openingFluxSamples: initial projection and every "<<*interface->openingSampleInterval
                  <<" accepted steps, canonical outward speed [m/s], tangential branch and preceding sweeps [m2, kg/m]\n";
        const bool predictorExchange=requiresOperation(system.runtime,"particle.transferPredictor");
        if(interface->stressSampleInterval)
            output<<"  stressTransferSamples: canonical interior faces of unequal density or width, first and every "
                  <<*interface->stressSampleInterval<<" accepted steps, both viscous velocity increments [m/s] at pressure face assembly\n";
        if(interface->responseSampleInterval)
            output<<"  pressureResponseSamples: projection work split by capillary, pressure correction and known loads, swept and final face work, PLIC cut and seam lengths, internal faces of unequal density or width"
                  <<(interface->usesCapillaryTrace()?", also mixed and phase-change faces":"")
                  <<", first and every "
                  <<*interface->responseSampleInterval<<" accepted steps, canonical faces at projection"
                  <<(predictorExchange?" after predictor exchange":" before any projected-velocity exchange")<<"\n";
        if(const auto& cloud=system.numericalSystem.particles) {
            const bool gravity=dependsOn(system.executableSystem.registry.at("momentum").rhs,"gravityX");
            output << "  particles: " << (cloud->maximumFraction?"displacedVolume ":cloud->representativeCount?"dragReaction ":"oneWay ")
                   << (cloud->finiteRe()?"schillerNaumann":cloud->sphere?"stokes":"tracer")
                   << ", initial=" << cloud->initial.size() << ", sample interval=" << cloud->intervalSteps
                   << " steps, unique int64 id, host-cell owner; old-time "
                   << (cloud->quadratic()?"quadraticSpline":interface->spatial()?"trilinear":"bilinear") << " sampling of U";
            if(interface->planarFaces)
                output << ", half-open planarFaces host, physical centre weights and cell areas";
            if(cloud->sphere)output << " and alpha, diameter=" << cloud->sphere->diameter
                   << " m, particle density=" << cloud->sphere->density << " kg/m^3" << (gravity?", submerged gravity":"");
            if(!cloud->quadratic())output << ", knotSupport=" << (cloud->fluidKnots()?
                "fluid (highest global lower-corner ID for values, solid-angle mean of complete in-band fluid gradients at exact centre knots)":
                "positive (forward interval at exact centre knots)");
            if(cloud->finiteRe())output << ", old slip Re=d rho |J(U)-V| / mu, C_D Re/24 = 1 below 0.1, "
                << "1+0.15 Re^0.687 through 1000, 0.44 Re/24 above 1000, held for this interval including the reaction";
            const bool average=cloud->response==FDM::ParticleInput::Response::FrozenExponential;
            const bool coupled=cloud->response==FDM::ParticleInput::Response::CoupledImplicit;
            if(coupled)output << ", stokesResponse=coupledImplicit (backward Euler drag on both masses, separate projection)"
                       << (cloud->endDrift()?
                           ", driftVelocity=implicitEnd (X + dt V_end from the same drag impulse, mass-norm CFL bound and endpoint check)":
                           ", driftVelocity=stepStart (X + dt V_old)")
                       << ", mass-inner-product CG, relativeTolerance=" << cloud->dragTolerance << ", maxIterations=" << cloud->dragIterations
                       << ", direction COPY depth " << (cloud->quadratic()?2:1) << ", true residual check";
            else if(cloud->sphere)output << (average?
                ", stokesResponse=frozenExponential (old U, alpha, X; exact mean drift and drag in the accepted interval)":
                ", stokesResponse=oldSample");
            if(average && cloud->representativeCount)
                output << (cloud->dragBound==FDM::ParticleInput::DragBound::EnergyStable?
                    ", dragBound=energyStable (pure drag in the mass norm, sign reversal allowed)":
                    ", dragBound=nonOscillatory (nonnegative pure drag amplification)");
            if((average || coupled) && cloud->maximumFraction)
                output << (cloud->projectionBound==FDM::ParticleInput::ProjectionBound::Longitudinal?
                    coupled?", projectionBound=longitudinal (frozen uniform-volume mode, dt/(tau+dt) <= 1-beta)":
                    ", projectionBound=longitudinal (frozen uniform-volume mode, 1-exp(-dt/tau) <= 1-beta)":
                    ", projectionBound=none");
            if(cloud->addedMassCoefficient)
                output << ", pure-liquid material acceleration, addedMassCoefficient=" << *cloud->addedMassCoefficient
                       << ", materialDerivative=advectedSample with projected velocity, diameter <= h";
            if(cloud->representativeCount)
                output << ", " << *cloud->representativeCount << (interface->spatial()?" particles per record":" particles per metre per record")
                       << (coupled?"\n    simultaneous drag impulse":average?"\n    interval mean drag":"\n    old-time drag")
                       << " SUM in (cell,particle ID) order before projection";
            if(cloud->maximumFraction)
                output << (gravity?", buoyancy returned to liquid":"") << ", maximumFraction=" << *cloud->maximumFraction
                       << ", displacementBound=" << (cloud->localDisplacementBound?
                           coupled?"localSupport (3x3 accepted occupancy, sweep and capacity)":
                           "localSupport (3x3 accepted occupancy, sweep, capacity and row mass-loading bounds)":"globalPopulation")
                       << (cloud->quadratic()?
                           (interface->spatial()?"\n    splitQuadraticSpline displacement in pure liquid, diameter <= h, three cyclic sweeps with three owner layers":
                           "\n    splitQuadraticSpline displacement in pure liquid, diameter <= h, 2 halo layers"):
                           interface->spatial()?"\n    splitTrilinear displacement in pure liquid, diameter <= h, three cyclic sweeps with three owner layers":
                           "\n    splitBilinear displacement in pure liquid, diameter <= h, transfer on two halo layers")
                       << "\n    faceOccupancy=" << (cloud->derivativeOpening()?
                           "cumulativeDerivative (same endpoint weights as j)":cloud->cellMoments()?
                           "cellMoments (interpolate beta and sum beta_p V_p)":"cellInterpolation (interpolate beta only)")
                       << ", div((1-beta_face) U + j)=0, total sweep minus particle sweep for carrier";
            else if(cloud->representativeCount && gravity)output << ", submerged gravity external";
            if(cloud->maximumFraction && system.executableSystem.registry.contains("levelSetTransport"))
                output << "\n    distance predictor: accepted intrinsic carrier face U = (total speed - j)/(1-beta_face), bound the sum of incoming Courant numbers by min(CFL,1)";
            if(cloud->maximumFraction && interface->unsplit())
                output << "\n    simultaneous carrier sweep = total sweep - point sweep, equal point shares per subcycle,"
                       << " linear occupancy between endpoints, pure liquid at each supported cell, mass donor by signed carrier flux";
            if(cloud->maximumFraction && !interface->unsplit() && (interface->momentumFlux==Choices::MomentumFlux::SweptMinmod ||
                                           interface->wallMomentum==Choices::WallMomentum::LinearNoSlip))
                output << "\n    liquid counterflow: donor by signed carrier mass, uniform intracell porosity, width = abs(liquid sweep)/(1-beta_donor)";
            if(cloud->binarySticking)
                output << "\n    coalescence=binarySticking, collisionDetection="
                       << (*cloud->binarySticking==FDM::ParticleInput::Detection::FrozenEntry?
                           "frozenEntry (strict initial separation; first inward root limits the step, coincident stored endpoints share the event)":"sweptChord")
                       << ", equal sphere count per record"
                       << "\n    exchange trials with owners within two cells, disjoint pairs only; conserve volume and linear momentum at endpoint"
                       << "\n    keep smaller ID, D^3 additive, new D <= h, both parents sweep to the common centroid before migration";
            if(const auto& policy=cloud->gasTransfer) {
                output << "\n    gasMapping=" << (cloud->quadratic()?
                    "splineQuadrature (3x3 spread and neighbour liquid remap at capture)":"cellQuadrature") << (cloud->binarySticking?", fixed multiplicity":", seeded multiplicity applies only to initial records")
                       << "\n    gasTransferStage=" << (predictorExchange?
                            "predictedMomentum (exchange before pressure face assembly)":"projectedVelocity (exchange at fixed projected flux)")
                       << ", signed gasTransfer positive into alpha, unique integer IDs across captures";
                if(predictorExchange && (interface->velocityTransfer!=interface->stressTransfer || interface->stressSampleInterval))
                    output<<", carry the separate stress increment with the same carrier mass quotas"
                          <<(interface->velocityTransfer==interface->stressTransfer?" on sampled steps":" at every transfer");
                if(interface->spatial())output << ", volume-equivalent sphere diameters";
                if(policy->captureCells)output << (policy->captureByAperture?
                    ", captureConnectivity=plicAperture (positive intersection of gas traces, joint veto over face-connected positive cells)":
                    ", captureConnectivity=positiveCells (face-connected gas at capture)");
                output << (policy->supportSphere()?
                    ", releaseReconstruction=supportSphere (one complete sphere per group, radial distance and normal at return, releasePairing=pooled)":policy->supportDisk()?
                    (policy->byCapture?
                     ", releaseReconstruction=supportDisk, releaseGrouping=capturedComponent (one disk per capture origin, diameter by origin, gas per disk and net liquid per connected support)":
                     ", releaseReconstruction=supportDisk, releaseGrouping=positiveSupport (one disk per positive support, radius >= h, conservative liquid counterflow)"):
                    ", releaseReconstruction=deposition (return in the occupied cells)");
                if(policy->supportSphere())output << (policy->byCapture?
                    ", releaseGrouping=capturedComponent (retain capture identity across migration, one sphere per origin or seed, joint liquid exchange for overlapping supports)":
                    ", releaseGrouping=positiveSupport");
                if(policy->supportDisk())output << (policy->symmetricPairing?
                    ", releasePairing=symmetricNearest (eight square symmetries, nearest positive demand first)":
                    ", releasePairing=pooled (independent volume-weighted donors)");
                if(policy->captureTime)output << ", capture once at first endpoint reaching " << *policy->captureTime << " s";
                if(policy->captureIntervalSteps)output << ", capture every " << *policy->captureIntervalSteps
                    << " accepted steps after any returns, exclude returned supports at this endpoint";
                if(policy->capturePeriod)output << ", align capture at positive multiples of " << *policy->capturePeriod
                    << " s after any returns, exclude returned supports at this endpoint";
                if(policy->captureCells)output << ", isolated support <= " << policy->captureCells << " cells";
                if(policy->captureMaxDiameterCells)output << ", capture requires equivalent diameter of connected alpha <= "
                    << *policy->captureMaxDiameterCells << " h";
                if(policy->releaseMinDiameterCells)output
                    << (policy->byCapture?", equivalent diameter of each capture origin or initial seed >= ":
                                           ", equivalent diameter of connected occupancy >= ")
                    << *policy->releaseMinDiameterCells << " h triggers return of its complete support";
                if(policy->byCapture)output << (interface->spatial()?
                    ", origins sharing cells return together without merging their target spheres":
                    ", all origins on the same connected occupied cells return together with separate target disks");
                if(!interface->spatial() && cloud->cellMoments())
                    output << ", capture excludes remaining gas on the occupied stencil and its face neighbours"
                           << (policy->separateSweeps()?" (guard includes one additional face layer)":"");
                if(policy->captureMaxFraction)output << ", all proposed cell fractions <= " << *policy->captureMaxFraction;
                if(policy->reserveSweep())output << ", liquidGuard=twoSweepCapture (capture excludes one-step point supports within three layers of remaining gas, current occupancy or gas inlets, and any resolved walls; release uses two layers)";
                else if(policy->guardTransport()) {
                    output << ", liquidGuard=transportStencil (next interval: ";
                    if(interface->unsplit())output<<interface->sweepSubcycles<<" face layers of gas";
                    else output<<"one split sweep in each gas direction";
                    output<<", include possible gas inflow and point sweep reach, close by whole support)";
                }
                else if(policy->separateSweeps())output << ", liquidGuard=splitSweep (separate next split-sweep supports by two liquid layers at accepted transfers)";
                if(policy->resolveAtWall)output << ", wallSupport=resolved (return the whole support touching slip/noSlip cells, exclude such captures)";
                if(policy->releaseMinFraction)output << ", any endpoint cell occupancy >= " << *policy->releaseMinFraction
                    << " returns its entire positive support, checked after displacement capacity";
                if(policy->captureGapCells)output << ", every candidate sphere must clear remaining PLIC by > "
                    << *policy->captureGapCells << " h after joint removal (centre query strictly below 3h)";
                if(policy->releaseGapCells)output << ", PLIC gap <= " << *policy->releaseGapCells
                    << " h returns the touching positive occupancy support (centre query strictly below 3h)";
                if(policy->releaseTime)output << ", return all gas records once at first endpoint reaching " << *policy->releaseTime << " s";
            }
            if(cloud->faceSampleInterval)
                output << "\n    displaced face samples at step 1 and every " << *cloud->faceSampleInterval << " steps";
            output << "\n    sampleGasFraction = sum(w*alpha)/sum(w) on the selected cell stencil, velocity and its transpose use w";
            output << "\n    accepted-time proximity: " << (interface->spatial()?"trilinear":"bilinear") << " distance";
            if(cloud->plicBoundary)
                output << " plus plicBoundary (finite cuts and exposed traces, in-domain paths strictly below 3h)";
            if(cloud->proximityNormal)
                output << " proximityNormal=shortestPath (outward from gas, accepted host, resolutionCells="
                       << *cloud->proximityNormal << ", competing paths and band ends carry status only)";
            if(interface->spatial() && interface->inletNormal==Choices::InletNormal::PureTrace &&
               (cloud->plicBoundary || (cloud->gasTransfer && (cloud->gasTransfer->releaseGapCells || cloud->gasTransfer->captureGapCells))))
                output << "\n    PLIC distance includes finite pureTrace faces against the opposite pure phase, including after trial removal";
            output << "\n    requires " << (interface->spatial()?(cloud->quadratic()?"27":"eight"):(cloud->quadratic()?"nine":"four"))
                   << " active cell centres at every sample; checked after mesh binding and migration"
                   << (cloud->binarySticking?"\n    no many-body contact, rebound or wall/exit law\n":
                       cloud->gasTransfer?"\n    no binary collision or wall/exit law\n":
                       cloud->maximumFraction?"\n    no collision, phase conversion or wall/exit law\n":
                       "\n    no volume displacement, collision, phase conversion or wall/exit law\n");
        }
        if(const auto& policy=interface->resolvedParcels) {
            output << "  resolvedParcels: shared velocity, alpha=eulerGas+parcelGas, disjoint PLIC support"
                   << ", connectivity=" << (policy->connectivity==Choices::GasConnectivity::PositiveCells?
                        "positiveCells (common support only; physical output retains PLIC apertures)":"plicAperture")
                   << ", captureCells<=" << policy->captureCells << ", retainCells<=" << policy->releaseCells
                   << ", accepted time >= " << policy->startTime;
            if(policy->endTime)output << " and < " << *policy->endTime;
            output << " s";
            if(const auto& points=system.numericalSystem.particles;points && points->maximumFraction)
                output << "\n    GasAllocation: carrier liquid excludes particleArea, alpha already includes parcelGas";
            output << "\n    signed gas sweeps connect successive PLIC regions, integer labels COPY and local moments SUM"
                   << "\n    release on boundary, neighbour conflict, size or topology change; no independent slip or drag\n";
        }
        printScalarBackend(interface->linear,"pressure");
        if(const auto& electric=system.numericalSystem.electric) {
            output<<"  electricPotential: "<<(electric->law==FDM::ElectricInput::Law::Inductionless?"inductionless":"electrostatic");
            if(const auto& b=electric->spatialField)
                output<<", imposed B=("<<(*b)[0]<<", "<<(*b)[1]<<", "<<(*b)[2]<<") T";
            else output<<(electric->magneticZGradient?", imposed Bz(0,0)=":", imposed Bz=")<<electric->magneticZ<<" T";
            if(const auto& grad=electric->magneticZGradient)
                output<<", grad Bz=("<<(*grad)[0]<<", "<<(*grad)[1]<<") T/m, fixed at physical cell centres";
            output<<", conductivity [S/m] liquid="<<electric->liquid<<", gas="<<electric->gas;
            if(electric->dispersed)output<<", dispersed="<<*electric->dispersed;
            output<<", harmonic, halfFace, velocity for "
                  <<(electric->law==FDM::ElectricInput::Law::Inductionless?"EMF and power=":"Lorentz power only=")
                  <<(electric->carrierVelocity==FDM::ElectricInput::Velocity::OppositeFaces?"oppositeFaces":"cell")
                  <<"; J cross B on carrier only; Joule heating "
                  <<(interface->thermal && interface->thermal->jouleHeating?"drives heatTransport from the old endpoint\n":"is output only\n");
            printElectricBoundaries(*electric);
            if(electric->insulatingPhase())
                output<<"    connectivity across positive conductances on "<<(electric->spatialField?6:4)<<" sides of each conducting cell\n"
                      <<"    zero-conductivity cells carry no current or Joule heat. Their potential is fixed to the datum.\n"
                      <<"    floatingReference="<<(electric->weightedReference()?
                          "maxDiagonal, then lowest global cell. Recheck unpinned components when conductivities change":
                          "lowestCell. Recheck when conducting support changes")<<'\n'
                      <<"    datum = "<<(electric->referenceCell>=0?"electric reference":"first prescribed electrode")<<", prescribed conducting reference takes priority\n";
            if(const auto& it=electric->electrodeIteration) {
                output<<"    direct fixed potential gas supply: pressure and motional current Picard on direct inlet speed, zero startup guess then accepted speed\n"
                      <<"    maxIterations="<<it->maxIterations<<" relaxation="<<it->relaxation
                      <<" relativeTolerance="<<it->relativeTolerance<<" absoluteTolerance [m/s]="<<it->absoluteTolerance
                      <<", unrelaxed face infinity norm and identical zero support, zero-current direct faces close exactly, one frozen supply per interval\n";
                if(const auto& target=electric->relativeSupplyTolerance)
                    output<<"    relativeSupplyTolerance="<<*target
                          <<" on every direct voltage-fed face with nonzero current (relative to local Faraday rate)\n";
            } else if(interface->hasCurrentFeedback())
                output<<"    direct fixed potential gas supply: old current for interval gas, solve new J before pressure and use projected U for power\n";
            if(interface->hasSurfaceStorage())
                output<<"    stored gas: explicit old-current production, use old mass for release including at zero current, no electrode speed iteration for these faces\n";
            output<<"    initial and accepted endpoints, canonical face COPY, electrode currents SUM, check active cells at mesh binding\n";
            printScalarBackend(electric->linear,"electricPotential");
            printSelf(*electric);
        }
        if(const auto& axial=system.numericalSystem.axialMagnetics) {
            output<<"  magneticPotentialZ: axial Ohmic current, magnetostatic self-field, Ez="<<axial->electricFieldZ
                  <<" V/m, permeability="<<axial->permeability<<" H/m, conductivity [S/m] liquid="<<axial->liquid
                  <<", gas="<<axial->gas;
            if(axial->dispersed)output<<", dispersed="<<*axial->dispersed;
            output<<", initial Az guess="<<axial->initial<<" T m\n"
                  <<"    Jz = conductivity Ez, no motional EMF, B = (d_y Az,-d_x Az,0), old J cross B on carrier, Jz Ez "
                  <<(interface->thermal && interface->thermal->jouleHeating?"drives heatTransport from the old endpoint\n":"is output only\n");
            const char* sides[]={"left","right","bottom","top"};
            for(int i=0;i<4;++i) {
                output<<"    "<<sides[i];
                if(axial->potential[i])output<<" fixedValue "<<*axial->potential[i]<<" T m\n";
                else output<<" zeroGradient d_n Az = 0\n";
            }
            output<<"    initial and accepted endpoints, canonical Ampere flux COPY, axial current SUM over cell areas, "
                  <<"check a fixed face per connected fluid region at mesh binding\n";
            printScalarBackend(axial->linear,"magneticPotentialZ");
        }
        if(const auto& t=interface->thermal) {
            output<<"  heatTransport: common T initially "<<t->initial<<" K, cp [J/(kg K)] liquid="
                  <<t->heatCapacity.liquid<<", gas="<<t->heatCapacity.gas;
            if(t->heatCapacity.dispersed)output<<", dispersed="<<*t->heatCapacity.dispersed;
            if(const auto& k=t->conductivity) {
                output<<", k [W/(m K)] liquid="<<k->liquid<<", gas="<<k->gas;
                if(k->dispersed)output<<", dispersed="<<*k->dispersed;
                output<<", explicit half-cell resistance";
            } else output<<", no diffusion";
            output<<(t->jouleHeating?", old Joule heating":", no Joule source")
                  <<", phase upwind heat flux COPY, no temperature feedback\n";
            if(t->heatCapacity.dispersed)
                output<<"    local thermal equilibrium, point heat follows ordered point sweeps with intermediate point donors, liquid excludes occupied volume\n";
            if(t->conductivity || t->jouleHeating)
                output<<"    apply selected diffusion and heating once over the full step before the first heat sweep\n";
            if(interface->unsplit())
                output<<"    "<<interface->sweepSubcycles<<" unsplit heat sweeps, update donor T at subinterval endpoints, publish T once\n";
            else output<<"    directional phase donors at the split intermediate state, publish T once\n";
        }
        using Patch=FDM::InterfacePatch;
        constexpr const char* sides[]={"left","right","bottom","top","front","back"};
        for(std::size_t i=0;i<interface->boundary.size();++i) {
            const auto& b=interface->boundary[i];
            output << (interface->spatial()?"  3D boundary ":"  planar boundary ") << sides[i] << ": ";
            if(b.kind==Patch::Kind::NoSlip || b.kind==Patch::Kind::Slip)
                output << (b.kind==Patch::Kind::NoSlip?"noSlip":"slip") << ", liquid angle=" << b.liquidAngle << " deg";
            else if(b.kind==Patch::Kind::Velocity) {
                if(b.faradaic)
                    output<<"faradaicInlet "<<(b.faradaic->cathodic?"cathodic":"anodic")
                          <<" gasMassPerCharge="<<std::abs(system.numericalSystem.gasInlets.at(i).value().signedYield)<<" kg/C, ";
                if(b.storesGas()) {
                    const auto& layer=system.numericalSystem.gasInlets.at(i)->storage.value();
                    output << (b.solvedFeed()?"current=solved":"current=prescribed")
                           << ", surfaceStorage=firstOrder, residenceTime=" << layer.residenceTime
                           << " s, initialMassPerArea=" << layer.initialMassPerArea
                           << " kg/m^2, canonical face, zero tangent, gas=" << b.gasFraction;
                } else if(b.solvedFeed())output << "current=solved, constrained by local electrode flux, zero tangent, gas=" << b.gasFraction;
                else {
                    if(b.faradaic)output << "current=prescribed, ";
                    output << "fixed U=(" << b.velocity[0] << "," << b.velocity[1];
                    if(interface->spatial())output << "," << b.velocity[2];
                    output << ") m/s, gas=" << b.gasFraction;
                }
            }
            else output << (b.openVelocity==Patch::OpenVelocity::PressureInletOutlet?
                            "pressureInletOutletVelocity (zero backflow tangent)":"zeroGradient")
                        << ", " << (b.kind==Patch::Kind::Pressure?"fixed pressure":"totalPressureRgh")
                        << "=" << b.pressure << " Pa, backflow gas=" << b.gasFraction;
            if(const auto& t=interface->thermal) {
                if(const auto& v=t->boundary[i])
                    output<<(b.kind==Patch::Kind::Pressure || b.kind==Patch::Kind::TotalReducedPressure?
                            ", inletOutlet backflow T=":", fixed T=")<<*v<<" K";
                else output<<", adiabatic";
            }
            output << "\n";
        }
    }
    if (const auto& packed=system.numericalSystem.conservative;packed && packed->pressureCorrection) {
        const auto& config=*packed->pressureCorrection;
        output << "  conservative pressure correction: reference cell=" << config.reference.referenceCell
               << " relaxation(momentum,p)=" << config.velocityRelaxation << "," << config.pressureRelaxation
               << " pressure boundary entries=" << system.numericalSystem.boundaryInputs().exteriorBoundary.pressure.size()
               << " linear=HYPRE\n";
    }
    if (pressure) {
        output << "  required pressure storage: U[3]/velocity owner=Field; p[1]/pressure owner=application; rho=rhoConst\n"
               << "    predictor Working/candidate/response owner=referenced cell occurrence; face geometry/arrays/publication owner=FaceFluxExecution; Correction and matrix owner=PressureOperators\n"
               << "    one orthogonal source zone, one patch per rank; fixed U/p/rho/phi/deltaP symbols; no implied phase/KKT or arbitrary scalar composition\n"
               << "    reference cell=" << pressure->reference.referenceCell << " value=" << pressure->reference.referencePressure
               << " (runtime gauge; application initial fields are applied separately)\n"
               << "    diffusion coefficient comes from compiled Equation terms; relaxation(U,p)=" << pressure->velocityRelaxation << "," << pressure->pressureRelaxation
               << " boundary inputs=bound cell field resources\n"
               << "  face coupling: RhieChow\n"
               << "    resource requirements are not proof of successful runtime binding\n";
        printScalarBackend(pressure->pressureLinear,"pressure");
    }
    if(const auto* phase=requiredPhaseInputs(programOf(system))) {
        output << "  required phase resources: PhaseSystem primary per-phase mass/momentum/enthalpy, N-1 alpha closure and shared pressure\n"
            << "    application owns phase/turbulence/source/boundary objects; EulerianStepper borrows them\n"
            << "    old-time/outer snapshots, pressure correction, paired canonical phase flux and linear systems owner=Eulerian numerical workspace\n"
            << "    relax(momentum,p)=" << phase->momentumRelaxation << "," << phase->pressureRelaxation
            << " reference(cell,value)=" << phase->reference.referenceCell << "," << phase->reference.referencePressure
            << " pressure boundary entries=" << phase->pressureBoundary.size() << "\n"
            << "    initialPressure must still equal referencePressure; distinct initial and correction gauge semantics\n"
            << "    complete fixed mathematical contracts; one local patch; no implied mixed phase/packed/constant-pressure assembly\n"
            << "    resource requirements are not proof of successful runtime binding\n";
    }
    output << "  frozen method -> runtime provider bindings:\n";
    for (const auto& call:system.solvePlan.compiledProgram.steps)
        output << "    " << call.source.equation << "@" << call.source.occurrence
               << " method=" << call.equationMethod << " provider=" << call.backendProvider << "\n";
    if(packed)output << "  requested backing: conservative components=" << packed
        << " requiredOwner=Field borrowed by STATE; numerical workspace allocated during operation binding\n"
        << "    operations bind by required OpId; field ports by compiled physical resources; binding success is a runtime check; phase assembly remains transitional\n";
    output << "  compiled physical resource requirements (binding validated before execution):\n";
    for (const auto& call:system.solvePlan.compiledProgram.steps)
        for (const auto& resource:call.physicalResources) {
            output << "    " << resource.id << " owner=" << resource.owner
                << " target=" << (resource.fields?resource.fields->target:call.target.symbol) << " access=" << (resource.writable?"write":"read");
            if(resource.fields) {
                output<<" states=[";for(const auto& id:resource.fields->states)output<<" "<<id;
                output<<" ] boundaries=[";for(const auto& id:resource.fields->boundaries)output<<" "<<id;
                output<<" ] sources=[";for(const auto& id:resource.fields->sources)output<<" "<<id;
                output<<" ] boundaryRequired="<<resource.fields->boundaryRequired<<" boundaryPolicy="<<(resource.fields->cellVolumeBoundary?"cell endpoint/nearest ghost":"nodal reflection");
            }
            output<<"\n";
        }
    output << "  explicit provider fusion contracts:\n";
    std::vector<std::string> shownFusion;
    for (const auto& call:system.solvePlan.compiledProgram.steps) {
        if (call.fusionKey.empty() || std::find(shownFusion.begin(),shownFusion.end(),call.fusionKey)!=shownFusion.end()) continue;
        shownFusion.push_back(call.fusionKey);
        output << "    " << call.fusionKey << " {";
        for (const auto& member:call.fusionMembers) output << " " << member.equation << "->" << member.target;
        output << " } -> " << call.backendOperation << " provider=" << call.backendProvider
               << " temporal=" << call.temporalMethod << "\n";
    }
    if(!system.solvePlan.compiledProgram.temporalParticipants.empty()) {
        output << "\nSYNCHRONOUS TEMPORAL GROUP\n"
               << "  one dt / recipe / physical clock / terminal Commit\n"
               << "  snapshots -> all prepare -> coefficient publication -> ordered RHS -> all advance -> validate all -> publish -> final coefficients -> time.commit\n";
        for(const auto& p:system.solvePlan.compiledProgram.temporalParticipants) {
            output<<"  participant "<<p.identity<<" provider="<<p.provider<<"\n    calls:";
            for(const auto& c:p.calls)output<<" "<<c.equation<<"->"<<c.target;
            for(const auto& r:p.stageRequires)output<<"\n    same-stage requires: "<<r;
            for(const auto& r:p.stageProvides)output<<"\n    RHS provides: "<<r;
            if(!p.coefficientPrepare.empty())output<<"\n    coefficients: "<<p.coefficientPrepare<<" / "<<p.coefficientPublish;
            for(const auto& input:p.coefficientInputs)output<<"\n    coefficient preparation input: "<<input.symbol<<" version="<<toString(input.version)<<" after Ready / before authored RHS";
            output<<"\n    RHS evaluations per stage: 1 (complete ordered numerical-owner group)";
            if(!p.coefficientProvides.empty()) {
                output<<"\n    coefficient publisher: "<<toString(p.coefficientVersion)<<" resource="<<p.coefficientProvides.front()<<" states:";
                for(const auto& symbol:p.coefficientStates)output<<" "<<symbol;
            }
            for(const auto& use:p.coefficientUses)output<<"\n    coefficient read: "<<use.symbol<<" version="<<toString(use.version)<<" producer="<<use.producer<<" resource="<<use.resource;
            output<<"\n    phases: "<<p.snapshot<<" / "<<p.prepareStage<<" / "<<p.rhs<<" / "<<p.advance<<" / "<<p.publish<<"\n";
        }
    }
    output << "\nCOMPILED OCCURRENCES / STORAGE / PROVIDERS\n";
    for(const auto& publication:fieldPublications(system.executableSystem.state,system.solvePlan.compiledProgram)) {
        const auto& backing=publication.backing;
        output<<"  field publication: "<<publication.occurrence<<" -> "<<backing.symbol
            <<" ("<<toString(publication.version)<<") on provider storage "<<backing.storage
            <<" ["<<backing.componentOffset<<", "<<backing.componentOffset+backing.components<<")\n";
    }
    for (const auto& step:system.solvePlan.compiledProgram.steps) {
        if(const auto* block=std::any_cast<CompiledLinearBlock>(&step.providerContract)){output<<"  [";for(const auto& e:block->equations)output<<" "<<e;output<<" ] => [";for(const auto& u:block->targets)output<<" "<<u;output<<" ]\n";}else output<<"  "<<step.source.equation<<" -> "<<targetText(step.source.target)<<"\n";
        output << "    call: " << step.source.occurrence << "\n"
               << "    equation method: " << step.equationMethod << "\n"
               << "    required halo width: " << step.halo.storage()
               << " (axial " << step.halo.axial << ", source box " << step.halo.box << ")\n"
               << "    selected runtime provider: " << step.backendProvider << "\n";
        for(const auto& origin:step.numericalOrigins)
            output<<"    WHICH selection layer: "<<toString(origin.kind)<<":"<<origin.source<<"\n";
        for(const auto& op:step.numericalOperators)
            output<<"    effective operator: "<<op.formula<<"/"<<op.occurrence<<" -> "<<op.provider<<"\n";
        for(const auto& use:step.coefficientUses)output<<"    coefficient binding: "<<use.symbol<<" version="<<toString(use.version)<<" producer="<<use.producer<<" resource="<<use.resource<<"\n";
        if (const auto* contract=eulerianAssemblyContract(step)) {
            output << "    compiled assembly contract: " << toString(contract->relation);
            if (contract->phaseSlot) output << " phaseSlot=" << *contract->phaseSlot << " phase=" << contract->phaseName;
            output << "\n    supported source extensions:";
            for (auto extension:contract->extensions) output << " " << toString(extension);
            output << "\n";
        }
        if (const auto* contract=eulerianTurbulenceContract(step)) {
            output<<"    compiled turbulence contract: "<<FDM::toString(contract->model)
                <<(contract->transport ? " phase-mass weighted transport" : " algebraic closure")<<"\n    selected phases:";
            for (const auto& phase:contract->phases) output<<" "<<phase.name<<"(slot="<<phase.slot<<")";
            output<<"\n";
        }
        if (!step.fragment.children.empty()) {
            output << "    compiled method fragment:\n";
            const auto printMethod=[&](const auto& self,
                const SolvePlanNode& node,int depth)->void {
                output << std::string(static_cast<std::size_t>(depth)*2,' ')
                       << toString(node.kind);
                if (!node.operation.empty()) output << " -> " << node.operation << " provider=" << node.provider;
                output << "\n";
                for (const auto& child:node.children) self(self,child,depth+1);
            };
            printMethod(printMethod,step.fragment,3);
        } else {
            output << "    compiled backend: " << step.backendOperation << "\n";
        }
        if (!step.temporalMethod.empty())
            output << "    temporal method: " << step.temporalMethod << "\n";
        if(const auto* block=std::any_cast<CompiledLinearBlock>(&step.providerContract)) {
            output<<"    realization: whole steady scalar block; no temporal recipe participates\n    columns: unknown-major, physical-node index; GlobalDof ScalarTransport identity\n    boundary: existing nodal fixedValue identity row / zeroGradient mirror-ghost elimination\n";
            for(std::size_t i=0;i<block->equations.size();++i)output<<"      equation="<<block->equations[i]<<" row target="<<block->rowTargets[i]<<"; cross columns extracted from the same WHAT residual\n";
            output<<"    linear method: HYPRE FlexGMRES / BoomerAMG max="<<block->linear.maxIterations<<" relative="<<block->linear.relativeTolerance<<" absolute="<<block->linear.absoluteTolerance<<"\n    order: assemble -> whole solve -> original-matrix residual acceptance -> all-target publication; physical clock unchanged\n";
            for(const auto& read:block->valueReads)output<<"      block input="<<read.symbol<<" version="<<toString(read.version)<<"\n";
        }
        if(const auto* closure=std::any_cast<CompiledSstClosure>(&step.providerContract)) {
            output<<"    realization: "<<(closure->eddyViscosity?"independent eddy dynamic viscosity":"shared nonlocal outputs reading published viscosity")<<"; not a time-integrated unknown\n"
                <<"    "<<(step.stageLocal?"Stage":"Step")<<" operation: "<<step.backendOperation;
            if(!step.temporalPublish.empty())output<<"; final Current refresh: "<<step.temporalPublish;
            output<<"\n    borrowed closure inputs:";
            for(const auto& id:closure->targets)output<<" "<<id;
            output<<"\n    viscosity input: "<<closure->viscosity<<"\n    only called outputs:";for(const auto& id:step.coefficientStates)output<<" "<<id;
            const auto& p=closure->parameters;
            output<<"\n    packed gradient operands: "<<closure->density<<", "<<closure->momentum
                <<"; "<<(closure->packedVelocity?"original packed/cache Central2":"bound velocity reader Central2")<<"; geometry-owned wall distance; original far-field convention\n"
                <<"    WHAT constants: mu="<<p.molecularViscosity<<" omegaFloor="<<p.omegaFloor
                <<" betaStar="<<p.betaStar<<" sigmaW2="<<p.sigmaW2<<" gamma1="<<p.gamma1<<" gamma2="<<p.gamma2<<" a1="<<p.a1<<"\n";

        }
        if(const auto* affine=std::any_cast<CompiledAffineEquation>(&step.providerContract)) {
            output<<"    realization: local affine residual A*target+R=0; target=-R/A; zero/non-finite A is an error\n"
                <<"    execution scope: "<<(step.stageLocal?"each declared recipe stage; publish relation after physical unknowns":"authored physical occurrence; no time integration")<<"\n";
            if(step.stageLocal)output<<"    physical relation publication: "<<step.temporalPublish<<" (same equation, committed physical inputs)\n";
            output<<"    output binding: "<<storageName(system.executableSystem.state.at(step.target.symbol).storageBinding)
                <<"; publication by HOW step="<<step.source.occurrence<<"; no hidden coefficient refresh\n";
            if(affine->boundaryPreparation==WorkspaceBoundary::NearestInterior)
                output<<"    spatial publication: internal final values -> nearest-interior extension over allocated ghost region -> readable; serial single patch, not MPI halo\n";
            else output<<"    spatial publication: internal nodes only; no implicit boundary preparation\n";
            for(const auto& read:step.stateUses)output<<"      affine input="<<read.symbol<<" version="<<toString(read.version)<<"\n";
        }
        if(const auto* scalar=std::any_cast<CompiledScalarEquation>(&step.providerContract)) {
            if(scalar->supportsDiffusionParity() && system.numericalSystem.boundary) {
                const auto& bc=system.numericalSystem.boundary->exteriorBoundary;
                if(bc.reconstruction.usesDiffusionParity())
                    output<<"    scalar stage boundary: DiffusionParity, D="<<scalar->normalEquation->diffusivity
                          <<", axial layers="<<step.halo.axial<<" minimum nodes/axis="<<std::max(3,step.halo.axial+1)<<"\n";
                else if(scalar->stencil==CompiledScalarEquation::Stencil::Central6ILW)
                    output<<"    scalar stage boundary: Cartesian Central6, D="<<scalar->normalEquation->diffusivity
                          <<", ILW7 (NG>=4) or ILW9 (NG>=5) on each active face\n";
            }
            if(scalar->metric)output<<"    metric set-boundary: "<<FDM::toString(scalar->metric->reconstruction.method)
                <<" accuracy="<<scalar->metric->reconstruction.accuracy()
                <<" bounds="<<scalar->metric->bounds.enabled<<" ["<<scalar->metric->bounds.lower<<","<<scalar->metric->bounds.upper
                <<"] mode="<<static_cast<int>(scalar->metric->bounds.mode)<<"; prepare before RHS, bounds after advance; ForwardEuler only\n";
            if(!scalar->fixedTime)output<<"    dt: explicit spatial CFL and maxDeltaT; published stage flux and diffusion checked before advance; no source stiffness estimate\n";
            if(scalar->fixedTime)output<<"    relaxation="<<scalar->relaxation<<"; defect=a-a_old-dt*R(a,t_new), same units as target; phi uses actual published generation, pressure samples remain at t_old\n";
            output<<"    execution frequency: "<<(scalar->fixedTime?"Step: fixed OldTime base, endpoint RHS, relaxed iterate; no clock":scalar->sequential?"Step: one ForwardEuler evaluation/publication; host dt, no clock":"Stage: shared recipe RHS/advance barriers")<<"\n";
            if(!scalar->volumeFlux.empty())output<<"    face input="<<scalar->volumeFlux<<" corrected volume flux, positive computational direction, cofactor weighted; inverseVolume once; published physical interval\n";
            output<<"    compiled RHS normalization: "<<scalar->normalized<<" (authored order preserved)\n";
            output<<"    target-relative structure: "<<(scalar->nonlinear?"nonlinear explicit values; no implicit Jacobian":"affine candidate")<<"\n";
            for(const auto& d:scalar->diffusions) {
                const auto read=std::find_if(scalar->valueReads.begin(),scalar->valueReads.end(),[&](const auto& use){return use.symbol==d.input;});
                output<<"      diffusion occurrence="<<d.occurrence<<" input="<<d.input
                    <<(scalar->conservativeTransport && !scalar->primitiveStorage?"/rho":"");
                if(read!=scalar->valueReads.end())output<<" version="<<toString(read->version)<<" view="<<targetText({read->symbol,read->kind});
                output<<" coefficient=";
                if(!d.coefficientState.empty())output<<d.coefficientState;
                else if(scalar->diffusivityState.empty())output<<d.coefficient;else output<<scalar->diffusivityState<<"(Stage)";
                output<<" components="<<d.components<<" halo=1\n";
            }
            for(const auto& read:scalar->valueReads) {
                output<<"      numerical input="<<read.symbol<<" version="<<toString(read.version);
                for(const auto& publisher:system.solvePlan.compiledProgram.steps) {
                    if(&publisher==&step)break;
                    if(publisher.target.symbol==read.symbol && publisher.source.occurrence!=step.source.occurrence
                        && ((publisher.stageLocal && read.version==StateVersion::Stage) || (read.version==StateVersion::Current && std::any_of(publisher.stateEffects.begin(),publisher.stateEffects.end(),[&](const auto& effect){return effect.symbol==read.symbol && effect.publish;}))))
                        output<<" publisher="<<publisher.source.occurrence<<" equation="<<publisher.source.equation
                            <<" operation="<<publisher.backendOperation;
                }
                output<<"\n";
            }
            for(const auto& read:scalar->stencilReads)output<<"      spatial input="<<targetText({read.symbol,read.kind})<<" version="<<toString(read.version)<<" region=one-node-neighborhood; selected boundary preparation before RHS\n";
            for(const auto& binding:scalar->lowering)output<<"      value lowering: "<<binding<<"\n";
        }
        if(const auto* scalar=std::any_cast<CompiledScalarEquation>(&step.providerContract);scalar && !scalar->volumeFlux.empty())
            output << "    face consumer: " << scalar->volumeFlux << " represents velocity=" << scalar->fluxVelocity
                << "; read-only corrected Physical, same prepared interval; no velocity reconstruction\n";
        if (!step.operatorBindings.empty()) {
            output << "    spatial/source providers:";
            for (const auto& provider:step.operatorBindings)
                output << " " << provider;
            output << "\n";
        }
        if(step.faceFlux) {
            const auto& flux=*step.faceFlux;
            output << "    face resource: " << flux.symbol << " relates surfaceFlux(" << flux.velocity
                << ") [0 3 -1 0 0 0 0] scalar/face; +computational direction; cofactor area; divergence / nodal volume\n"
                << "      storage=" << flux.storage << " version=" << (flux.corrected?"corrected Physical":"predicted Working")
                << " publication=" << flux.publication << "; canonical COPY; "
                << (system.numericalSystem.projectedStages()?"current projection stage":"active physical step/time/dt") << " only\n"
                << "      numerical inputs:";
            for(const auto& input:flux.numericalInputs)output << " " << input;
            output << "\n";
        }
        for(const auto& preparation:step.stepInputs)if(preparation.beginsPhysicalInterval)
            output << "    physical interval begins: " << preparation.operation << "; acceptance=" << step.physicalPublication.operation << "\n";
        for(const auto& view:step.viewOutputs)
            output << "    call-completion publication: " << view.symbol << " " << toString(view.kind)
                << " backing=" << view.storage << " owner=numerical implementation; readable/revision checked; boundary prepared on this backing\n";
        auto borrowed=step.borrowedViews;
        for(const auto& read:step.stateUses)if(read.kind!=TargetKind::Physical)
            borrowed.push_back({read.symbol,read.kind});
        for(const auto& read:borrowed) {
            const auto kind=read.kind==TargetKind::Working?StateViewKind::Working:StateViewKind::Correction;
            const auto& views=system.solvePlan.compiledProgram.stateViews;
            const auto view=std::find_if(views.begin(),views.end(),[&](const auto& value) {
                return value.symbol==read.symbol && value.kind==kind;
            });
            if(view!=views.end())output<<"    STATE view read: "<<view->symbol<<" kind="<<toString(view->kind)
                <<" storage="<<view->storage<<" owner="<<(view->owner==StateViewOwner::CompilerWorkspace?"compiler-workspace":"numerical-provider")<<"\n";
        }
        for (const auto& use:step.stateUses) output << "    STATE read: " << targetText({use.symbol,use.kind}) << " version=" << toString(use.version) << (use.halo ? " halo-required" : " owner/view") << (use.perIteration ? " frozen-per-enclosing-iteration" : "") << "\n";
        for (const auto& effect:step.stateEffects) output << "    STATE write: " << effect.symbol << (effect.publish ? " publication/snapshot" : " invalidates dependent materialized views") << (effect.halo ? " with halo publication" : " without halo publication") << "\n";
        for (const auto& requirement:step.capabilityRequirements) output << "    capability: " << requirement.required << " when=" << requirement.when << " equation=" << requirement.equation << " fluid-port=" << requirement.fluidPort << " boundary=" << requirement.boundary << " : " << requirement.reason << "\n";
        output
               << "    output symbols:";
        for (const auto& symbol:step.writes)
            output << " " << symbol;
        output << "\n";
        if (!step.target.workspace.empty())
            output << "    output workspace: "
                   << step.target.workspace << "\n";
        if (!step.workspaceRequires.empty()) {
            output << "    requires workspace:";
            for (const auto& id:step.workspaceRequires) output << " " << id;
            output << "\n";
        }
        for (const auto& id:step.workspaceInvalidates) output << "    invalidates workspace: " << id << "\n";
        for (const auto& id:step.commitRequires) output << "    Commit requires publication: " << id << "\n";
        if (!step.workspaceProvides.empty()) {
            output << "    provides workspace:";
            for (const auto& id:step.workspaceProvides) output << " " << id;
            output << "\n";
        }
        if (!step.sourceMathInputs.empty()) {
            output << "    source mathematics (Equation):";
            for (const auto& id:step.sourceMathInputs) output << " " << id;
            output << "\n";
        }
        for (const auto& requirement:step.requirements)
            output << "    requires: " << requirement << "\n";
        if (!step.fragment.children.empty())
            output << "    execution: selected provider [Implemented numerical backend]"
                      " (method owns operation order)\n";
        else if (step.temporalResidual)
            output << "    execution: selected temporal stage provider\n";
        else
            output << "    execution: registered relation provider\n";
    }
    if (std::any_of(system.solvePlan.compiledProgram.steps.begin(),
            system.solvePlan.compiledProgram.steps.end(),
            [](const CompiledEquationCall& step) {
                return step.equationMethod=="CellExplicit";
            }))
        output << (system.numericalSystem.projectedStages()
            ?"  execution authority: compiled StageLoop over the ordered pressure body\n"
            :"  execution authority: ordered ExecutionProgram.root\n");

    output << "SYSTEM / STATE / BACKEND DETAILS\n"

           << "  template origin : "
           << toString(system.classification.templateOrigin)
           << "\n"
           << "  density behavior: "
           << system.classification.densityBehavior << "\n"
           << "  thermo compress.: "
           << system.classification.thermodynamicCompressibility
           << "\n";

    // STATE role summary is independent of HOW order.
    output << "\nSTATE REALIZATION\n"
           << "  conservative transported mass : "
           << (system.realization.conservativeTransportedMass ? "yes" : "no")
           << "\n"
           << "  conservative momentum         : "
           << (system.realization.conservativeMomentum ? "yes" : "no")
           << "\n"
           << "  pressure as multiplier        : "
           << (system.realization.pressureMultiplier ? "yes" : "no")
           << "\n"
           << "  thermodynamic pressure closure: "
           << (system.realization.thermodynamicPressure ? "yes" : "no")
           << "\n"
           << "  phase transported state       : "
           << (system.realization.phaseTransportedState ? "yes" : "no")
           << "\n";
    const auto printRoleGroup = [&output](const char* label,
                                          const auto& groups) {
        if (groups.empty()) return;
        output << "  " << label << " :";
        for (const auto& group : groups) {
            output << " " << group.id << "[" << group.components
                   << "@" << group.componentOffset << "," << group.storageKey;
            if (group.constantValue) output << "=" << *group.constantValue;
            output << "]";
        }
        output << "\n";
    };
    printRoleGroup("transported",system.realization.transported);
    printRoleGroup("derived",system.realization.derived);
    printRoleGroup("multipliers",system.realization.multipliers);

    if(advances) {
        const auto& selected=system.timeRecipe;
        const auto& time=system.numericalSystem.time.recipe;
        output << "\nCONFIGURED TIME RECIPE (tableau only; actual execution above)\n"
               << "  id       : " << FDM::toString(selected.id()) << "\n"
               << "  family   : " << FDM::toString(selected.family()) << "\n"
               << "  order    : " << selected.order() << "\n"
               << "  topology : " << FDM::toString(selected.topology()) << "\n"
               << "  stages   : " << selected.stageCount() << "\n";
        for (int index=0;index<time.stageCount();++index) {
            const auto& stage=time.stage(index);
            output << "    stage " << index+1 << ": c=" << stage.abscissa
                   << " base=" << stage.baseWeight
                   << " increment=" << stage.incrementWeight << "\n";
        }
        if (selected.id()==FDM::TimeRecipeId::ClassicalRK4) {
            const auto weights=time.finalWeights();
            output << "    final weights: " << weights[0] << "," << weights[1]
                   << "," << weights[2] << "," << weights[3]
                   << " / " << time.finalDivisor() << "\n";
        }
    }

    printNumericalSystem(output,system.numericalSystem,system.solvePlan.compiledProgram,system.executableSystem.registry);

    printContributions(output,system);
    printRawSystem(output,system);
    printTransformations(output,system);
    printCompiledBindings(output,system);

    output << "\nEXECUTABLE EQUATION SYSTEM\n";

    output << "\nEXECUTABLE OPERATIONS\n";
    if (system.executableSystem.operations.empty()) output << "  (none)\n";
    for (const auto& operation : system.executableSystem.operations) {
        output << "  " << operation.operation << "\n";
        for (const auto requirement : operation.requirements) {
            output << "    requires: " << toString(requirement) << "\n";
        }
    }
    output << "\nOPERATION BINDINGS\n";
    if (system.runtime.operationBindings.empty()) output << "  (none)\n";
    for (const auto& binding : system.runtime.operationBindings) {
        output << "  " << binding.operation << "\n"
               << "    provider : "
               << (binding.provider.empty() ? "none" : binding.provider) << "\n"
               << "    status   : "
               << (binding.status == BindingStatus::Resolved
                   ? "Resolved" : binding.status == BindingStatus::Invalid
                       ? "Invalid" : "Unsupported") << "\n";
        if (!binding.reason.empty()) {
            output << "    reason   : " << binding.reason << "\n";
        }
    }

    printUnknownSection(output, "STATE VARIABLES", system, isStateUnknown);
    printUnknownSection(output, "AUXILIARY UNKNOWNS", system,
                        isAuxiliaryUnknown);
    printUnknownSection(output, "SOLID VARIABLES", system, isSolidUnknown);
    printUnknownSection(output, "CONSTRAINT VARIABLES", system,
                        isConstraintUnknown);
    printAlgebraicConstraints(output, system);

    printCompiledPlan(output,system);
    output << "\nFORMULA CALL EXECUTION\n";
    bool hasEquationCalls=false;
    const auto printCallBindings=[&](const auto& self,const SolvePlanNode& node)
        -> void {
        for (const CompiledMathRef& call:node.equationCalls) {
            hasEquationCalls=true;
            output << "  " << call.equation << " -> " << node.operation
                   << " provider="
                   << (node.provider.empty() ? "unbound" : node.provider) << "\n";
        }
        for (const auto& child:node.children) self(self,child);
    };
    printCallBindings(printCallBindings,system.solvePlan.root);
    if (hasEquationCalls) {
        output << "  lowering: frozen operation bindings; AST compilation belongs to the selected numerical provider\n";
    } else {
        output << "  (none)\n";
    }
    output << "\nEXECUTION REQUIREMENTS\n";
    for (const auto& requirement : system.runtime.requirements) {
        output << "  " << requirement.name << "  "
               << requirementStatus(requirement, system);
        if (requirement.required) output << "  " << requirement.detail;
        output << "\n";
    }
    output << "\nWORKSPACE REQUIREMENTS\n";
    if (system.runtime.workspaceRequirements.empty()) {
        output << "  (none)\n";
    } else {
        for (const auto& workspace : system.runtime.workspaceRequirements) {
            output << "  " << workspace.id
                   << "  [" << toString(workspace.location) << ", "
                   << toString(workspace.ownership) << ", components="
                   << workspace.components << "]\n";
        }
    }
    output << "\nNUMERICAL PROVIDERS\n";
    if (system.runtime.providerRequirements.empty()) output << "  (none)\n";
    for (const auto& provider : system.runtime.providerRequirements) {
        output << "  " << provider.id << "  "
               << provider.responsibility << "\n";
    }
    output << "\nRUNTIME SERVICES\n";
    if (system.runtime.runtimeServiceRequirements.empty()) output << "  (none)\n";
    for (const auto& service : system.runtime.runtimeServiceRequirements) {
        output << "  " << service.id << "  " << service.reason << "\n";
    }
    output << "============================================================";
    return output.str();
}

} // namespace SF::System
