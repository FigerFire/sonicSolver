/// @file SF_numericalCompiler.cpp
/// @brief Bind selected Equation AST occurrences to spatial numerical providers.

#include "SF_numericalCompiler.h"
#include "SF_block.h"
#include "SF_config.h"
#include "SF_numericalSelection.h"
#include "SF_scalarMethod.h"
#include "core/system/SF_operationIds.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace SF::System::NumericalCompiler {
namespace {

void appendUnique(std::vector<std::string>& values,std::string value) {
    if (std::find(values.begin(),values.end(),value)==values.end())
        values.push_back(std::move(value));
}

} // namespace

void resolveSpatialInputs(const FDM::SolverConfig& config,CompiledNumericalSystem& system,
                          bool parallel,std::size_t sourceMeshes,const RuntimeRequirements& runtime,
                          const CompiledExecutionProgram& execution) {
    const bool serialSinglePatch=!parallel && sourceMeshes==1;
    const bool packedConservative=requiresProvider(runtime,"flow.conservative");
    const auto backend=config.pressure.linear.pressure.backend;
    if(backend==FDM::LinearBackend::EigenSimplicialLDLT || backend==FDM::LinearBackend::Native) {
        if(config.pressure.linear.pressure.solutionPrecision==FDM::SolutionPrecision::Compensated
           && !system.immiscible)
            throw std::invalid_argument("solutionPrecision compensated requires a face pressure update that consumes both solution parts.");
        if(requiresOperation(runtime,OpIds::IbmKktSolve))
            throw std::invalid_argument("IBM KKT has an indefinite saddle-point matrix. The selected scalar backend requires SPD.");
        if(requiresOperation(runtime,OpIds::EePressureSolve) ||
           (packedConservative && requiresOperation(runtime,OpIds::PressureSolve)))
            throw std::invalid_argument("This pressure assembly does not supply the stable GlobalDof row identities required by the selected scalar backend.");
    }
    config.validateThermophysicalProjection();
    const auto* thermo=config.thermophysical.get();
    system.thermophysical=config.thermophysical;
    const auto& exterior=config.boundaries;
    if (config.numerics.smoothFlux==FDM::SmoothFlux::Central6) {
        const auto* recipe=findUniqueRecipe(system,FDM::TermRole::Convection);
        if (!packedConservative || !thermo || thermo->selection.equationOfState!="perfectGas" ||
            requiresOperation(runtime,OpIds::PressurePrepare) || !recipe || recipe->fdWeno() ||
            recipe->convection()!=FDM::ConvectionScheme::TENO6)
            throw std::invalid_argument("smoothFlux central6 needs a TENO6 characteristic stencil and explicit perfectGas Euler convection.");
        if (!serialSinglePatch || config.ibm.enabled || exterior.periodic)
            throw std::invalid_argument("smoothFlux central6 requires one serial Cartesian patch without immersed cuts or periodic replicas.");
    }
    if (const auto& limiting=config.numerics.positivity) {
        if (!(limiting->reserve>0. && limiting->reserve<1.))
            throw std::invalid_argument("numerics/positivity/reserve must be strictly between zero and one.");
        if (!packedConservative || !thermo || thermo->selection.equationOfState!="perfectGas"
            || requiresOperation(runtime,OpIds::PressurePrepare))
            throw std::invalid_argument("convexFlux needs an explicit perfectGas Euler residual without pressure corrections.");
        const auto method=system.time.recipe.id();
        if (method!=FDM::TimeRecipeId::ForwardEuler && method!=FDM::TimeRecipeId::SSPRK3)
            throw std::invalid_argument("convexFlux needs forwardEuler or SSPRK3: each stage must be a convex combination of Euler updates.");
        if (!(system.dt.cfl>0. && system.dt.cfl<=0.5))
            throw std::invalid_argument("convexFlux needs 0 < CFL <= 0.5 for the directional Lax-Friedrichs splitting bound.");
        const auto* recipe=findUniqueRecipe(system,FDM::TermRole::Convection);
        if (!recipe || recipe->fdWeno() || recipe->convection()==FDM::ConvectionScheme::Upwind1)
            throw std::invalid_argument("convexFlux needs characteristic StateWENO left and right states before the numerical flux.");
        if (!serialSinglePatch || config.ibm.enabled || exterior.periodic)
            throw std::invalid_argument("convexFlux needs both physical endpoints of each face on one serial patch without IBM or periodic replicas.");
        for (const auto& term:system.operators)
            if (term.equationMethod=="ConservativeResidual" && term.operation!=Math::Op::Div)
                throw std::invalid_argument("convexFlux only bounds Euler face contributions, not "+
                    term.formulaId+"/"+term.occurrence+" at "+term.callOccurrence+".");
        for (const auto* output:{"rho","rhoU","rhoE"})
            if (std::none_of(system.operators.begin(),system.operators.end(),[&](const auto& term) {
                return term.equationMethod=="ConservativeResidual" && term.operation==Math::Op::Div
                    && term.recipe && term.recipe->role()==FDM::TermRole::Convection && term.output==output;
            })) throw std::invalid_argument(std::string("convexFlux missing Euler flux divergence for ")+output+".");
    }
    for(const auto& [name,selection]:exterior.patchReconstruction)
        if(selection.usesDiffusionParity())
            throw std::invalid_argument(name+": DiffusionParity requires a single selection for all active scalar faces");
    if(exterior.reconstruction.usesDiffusionParity()) {
        if(!serialSinglePatch || packedConservative || system.pressureOperator || system.phaseOperator ||
           config.ibm.enabled || exterior.periodic || !exterior.patchReconstruction.empty() || exterior.reconstruction.order)
            throw std::invalid_argument("DiffusionParity needs a serial scalar patch with physical planes, no IBM, order or patches");
        bool consumed=false;
        for(const auto& call:execution.steps) {
            if(!call.halo.storage() && std::none_of(call.physicalResources.begin(),call.physicalResources.end(),
                    [](const auto& port){return port.fields && port.fields->boundaryRequired;})) continue;
            const auto* scalar=std::any_cast<CompiledScalarEquation>(&call.providerContract);
            if(!scalar || !scalar->supportsDiffusionParity())
                throw std::invalid_argument(call.source.occurrence+": DiffusionParity needs a pure constant scalar diffusion stage with a nodal Central2 or Central6 stencil");
            consumed=true;
        }
        if(!consumed) throw std::invalid_argument("DiffusionParity has no active scalar diffusion stencil");
    }
    if(system.pressureOperator) {
        const auto check=[&](const auto& boundaries) {
            for(const auto& bc:boundaries) {
                const auto method=exterior.reconstructionFor(bc.name);
                if(bc.type!=EMPTY && method.usesTaylor())
                    throw std::invalid_argument(bc.name+": "+FDM::toString(method.method)+
                        " has no Cell velocity-pressure boundary operation. Select a supported wall law explicitly.");
            }
        };
        check(exterior.velocity);
        check(exterior.pressure);
    }
    for(const auto& patch:exterior.fixedStates) {
        patch.validate();
        const auto source=patch.name+": fixedState ";
        if(!packedConservative || !thermo || thermo->selection.equationOfState!="perfectGas" ||
           !findUniqueRecipe(system,FDM::TermRole::Convection) || requiresOperation(runtime,OpIds::PressurePrepare))
            throw std::invalid_argument(source+"needs an explicit single-fluid perfectGas Euler convection update");
        if(exterior.reconstructionFor(patch.name).method!=FDM::ExteriorReconstruction::Method::Linear ||
           findUniqueRecipe(system,FDM::TermRole::Diffusion))
            throw std::invalid_argument(source+"only publishes prescribed Euler states with Linear exterior extension, no viscous gradients");
        if(!serialSinglePatch || config.ibm.enabled || exterior.periodic)
            throw std::invalid_argument(source+"needs a complete serial face without immersed or periodic intersections");
    }
    for(const auto& patch:exterior.characteristics) {
        const auto method=exterior.reconstructionFor(patch.name);
        if(!packedConservative || !serialSinglePatch || !thermo ||
           thermo->selection.equationOfState!="perfectGas" || thermo->selection.thermo!="hConst" ||
           (method.method!=FDM::ExteriorReconstruction::Method::Linear && !method.usesILW()))
            throw std::invalid_argument(patch.name+": characteristics require serial perfectGas+hConst and Linear or ILW");
        if(method.usesILW()) {
            if(!FDM::isILWAccuracy(method.order) || !findUniqueRecipe(system,FDM::TermRole::Convection) ||
               std::any_of(system.operators.begin(),system.operators.end(),
                   [](const auto& op){return op.operation==Math::Op::Source;}))
                throw std::invalid_argument(patch.name+": characteristic ILW needs convection and no unbound source terms");
            if(config.turbulence.enabled && config.turbulence.family!=FDM::TurbulenceFamily::DNS &&
               (config.turbulence.stageConservativeTransport || config.turbulence.fixedVolumeTransport ||
                config.turbulence.model!=FDM::TurbulenceModelKind::kOmegaSST))
                throw std::invalid_argument(patch.name+": characteristic ILW needs available once-step SST viscosity");
            if(config.ibm.enabled && config.ibm.boundaryReconstruction.motion.moving())
                throw std::invalid_argument(patch.name+": characteristic ILW needs fixed interior support");
        }
        if(patch.kind==FDM::CharacteristicPatch::Kind::NonReflectingOutlet &&
           !(patch.normalVelocity>0. && patch.normalVelocity<std::sqrt(thermo->gamma*thermo->gasConstant*patch.temperature)))
            throw std::invalid_argument(patch.name+": reference outlet must be subsonic and outward");
        if(const auto& mean=patch.meanPressure)
            if(patch.kind!=FDM::CharacteristicPatch::Kind::NonReflectingOutlet ||
               !(mean->target>0. && mean->relaxationTime>0.) ||
               !std::isfinite(mean->target) || !std::isfinite(mean->relaxationTime))
                throw std::invalid_argument(patch.name+": nonReflectingOutlet requires finite positive meanPressure and relaxationTime");
    }
    int boxHaloWidth=0;
    if(packedConservative) {
        const auto* diffusion=findUniqueRecipe(system,FDM::TermRole::Diffusion);
        if(diffusion && diffusion->diffusion()==FDM::ViscousScheme::Central6) {
            // 对跨面点对，速度还读取横移 ±s，材料系数只在法向端点取值。
            const auto zeroGradient=[&](const auto& conditions) {
                bool active=false;
                for(const auto& bc:conditions) if(bc.type!=EMPTY) {
                    if(bc.type!=ZERO_GRADIENT ||
                       exterior.reconstructionFor(bc.name).method!=FDM::ExteriorReconstruction::Method::Linear)
                        return false;
                    active=true;
                }
                return active;
            };
            const bool constant=sourceMeshes==1 && !config.ibm.enabled && !exterior.periodic
                && exterior.characteristics.empty() && exterior.fixedStates.empty()
                && std::all_of(exterior.thermal.begin(),exterior.thermal.end(),
                    [](const auto& bc){return bc.type==ThermalBCType::Empty;})
                && zeroGradient(exterior.density) && zeroGradient(exterior.velocity) && zeroGradient(exterior.pressure);
            if(!serialSinglePatch && !constant)
                throw std::runtime_error("CENTRAL6 distributed edge support needs one conformal Cartesian source, Linear zeroGradient on all active rho/U/p faces, no periodic/immersed cuts or other thermal and coupled writers.");
            if(constant)boxHaloWidth=diffusion->haloWidth();
            if(system.eddyTransport && (system.eddyTransport->stress || system.eddyTransport->heatPerViscosity))
                system.eddyHaloWidth=diffusion->haloWidth();
            system.halo.axial=std::max(system.halo.axial,diffusion->haloWidth());
        }
    }
    // The fitted Euler law is the stationary reflection-symmetric planar case.
    // Other packed laws require a coupled characteristic or viscous closure.
    const auto symmetric=[&](const auto& conditions,const std::string& patch) {
        return std::any_of(conditions.begin(),conditions.end(),
            [&](const auto& bc){return bc.name==patch && (bc.type==SYMMETRY || bc.type==SLIP_WALL);});
    };
    const auto verifyEulerWall=[&](const auto& conditions) {
        for(const auto& bc:conditions) {
            if(bc.type==EMPTY || !exterior.reconstructionFor(bc.name).usesILW()) continue;
            const bool extraEnergy=std::any_of(exterior.thermal.begin(),exterior.thermal.end(),
                [&](const auto& thermal){return thermal.name==bc.name && thermal.type!=ThermalBCType::Empty;});
            const bool otherTerms=std::any_of(system.operators.begin(),system.operators.end(),
                [](const auto& op){return (op.recipe && op.recipe->role()==FDM::TermRole::Diffusion) || op.operation==Math::Op::Source;});
            if (!thermo || thermo->selection.equationOfState!="perfectGas" || otherTerms || extraEnergy
                || !findUniqueRecipe(system,FDM::TermRole::Convection)
                || (bc.type!=SYMMETRY && bc.type!=SLIP_WALL) || !symmetric(exterior.density,bc.name)
                || !symmetric(exterior.velocity,bc.name) || !symmetric(exterior.pressure,bc.name))
                throw std::runtime_error("Packed exterior "+bc.name+
                    ": ILW supports the stationary planar Euler wall with symmetric rho, U and p; "
                    "use a coupled characteristic law for open boundaries. "
                    "The existing fitted method is ConstrainedTaylor.");
        }
    };
    verifyEulerWall(exterior.density);
    verifyEulerWall(exterior.velocity);
    verifyEulerWall(exterior.pressure);
    if(system.eddyTransport && system.eddyTransport->heatPerViscosity) {
        for(const auto& bc:exterior.thermal)
            if(bc.type==ThermalBCType::HeatFlux && bc.value!=0.)
                throw std::invalid_argument("Prescribed heat flux at "+bc.name+
                    " requires the local effective conductivity in the thermal boundary gradient before turbulent heat feedback");
    }
    for(const auto& bc:exterior.thermal)
        if(bc.type!=ThermalBCType::Empty && exterior.reconstructionFor(bc.name).usesILW())
            throw std::runtime_error("Packed thermal "+bc.name+
                ": ILW needs the coupled energy compatibility relation; ConstrainedTaylor performs thermal reconstruction with EOS.");
    if(std::find(config.sources.enabled.begin(),config.sources.enabled.end(),FDM::SourceKind::WallHeat)!=config.sources.enabled.end())
        for(const auto& boundary:exterior.thermal) if(boundary.type==ThermalBCType::HeatFlux)
            for(const auto& source:config.sources.wallHeat)
                if(source.coupleEnergy && (source.patch==boundary.name || source.patch=="all"))
                    throw std::runtime_error("Heat flux already enters via the thermal boundary: "+boundary.name);
    for (const auto& wall:exterior.velocity) {
        if (!packedConservative || wall.type!=SLIP_WALL
            || exterior.reconstructionFor(wall.name).usesTaylor()) continue;
        const auto* convection=findUniqueRecipe(system,FDM::TermRole::Convection);
        const auto* diffusion=findUniqueRecipe(system,FDM::TermRole::Diffusion);
        const bool source=std::any_of(system.operators.begin(),system.operators.end(),
            [](const auto& term){return term.operation==Math::Op::Source;});
        const auto& patch=wall.name;
        // 所有左右态特征面共用几何壁压强通量和逐层奇偶延拓。黏性半体积仍限已接通的组合。
        if (!serialSinglePatch || !thermo || thermo->selection.equationOfState!="perfectGas"
            || !convection || convection->convection()==FDM::ConvectionScheme::Upwind1
            || convection->fdWeno() || source
            || std::any_of(exterior.velocity.begin(),exterior.velocity.end(),
                [&](const auto& bc){return bc.type!=EMPTY && exterior.reconstructionFor(bc.name).usesTaylor();})
            || (diffusion && (convection->convection()!=FDM::ConvectionScheme::WENO5 ||
                              diffusion->diffusion()!=FDM::ViscousScheme::Central2)))
            throw std::runtime_error("Linear slipWall "+patch+
                ": conservative half-cells require serial single-patch PerfectGas StateWENO, "
                "no active sources or Taylor exterior reconstruction. Viscous half-cells need WENO5 and Central2.");
    }
    const auto ghost = config.ibm.enabled ? config.ibm.boundaryReconstruction : FDM::GhostReconstruction{};
    auto strategy = config.ibm.enabled ? config.ibm.nearWallFlux : FDM::IBMNearWallFlux::None;
    if (ghost.usesEulerILW() || ghost.usesViscousCompatibility())
        strategy = FDM::IBMNearWallFlux::ClosedStencil;
    if (ghost.usesViscousCompatibility() && !config.ibm.wallTemperature) {
        if(packedConservative || !system.pressureOperator || !serialSinglePatch || ghost.motion.moving() || exterior.periodic)
            throw std::invalid_argument("Mechanical Ghost samples require a fixed serial U,p response without a periodic seam");
    } else if (ghost.usesViscousCompatibility()) {
        const auto* convection=findUniqueRecipe(system,FDM::TermRole::Convection);
        const auto* diffusion=findUniqueRecipe(system,FDM::TermRole::Diffusion);
        if (!packedConservative || !serialSinglePatch || !thermo
            || thermo->selection.equationOfState!="perfectGas" || thermo->selection.transport!="const"
            || thermo->selection.thermo!="hConst"
            || (config.turbulence.enabled && config.turbulence.family!=FDM::TurbulenceFamily::DNS)
            || std::any_of(system.operators.begin(),system.operators.end(),
                [](const auto& op){return op.operation==Math::Op::Source;}))
            throw std::runtime_error("ViscousCompatibility requires a serial single-patch PerfectGas hConst "
                "flow with constant transport, no turbulence closure and no active sources.");
        if (!convection || convection->convection()==FDM::ConvectionScheme::Upwind1
            || !diffusion || diffusion->diffusion()!=FDM::ViscousScheme::Central6)
            throw std::runtime_error("ViscousCompatibility requires reconstructed conservative convection and CENTRAL6.");
    }
    if (std::any_of(system.operators.begin(),system.operators.end(),[](const auto& term) {
            return term.recipe && term.recipe->fdWeno();
        })) {
        (void)requireUniqueRecipe(system,FDM::TermRole::Convection);
        if (!ghost.usesViscousCompatibility() && (strategy!=FDM::IBMNearWallFlux::None || config.ibm.enabled))
            throw std::runtime_error("FDWENO5 with IBM requires side-specific ViscousCompatibility samples.");
        if (!serialSinglePatch)
            throw std::runtime_error("FDWENO5 currently requires a serial single patch.");
    }
    system.boundary=BoundaryExecutionInputs{exterior,ghost,config.numerics.interfaceFlux};
    system.halo.axial=std::max(system.halo.axial,FDM::requiredBoundaryHalo(exterior,ghost));
    system.conservative.reset();
    if(!packedConservative) return;
    // Q 的一次持久 COPY 同时服务法向对流与横向黏性模板。用最小包围盒覆盖两者，
    // 物理边界的零梯度横向延拓仍只按黏性模板深度执行。
    if(boxHaloWidth)system.halo.box=std::max(system.halo.storage(),boxHaloWidth);
    std::optional<FDM::FluxSplitter> nearWallFlux;
    if (strategy==FDM::IBMNearWallFlux::LowOrder || strategy==FDM::IBMNearWallFlux::FluidLinear) {
        const auto flux=config.ibm.nearWallFluxMethod
            ? *config.ibm.nearWallFluxMethod
            : requireUniqueRecipe(system,FDM::TermRole::Convection).flux();
        switch (flux) {
        case FDM::FluxSplitter::LaxFriedrichs:
        case FDM::FluxSplitter::Roe:
        case FDM::FluxSplitter::HLLC:
        case FDM::FluxSplitter::StegerWarming:
        case FDM::FluxSplitter::Rusanov:
            nearWallFlux=flux;
            break;
        default:
            throw std::runtime_error(std::string("models/IBM.yaml: IBM.nearWallFlux=LowOrder has no one-sided-state implementation for ")
                +FDM::toString(flux));
        }
    }
    system.conservative=ConservativeExecutionInputs{
        strategy,nearWallFlux,
        thermo?thermo->dynamicViscosity:config.numerics.dynamicViscosity,
        thermo?thermo->prandtl:config.numerics.prandtl,
        thermo?thermo->gamma:config.numerics.idealGasGamma,
        thermo?thermo->gasConstant:config.numerics.idealGasConstant,
        thermo?thermo->source:"explicit low-level numerics parameters",std::nullopt,
        config.numerics.positivity,config.numerics.smoothFlux,boxHaloWidth};
    if(std::any_of(runtime.operationBindings.begin(),runtime.operationBindings.end(),[](const auto& binding) {
        return binding.operation==OpIds::PressurePrepare && binding.provider=="flow.conservative"
            && binding.status==BindingStatus::Resolved;
    })) {
        FDM::validatePressureCorrectionConfig(config.pressure);
        system.conservative->pressureCorrection=PressureNumericalConfig::from(config.pressure);
    }
}
const ConservativeExecutionInputs& requireConservativeInputs(const CompiledNumericalSystem& system) {
    if(!system.conservative)throw std::runtime_error("Conservative execution inputs were not resolved at composition");
    return *system.conservative;
}

CompiledEquationCall compileCall(
        const ExecutableEquationSystem& system,const StateRegistry& state,
        const ExecutionScope& site,const std::vector<NumericalBinding>& bindings,
        const CompiledTimeRecipe* time,const std::vector<EquationCall*>& how) {
    const auto& step=site.step;
    const bool block=site.kind==ExecutionKind::BlockSolve;
    auto effective=resolveNumerics(step,bindings,block,&system);
    const auto& selected=effective.value;
    const auto& mathematical=system.registry.at(step.equation);
    CompiledEquationCall compiled;
    try {
        state.validateSymbols(mathematical.lhs);state.validateSymbols(mathematical.rhs);
        if(block)compiled=compileLinearBlock(system,site,selected);
        else compiled=compileDirectEquation(system,step,selected,how);
    }
    catch(const std::exception& error) {
        throw std::runtime_error(mathematical.origin.source+": occurrence="+step.occurrence+" equation="+step.equation+" target="+step.target.symbol+" provider="+selected.method+": "+error.what());
    }
    for(const auto& read:step.inputs)
        if(std::find(compiled.stateUses.begin(),compiled.stateUses.end(),read)==compiled.stateUses.end())
            throw std::runtime_error("Unconsumed STATE input: "+targetText({read.symbol,read.kind})+" version="
                +toString(read.version)+" at "+step.occurrence+" / "+step.equation+" / "+selected.method);
    if(!compiled.lowerSpatial)for(const auto& op:selected.operators)
        if(std::none_of(compiled.numericalOperators.begin(),compiled.numericalOperators.end(),[&](const auto& bound) {
            return bound.formula==op.formula && bound.occurrence==op.occurrence && bound.provider==op.provider;
        }))
            throw std::runtime_error("Unconsumed numerical operator choice: occurrence="+step.occurrence+" equation="+step.equation+" operator="+op.occurrence+" provider="+op.provider);

    if(selected.time && (!compiled.temporalResidual || !time || *selected.time!=time->id()))
        throw std::runtime_error("Time recipe conflict/unused ddt choice: occurrence="+step.occurrence+" equation="+step.equation+" provider="+selected.method+"; one resolved time recipe is required");
    if (compiled.source.equation!=step.equation || compiled.source.occurrence!=step.occurrence
        || compiled.source.target.symbol!=step.target.symbol || compiled.source.target.kind!=step.target.kind
        || compiled.target.symbol!=step.target.symbol || compiled.target.kind!=step.target.kind)
        throw std::runtime_error("Provider changed frozen equation occurrence/target semantics: "+step.occurrence);
    if (time && !compiled.temporalCapabilities.empty()
        && std::find(compiled.temporalCapabilities.begin(),compiled.temporalCapabilities.end(),time->id())
            ==compiled.temporalCapabilities.end())
        throw std::runtime_error("Unsupported: provider "+selected.method+" cannot compile occurrence "
            +step.occurrence+" with selected temporal method "+FDM::toString(time->id()));
    if (!compiled.fragment.children.empty() || !compiled.fragment.operation.empty()) {
        if (!compiled.backendOperation.empty())
            throw std::runtime_error("EquationMethod has both fragment and backend operation authorities.");
        const auto validate=[&](const auto& self,const SolvePlanNode& node)
            -> void {
            if (node.children.empty() && node.operation.empty())
                throw std::runtime_error("EquationMethod fragment has a leaf without OpId.");
            for (const auto& child:node.children) self(self,child);
        };
        validate(validate,compiled.fragment);
    } else if (compiled.backendOperation.empty()) {
        throw std::runtime_error("EquationMethod supplied neither a fragment nor backend OpId.");
    }
    if (compiled.stateEffects.empty() && compiled.temporalResidual
        && compiled.publishesStageToPhysicalTarget && compiled.target.kind==TargetKind::Physical) {
        for (const auto& written:compiled.writes) if (state.contains(written))
            compiled.stateEffects.push_back({written,false,false});
    }
    if(compiled.lowerSpatial)compiled.numericalOperators=std::move(effective.value.operators);
    compiled.numericalOrigins=std::move(effective.origins);
    return compiled;
}

CompiledNumericalSystem compile(
        const ExecutableEquationSystem& equations,
        CompiledExecutionProgram& program,
        const FDM::NumericalRecipeSet& recipes,
        const TermProviderCatalog& catalog,
        const CompiledTimeRecipe& time,
        const std::vector<FormulaOperatorBinding>& bindings) {
    CompiledNumericalSystem result;
    result.time.recipe=time;
    const auto bindRecipe=[&](const FDM::TermRecipe& recipe,
                              RecipeConsumerKind kind,std::string consumer) {
        result.recipeBindings.push_back({recipe,kind,std::move(consumer)});
    };
    for (auto& call:program.steps) {
        for (const auto& workspace:call.numericalWorkspaces)
            appendUnique(result.workspaceRequirements,workspace);
        // 已消元的数学输入不一定再生成独立空间项。是否需要展开由 WHICH 明确声明。
        if (call.spatialTerms) {
            const auto first=result.operators.size();
            auto selected=bindings;
            for(const auto& op:call.numericalOperators) {
                selected.erase(std::remove_if(selected.begin(),selected.end(),[&](const auto& other){
                    return other.formula==op.formula && other.occurrence==op.occurrence;
                }),selected.end());
                selected.push_back(op);
            }
            if(!call.lowerSpatial)
                throw std::runtime_error("Selected method has no spatial lowering implementation: "+
                    call.equationMethod+" at "+call.source.occurrence);
            try {
                call.lowerSpatial(equations,call,recipes,catalog,selected,result);
                const auto begin=result.operators.begin()+first;
                for(const auto& choice:call.numericalOperators)
                    if(std::none_of(begin,result.operators.end(),[&](const auto& term) {
                        return term.formulaId==choice.formula && term.occurrence==choice.occurrence
                            && term.provider==choice.provider && (!choice.operation || term.operation==*choice.operation);
                    }))
                        throw std::runtime_error("Unconsumed operator choice: "+choice.formula+"/"+choice.occurrence+" implementation="+choice.provider);
                for(auto term=begin;term!=result.operators.end();++term) {
                    term->callOccurrence=call.source.occurrence;
                    if(!term->provider.empty())appendUnique(call.operatorBindings,term->provider);
                }
            } catch(const std::exception& error) {
                throw std::runtime_error("Spatial lowering: occurrence="+call.source.occurrence
                    +" equation="+call.source.equation+" method="+call.equationMethod+": "+error.what());
            }
        }
        result.halo.include(call.halo);
    }
    // The packed Newtonian kernel writes traction, stress work and heat together.
    bool momentumDiffusion=false, energyDiffusion=false;
    for (const auto& term:result.operators) {
        if(term.equationMethod!="ConservativeResidual" && term.equationMethod!="ConservativePressureMomentum")continue;
        if (term.recipe && term.recipe->role()==FDM::TermRole::Diffusion) {
            momentumDiffusion |= term.output=="rhoU";
            energyDiffusion |= term.output=="rhoE";
        }
        if (term.fieldSource.bind && term.output!="rhoU" && term.output!="rhoE")
            throw std::runtime_error("Unsupported conservative field source target "+term.output+
                " at "+term.callOccurrence+"/"+term.occurrence+"; only momentum and energy writes are implemented.");
    }
    if (momentumDiffusion!=energyDiffusion)
        throw std::runtime_error("Packed conservative evaluation requires paired momentum and energy diffusion (traction, stress work and heat flux).");
    for (const auto& binding:bindings) {
        const bool addressed=std::any_of(result.operators.begin(),
            result.operators.end(),[&](const CompiledSpatialBinding& item) {
                return (binding.formula.empty()
                    && binding.operation && *binding.operation==item.operation)
                    || (binding.formula==item.formulaId
                        && (binding.occurrence.empty()
                            || binding.occurrence==item.occurrence));
            });
        if (!addressed)
            throw std::runtime_error("Numerical binding '"+binding.formula+"/"
                +binding.occurrence+"' addresses no selected Equation occurrence.");
    }
    for (const auto& operation:equations.operations)
        for (const auto role:operation.consumedRecipes) {
            const FDM::TermRecipe* recipe=role==OperationRecipeRole::Convection
                ? (recipes.convection ? &*recipes.convection : nullptr)
                : (recipes.diffusion ? &*recipes.diffusion : nullptr);
            if (!recipe)
                throw std::runtime_error("Executable operation '"
                    +operation.operation+"' consumes an unselected recipe.");
            bindRecipe(*recipe,RecipeConsumerKind::ExecutableOperation,
                       operation.operation);
        }
    if (recipes.diffusion && std::none_of(result.recipeBindings.begin(),
            result.recipeBindings.end(),[](const CompiledRecipeBinding& binding) {
                return binding.recipe.role()==FDM::TermRole::Diffusion;
            }))
        throw std::runtime_error("A diffusion TermRecipe was selected without a consuming Equation occurrence.");
    return result;
}


const FDM::TermRecipe* findUniqueRecipe(const CompiledNumericalSystem& system,
                                       FDM::TermRole role) {
    const FDM::TermRecipe* found=nullptr;
    const bool packed=std::any_of(system.operators.begin(),system.operators.end(),
        [](const auto& term){return term.equationMethod=="ConservativeResidual";});
    for (const auto& binding:system.operators) {
        if (packed && binding.equationMethod!="ConservativeResidual") continue;
        if (!binding.recipe || binding.recipe->role()!=role) continue;
        if (found && found->id()!=binding.recipe->id())
            throw std::runtime_error("Compiled numerical system has multiple recipes for one fused role.");
        found=&*binding.recipe;
    }
    return found;
}

const FDM::TermRecipe& requireUniqueRecipe(const CompiledNumericalSystem& system,
                                           FDM::TermRole role) {
    if (const auto* recipe=findUniqueRecipe(system,role)) return *recipe;
    throw std::runtime_error(std::string("Compiled numerical system has no bound ")
                             +FDM::toString(role)+" recipe.");
}

} // namespace SF::System::NumericalCompiler
