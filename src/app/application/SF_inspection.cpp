#include "solver/system/SF_systemPrinter.h"
#include <sstream>
/// @file SF_inspection.cpp
/// @brief 构造稳定的 case inspection snapshot。

#include "SF_inspection.h"

#include "SF_compose.h"
#include "SF_systemValidator.h"
#include "solver/system/SF_scalarMethod.h"
#include "app/application/model/SF_model.h"
#include "app/application/model/SF_runtimeConfig.h"
#include "models/physics/multiphase/SF_multiphaseSystemContribution.h"

#include <algorithm>
#include <stdexcept>

namespace SF::Application {
namespace {

/// 把原始 CaseConfig 转换成一份已经解析、校验、补全了运行需求的 CaseInspection 快照
// case 文件
//    ↓
// CaseConfig
//    ↓
// inspectCase()
//    ├─ 判断物理体系
//    ├─ 解析 IBM
//    ├─ 展开预制与模型声明
//    ├─ build ResolvedSimulationSystem
//    ├─ validate
//    ├─ 根据数值系统反推出 halo width
//    └─ 生成最终 Mesh / IBM runtime config
//    ↓
// CaseInspection
/// 数据依赖方向是 CaseConfig -> ResolvedSimulationSystem；执行计划不参与
/// physics/equation template 的解析。

// resolvePhysics根据 case 的 multiphase 配置，判断当前物理状态属于哪个 physics template
System::PhysicsTemplateKind resolvePhysics(const CaseConfig& config) {
    if(config.immiscible)return System::PhysicsTemplateKind::OneFluidInterface;
    if (!config.multiPhaseEnabled || !config.multiPhase.enabled) {
        return System::PhysicsTemplateKind::SingleFluid;
    }

    const std::string& type = config.multiPhase.type;
    if (Physics::Multiphase::isHomogeneousType(type)) {
        return System::PhysicsTemplateKind::HomogeneousMixture;
    }
    if (Physics::Multiphase::isEulerianEulerianType(type)) {
        return System::PhysicsTemplateKind::EulerianEulerian;
    }
    if (Physics::Multiphase::isLevelSetType(type)) {
        return System::PhysicsTemplateKind::OneFluidInterface;
    }

    if (Physics::Multiphase::isThermalType(type)) return System::PhysicsTemplateKind::SingleFluid;
    if (Physics::Multiphase::isMixtureType(type)) return System::PhysicsTemplateKind::HomogeneousMixture;
    throw std::runtime_error("Unknown physical system contribution: "+type);
}


} // namespace

CaseInspection inspectCase(const CaseConfig& config) {
    CaseInspection result;
    result.config = config;
    if (config.multiPhaseEnabled && config.multiPhase.enabled
        && Physics::Multiphase::isThermalType(config.multiPhase.type)
        && (config.parallel.enabled || config.meshFiles.size()!=1))
        throw std::runtime_error("Unsupported thermal transport: serial single patch boundary/halo binding required.");
    result.system = composeSystem(config,resolvePhysics(config));
    for(const auto& selection:config.solver.boundaries.patchReconstruction) {
        const auto& patch=selection.first;
        const auto hasPatch=[&](const auto& conditions) {
            return std::any_of(conditions.begin(),conditions.end(),[&](const auto& bc){return bc.name==patch;});
        };
        bool declared=hasPatch(config.solver.boundaries.fixedStates) || hasPatch(config.solver.boundaries.characteristics)
            || hasPatch(config.solver.boundaries.density) || hasPatch(config.solver.boundaries.velocity)
            || hasPatch(config.solver.boundaries.pressure) || hasPatch(config.solver.boundaries.thermal);
        if(config.modelDescription)for(const auto& field:config.modelDescription->fields)
            declared=declared || field.boundaries.contains(patch);
        for (const auto& state:result.system.executableSystem.state.symbols())
            declared=declared || (state.fieldInput && hasPatch(state.fieldInput->boundaries));
        if(!declared) throw std::runtime_error("WHICH exterior reconstruction patch has no field boundary: "+patch);
    }
    if (const auto& immersed=result.system.executableSystem.immersed)
        result.ibmExplain=IBM::explainSnapshot(*immersed);
    System::validate(result.system);
    // Direct named provider storage declares its native initialization/BC backing.
    // Reconstructed phase primaries and specialized ports keep their owning binder contracts.
    if(config.modelDescription)for(const auto& symbol:result.system.executableSystem.state.symbols()) {
        if(symbol.storageBinding!=System::StorageBinding::ProviderDistributed
            || symbol.storageKey!=symbol.id || symbol.role!=System::StateRole::Transported)continue;
        const auto& fields=config.modelDescription->fields;
        const auto field=std::find_if(fields.begin(),fields.end(),[&](const auto& value){return value.symbol==symbol.id;});
        if(field==fields.end())throw std::runtime_error("Required native STATE lacks registered field: "+symbol.id);
        if(symbol.initializationRequired && field->initial.is_null())
            throw std::runtime_error("Required native STATE initialization missing: "+symbol.id+" ("+symbol.origin.source+")");
        if(symbol.boundaryRequired && field->boundaries.empty())
            throw std::runtime_error("Required native STATE boundary missing: "+symbol.id+" ("+symbol.origin.source+")");
    }
    result.mesh = Runtime::makeMeshRuntimeConfig(
        config,result.system.numericalSystem.boundaryInputs().exteriorBoundary,
        result.system.numericalSystem.halo);
    const auto* pressureInputs=System::requiredPressureInputs(System::programOf(result.system));
    const auto& solver=config.solver;
    const bool variable=solver.thermophysical && solver.thermophysical->sutherland;
    if(variable || !solver.boundaries.characteristics.empty() || !solver.boundaries.fixedStates.empty()) {
        if(config.multiPhaseEnabled || pressureInputs || !result.system.numericalSystem.conservative ||
           !System::requiresProvider(result.system,"thermodynamics.single-fluid"))
            throw std::invalid_argument("Characteristic boundaries, fixedState and Sutherland need explicit single-fluid execution");
        if(variable && solver.turbulence.enabled && (solver.turbulence.model!=FDM::TurbulenceModelKind::kOmegaSST ||
            solver.turbulence.stageConservativeTransport || solver.turbulence.fixedVolumeTransport))
            throw std::invalid_argument("Sutherland turbulence requires once-step kOmegaSST");
    }
    if(config.solver.boundaries.periodic) {
        const auto& turbulence=config.solver.turbulence;
        if(turbulence.enabled && (turbulence.model!=FDM::TurbulenceModelKind::kOmegaSST ||
            turbulence.stageConservativeTransport || turbulence.fixedVolumeTransport))
            throw std::invalid_argument("Periodic turbulence supports once-step kOmegaSST only");
        for(const auto& step:result.system.solvePlan.compiledProgram.steps)
            if(std::any_cast<System::CompiledScalarEquation>(&step.providerContract))
                throw std::invalid_argument("Independent scalar transport needs a periodic stencil binding");
        if(config.multiPhaseEnabled || pressureInputs || !result.system.numericalSystem.conservative)
            throw std::invalid_argument("Periodic translation requires single-fluid explicit conservative execution");
    }
    result.mesh.initializeConservativeState=System::requiredPackedComponents(result.system.executableSystem.state,
        result.system.solvePlan.compiledProgram,"conservative")>0
        || System::requiredPhaseInputs(System::programOf(result.system))!=nullptr;
    if(config.modelDescription)for(const auto& field:config.modelDescription->fields) {
        if(!result.system.executableSystem.state.contains(field.symbol))continue;
        if((result.mesh.initializeConservativeState || pressureInputs)
            && result.system.executableSystem.state.at(field.symbol).storageBinding!=System::StorageBinding::NamedDistributed)continue;
        // A declared scalar default initializes the entire geometry, unlike a fluid set-only IC.
        if(field.initial.is_number())result.mesh.configuredSetNames.push_back("all");
        for(const auto& item:field.sets.items())result.mesh.configuredSetNames.push_back(item.key());
        for(const auto& item:field.boundaries.items()) {
            result.mesh.configuredSetNames.push_back(item.key());result.mesh.physicalBoundaryNames.push_back(item.key());
        }
    }
    for(const auto& symbol:result.system.executableSystem.state.symbols())if(symbol.fieldInput) {
        for(const auto& value:symbol.fieldInput->initialConditions)result.mesh.configuredSetNames.push_back(value.name);
        for(const auto& value:symbol.fieldInput->boundaries) {
            result.mesh.configuredSetNames.push_back(value.name);result.mesh.physicalBoundaryNames.push_back(value.name);
        }
    }
    if(config.immiscible)result.mesh.configuredSetNames.push_back(config.immiscible->cellSet);
    result.ibm = Runtime::makeIBMRuntimeConfig(config.solver,result.system);

    return result;
}

CaseInspection inspectCase(const std::string& path) {
    return inspectCase(ModelLoader::read(path));
}

std::string describeCase(const CaseInspection& inspection) {
    std::ostringstream out;out << "BUILT-IN COMPOSITION / SELECTION ORIGINS\n"
        << "  optional model: absent=disabled; present=enabled unless enabled:false; laminar adds no turbulence transport.\n";
    if(inspection.config.modelDescription)for(const auto& [target,source]:inspection.config.modelDescription->selectionOrigins)
        out << "  " << target << " <- " << source << "\n";
    const auto& config=inspection.config.solver;
    out << "  actual turbulence: " << (config.turbulence.enabled ? "active" : "inactive (laminar/no turbulence transport)")
        << "; model=" << FDM::toString(config.turbulence.model) << "\n";
    out << "  actual source contributors: gravity=" << config.sources.gravity.size()
        << " MRF=" << config.sources.rotating.size() << " wallHeat=" << config.sources.wallHeat.size() << "\n";
    out << "  inactive model parameters/field files may remain authored; compiled consumers determine resources.\n";
    if(inspection.config.modelDescription) {
        out<<"REGISTERED FIELD BOUNDARY INPUTS (runtime resources validated on run)\n";
        for(const auto& field:inspection.config.modelDescription->fields) {
            if(!inspection.system.executableSystem.state.contains(field.symbol))continue;
            for(const auto& item:field.boundaries.items()) {
                const auto type=item.value().value("type",std::string{});
                const auto method=inspection.system.numericalSystem.boundaryInputs().exteriorBoundary.reconstructionFor(item.key());
                out<<"  "<<field.symbol<<" / "<<item.key()<<" : "<<item.value().dump();
                if(type=="empty") out<<" | inactive direction; no physical differential operator";
                out<<"\n";
                for(const auto& step:inspection.system.solvePlan.compiledProgram.steps) {
                    const auto* scalar=std::any_cast<System::CompiledScalarEquation>(&step.providerContract);
                    if(!scalar || scalar->target!=field.symbol || type=="empty"
                        || std::none_of(step.physicalResources.begin(),step.physicalResources.end(),
                            [](const auto& port){return port.fields && port.fields->boundaryRequired;}))continue;
                    const auto selected=scalar->metric?scalar->metric->reconstruction:method;
                    out<<"    equation="<<step.source.equation<<" step="<<step.source.occurrence
                       <<" method="<<FDM::toString(selected.method);
                    if(selected.usesDiffusionParity() && scalar->normalEquation) {
                        out<<" D="<<scalar->normalEquation->diffusivity<<" s=outward distance";
                        if(type=="fixedValue" || type=="fixedTemperature")
                            out<<" relation=u(+s)=2g(t)-u(-s)+g'*s^2/D";
                        else if(type=="heatFlux") out<<" relation=T(+s)=T(-s)+2s*q/k, q positive inward";
                        else if(type=="zeroGradient" || type=="symmetry" || type=="adiabatic")
                            out<<" relation=u(+s)=u(-s), evolved endpoint";
                        else out<<" unsupported scalar condition";
                        out<<" | axial layers="<<step.halo.axial<<" -> "<<step.temporalRhs<<", geometry checked at binding";
                    } else out<<" accuracy="<<selected.accuracy();
                    if(selected.usesILW() && scalar->normalEquation) {
                        const auto& eq=*scalar->normalEquation;
                        if(type=="fixedValue" || type=="fixedTemperature" || type=="noSlipWall" || type=="noSlip")
                            out<<" relation=g'(t)=-a_n*u_n+D*u_nn";
                        else if(type=="heatFlux") out<<" relation=k*T_n=q; higher odd derivatives from heat PDE";
                        else if(type=="symmetry") out<<" relation=declared parity and normal diffusion";
                        else out<<" relation=u_n=0; derivative compatibility from PDE";
                        out<<" velocity="<<(eq.velocity.empty()?"zero":eq.velocity)<<" D="<<eq.diffusivity
                           <<" | Stage boundary node + ghosts -> "<<step.temporalRhs<<"; geometry checked at binding";
                    } else if (selected.usesILW()) out<<" | no compiled compatibility relation";
                    out<<"\n";
                }
            }
        }
    }
    return out.str()+System::describe(inspection.system)+IBM::renderExplain(inspection.ibmExplain);
}

} // namespace SF::Application
