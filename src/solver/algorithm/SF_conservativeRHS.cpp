/// @file
/// @brief Density-based stage RHS 的共享编排；不拥有 RK 或 timestep commit。

#include "solver/algorithm/SF_conservativeRHS.h"
#include "solver/algorithm/SF_highOrderTrace.h"

#include "SF_equationState.h"
#include "SF_numericsPolicy.h"
#include "methods/numerics/structured/SF_structured.h"
#include "solver/system/SF_numericalCompiler.h"

#include <cmath>
#include <algorithm>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace SF::SolverAlgorithm::ConservativeRHS {
const FDM::ITransportModel* transportFor(
        const Field& field, const FDM::SolverServices& services) {
    if (services.transportModel) return services.transportModel;
    return services.equationSystem
        ? services.equationSystem->transportModel(field) : nullptr;
}

namespace {
void copyPeriodicFaces(const Field& f,Residual& r,FluxField* flux=nullptr) {
    for(int d=0;d<3;++d) for(const auto& pair:f.periodic.faces[d]) {
        const auto slot=[&](auto p) {
            return std::size_t(d)*f.TotalSize()+f.getIdx(p[0],p[1],p[2]);
        };
        for(int v=0;v<f.NVar();++v) {
            const auto face=[&](auto p)->double& {
                const auto [i,j,k]=p;
                return d==0?r.x(i,j,k,v):d==1?r.y(i,j,k,v):r.z(i,j,k,v);
            };
            if(flux) (*flux)(slot(pair.replica),v)=(*flux)(slot(pair.owner),v);
            face(pair.replica)=face(pair.owner);
        }
    }
}
void addWriteOnce(std::vector<Execution::FieldAccess>& writes,
                  const std::string& field) {
    for (const auto& access : writes) {
        if (access.field == field) return;
    }
    writes.push_back(Execution::writeOwned(field));
}

} // namespace

void validateConvectionGeometry(const State::StateBundle& state,
                                const System::CompiledNumericalSystem& numericalSystem) {
    const auto& recipe=System::NumericalCompiler::requireUniqueRecipe(numericalSystem,FDM::TermRole::Convection);
    const bool sided=numericalSystem.boundaryInputs().ghostReconstruction.usesViscousCompatibility();
    if (!recipe.fdWeno() && !sided) return;
    const std::string mode=sided ? "ViscousCompatibility" : "FDWENO5";
    if (state.patches.size()!=1 || !state.stateModel
        || state.stateModel->family()!=Physics::FluidStateModel::Family::SingleFluid)
        throw std::runtime_error(mode+" requires one single-fluid patch.");
    const Field& field=state.singlePatch();
    const int ng=field.NG();
    const int shape[]={field.NX(),field.NY(),field.NZ()};
    const auto coords=[&](int i,int j,int k) {
        return std::array<double,3>{field.X(i,j,k),field.Y(i,j,k),field.Z(i,j,k)};
    };
    const auto origin=coords(ng,ng,ng);
    const double jacobian=field.Jac(ng,ng,ng);
    const auto same=[](double a,double b,double scale) {
        return std::isfinite(a) && std::isfinite(b) && std::abs(a-b)<=1e-10*scale;
    };
    if (!std::isfinite(jacobian) || jacobian<=0)
        throw std::runtime_error(mode+" requires a positive Cartesian Jacobian.");
    double spacing[3]={};
    for (int d=0;d<3;++d) {
        if (shape[d]>1) {
            int index[]={ng,ng,ng};
            ++index[d];
            spacing[d]=coords(index[0],index[1],index[2])[d]-origin[d];
            if (!(spacing[d]>0) || !std::isfinite(spacing[d]))
                throw std::runtime_error(mode+" requires positive axis-aligned Cartesian spacing.");
        }
    }
    Math::forInterior(field,[&](int i,int j,int k) {
        const int index[]={i-ng,j-ng,k-ng};
        const auto x=coords(i,j,k);
        for (int d=0;d<3;++d)
            if (!same(x[d],origin[d]+index[d]*spacing[d],spacing[d]))
                throw std::runtime_error(mode+" requires uniform axis-aligned Cartesian node coordinates.");
        if (!same(field.Jac(i,j,k),jacobian,jacobian))
            throw std::runtime_error(mode+" requires a constant Cartesian Jacobian.");
    });
    for (const auto dir : {Math::XI,Math::ETA,Math::ZETA}) {
        if (!Math::isDirectionActive(dir)) continue;
        double reference[4];
        Math::faceMetrics(field,ng,ng,ng,dir,reference);
        const double scale=reference[dir];
        if (!std::isfinite(scale) || scale<=0)
            throw std::runtime_error(mode+" requires a positive oriented Cartesian cofactor.");
        Math::forFaces(field,dir,[&](int i,int j,int k) {
            double metrics[4];
            Math::faceMetrics(field,i,j,k,dir,metrics);
            for (int d=0;d<3;++d)
                if (!same(metrics[d],d==dir ? scale : 0.0,scale))
                    throw std::runtime_error(mode+" requires constant axis-aligned face cofactors.");
        });
    }
}

void validateTimestepState(
        const State::StateBundle& state,
        const System::CompiledNumericalSystem& numericalSystem) {
    state.validateThermodynamicBinding();
    const auto& convection = System::NumericalCompiler::requireUniqueRecipe(
        numericalSystem,FDM::TermRole::Convection);
    const auto gamma = state.stateModel->perfectGasGamma();
    // Characteristic matrices still use this specific component order.
    if (!gamma || state.stateModel->variableCount() != 5
        || state.stateModel->densityVariableCount()!=1 || state.stateModel->momentumIndex(0)!=RU
        || state.stateModel->momentumIndex(1)!=RV || state.stateModel->momentumIndex(2)!=RW
        || state.stateModel->energyIndex()!=E) {
        std::ostringstream message;
        message
            << "Density-based reconstructed convection '"
            << FDM::toString(convection.id())
            << "' requires a five-variable PerfectGas FluidStateModel ordered rho,rhoU,rhoV,rhoW,rhoE; selected "
            << "FluidStateModel family="
            << static_cast<int>(state.stateModel->family())
            << ", variables=" << state.stateModel->variableCount()
            << ". No whole-field Rusanov bypass is permitted.";
        throw std::runtime_error(
            message.str());
    }
    const auto& inputs=System::NumericalCompiler::requireConservativeInputs(numericalSystem);
    // This compares the actual resource with its declaration, not two configurations.
    if(numericalSystem.thermophysical && numericalSystem.thermophysical->selection.equationOfState=="perfectGas") {
        const double tolerance = 64.0 * std::numeric_limits<double>::epsilon()
            * std::max({1.0, std::abs(*gamma),
                        std::abs(inputs.caloricGamma)});
        if (std::abs(*gamma - inputs.caloricGamma) > tolerance) {
            std::ostringstream message;
            message << "Density-based reconstructed convection '"
                    << FDM::toString(convection.id())
                    << "' received PerfectGas FluidStateModel gamma=" << *gamma
                    << " but declared thermophysical gamma="
                    << inputs.caloricGamma
                    << "; no fixed-gamma fallback is permitted.";
            throw std::runtime_error(message.str());
        }
    }
}

void assembleAllPatches(
        const std::vector<Field*>& fields,
        std::vector<PatchWorkspace>& workspaces,
        const System::CompiledNumericalSystem& numericalSystem,
        const std::vector<System::ConservativeSourceKernel>& boundSources,
        SF::Equation::Compressible::System& equations,
        State::StateBundle& state,
        FDM::SolverServices& services,
        double stageTime) {
    if (fields.empty() || fields.size() != workspaces.size()) {
        throw std::runtime_error(
            "Density-based RHS requires one workspace for every patch.");
    }
    const bool trace = HighOrderTrace::activeFor(state.step);
    std::vector<PatchWorkspace*> traceWorkspaces;
    if (trace) {
        HighOrderTrace::beginStage(state.step, stageTime);
        traceWorkspaces.reserve(workspaces.size());
        for (std::size_t index = 0; index < workspaces.size(); ++index) {
            if (!fields[index]) {
                throw std::runtime_error(
                    "high-order trace found a null patch with a workspace slot.");
            }
            traceWorkspaces.push_back(&workspaces[index]);
            std::cout << "[SF TRACE] workspace patch=" << index
                      << " field=" << static_cast<const void*>(fields[index])
                      << " workspace=" << static_cast<const void*>(&workspaces[index])
                      << '\n';
        }
    }
    if (services.equationSystem) services.equationSystem->prepareRHS(fields, state.dt);

    const Execution::OperatorContract convectionContract{
        "compressible convection",
        {Execution::readHalo(
            "conservative",numericalSystem.requiredHaloWidth)}};
    if (services.executionRuntime) services.executionRuntime->prepare(convectionContract);
    if (trace && std::getenv("SF_HIGH_ORDER_CHECKPOINT_DIR"))
        HighOrderTrace::conservative("stage boundary-ready Q",fields,true);

    const auto& convectionRecipe =
        System::NumericalCompiler::requireUniqueRecipe(
            numericalSystem,FDM::TermRole::Convection);
    const auto* diffusionRecipe =
        System::NumericalCompiler::findUniqueRecipe(
            numericalSystem,FDM::TermRole::Diffusion);
    const auto& inputs=System::NumericalCompiler::requireConservativeInputs(numericalSystem);
    const SF::Equation::Compressible::AssemblyContext assembly{
        &convectionRecipe,diffusionRecipe,&boundSources,
        state.dt,nullptr,
        inputs.molecularViscosity,inputs.prandtl,inputs.caloricGamma,inputs.gasConstant,
        nullptr,state.stateModel.get()};

    for (size_t index = 0; index < fields.size(); ++index) {
        Field* field = fields[index];
        if (!field) continue;
        auto& workspace = workspaces[index];
        workspace.massFlux->invalidate();
        workspace.ensureFor(*field);
        equations.begin(workspace.convectiveFlux, workspace.residual);
        if (trace) HighOrderTrace::workspaceAfterClear(*field, workspace, index);
        auto patchAssembly = assembly;
        patchAssembly.facePlan = &workspace.facePlan;
        equations.convection(
            *field,workspace.convectiveFlux,workspace.residual,patchAssembly);
        copyPeriodicFaces(*field,workspace.residual,&workspace.convectiveFlux);
    }
    if (trace) {
        HighOrderTrace::flux("candidate face flux before canonical COPY",
                             fields, traceWorkspaces);
        HighOrderTrace::residual("directional residual before canonical COPY",
                                 fields, traceWorkspaces, false, false);
    }

    // 每个 patch 必须先产生候选 face flux，才能进入唯一的 canonical-face
    // barrier。Runtime 在此处 COPY canonical F* 并做 +/- 残差装配；不能把
    // finalize 放进 patch 循环，否则跨 patch face 会失去同一个物理通量。
    if (services.executionRuntime) {
        std::vector<FluxField*> fluxes;
        fluxes.reserve(workspaces.size());
        for (auto& workspace : workspaces) fluxes.push_back(&workspace.convectiveFlux);
        std::vector<Residual*> residuals;
        residuals.reserve(workspaces.size());
        for (auto& workspace : workspaces) residuals.push_back(&workspace.residual);
        services.executionRuntime->synchronizeCanonicalFaceFluxes(fields, fluxes, residuals);
    }
    for(auto& workspace:workspaces)workspace.massFlux->finalizeCanonical();
    if (trace) {
        HighOrderTrace::flux("face flux after canonical COPY", fields, traceWorkspaces);
        HighOrderTrace::residual("directional residual after canonical COPY",
                                 fields, traceWorkspaces, false, false);
    }

    for (size_t index = 0; index < fields.size(); ++index) {
        Field* field = fields[index];
        if (!field) continue;
        auto patchAssembly = assembly;
        patchAssembly.facePlan = &workspaces[index].facePlan;
        patchAssembly.transport = transportFor(*field,services);
        equations.diffusionAndSources(
            *field,workspaces[index].residual,patchAssembly);
        copyPeriodicFaces(*field,workspaces[index].residual);
    }
    if (services.equationSystem) {
        std::vector<Residual*> residuals;
        residuals.reserve(workspaces.size());
        for (auto& workspace : workspaces) residuals.push_back(&workspace.residual);
        services.equationSystem->assembleRHS(fields, residuals, state.dt);
    }
    if (services.executionRuntime) {
        for (size_t index = 0; index < fields.size(); ++index) {
            if (fields[index]) Math::stageLocalSpatialResidual(
                *fields[index], workspaces[index].residual);
        }
        if (trace) {
            HighOrderTrace::residual("local residual before GlobalDof SUM",
                                     fields, traceWorkspaces, true, false);
        }
        std::vector<Residual*> residuals;
        residuals.reserve(workspaces.size());
        for (auto& workspace : workspaces) residuals.push_back(&workspace.residual);
        services.executionRuntime->accumulateGlobalDofResiduals(fields, residuals);
        if (trace) {
            HighOrderTrace::residual("global residual after GlobalDof SUM",
                                     fields, traceWorkspaces, true, true);
        }
    }
}

void publishIntegratedState(
        const std::vector<Field*>& fields,
        const State::StateBundle& state,
        FDM::SolverServices& services) {
    if (!services.executionRuntime) return;
    std::vector<Execution::FieldAccess> writes{Execution::writeOwned("conservative")};
    for (const auto& variable : state.transported.variables()) {
        if (variable.rhs) addWriteOnce(writes, variable.descriptor.name);
    }
    if (services.equationSystem) {
        for (Field* field : fields) {
            if (!field) continue;
            const auto* variables = services.equationSystem->variables(*field);
            if (!variables) continue;
            for (const auto& variable : variables->variables()) {
                if (variable.rhs) addWriteOnce(writes, variable.descriptor.name);
            }
        }
    }
    for(auto* f:fields) if(f && f->periodic.axis>=0) {
        f->copyPeriodicState();
        f->invalidateThermodynamicCache();
    }
    services.executionRuntime->finalize({"explicit integrated-state update", writes});
}

void publishCorrectedConservativeState(
        bool wroteConservativeState, FDM::SolverServices& services) {
    if (!wroteConservativeState || !services.executionRuntime) return;
    services.executionRuntime->finalize({
        "immersed forcing corrected state", {Execution::writeOwned("conservative")}});
}

void validateStateClosure(
        const std::vector<Field*>& fields,
        const State::StateBundle& state,
        FDM::SolverServices& services,
        const char* stage,
        bool labelPatches) {
    for (size_t index = 0; index < fields.size(); ++index) {
        Field* field = fields[index];
        if (!field) continue;
        std::ostringstream label;
        label << stage;
        if (labelPatches) label << ", block=" << index;
        const std::string context = label.str();
        const auto summary = Numerics::validateEquationState(
            *field, *state.stateModel, context.c_str());
        if (!services.observer) continue;
        std::ostringstream detail;
        detail << context << ": checked=" << summary.checkedCells
               << ", min(rho)=" << summary.minDensity
               << ", min(p)=" << summary.minPressure
               << ", min(T)=" << summary.minTemperature
               << ", min(c)=" << summary.minSoundSpeed;
        services.observer->onSolverMessage({FDM::SolverMessageKind::StateClosure,
            "EOS state closure", detail.str(), state.step, state.time, state.dt});
    }
}

} // namespace SF::SolverAlgorithm::ConservativeRHS
