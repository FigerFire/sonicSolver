/// @file SF_conservativeRHS.cpp
/// @brief 核对守恒对流的几何支撑，组织阶段右端、共享面和节点残差汇总。时间层负责积分与提交。

#include "solver/algorithm/SF_conservativeRHS.h"
#include "solver/algorithm/SF_highOrderTrace.h"

#include "SF_equationState.h"
#include "SF_numericsPolicy.h"
#include "methods/numerics/Flux/SF_convexFlux.h"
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
void copyPeriodicFaces(const Field& f,Residual& r,FluxField& flux) {
    for(int d=0;d<3;++d) for(const auto& pair:f.periodic.faces[d]) {
        const auto slot=[&](auto p) {
            return std::size_t(d)*f.TotalSize()+f.getIdx(p[0],p[1],p[2]);
        };
        for(int v=0;v<f.NVar();++v) {
            const auto face=[&](auto p)->double& {
                const auto [i,j,k]=p;
                return d==0?r.x(i,j,k,v):d==1?r.y(i,j,k,v):r.z(i,j,k,v);
            };
            flux(slot(pair.replica),v)=flux(slot(pair.owner),v);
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

// 对实际装配的 Q-dt R 做最后一次只读检查。与浮点求值、边界行或汇总有关的偏差
// 必须在改写任一物理节点前报告，不能由 SSP 组合或更新后的压力修补掩盖。
void verifyEulerCandidate(const Field& field,const Residual& residual,double dt,double stageTime) {
    Math::forFluidInterior(field,[&](int i,int j,int k) {
        double next[5];
        for (int v=0;v<5;++v)
            next[v]=field(i,j,k,v)-dt*Math::spatialResidual(field,residual,i,j,k,v);
        if (Numerics::ConvexFlux::resolvedState(next)) return;
        std::ostringstream error;
        error.precision(std::numeric_limits<double>::max_digits10);
        error<<"convexFlux: assembled Euler candidate is inadmissible at index ("
             <<i<<','<<j<<','<<k<<"), RHS time="<<stageTime<<", dt="<<dt
             <<", Q-dt*R=["<<next[0]<<','<<next[1]<<','<<next[2]<<','<<next[3]<<','<<next[4]<<']';
        throw std::domain_error(error.str());
    });
}

} // namespace

void validateConvectionGeometry(const State::StateBundle& state,
                                const System::CompiledNumericalSystem& numericalSystem) {
    const auto& recipe=System::NumericalCompiler::requireUniqueRecipe(numericalSystem,FDM::TermRole::Convection);
    const bool sided=numericalSystem.boundaryInputs().ghostReconstruction.usesViscousCompatibility();
    const bool positive=numericalSystem.conservative && numericalSystem.conservative->positivity;
    const bool central=numericalSystem.conservative &&
        numericalSystem.conservative->smoothFlux==FDM::SmoothFlux::Central6;
    if (!recipe.fdWeno() && !sided && !positive && !central) return;
    const std::string mode=positive ? "convexFlux" : (central ? "smoothFlux central6" :
        (sided ? "ViscousCompatibility" : "FDWENO5"));
    if (state.patches.size()!=1 || !state.stateModel
        || state.stateModel->family()!=Physics::FluidStateModel::Family::SingleFluid)
        throw std::runtime_error(mode+" requires one single-fluid patch.");
    const Field& field=state.singlePatch();
    if ((positive || central) && field.periodic.axis>=0)
        throw std::runtime_error(mode+" requires local physical endpoints without periodic replicas.");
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
        if (central && shape[dir]<6)
            throw std::runtime_error("smoothFlux central6 needs at least six physical nodes along each active axis.");
        double reference[4];
        Math::faceMetrics(field,ng,ng,ng,dir,reference);
        // 比较未裁切的 Cartesian 面积。滑移行的切向通量使用实际半面积。
        const auto fullArea=[&](int i,int j,int k) {
            return (positive || central) && Math::isSlipTangentFace(field,i,j,k,dir) ? 2. : 1.;
        };
        const double scale=reference[dir]*fullArea(ng,ng,ng);
        if (!std::isfinite(scale) || scale<=0)
            throw std::runtime_error(mode+" requires a positive oriented Cartesian cofactor.");
        if ((positive || central) && (!(spacing[dir]>0.) || !same(scale*jacobian*spacing[dir],1.,1.)))
            throw std::runtime_error(mode+" needs face area / volume = 1 / directional grid spacing.");
        if (positive) {
            // 选步和分裂权读取首个物理节点的逆间距，面限制使用独立存储的面积和逆体积。
            // 两者必须使用同一个长度尺度，尤其是网格文件另带规范面度量时。
            const double rateMetric=dir==Math::XI ? field.XiX(ng,ng,ng) :
                                    dir==Math::ETA ? field.EtY(ng,ng,ng) : field.ZeZ(ng,ng,ng);
            if (!same(rateMetric,scale*jacobian,scale*jacobian))
                throw std::runtime_error("convexFlux: the CFL node metric and full face area / volume disagree on axis "+
                                         std::to_string(static_cast<int>(dir))+".");
        }
        Math::forFaces(field,dir,[&](int i,int j,int k) {
            double metrics[4];
            Math::faceMetrics(field,i,j,k,dir,metrics);
            for (int d=0;d<3;++d)
                if (!same(metrics[d]*fullArea(i,j,k),d==dir ? scale : 0.0,scale))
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
            "conservative",numericalSystem.halo.storage())}};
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
        equations.begin(workspace.faceFlux, workspace.residual);
        if (trace) HighOrderTrace::workspaceAfterClear(*field, workspace, index);
        auto patchAssembly = assembly;
        patchAssembly.facePlan = &workspace.facePlan;
        patchAssembly.smoothFlux=inputs.smoothFlux;
        if (inputs.smoothFlux==FDM::SmoothFlux::Central6 && services.lastStageConvection)
            patchAssembly.selection=&workspace.selection;
        std::optional<Flux::ConvexEulerStage> limiting;
        if (inputs.positivity) {
            limiting.emplace(*field,*state.stateModel,workspace.positivity,*inputs.positivity,state.dt);
            patchAssembly.positivity=&*limiting;
        }
        equations.convection(
            *field,workspace.faceFlux,workspace.residual,patchAssembly);
        // 两端速度梯度属于同一张面，分区交点的副本不能独立读取未映射的对角点。
        patchAssembly.transport=transportFor(*field,services);
        equations.diffusionAndSources(*field,workspace.faceFlux,workspace.residual,patchAssembly);
        copyPeriodicFaces(*field,workspace.residual,workspace.faceFlux);
    }
    if (trace) {
        HighOrderTrace::flux("candidate face flux before canonical COPY",
                             fields, traceWorkspaces);
        HighOrderTrace::residual("directional residual before canonical COPY",
                                 fields, traceWorkspaces, false, false);
    }

    // 各区先生成 F_c − F_v 的规范面值，所有活动方向共用一次 canonical-face
    // barrier。Runtime 在此处 COPY canonical F* 并做 +/- 残差装配；不能把
    // finalize 放进 patch 循环，否则跨 patch face 会失去同一个物理通量。
    std::vector<Residual*> residuals;
    if (services.executionRuntime || services.equationSystem) {
        residuals.reserve(workspaces.size());
        for (auto& workspace : workspaces) residuals.push_back(&workspace.residual);
    }
    if (services.executionRuntime) {
        std::vector<FluxField*> fluxes;
        fluxes.reserve(workspaces.size());
        for (auto& workspace : workspaces) fluxes.push_back(&workspace.faceFlux);
        services.executionRuntime->synchronizeCanonicalFaceFluxes(fields, fluxes, residuals);
    }
    for(auto& workspace:workspaces)workspace.massFlux->finalizeCanonical();
    if (trace) {
        HighOrderTrace::flux("face flux after canonical COPY", fields, traceWorkspaces);
        HighOrderTrace::residual("directional residual after canonical COPY",
                                 fields, traceWorkspaces, false, false);
    }

    if (services.equationSystem) {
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
        services.executionRuntime->accumulateGlobalDofResiduals(fields, residuals);
        // 跨块 SUM 全部完成后才允许时间层读取。即使串行没有共享点，局部值也已冻结。
        for (size_t index = 0; index < fields.size(); ++index)
            if (fields[index]) residuals[index]->publishSpatialAssembly();
        if (trace) {
            HighOrderTrace::residual("global residual after GlobalDof SUM",
                                     fields, traceWorkspaces, true, true);
        }
    }
    if (inputs.positivity)
        verifyEulerCandidate(*fields.front(),workspaces.front().residual,state.dt,stageTime);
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
