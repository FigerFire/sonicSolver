/// @file SF_phase.cpp
/// @brief 双欧拉每相连续、动量和能量离散系统的组装求解。

#include "solver/algorithm/eulerian/equation/SF_equations.h"

#include "SF_linearSystem.h"
#include "solver/discretization/SF_cellFace.h"


#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace SF::EulerianEulerian {
PhaseEquationAssembler::PhaseEquationAssembler(
        Physics::PhaseSystems::PhaseSystem& system,
        const System::PhaseNumericalConfig& config,
        PhaseSolverWorkspace& workspace)
    : system_(system), config_(config), workspace_(workspace),
      pressureSolver_(config.linear.pressure) {
    const size_t phaseCount = system_.phases().size();
    momentumSolvers_.reserve(3 * phaseCount);
    energySolvers_.reserve(phaseCount);
    for (size_t phase = 0; phase < phaseCount; ++phase) {
        if (Physics::Multiphase::phaseDensityProportionalToPressure(system_.phaseProperties(phase)))
            pressureDensityPhases_.push_back(phase);
        for (int component = 0; component < 3; ++component) {
            momentumSolvers_.push_back(
                std::make_unique<LinearAlgebra::SolverSession>(
                    config_.linear.momentum));
        }
        energySolvers_.push_back(
            std::make_unique<LinearAlgebra::SolverSession>(
                config_.linear.energy));
    }
}

void PhaseEquationAssembler::bindRows(FDM::IExecutionRuntime& runtime,int blockId) {
    if(!rowMap_.global.empty())throw std::logic_error("Phase equation rows were already bound.");
    const Field& field=system_.geometry();
    const auto& geometry=system_.config().eulerianEulerian;
    const bool distributed=runtime.distributed();
    const auto solved=[&](int i,int j,int k) {
        return Ops::solved(field,i,j,k,geometry.axisymmetric,geometry.radialCoordinate);
    };
    const std::array<bool,3> active{Math::isDirectionActiveIndex(0),Math::isDirectionActiveIndex(1),
                                    Math::isDirectionActiveIndex(2)};
    const int g=field.NG();
    faceGradientNeeded_.assign(field.TotalSize(),0);
    bool valid=true;
    for(int k=g;k<g+field.NZ();++k) for(int j=g;j<g+field.NY();++j) for(int i=g;i<g+field.NX();++i) {
        if(!solved(i,j,k))continue;
        if(distributed)valid=valid && field.globalDofId(i,j,k)>=0;
        if(!distributed || field.isGlobalDofOwner(i,j,k))rowMap_.localCells.push_back(field.getIdx(i,j,k));
        Discretization::forEachOwnedFaceAt(field,i,j,k,active,distributed,solved,
            [&](int axis,int x,int y,int z) {
                const int lower=field.getIdx(x,y,z);
                int di,dj,dk;Ops::offset(axis,1,di,dj,dk);
                const bool interpolate=solved(x,y,z) && solved(x+di,y+dj,z+dk);
                ownedFaces_.push_back({lower,static_cast<unsigned char>(axis),interpolate});
                if(interpolate)faceGradientNeeded_[lower]=faceGradientNeeded_[field.getIdx(x+di,y+dj,z+dk)]=1;
            });
    }
    if(runtime.globalMinimum(valid?1.:0.)<.5)
        throw std::runtime_error("Eulerian assembly requires global mesh identities on all active cells.");
    const auto range=LinearAlgebra::numberOwnedCells(field,blockId,runtime,rowMap_.localCells,rowMap_.global);
    rowMap_.first=range.first;
    rowMap_.last=range.last;
    rowMap_.total=range.total;
    transport_.bind(field,rowMap_);
    const auto reference=LinearAlgebra::referenceEntity(field,runtime,rowMap_.localCells,range.total,
                                                        config_.reference.referenceCell);
    auto& matrix=pressureMatrix_;
    matrix.firstRow=range.first;
    matrix.lastRow=range.last;
    matrix.globalSize=range.total;
    matrix.rows.reserve(rowMap_.localCells.size());
    matrix.rhs.assign(rowMap_.localCells.size(),0.);
    for(int cell:rowMap_.localCells) {
        int i,j,k;field.getIJK(cell,i,j,k);
        auto& row=matrix.rows.emplace_back();
        row.globalRow=rowMap_.global[cell];
        if((distributed?field.globalDofId(i,j,k):cell)==reference) {
            localReferenceCell_=cell;
            row.columns={row.globalRow};
            row.values={1.};
            continue;
        }
        // 保留原方向、负侧、正侧、对角的压差行顺序。非活动邻点仍只贡献对角。
        row.columns.reserve(1+2*Math::activeDimensionCount());
        for(int axis=0;axis<3;++axis) if(active[axis])for(int sign:{-1,1}) {
            int di,dj,dk;Ops::offset(axis,sign,di,dj,dk);
            const auto column=rowMap_.global[field.getIdx(i+di,j+dj,k+dk)];
            if(column>=0)row.columns.push_back(column);
        }
        row.columns.push_back(row.globalRow);
        row.values.resize(row.columns.size());
    }
}

void PhaseEquationAssembler::preparePressureGradient(bool forFaces) {
    const auto& field=system_.geometry();
    const auto& pressure=system_.sharedPressure();
    const auto evaluate=[&](int cell) {
        int i,j,k;field.getIJK(cell,i,j,k);
        workspace_.pressureGradient[cell]=Ops::gradient(field,pressure,i,j,k);
    };
    // 规范面的端点包含本地并不负责装配的共享行。行方程只取自己持有的点。
    if(forFaces) {
        for(int cell=0;cell<field.TotalSize();++cell)if(faceGradientNeeded_[cell])evaluate(cell);
    } else {
        for(int cell:rowMap_.localCells)evaluate(cell);
    }
}

void PhaseEquationAssembler::initializeMomentumDiagonal(double dt) {
    if (!std::isfinite(dt) || dt <= 0.0) {
        throw std::runtime_error(
            "Eulerian equation assembly requires finite positive dt.");
    }
    currentTimeStep_ = dt;
    for (size_t phase = 0; phase < system_.phases().size(); ++phase) {
        const auto& mass = system_.phases()[phase].primary.phaseMass.values();
        auto& diagonal = workspace_.momentumDiagonal[phase].values();
        for (size_t cell = 0; cell < mass.size(); ++cell) {
            diagonal[cell] = mass[cell] / dt;
            if (!std::isfinite(diagonal[cell]) || diagonal[cell] <= 0.0) {
                throw std::runtime_error(
                    "Eulerian momentum diagonal is invalid.");
            }
        }
    }
}

void PhaseEquationAssembler::assembleContinuity(
        double dt, StepSummary& summary) {
    const Field& field = system_.geometry();
    const size_t reference = system_.referencePhaseIndex();
    for (size_t phase = 0; phase < system_.phases().size(); ++phase) {
        if (phase == reference) continue;
        auto& mass = system_.phases()[phase].primary.phaseMass;
        const auto& old = workspace_.previousPhaseMass[phase].values();
        const auto& source = system_.sources().mass[phase];
        for (int cell : rowMap_.localCells) {
            int i = 0, j = 0, k = 0;
            field.getIJK(cell, i, j, k);
            const double rhs = -Ops::faceDivergence(
                field, workspace_.faceFlux[phase].mass, i, j, k,
                system_.config().eulerianEulerian.axisymmetric,
                system_.config().eulerianEulerian.radialCoordinate)
                + source.values()[(size_t)cell];
            const double next = old[(size_t)cell] + dt * rhs;
            if (!std::isfinite(next) || next <= 0.0) {
                throw std::runtime_error(
                    "Eulerian continuity produced non-positive phaseMass.");
            }
            // 连续方程与动量/焓矩阵分步求解。这里按质量比临时缩放主状态，
            // 仅用于连续步后的 primitive recovery 保持 U_k、h_k 不跳变；
            // 后续矩阵仍以 workspace 中的旧守恒量和完整源项装配，因此不会
            // 重复计入质量传递携带的动量或能量。
            const double oldMass = mass.values()[(size_t)cell];
            if (!std::isfinite(oldMass) || oldMass <= 0.0) {
                throw std::runtime_error(
                    "Eulerian continuity received invalid old phaseMass.");
            }
            const double ratio = next / oldMass;
            for (int component = 0; component < 3; ++component) {
                system_.phases()[phase].primary.momentum
                    [(size_t)component].values()[(size_t)cell] *= ratio;
            }
            system_.phases()[phase].primary.phaseEnthalpy
                .values()[(size_t)cell] *= ratio;
            mass.values()[(size_t)cell] = next;
            summary.massImbalance += std::abs(
                (next - old[(size_t)cell]) - dt * rhs);
        }
    }
    system_.recoverPrimitiveState();
}

void PhaseEquationAssembler::solveMomentumPredictors(double dt) {
    const Field& field = system_.geometry();
    const auto& geometry=system_.config().eulerianEulerian;
    const auto& couplings=system_.sources().momentumCouplings;
    preparePressureGradient(false);
    ScalarField diffusivity,source;
    diffusivity.setupLike(field,"momentumDiffusivity");
    source.setupLike(field,"momentumRhs");
    for (size_t phase = 0; phase < system_.phases().size(); ++phase) {
        auto& state = system_.phases()[phase];
        const auto& properties = system_.phaseProperties(phase);
        for (int cell = 0; cell < field.TotalSize(); ++cell) {
            const double temperature = state.primitive.temperature
                .values()[(size_t)cell];
            diffusivity.values()[(size_t)cell] =
                state.primitive.alpha.values()[(size_t)cell]
                * Physics::Multiphase::phaseViscosity(
                    properties, temperature);
            if (turbulence_) {
                diffusivity.values()[(size_t)cell] +=
                    state.primitive.alpha.values()[(size_t)cell]
                    * turbulence_->momentumEddyViscosity(phase, cell);
            }
        }
        // 本相三个分量的容量、黏度、对流质量流量相同。边界值只在组装各自右端时参与。
        transport_.assemble(field,state.primary.phaseMass,diffusivity,workspace_.faceFlux[phase].mass,dt,
                            geometry.axisymmetric,geometry.radialCoordinate,&workspace_.momentumDiagonal[phase]);
        for (int component = 0; component < 3; ++component) {
            for (int cell:rowMap_.localCells) {
                double value = system_.sources().momentum[phase]
                    [(size_t)component].values()[(size_t)cell];
                for (const auto& coupling : couplings) {
                    size_t other = system_.phases().size();
                    if (phase == coupling.first) other = coupling.second;
                    else if (phase == coupling.second) other = coupling.first;
                    if (other == system_.phases().size()) continue;
                    value -= coupling.coefficient.values()[(size_t)cell]
                        * (system_.phases()[other].primitive.velocity
                              [(size_t)component].values()[(size_t)cell]
                           - state.primitive.velocity[(size_t)component]
                                 .values()[(size_t)cell]);
                }
                source.values()[cell]=value-state.primitive.alpha.values()[cell]
                    *workspace_.pressureGradient[cell][component];
            }
            const auto& matrix=transport_.withRightHandSide(
                state.primitive.velocity[component],workspace_.previousMomentum[phase][component],source);
            auto& session = momentumSolvers_[3 * phase
                                             + (size_t)component];
            LinearAlgebra::SolveResult result;
            try {
                result = session->solve(matrix);
            } catch (const std::exception& error) {
                throw std::runtime_error(
                    "Eulerian momentum solve failed for phase '"
                    + state.name + "', component="
                    + std::to_string(component) + ": " + error.what());
            }
            auto& predicted = workspace_.predictedVelocity[phase]
                                  [(size_t)component].values();
            predicted = state.primitive.velocity[(size_t)component].values();
            for (size_t row = 0; row < rowMap_.localCells.size(); ++row) {
                const int cell = rowMap_.localCells[row];
                const double old = predicted[(size_t)cell];
                predicted[(size_t)cell] = old
                    + config_.momentumRelaxation
                    * (result.solution[row] - old);
            }
        }
        for (double& value : workspace_.momentumDiagonal[phase].values()) {
            value /= config_.momentumRelaxation;
        }
    }
}

void PhaseEquationAssembler::applySemiImplicitInterphase(double dt) {
    if (!std::isfinite(dt) || dt <= 0.0) {
        throw std::runtime_error(
            "Semi-implicit interphase coupling requires positive dt.");
    }
    auto& phases = system_.phases();
    const auto& couplings = system_.sources().momentumCouplings;
    const size_t phaseCount = phases.size();
    // 三个方向共用同一相间动量矩阵。单元间只复用存储，每个单元从本次动量对角重新装配。
    std::vector<std::vector<double>> matrix(phaseCount,std::vector<double>(phaseCount));
    std::vector<Vector3> rhs(phaseCount);
    std::vector<double> diagonal(phaseCount);
    for (int cell = 0; cell < system_.geometry().TotalSize(); ++cell) {
        for (size_t phase = 0; phase < phaseCount; ++phase) {
            const double base=workspace_.momentumDiagonal[phase].values()[cell];
            if (!std::isfinite(base) || base<=0.0)
                throw std::runtime_error("Semi-implicit coupling received invalid momentum diagonal.");
            std::fill(matrix[phase].begin(),matrix[phase].end(),0.);
            matrix[phase][phase]=base;
            for (int component=0;component<3;++component)
                rhs[phase][component]=base*workspace_.predictedVelocity[phase][component].values()[cell];
        }
        for (const auto& coupling : couplings) {
            const double coefficient =
                coupling.coefficient.values()[(size_t)cell];
            if (!std::isfinite(coefficient) || coefficient < 0.0) {
                throw std::runtime_error(
                    "Semi-implicit pair coefficient is invalid.");
            }
            matrix[coupling.first][coupling.first] += coefficient;
            matrix[coupling.second][coupling.second] += coefficient;
            matrix[coupling.first][coupling.second] -= coefficient;
            matrix[coupling.second][coupling.first] -= coefficient;
        }
        // 压力响应需要消元前的对角。只在小系统成功求解后发布速度和该对角。
        for (size_t phase=0;phase<phaseCount;++phase)diagonal[phase]=matrix[phase][phase];
        if (!Math::LinearSystem::solveInPlace(matrix,rhs))
            throw std::runtime_error("Semi-implicit phase-pair momentum block is singular.");
        for (int component=0;component<3;++component) {
            for (size_t phase=0;phase<phaseCount;++phase) {
                if (!std::isfinite(rhs[phase][component]))
                    throw std::runtime_error("Semi-implicit phase-pair solution is non-finite.");
                phases[phase].primitive.velocity[component].values()[cell]=rhs[phase][component];
            }
        }
        for (size_t phase=0;phase<phaseCount;++phase)
            workspace_.momentumDiagonal[phase].values()[cell]=diagonal[phase];
    }
    for (size_t phase = 0; phase < phases.size(); ++phase) {
        for (int cell = 0; cell < system_.geometry().TotalSize(); ++cell) {
            const double mass = phases[phase].primary.phaseMass
                                    .values()[(size_t)cell];
            for (int component = 0; component < 3; ++component) {
                const double velocity = phases[phase].primitive.velocity
                    [(size_t)component].values()[(size_t)cell];
                phases[phase].primary.momentum[(size_t)component]
                    .values()[(size_t)cell] = mass * velocity;
            }
            const double temperature = phases[phase].primitive.temperature
                                           .values()[(size_t)cell];
            const auto& properties = system_.phaseProperties(phase);
            phases[phase].primary.phaseEnthalpy.values()[(size_t)cell] =
                mass * Physics::Multiphase::phaseSpecificEnthalpy(
                    properties, temperature);
        }
    }
    system_.recoverPrimitiveState();
}

void PhaseEquationAssembler::solvePhaseEnergy(double dt) {
    const Field& field = system_.geometry();
    const auto& geometry=system_.config().eulerianEulerian;
    preparePressureGradient(false);
    ScalarField diffusivity,source;
    diffusivity.setupLike(field,"energyDiffusivity");
    source.setupLike(field,"energyRhs");
    for (size_t phase = 0; phase < system_.phases().size(); ++phase) {
        auto& state = system_.phases()[phase];
        const auto& properties = system_.phaseProperties(phase);
        for (int cell = 0; cell < field.TotalSize(); ++cell) {
            const double temperature = state.primitive.temperature
                .values()[(size_t)cell];
            const double cp =
                Physics::Multiphase::phaseSpecificHeat(
                    properties, temperature);
            const double conductivity =
                Physics::Multiphase::phaseThermalConductivity(
                    properties, temperature);
            diffusivity.values()[(size_t)cell] = state.primitive.alpha
                .values()[(size_t)cell]
                * conductivity / cp;
            if (turbulence_) {
                diffusivity.values()[(size_t)cell] +=
                    state.primitive.alpha.values()[(size_t)cell]
                    * turbulence_->energyEddyDiffusivity(phase, cell);
            }
        }
        for(int cell:rowMap_.localCells) {
            const auto& pressureGradient=workspace_.pressureGradient[cell];
            double materialPressureRate=(system_.sharedPressure().values()[cell]
                                        -workspace_.previousPressure.values()[cell])/dt;
            for(int component=0;component<3;++component)
                materialPressureRate+=state.primitive.velocity[component].values()[cell]*pressureGradient[component];
            const double pressureWork=state.primitive.alpha.values()[cell]*materialPressureRate;
            source.values()[cell]=system_.sources().energy[phase].values()[cell]+pressureWork;
        }
        transport_.assemble(field,state.primary.phaseMass,diffusivity,workspace_.faceFlux[phase].mass,dt,
                            geometry.axisymmetric,geometry.radialCoordinate);
        const auto& matrix=transport_.withRightHandSide(
            state.primitive.enthalpy,workspace_.previousPhaseEnthalpy[phase],source);
        LinearAlgebra::SolveResult result;
        try {
            result = energySolvers_[phase]->solve(matrix);
        } catch (const std::exception& error) {
            throw std::runtime_error(
                "Eulerian energy solve failed for phase '" + state.name
                + "': " + error.what());
        }
        for (size_t row = 0; row < rowMap_.localCells.size(); ++row) {
            state.primitive.enthalpy.values()
                [(size_t)rowMap_.localCells[row]] = result.solution[row];
        }
        for (int cell = 0; cell < field.TotalSize(); ++cell) {
            const double mass = state.primary.phaseMass.values()[(size_t)cell];
            const double enthalpy =
                state.primitive.enthalpy.values()[(size_t)cell];
            if (!std::isfinite(enthalpy) || enthalpy <= 0.0) {
                throw std::runtime_error(
                    "Eulerian enthalpy solve produced invalid state.");
            }
            state.primary.phaseEnthalpy.values()[(size_t)cell] =
                mass * enthalpy;
            state.primitive.temperature.values()[(size_t)cell] =
                Physics::Multiphase::phaseTemperatureFromEnthalpy(
                    properties, enthalpy);
        }
    }
    system_.recoverPrimitiveState();
}

} // namespace SF::EulerianEulerian
