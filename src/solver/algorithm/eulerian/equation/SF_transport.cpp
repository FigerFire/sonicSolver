/// @file SF_transport.cpp
/// @brief 双欧拉面输运系数、梯度和通量的结构网格算子。

#include "solver/algorithm/eulerian/equation/SF_transport.h"
#include "SF_canonicalFace.h"
#include <iomanip>
#include <fstream>
#include <cstdlib>
#include <algorithm>
#include "solver/boundary/SF_scalarBoundary.h"
#include "solver/algorithm/eulerian/equation/SF_equations.h"

#include <cmath>
#include <stdexcept>

namespace SF::EulerianEulerian {

void TransportMatrix::bind(const Field& field,const LinearAlgebra::DistributedRowMap& rows) {
    if(!layout_.empty() || rows.localCells.empty() || rows.global.size()!=std::size_t(field.TotalSize()))
        throw std::logic_error("Eulerian transport requires one bound layout with owned rows.");
    size_=field.TotalSize();
    matrix_.firstRow=rows.first;
    matrix_.lastRow=rows.last;
    matrix_.globalSize=rows.total;
    matrix_.rows.resize(rows.localCells.size());
    matrix_.rhs.resize(rows.localCells.size());
    matrix_.initialGuess.resize(rows.localCells.size());
    layout_.resize(rows.localCells.size());
    for(std::size_t index=0;index<layout_.size();++index) {
        auto& slots=layout_[index];
        auto& row=matrix_.rows[index];
        slots.cell=rows.localCells[index];
        row.globalRow=rows.global.at(slots.cell);
        row.columns.reserve(1+2*Math::activeDimensionCount());
        const auto column=[&](std::int64_t global) -> std::int8_t {
            if(global<0)return -1;
            const auto found=std::find(row.columns.begin(),row.columns.end(),global);
            const auto slot=found-row.columns.begin();
            if(found==row.columns.end())row.columns.push_back(global);
            return static_cast<std::int8_t>(slot);
        };
        int i,j,k;field.getIJK(slots.cell,i,j,k);
        for(int axis=0;axis<3;++axis)if(Math::isDirectionActiveIndex(axis))for(int sign:{-1,1}) {
            int di,dj,dk;Ops::offset(axis,sign,di,dj,dk);
            const int other=field.getIdx(i+di,j+dj,k+dk);
            slots.neighbour[2*axis+(sign>0)]=column(rows.global.at(other));
        }
        slots.diagonal=column(row.globalRow);
        if(slots.diagonal<0)throw std::logic_error("Eulerian transport row has no global identity.");
        row.values.resize(row.columns.size());
    }
}

void TransportMatrix::assemble(const Field& field,const ScalarField& capacity,
        const ScalarField& diffusivity,const std::vector<double>& canonicalMassFlux,
        double timeStep,bool axisymmetric,int radialCoordinate,ScalarField* diagonal,
        const ScalarField* implicitSink) {
    timeStep_=0.;
    if(!std::isfinite(timeStep) || timeStep<=0)
        throw std::runtime_error("Eulerian transport requires finite positive dt.");
    if(layout_.empty() || size_!=std::size_t(field.TotalSize()) ||
       capacity.values().size()!=size_ || diffusivity.values().size()!=size_ ||
       (diagonal && diagonal->values().size()!=size_) ||
       (implicitSink && implicitSink->values().size()!=size_) || canonicalMassFlux.size()!=3*size_)
        throw std::runtime_error("Eulerian transport needs bound rows and matching capacity, diffusivity, face, sink and diagonal layouts.");
    known_.clear();
    for(std::size_t index=0;index<layout_.size();++index) {
        const auto& slots=layout_[index];
        const int cell=slots.cell;
        int i,j,k;field.getIJK(cell,i,j,k);
        auto& values=matrix_.rows[index].values;
        std::fill(values.begin(),values.end(),0.);
        const double cellCapacity=capacity.values()[cell];
        if(!std::isfinite(cellCapacity) || cellCapacity<=0.)
            throw std::runtime_error("Eulerian transport capacity must remain positive.");
        const double inverseVolume=Ops::inverseCellVolume(field,i,j,k,axisymmetric,radialCoordinate);
        double diagonalValue=cellCapacity/timeStep;
        if(implicitSink) {
            const double sink=implicitSink->values()[cell];
            if(!std::isfinite(sink) || sink<0.)
                throw std::runtime_error("Eulerian implicit transport sink is invalid.");
            diagonalValue+=sink;
        }
        for (int axis = 0; axis < 3; ++axis) {
            if (!Math::isDirectionActiveIndex(axis)) continue;
            for (int sign : {-1, 1}) {
                int di = 0, dj = 0, dk = 0;
                Ops::offset(axis, sign, di, dj, dk);
                const int ni = i + di;
                const int nj = j + dj;
                const int nk = k + dk;
                const int neighbour = field.getIdx(ni, nj, nk);
                const double spacing = Ops::spacing(
                    field, i, j, k, ni, nj, nk);
                const int lowerI = sign > 0 ? i : ni;
                const int lowerJ = sign > 0 ? j : nj;
                const int lowerK = sign > 0 ? k : nk;
                const auto area = Ops::faceCofactor(
                    field, axis, lowerI, lowerJ, lowerK,
                    axisymmetric, radialCoordinate);
                const double areaNorm = std::sqrt(
                    area[0]*area[0] + area[1]*area[1]
                    + area[2]*area[2]);
                const double gamma = 0.5
                    * (diffusivity.values()[(size_t)cell]
                       + diffusivity.values()[(size_t)neighbour]);
                const double diffusion =
                    inverseVolume * gamma * areaNorm / spacing;
                if (!std::isfinite(diffusion) || diffusion < 0.0) {
                    throw std::runtime_error(
                        "Eulerian diffusion coefficient is invalid.");
                }
                diagonalValue += diffusion;
                const auto column=slots.neighbour[2*axis+(sign>0)];
                if(column>=0)values[column]-=diffusion;

                const size_t face = PhaseFaceFlux::index(
                    field, axis, lowerI, lowerJ, lowerK);
                const double outwardMassFlux =
                    Numerics::CanonicalFace::outward(
                        canonicalMassFlux[face],
                        sign>0
                            ?Numerics::CanonicalFace::CellSide::LowerOwner
                            :Numerics::CanonicalFace::CellSide::UpperNeighbour);
                const double convection=inverseVolume*outwardMassFlux;
                if(!std::isfinite(convection))
                    throw std::runtime_error("Eulerian canonical mass flux is non-finite.");
                if(convection>=0.)diagonalValue+=convection;
                else if(column>=0)values[column]+=convection;
                // 已知邻点没有矩阵列。保留两项及原来的顺序，逐分量读取对应边界值。
                if(column<0)known_.push_back({index,neighbour,diffusion,convection});
            }
        }
        if(diagonal)diagonal->values()[cell]=diagonalValue;
        values[slots.diagonal]+=diagonalValue;
    }
    timeStep_=timeStep;
}

const LinearAlgebra::SparseSystem& TransportMatrix::withRightHandSide(
        const ScalarField& unknown,const ScalarField& previousConserved,const ScalarField& explicitSource) {
    if(!(timeStep_>0.))throw std::logic_error("Eulerian transport RHS needs current matrix coefficients.");
    if(unknown.values().size()!=size_ || previousConserved.values().size()!=size_ ||
       explicitSource.values().size()!=size_ || unknown.values().data()==previousConserved.values().data())
        throw std::runtime_error("Eulerian transport old-time, source or unknown layout/alias is invalid.");
    for(std::size_t index=0;index<layout_.size();++index) {
        const int cell=layout_[index].cell;
        matrix_.rhs[index]=previousConserved.values()[cell]/timeStep_+explicitSource.values()[cell];
        matrix_.initialGuess[index]=unknown.values()[cell];
    }
    for(const auto& face:known_) {
        const double value=unknown.values()[face.neighbour];
        matrix_.rhs[face.row]+=face.diffusion*value;
        if(face.convection<0.)matrix_.rhs[face.row]-=face.convection*value;
    }
    return matrix_;
}

namespace {
std::ofstream& turbulenceEvidence() {
    static std::ofstream output;
    if (!output.is_open()) if (const char* path=std::getenv("SF_EULERIAN_TURBULENCE_EVIDENCE")) {
        output.open(path); output << std::setprecision(17);
        if (!output) throw std::runtime_error("Cannot open Eulerian turbulence evidence file.");
    }
    return output;
}
void recordField(const char* role,const ScalarField& field) {
    auto& out=turbulenceEvidence(); if (!out.is_open()) return;
    out << role << ' ' << field.name();
    for (double value:field.values()) out << ' ' << value;
    out << '\n';
}
void recordMatrix(const LinearAlgebra::DistributedRowMap& map,
        const LinearAlgebra::SparseSystem& matrix,const ScalarField& old,
        const ScalarField& diagonal) {
    auto& out=turbulenceEvidence(); if (!out.is_open()) return;
    recordField("old",old);recordField("diagonal",diagonal);
    for (size_t row=0;row<matrix.rows.size();++row) {
        const auto& value=matrix.rows[row];
        out << "row " << map.localCells[row] << ' ' << value.globalRow;
        for (size_t column=0;column<value.columns.size();++column)
            out << ' ' << value.columns[column] << ':' << value.values[column];
        out << " rhs " << matrix.rhs[row] << " initial " << matrix.initialGuess[row] << '\n';
    }
}
void recordResult(const LinearAlgebra::SolveResult& result) {
    auto& out=turbulenceEvidence();if(!out.is_open()) return;
    out << "solve " << result.iterations << ' ' << result.relativeResidual;
    for(double value:result.solution) out << ' ' << value;
    out << '\n';
}
}


void PhaseEquationAssembler::attachTurbulence(
        Turbulence::EquationSystem* turbulence) {
    turbulence_ = turbulence;
    turbulenceSolvers_.clear();
    workspace_.turbulenceOldTime.clear();
    if (!turbulence_) return;
    applyTurbulenceBoundary();
    turbulence_->prepare(system_);
    turbulence_->validate(system_,"initialization");
    if (!turbulence_->hasTransportEquations()) return;
    workspace_.turbulenceDiagonal.setupLike(system_.geometry(),"turbulenceDiagonal");
    for (auto& state : turbulence_->states()) {
        for (const auto* equation :
             turbulence_->transportEquations(state)) {
            TurbulenceTimeLevel old{state.phaseIndex,&equation->variable,{}};
            old.previousConserved.setupLike(system_.geometry(),"previous."+equation->variable.name());
            const auto& mass=system_.phases().at(state.phaseIndex).primary.phaseMass.values();
            for(size_t cell=0;cell<mass.size();++cell)
                old.previousConserved.values()[cell]=mass[cell]*equation->variable.values()[cell];
            workspace_.turbulenceOldTime.push_back(std::move(old));
            turbulenceSolvers_.push_back(
                std::make_unique<LinearAlgebra::SolverSession>(
                    config_.linear.turbulence));
        }
    }
}

void PhaseEquationAssembler::applyTurbulenceBoundary() {
    if (!turbulence_ || !turbulence_->hasTransportEquations()) return;
    const auto& config=turbulence_->config();
    for (auto& state : turbulence_->states()) {
        Boundary::applyNodeScalarBoundary(
            system_.geometry(), config.scalars.kBoundary,
            state.kineticEnergy.variable);
        ScalarField* second = nullptr;
        const std::vector<BCSetting<double>>* secondBoundary = nullptr;
        if (config.model == FDM::TurbulenceModelKind::kEpsilon) {
            second = &state.dissipation.variable;
            secondBoundary = &config.scalars.epsilonBoundary;
        } else {
            second = &state.specificDissipation.variable;
            secondBoundary = &config.scalars.omegaBoundary;
        }
        Boundary::applyNodeScalarBoundary(
            system_.geometry(), *secondBoundary, *second);
    }
}

void PhaseEquationAssembler::resetTurbulenceDiagnostics() {
    turbulenceIterations_ = 0;
    turbulenceResidual_ = 0.0;
}

LinearAlgebra::ReuseStatistics
PhaseEquationAssembler::turbulenceReuseStatistics() const {
    LinearAlgebra::ReuseStatistics total;
    for (const auto& solver : turbulenceSolvers_) {
        const auto& value = solver->statistics();
        total.structureRebuilds += value.structureRebuilds;
        total.coefficientUpdates += value.coefficientUpdates;
        total.rhsUpdates += value.rhsUpdates;
        total.preconditionerRefreshes +=
            value.preconditionerRefreshes;
        total.solves += value.solves;
    }
    return total;
}

void PhaseEquationAssembler::beginTurbulenceStep(std::uint64_t step) {
    if(turbulenceStep_) throw std::runtime_error("Eulerian turbulence has an uncommitted physical step.");
    turbulenceStep_=step;coefficientEpoch_.reset();solvedTurbulenceOuter_.reset();
}
void PhaseEquationAssembler::publishTurbulenceCoefficients(std::uint64_t step,int outer) {
    if(turbulenceStep_!=step || outer<0)
        throw std::runtime_error("Wrong Eulerian turbulence coefficient physical epoch.");
    coefficientEpoch_={{step,outer}};
}
void PhaseEquationAssembler::commitTimeLevel(std::uint64_t step) {
    if(turbulenceStep_!=step || (turbulence_ && turbulence_->hasTransportEquations() && !solvedTurbulenceOuter_))
        throw std::runtime_error("Missing or duplicate Eulerian physical commit.");
    workspace_.commitTimeLevel(system_);
    turbulenceStep_.reset();coefficientEpoch_.reset();solvedTurbulenceOuter_.reset();
}
void PhaseEquationAssembler::solveTurbulence(double timeStep,std::uint64_t step,int outer) {
    if (!turbulence_ || !turbulence_->hasTransportEquations()) return;
    if(turbulenceStep_!=step || coefficientEpoch_!=std::make_pair(step,outer)
        || solvedTurbulenceOuter_==outer)
        throw std::runtime_error("Eulerian turbulence requires freshly published frozen coefficients for this physical step/outer; duplicate transport is invalid.");
    const Field& field = system_.geometry();
    auto& diagonal=workspace_.turbulenceDiagonal;
    size_t solverIndex = 0;

    for (auto& phaseState : turbulence_->states()) {
        const size_t phase = phaseState.phaseIndex;
        auto solveEquation = [&](
                Turbulence::TransportEquationState& equation) {
            const auto& old=workspace_.turbulenceOldTime.at(solverIndex);
            if (old.phaseIndex!=phase || old.physical!=&equation.variable || old.previousConserved.empty()
                || old.physical->values().data()==old.previousConserved.values().data())
                throw std::runtime_error("Eulerian turbulence old-time target/phase mismatch.");
            transport_.assemble(field,system_.phases()[phase].primary.phaseMass,
                equation.diffusivity,workspace_.faceFlux[phase].mass,timeStep,
                system_.config().eulerianEulerian.axisymmetric,
                system_.config().eulerianEulerian.radialCoordinate,
                &diagonal,&equation.implicitSink);
            const auto& matrix=transport_.withRightHandSide(
                equation.variable,old.previousConserved,equation.explicitSource);
            recordField("target",equation.variable);
            recordField("diffusivity",equation.diffusivity);
            recordField("source",equation.explicitSource);
            recordField("sink",equation.implicitSink);
            recordMatrix(rowMap_,matrix,old.previousConserved,diagonal);
            LinearAlgebra::SolveResult result;
            try {
                result =
                    turbulenceSolvers_.at(solverIndex)->solve(matrix);
            } catch (const std::exception& error) {
                throw std::runtime_error(
                    "Eulerian turbulence solve failed for '"
                    + equation.variable.name() + "': " + error.what());
            }
            recordResult(result);
            ++solverIndex;
            turbulenceIterations_ += result.iterations;
            turbulenceResidual_ = std::max(
                turbulenceResidual_, result.relativeResidual);
            for (size_t row = 0; row < rowMap_.localCells.size(); ++row) {
                equation.variable.values()
                    [(size_t)rowMap_.localCells[row]] =
                        result.solution[row];
            }
        };
        for (auto* equation :
             turbulence_->transportEquations(phaseState)) {
            solveEquation(*equation);
        }
    }

    solvedTurbulenceOuter_=outer;
}

void PhaseEquationAssembler::refreshTurbulenceClosure() {
    turbulence_->prepare(system_);
    for(auto& state:turbulence_->states()) {
        for(auto* equation:turbulence_->transportEquations(state)) recordField("published",equation->variable);
        recordField("mut",state.eddyViscosity);
    }
}

} // namespace SF::EulerianEulerian
