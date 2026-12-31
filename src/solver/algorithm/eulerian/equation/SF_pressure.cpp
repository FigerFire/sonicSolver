/// @file SF_pressure.cpp
/// @brief 双欧拉共享压力方程及所有相压力贡献的装配。

#include "solver/algorithm/eulerian/equation/SF_equations.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace SF::EulerianEulerian {
namespace {

struct FaceGeometry {
    int lowerI = 0, lowerJ = 0, lowerK = 0;
    int upperI = 0, upperJ = 0, upperK = 0;
    int lowerCell = -1, upperCell = -1;
    double spacing = 0.0;
    double metricNorm = 0.0;
    std::array<double, 3> area{0.0, 0.0, 0.0};
    std::array<double, 3> normal{0.0, 0.0, 0.0};
};

FaceGeometry faceGeometry(const Field& field, int axis,
                          int lowerI, int lowerJ, int lowerK,
                          bool axisymmetric, int radialCoordinate) {
    FaceGeometry face;
    face.lowerI = lowerI;
    face.lowerJ = lowerJ;
    face.lowerK = lowerK;
    int di = 0, dj = 0, dk = 0;
    Ops::offset(axis, 1, di, dj, dk);
    face.upperI = lowerI + di;
    face.upperJ = lowerJ + dj;
    face.upperK = lowerK + dk;
    face.lowerCell = field.getIdx(lowerI, lowerJ, lowerK);
    face.upperCell = field.getIdx(
        face.upperI, face.upperJ, face.upperK);
    face.spacing = Ops::spacing(
        field, lowerI, lowerJ, lowerK,
        face.upperI, face.upperJ, face.upperK);
    face.area = Ops::faceCofactor(
        field, axis, lowerI, lowerJ, lowerK,
        axisymmetric, radialCoordinate);
    for (int component = 0; component < 3; ++component) {
        const double lowerCoordinate = component == 0
            ? field.X(lowerI, lowerJ, lowerK)
            : component == 1 ? field.Y(lowerI, lowerJ, lowerK)
                             : field.Z(lowerI, lowerJ, lowerK);
        const double upperCoordinate = component == 0
            ? field.X(face.upperI, face.upperJ, face.upperK)
            : component == 1 ? field.Y(face.upperI, face.upperJ, face.upperK)
                             : field.Z(face.upperI, face.upperJ, face.upperK);
        face.normal[(size_t)component] =
            (upperCoordinate - lowerCoordinate) / face.spacing;
        face.metricNorm += face.area[(size_t)component]
                         * face.area[(size_t)component];
    }
    face.metricNorm = std::sqrt(face.metricNorm);
    if (!std::isfinite(face.metricNorm) || face.metricNorm <= 0.0) {
        throw std::runtime_error(
            "Eulerian face metric is degenerate.");
    }
    return face;
}

double pointResponse(double alpha,double diagonal) {
    if (!std::isfinite(diagonal) || diagonal<=0.0)
        throw std::runtime_error("Rhie-Chow interpolation found invalid momentum diagonal.");
    return alpha*alpha/diagonal;
}

double faceResponse(double lower,double upper) {
    const double response=0.5*(lower+upper);
    if (!std::isfinite(response) || response<=0.0)
        throw std::runtime_error("Rhie-Chow pressure response is invalid.");
    return response;
}

} // namespace

void PhaseEquationAssembler::buildMomentumInterpolatedFlux() {
    const Field& field = system_.geometry();
    const ScalarField& pressure = system_.sharedPressure();
    const auto& geometry = system_.config().eulerianEulerian;
    if (pressureResponseReady_)
        throw std::logic_error("Cannot replace phase flux before pressure correction is consumed.");
    for (auto& flux : workspace_.faceFlux) {
        std::fill(flux.volume.begin(), flux.volume.end(), 0.0);
        std::fill(flux.mass.begin(), flux.mass.end(), 0.0);
    }
    // 几何和共享压力插值只依赖面，所有相在此处共用同一方向与同一压力版本。
    preparePressureGradient(true);
    for (const auto& address:ownedFaces_) {
        int i,j,k;field.getIJK(address.lower,i,j,k);
        const FaceGeometry face=faceGeometry(field,address.axis,i,j,k,
            geometry.axisymmetric,geometry.radialCoordinate);
        const size_t index=PhaseFaceFlux::index(field,address.axis,i,j,k);
        const double directGradient =
            (pressure.values()[(size_t)face.upperCell]
             - pressure.values()[(size_t)face.lowerCell]) / face.spacing;
        double interpolatedGradient = directGradient;
        if (address.interpolate) {
            const auto& lowerGradient=workspace_.pressureGradient[face.lowerCell];
            const auto& upperGradient=workspace_.pressureGradient[face.upperCell];
            interpolatedGradient = 0.0;
            for (int component = 0; component < 3; ++component) {
                interpolatedGradient += 0.5
                    * (lowerGradient[(size_t)component]
                       + upperGradient[(size_t)component])
                    * face.normal[(size_t)component];
            }
        }
        for (size_t phaseIndex=0;phaseIndex<system_.phases().size();++phaseIndex) {
            const auto& phase=system_.phases()[phaseIndex];
            auto& flux=workspace_.faceFlux[phaseIndex];
            const double alpha = 0.5
                * (phase.primitive.alpha.values()[(size_t)face.lowerCell]
                   + phase.primitive.alpha.values()[(size_t)face.upperCell]);
            const double density = 0.5
                * (phase.primitive.density.values()[(size_t)face.lowerCell]
                   + phase.primitive.density.values()[(size_t)face.upperCell]);
            double velocityFlux = 0.0;
            for (int component = 0; component < 3; ++component) {
                const double velocity = 0.5
                    * (phase.primitive.velocity[(size_t)component]
                           .values()[(size_t)face.lowerCell]
                       + phase.primitive.velocity[(size_t)component]
                           .values()[(size_t)face.upperCell]);
                velocityFlux += velocity * face.area[(size_t)component];
            }
            const auto& diagonal=workspace_.momentumDiagonal[phaseIndex].values();
            const auto& fraction=phase.primitive.alpha.values();
            const double response=faceResponse(
                pointResponse(fraction[face.lowerCell],diagonal[face.lowerCell]),
                pointResponse(fraction[face.upperCell],diagonal[face.upperCell]));
            const double volumeFlux = alpha * velocityFlux
                - response * (directGradient - interpolatedGradient)
                    * face.metricNorm;
            if (!std::isfinite(volumeFlux)
                || !std::isfinite(density) || density <= 0.0) {
                throw std::runtime_error(
                    "Rhie-Chow interpolation produced invalid phase flux.");
            }
            flux.volume[index] = volumeFlux;
            flux.mass[index] = density * volumeFlux;
        }
    }
}

LinearAlgebra::SolveResult
PhaseEquationAssembler::solvePressureCorrection() {
    const Field& field = system_.geometry();
    const auto& geometry = system_.config().eulerianEulerian;
    if (rowMap_.total<=0 || pressureResponseReady_)
        throw std::logic_error("Eulerian pressure solve needs bound rows and a consumed previous correction.");
    // 恢复相状态会重算可压缩相密度及参考相体积分数。矩阵和面修正必须读同一次线性化。
    for (size_t phase=0;phase<system_.phases().size();++phase) {
        const auto& primitive=system_.phases()[phase].primitive;
        const auto& diagonal=workspace_.momentumDiagonal[phase].values();
        auto& points=workspace_.pressurePoints[phase];
        for (std::size_t cell=0;cell<points.size();++cell)
            points[cell]={pointResponse(primitive.alpha.values()[cell],diagonal[cell]),
                          primitive.density.values()[cell]};
    }
    auto& matrix=pressureMatrix_;
    // 同一列序下逐项比较，不假设 α、动量对角或可压缩性在不同校正之间不变。
    bool changed=pressureMatrixRevision_==0;
    const auto update=[&](double& current,double value) {
        if(current!=value){current=value;changed=true;}
    };
    for (std::size_t index=0;index<rowMap_.localCells.size();++index) {
        const int cell=rowMap_.localCells[index];
        if (cell==localReferenceCell_) continue;
        int i,j,k;field.getIJK(cell,i,j,k);
        const double inverseVolume=Ops::inverseCellVolume(
            field,i,j,k,geometry.axisymmetric,geometry.radialCoordinate);
        auto& row=matrix.rows[index];
        std::size_t column=0;
        double diagonal = 0.0;
        for (int axis = 0; axis < 3; ++axis) {
            if (!Math::isDirectionActiveIndex(axis)) continue;
            for (int sign : {-1, 1}) {
                int di = 0, dj = 0, dk = 0;
                Ops::offset(axis, sign, di, dj, dk);
                const int ni = i + di, nj = j + dj, nk = k + dk;
                const int lowerI = sign > 0 ? i : ni;
                const int lowerJ = sign > 0 ? j : nj;
                const int lowerK = sign > 0 ? k : nk;
                const FaceGeometry face = faceGeometry(
                    field, axis, lowerI, lowerJ, lowerK,
                    geometry.axisymmetric, geometry.radialCoordinate);
                double response = 0.0;
                for (const auto& points:workspace_.pressurePoints)
                    response+=faceResponse(points[face.lowerCell].response,points[face.upperCell].response);
                const double coefficient=inverseVolume*response*face.metricNorm/face.spacing;
                if (!std::isfinite(coefficient) || coefficient <= 0.0) {
                    throw std::runtime_error(
                        "Eulerian pressure coefficient is invalid.");
                }
                diagonal += coefficient;
                const int neighbour = field.getIdx(ni, nj, nk);
                if (rowMap_.global[neighbour]>=0) update(row.values.at(column++),-coefficient);
            }
        }
        if(column+1!=row.values.size())
            throw std::logic_error("Eulerian pressure row topology changed after binding.");
        double mixtureDivergence = 0.0;
        for (const auto& flux : workspace_.faceFlux) {
            mixtureDivergence += Ops::faceDivergence(
                field, flux.volume, i, j, k,
                geometry.axisymmetric, geometry.radialCoordinate);
        }
        double volumeSource=0.0,compressibility=0.0;
        for (size_t phase=0;phase<system_.phases().size();++phase)
            volumeSource+=system_.sources().mass[phase].values()[cell]
                         /workspace_.pressurePoints[phase][cell].density;
        for (size_t phase:pressureDensityPhases_)
            compressibility+=system_.phases()[phase].primitive.alpha.values()[cell]
                            /system_.sharedPressure().values()[cell];
        const double pressureHistory = compressibility
            * (system_.sharedPressure().values()[(size_t)cell]
               - workspace_.previousPressure.values()[(size_t)cell])
            / currentTimeStep_;
        diagonal += compressibility / currentTimeStep_;
        update(row.values.back(),diagonal);
        matrix.rhs[index]=volumeSource-mixtureDivergence-pressureHistory;
    }
    if (changed)++pressureMatrixRevision_;
    auto result=pressureSolver_.solve(matrix,pressureMatrixRevision_);
    pressureResponseReady_=true;
    return result;
}

void PhaseEquationAssembler::setPressureCorrection(
        const std::vector<double>& correction) {
    if (correction.size() != rowMap_.localCells.size()) {
        throw std::runtime_error(
            "Pressure correction does not match local matrix rows.");
    }
    std::fill(workspace_.pressureCorrection.values().begin(),
              workspace_.pressureCorrection.values().end(), 0.0);
    for (size_t row = 0; row < correction.size(); ++row) {
        workspace_.pressureCorrection.values()
            [(size_t)rowMap_.localCells[row]] = correction[row];
    }
}

void PhaseEquationAssembler::correctAllPhases() {
    const Field& field = system_.geometry();
    const ScalarField& correction = workspace_.pressureCorrection;
    for (int cell : rowMap_.localCells) {
        int i = 0, j = 0, k = 0;
        field.getIJK(cell, i, j, k);
        const auto gradient = Ops::gradient(field, correction, i, j, k);
        for (size_t phase = 0; phase < system_.phases().size(); ++phase) {
            auto& state = system_.phases()[phase];
            const double alpha = state.primitive.alpha
                                     .values()[(size_t)cell];
            const double diagonal = workspace_.momentumDiagonal[phase]
                                        .values()[(size_t)cell];
            const double mass = state.primary.phaseMass
                                    .values()[(size_t)cell];
            for (int component = 0; component < 3; ++component) {
                const double velocity = state.primitive.velocity
                    [(size_t)component].values()[(size_t)cell]
                    - alpha / diagonal * gradient[(size_t)component];
                if (!std::isfinite(velocity)) {
                    throw std::runtime_error(
                        "Pressure correction produced invalid phase velocity.");
                }
                state.primary.momentum[(size_t)component]
                    .values()[(size_t)cell] = mass * velocity;
            }
        }
        const double pressure = system_.sharedPressure()
                                    .values()[(size_t)cell]
            + config_.pressureRelaxation
                * correction.values()[(size_t)cell];
        if (!std::isfinite(pressure) || pressure <= 0.0) {
            throw std::runtime_error(
                "Pressure correction produced non-positive pressure.");
        }
        system_.sharedPressure().values()[(size_t)cell] = pressure;
    }
    system_.recoverPrimitiveState();
}

void PhaseEquationAssembler::correctCanonicalFaceFlux() {
    const Field& field = system_.geometry();
    const ScalarField& correction = workspace_.pressureCorrection;
    const auto& geometry = system_.config().eulerianEulerian;
    if (!pressureResponseReady_)
        throw std::logic_error("Phase face correction needs the current unused pressure linearization.");
    for (const auto& address:ownedFaces_) {
        int i,j,k;field.getIJK(address.lower,i,j,k);
        const FaceGeometry face=faceGeometry(field,address.axis,i,j,k,
            geometry.axisymmetric,geometry.radialCoordinate);
        const size_t index=PhaseFaceFlux::index(field,address.axis,i,j,k);
        const double pressureGradient=
            (correction.values()[face.upperCell]-correction.values()[face.lowerCell])/face.spacing;
        for (size_t phase=0;phase<workspace_.faceFlux.size();++phase) {
            const auto& points=workspace_.pressurePoints[phase];
            const auto& lower=points[face.lowerCell];
            const auto& upper=points[face.upperCell];
            const double deltaFlux=faceResponse(lower.response,upper.response)*pressureGradient*face.metricNorm;
            const double density=0.5*(lower.density+upper.density);
            if(!std::isfinite(deltaFlux) || !std::isfinite(density) || density<=0.)
                throw std::runtime_error("Invalid phase pressure flux correction or frozen face density.");
            auto& flux=workspace_.faceFlux[phase];
            flux.volume[index]-=deltaFlux;
            flux.mass[index]-=density*deltaFlux;
        }
    }
    pressureResponseReady_=false;
}

} // namespace SF::EulerianEulerian
