/// @file SF_equationModelOps.cpp
/// @brief 为已选择的湍流模型提供输运和闭合计算操作。

#include "SF_equationModelOps.h"

#include "core/mesh/SF_meshBoundaryGeometry.h"
#include "core/mesh/SF_dimension.h"
#include "methods/numerics/structured/SF_vectorCalculus.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace SF::Turbulence::ModelOps {

bool isPhysical(const Field& geometry, int i, int j, int k) {
    return StructuredMesh::BoundaryGeometry::isPhysicalPoint(geometry, i, j, k);
}

double strainSquared(
        const Field& geometry,
        const Physics::PhaseSystems::PhaseState& phase,
        int i, int j, int k) {
    const SymmTensor3 strain = Math::symm(CENTRAL2::grad(
        geometry, phase.primitive.velocity, i, j, k));
    return 2.0 * Math::doubleDot(strain, strain);
}

double vorticityMagnitude(
        const Field& geometry,
        const Physics::PhaseSystems::PhaseState& phase,
        int i, int j, int k) {
    return norm(Math::curl(CENTRAL2::grad(
        geometry, phase.primitive.velocity, i, j, k)));
}

double filterWidth(
        const Field& geometry,
        int i, int j, int k,
        double scale) {
    if (!std::isfinite(scale) || scale <= 0.0) {
        throw std::runtime_error(
            "Smagorinsky filterScale must be finite and positive.");
    }
    double product = 1.0;
    int dimensions = 0;
    for (int axis = 0; axis < 3; ++axis) {
        if (!Math::isDirectionActiveIndex(axis)) continue;
        int di=0,dj=0,dk=0;
        if (axis==0) di=1;
        else if (axis==1) dj=1;
        else dk=1;
        const int lo = geometry.NG();
        const int coordinate = axis==0 ? i : (axis==1 ? j : k);
        const int count = axis==0 ? geometry.NX()
            : (axis==1 ? geometry.NY() : geometry.NZ());
        if (coordinate == lo+count-1) {
            di=-di; dj=-dj; dk=-dk;
        }
        const double dx=geometry.X(i+di,j+dj,k+dk)-geometry.X(i,j,k);
        const double dy=geometry.Y(i+di,j+dj,k+dk)-geometry.Y(i,j,k);
        const double dz=geometry.Z(i+di,j+dj,k+dk)-geometry.Z(i,j,k);
        const double spacing=std::sqrt(dx*dx+dy*dy+dz*dz);
        if (!std::isfinite(spacing) || spacing <= 0.0) {
            throw std::runtime_error(
                "Smagorinsky found invalid active-direction spacing.");
        }
        product *= spacing;
        ++dimensions;
    }
    if (dimensions == 0) {
        throw std::runtime_error(
            "Smagorinsky requires at least one active direction.");
    }
    return scale*std::pow(product,1.0/(double)dimensions);
}

void clearEquationCell(
        TransportEquationState& equation,
        int cell) {
    if (equation.variable.empty()) return;
    equation.diffusivity.values()[(size_t)cell]=0.0;
    equation.explicitSource.values()[(size_t)cell]=0.0;
    equation.implicitSink.values()[(size_t)cell]=0.0;
}

void requirePositiveState(
        const std::string& model,
        const std::string& phase,
        const std::string& secondName,
        double density,
        double phaseMass,
        double kineticEnergy,
        double secondVariable,
        double kineticEnergyFloor,
        double secondFloor,
        int i, int j, int k) {
    if (std::isfinite(density) && density>0.0
        && std::isfinite(phaseMass) && phaseMass>0.0
        && std::isfinite(kineticEnergy)
        && kineticEnergy>=kineticEnergyFloor
        && std::isfinite(secondVariable)
        && secondVariable>=secondFloor) {
        return;
    }
    throw std::runtime_error(
        model+" received invalid state for phase '"+phase+"' at ("
        +std::to_string(i)+","+std::to_string(j)+","+std::to_string(k)
        +"): rho="+std::to_string(density)
        +", phaseMass="+std::to_string(phaseMass)
        +", k="+std::to_string(kineticEnergy)
        +", "+secondName+"="+std::to_string(secondVariable)+".");
}



} // namespace SF::Turbulence::ModelOps
