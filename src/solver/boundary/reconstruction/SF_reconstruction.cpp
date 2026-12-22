/// @file SF_reconstruction.cpp
/// @brief 根据用户选择创建线性或 ILW 边界重建器。

#include "reconstruction/SF_reconstruction.h"

#include "reconstruction/ILW/SF_ILW.h"
#include "reconstruction/linear/SF_linear.h"

#include <stdexcept>

namespace SF::Boundary::Reconstruction {
void applyScalar(Field& field, int i, int j, int k,
                 int axis, int variable, double prescribedValue,
                 Law::Kind law, FDM::ExteriorReconstruction selection) {
    const bool taylor = selection.usesTaylor();
    switch (law) {
        case Law::Kind::NoSlip:
        case Law::Kind::Slip:
            throw std::runtime_error("slip/noSlip are velocity boundary laws; configure scalar/thermal boundaries independently.");
        case Law::Kind::FixedValue:
            if (taylor) ILW::setFixedValueScalar(
                field,i,j,k,prescribedValue,variable,selection.order,axis,selection.projectionCoefficient);
            else Algebraic::setFixedValueScalar(
                field,i,j,k,axis,prescribedValue,variable);
            return;
        case Law::Kind::ZeroGradient:
            if (taylor) ILW::setZeroGradientScalar(
                field,i,j,k,variable,selection.order,axis,selection.projectionCoefficient);
            else Algebraic::setZeroGradientScalar(
                field,i,j,k,axis,variable);
            return;
        case Law::Kind::Symmetry:
            if (taylor) ILW::setSymmetryScalar(
                field,i,j,k,variable,selection.order,axis,selection.projectionCoefficient);
            else Algebraic::setSymmetryScalar(
                field,i,j,k,axis,variable);
            return;
        case Law::Kind::Empty:
            if (taylor) ILW::setEmptyScalar(field,i,j,k,variable,axis);
            else Algebraic::setEmptyScalar(field,i,j,k,variable,axis);
            return;
    }
    throw std::runtime_error("Unknown scalar boundary law.");
}

void applyVector(Field& field, int i, int j, int k,
                 int axis, int variable, const Vector3& prescribedValue,
                 Law::Kind law, FDM::ExteriorReconstruction selection) {
    // Wall laws lower to the existing reconstruction-independent constraints.
    // They never select a time method, EOS, pressure law or thermal law.
    if (law == Law::Kind::NoSlip || law == Law::Kind::Slip) {
        const int momentum = field.hasStateModel()
            ? field.stateModel()->momentumIndex(0) : RU;
        if (variable != momentum)
            throw std::runtime_error("slip/noSlip require the velocity/momentum binding.");
        if (prescribedValue.x != 0. || prescribedValue.y != 0. || prescribedValue.z != 0.)
            throw std::runtime_error("slip/noSlip are stationary walls; use an explicit supported moving-wall law for nonzero velocity.");
        law = law == Law::Kind::NoSlip ? Law::Kind::FixedValue : Law::Kind::Symmetry;
    }
    const bool taylor = selection.usesTaylor();
    switch (law) {
        case Law::Kind::FixedValue:
            if (taylor) ILW::setFixedValueVector3(
                field,i,j,k,prescribedValue,variable,selection.order,axis,selection.projectionCoefficient);
            else Algebraic::setFixedValueVector3(
                field,i,j,k,axis,prescribedValue,variable);
            return;
        case Law::Kind::ZeroGradient:
            if (taylor) ILW::setZeroGradientVector3(
                field,i,j,k,variable,selection.order,axis,selection.projectionCoefficient);
            else Algebraic::setZeroGradientVector3(
                field,i,j,k,axis,variable);
            return;
        case Law::Kind::Symmetry:
            if (taylor) ILW::setSymmetryVector3(
                field,i,j,k,variable,selection.order,axis,selection.projectionCoefficient);
            else Algebraic::setSymmetryVector3(
                field,i,j,k,axis,variable);
            return;
        case Law::Kind::Empty:
            if (taylor) ILW::setEmptyVector3(field,i,j,k,variable,axis);
            else Algebraic::setEmptyVector3(field,i,j,k,variable,axis);
            return;
        case Law::Kind::NoSlip:
        case Law::Kind::Slip:
            break; // Resolved above; no independent numerical implementation.
    }
    throw std::runtime_error("Unknown vector boundary law.");
}

} // namespace SF::Boundary::Reconstruction
