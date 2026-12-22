/// @file SF_methodSelection.cpp
/// @brief IBM 正交方法选择实现。

#include "common/SF_methodSelection.h"

namespace SF::IBM::Common {

FDM::ImmersedMethodSelection selectMethod(
        const IBMRuntimeConfig& config) {
    FDM::ImmersedMethodSelection selection;
    selection.method = config.method;
    if (config.method == FDM::IBMMethod::Ghost) {
        selection.support = FDM::IBMConstraintSupport::Surface;
        selection.representation = FDM::IBMRepresentation::SharpJump;
        selection.enforcement = FDM::IBMEnforcement::GhostCell;
        selection.solid = FDM::IBMSolidModel::Prescribed;
        selection.fluidPorts.push_back(
            {"momentum", "energy", -1, true, true});
        return selection;
    }

    throw std::runtime_error("Only Ghost IBM is supported.");
}
} // namespace SF::IBM::Common
