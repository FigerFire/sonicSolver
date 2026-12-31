#pragma once

/// @file SF_methodSetup.h
/// @brief 根据单一 method 选择完成 Ghost 方法装配。

#include "SF_field.h"
#include "SF_ibmConfig.h"
#include "SF_immersedSystem.h"
#include "geoProcessing/SF_STLGeometry.h"
#include "method/ghost/SF_weightBuilder.h"
#include "method/ghost/SF_viscousStencil.h"
#include <memory>


namespace SF::IBM::Common {

FDM::ImmersedAlgorithmDescriptor setupMethod(
    Field& field,
    const GeoProcessing::STLGeometry& geometry,
    const IBMRuntimeConfig& config,
    double stlSeconds,
    GhostIBM::WeightBuilder& ghostWeights,
    std::unique_ptr<GhostIBM::ViscousStencil>& stencil);

} // namespace SF::IBM::Common
