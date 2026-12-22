/// @file SF_methodSetup.cpp
/// @brief IBM Ghost 方法装配实现。

#include "common/SF_methodSetup.h"

#include "common/SF_methodSelection.h"
#include "common/SF_setupLog.h"
#include "descriptor/SF_algorithmDescriptor.h"
#include "core/interfaces/SF_log.h"
#include <stdexcept>

namespace SF::IBM::Common {

FDM::ImmersedAlgorithmDescriptor setupMethod(
        Field& field,
        const GeoProcessing::STLGeometry& geometry,
        const IBMRuntimeConfig& config,
        double stlSeconds,
        GhostIBM::WeightBuilder& ghostWeights,
        std::unique_ptr<GhostIBM::ViscousStencil>& stencil) {
    if (config.boundaryReconstruction.usesViscousCompatibility()!=config.viscousWall.has_value())
        throw std::invalid_argument("Immersed wall recipe and geometry selection disagree");
    if (config.viscousWall) {
        broadcast("IBM wall closure: ","stationaryNoSlip (ViscousCompatibility, serial, fixed geometry)");
        const auto& shape=config.boundaryReconstruction;
        stencil=std::make_unique<GhostIBM::ViscousStencil>(field,geometry,*config.viscousWall,shape.surface,shape.seedLayers);
    } else {
        logGeometryDiagnostics(geometry);
        broadcast("IBM wall closure: ",config.wallClosure==FDM::ImmersedWallClosure::EulerSlip
            ?"eulerSlip (original Euler/ILW compatibility)"
            :config.boundaryReconstruction.motion.moving()?"prescribed rigid no-slip adiabatic (quadratic)":"stationaryNoSlipAdiabatic (constrained quadratic, serial, fixed geometry)");
        broadcast("IBM preprocessing: ", "start");
        ghostWeights.build(field, geometry, config);
        logGhostSetup(config, ghostWeights, stlSeconds);
    }
    auto descriptor=Descriptor::ghostCell();
    descriptor.wallClosure=config.wallClosure;
    if(config.viscousWall) descriptor.wallTemperature=config.viscousWall->thermal;
    return descriptor;
}

} // namespace SF::IBM::Common
