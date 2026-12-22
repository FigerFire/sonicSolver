/// @file SF_IBM.cpp
/// @brief IBM 薄 facade 的生命周期和端口转发实现。

#include "SF_IBM.h"

#include "common/SF_capabilityConfig.h"
#include "common/SF_geometrySetup.h"
#include "common/SF_methodSelection.h"
#include "common/SF_methodSetup.h"
#include "common/SF_stageTime.h"

#include <stdexcept>

namespace SF::IBM {

bool IB::setup(Field& field,
               const std::string& caseDir,
               const std::vector<std::string>& stlFiles,
               const IBMRuntimeConfig& config) {
    active_ = false;
    stencil_.reset();
    geometryTime_=0.;
    publishDistance_={};
    config_ = config;
    wallField_ = &field;
    selection_ = {};
    capabilities_ = {};
    descriptor_ = {};
    fluidPorts_.clear();
    if (config_.wallClosure==FDM::ImmersedWallClosure::StationaryNoSlip
        && (config_.method!=FDM::IBMMethod::Ghost || config_.usesEulerILW()))
        throw std::runtime_error("stationaryNoSlipAdiabatic requires Ghost and explicit Euler ILW disablement.");
    if (stlFiles.empty()) return false;

    const Common::GeometrySetup geometry =
        Common::loadGeometry(geometry_, stlFiles, caseDir);
    if (!geometry.loaded) return false;
    if(field.periodic.axis>=0) {
        const int g=field.NG();
        const double lower[]={field.X(g,g,g),field.Y(g,g,g),field.Z(g,g,g)};
        geometry_.extendPeriod(field.periodic.axis,lower[field.periodic.axis],field.periodic.length);
    }

    selection_ = Common::selectMethod(config_);
    fluidPorts_ = selection_.fluidPorts;
    capabilities_ = Common::configureCapabilities(selection_);
    descriptor_ = Common::setupMethod(
        field, geometry_, config_, geometry.loadSeconds,
        ghostWeights_,stencil_);
    active_ = true;
    return true;
}

bool IB::usesGhostCells() const {
    return active_ && config_.method == FDM::IBMMethod::Ghost;
}

bool IB::visible(int reader,int target) const {
    if (!usesGhostCells() || !wallField_ || reader<0 || reader>=wallField_->TotalSize() ||
        target<0 || target>=wallField_->TotalSize() || reader==target)
        throw std::invalid_argument("Invalid Ghost visibility segment");
    if (stencil_) return stencil_->visible(reader,target);
    const auto& field=*wallField_;
    const auto pose=config_.boundaryReconstruction.motion.at(geometryTime_);
    const auto reference=[&](int id) {
        int i,j,k;
        field.getIJK(id,i,j,k);
        const auto x=pose.reference({field.X(i,j,k),field.Y(i,j,k),field.Z(i,j,k)});
        return GeoProcessing::Point{x.x,x.y,x.z};
    };
    return geometry_.visible(reference(reader),reference(target));
}

const FDM::ImmersedMethodSelection& IB::methodSelection() const {
    return selection_;
}

const FDM::ImmersedMethodCapabilities& IB::capabilities() const {
    return capabilities_;
}

const FDM::ImmersedAlgorithmDescriptor& IB::algorithmDescriptor() const {
    return descriptor_;
}

const std::vector<FDM::ImmersedFluidPort>& IB::fluidPorts() const {
    return fluidPorts_;
}

bool IB::commitGeometry(Field& field,double time) {
    const auto& choice=config_.boundaryReconstruction;
    if (!choice.stepGeometry || !choice.motion.moving() || time==geometryTime_) return false;
    if (&field!=wallField_) throw std::runtime_error("Moving wall patch mismatch");
    ghostWeights_.build(field,geometry_,config_,time,false,true,geometryTime_);
    if(publishDistance_) publishDistance_(field);
    geometryTime_=time;
    return ghostWeights_.classificationChanged();
}

void IB::applyGhostCells(Field& field, double time, double dt) {
    if (!usesGhostCells()) return;
    if (config_.wallClosure==FDM::ImmersedWallClosure::StationaryNoSlip && wallField_!=&field)
        throw std::runtime_error("Viscous immersed wall is bound to a different physical patch.");
    Common::validateStageTime(time, dt);
    const auto& motion=config_.boundaryReconstruction.motion;
    if (!config_.boundaryReconstruction.stepGeometry && motion.moving() && time!=geometryTime_) {
        ghostWeights_.build(field,geometry_,config_,time,true,false,geometryTime_);
        if(publishDistance_) publishDistance_(field);
        geometryTime_=time;
        broadcast("IBM pose time (s): ",time);
    }
    if (stencil_) stencil_->publish();
    else ghostCell_.apply(field, ghostWeights_, config_,motion.at(geometryTime_));
}

void IB::applySST(const Field& field,double laminarMu,std::vector<double>& k,
        std::vector<double>& omega,std::vector<double>& muT) const {
    if (stencil_) throw std::runtime_error("SST wall data are unavailable for ViscousCompatibility.");
    if (!usesGhostCells() || config_.wallClosure!=FDM::ImmersedWallClosure::StationaryNoSlip)
        throw std::runtime_error("SST requires the bound stationary no-slip immersed wall.");
    if (wallField_!=&field) throw std::runtime_error("SST immersed wall is bound to a different physical patch.");
    GhostIBM::applySSTWall(field,ghostWeights_.viscousPlans(),laminarMu,k,omega,muT);
}

} // namespace SF::IBM
