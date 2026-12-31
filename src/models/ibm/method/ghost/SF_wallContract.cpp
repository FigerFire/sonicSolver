/// @file SF_wallContract.cpp
/// @brief 为 Ghost 壁闭合声明所需状态、样本发布方式和相容定律。

#include "SF_wallContract.h"
#include "core/config/SF_config.h"
#include "core/state/SF_distributedField.h"
#include "core/system/SF_systemContribution.h"
#include "models/ibm/SF_immersedMathematics.h"

namespace SF::IBM::GhostIBM {
using namespace SF::System;
namespace Mathematics = SystemContribution::Mathematics;

void declareBoundary(System::SystemContribution& system,
                     const FDM::ImmersedAlgorithmDescriptor& immersed,
                     const FDM::SolverConfig& config) {
    FDM::validateGhostBoundary(config.ibm, "models/IBM.yaml");
    const bool sided=config.ibm.boundaryReconstruction.usesViscousCompatibility();
    system.addBoundaryClosure({"immersed.ghost","ibm.boundary",{"conservative","geometry","classification"},
        {sided ? "conservative.ghost.samples" : "conservative.ghost"},true,
        {BoundaryStep::Physical, BoundaryStep::Halo, BoundaryStep::Reconstruct},{}});
    auto& boundary=system.boundaryClosures.back();
    if (!sided) boundary.order.insert(boundary.order.end(),{BoundaryStep::Publish,BoundaryStep::ReplicaHalo});
    boundary.capabilities={"velocity.immersed"};
    using Publication=BoundaryClosureContract::Publication;
    boundary.publication=sided ? Publication::ImmersedSamples : Publication::ImmersedGhost;
    const bool mechanical=sided && !config.ibm.wallTemperature;
    if(mechanical) {
        if(config.turbulence.enabled && config.turbulence.family!=FDM::TurbulenceFamily::DNS)
            throw std::invalid_argument("Immersed U,p samples lack turbulent stress treatment");
        boundary.reads={"U(Physical/Working)","p(Current)","geometry","classification"};
        boundary.writes={"velocity.ghost.samples","pressure.ghost.samples","blocked.faces"};
    } else boundary.packedState=PackedBoundaryState{"conservative",sided ? 0 : 5};
    if(sided) {
        auto& wall=boundary.viscousWall.emplace();
        wall.method=config.ibm.boundaryReconstruction.viscousWall(config.ibm.wallTemperature);
        if(!mechanical) {
            wall.mu=config.thermophysical?config.thermophysical->dynamicViscosity:config.numerics.dynamicViscosity;
            boundary.reads.insert(boundary.reads.end(),{"mu","conductivity"});
        }
    }
    if (immersed.wallClosure==FDM::ImmersedWallClosure::StationaryNoSlip) {
        if (config.turbulence.enabled && config.turbulence.model!=FDM::TurbulenceModelKind::kOmegaSST
            && config.turbulence.family!=FDM::TurbulenceFamily::DNS)
            throw std::runtime_error("stationaryNoSlipAdiabatic turbulence port currently implements only SST.");
        if(boundary.packedState) {
            boundary.packedState->stationaryStageReady=true;
            boundary.packedState->requiredDiffusion=sided
                ? FDM::ViscousScheme::Central6 : FDM::ViscousScheme::Central2;
            boundary.boundCapabilities={{"meanflow.boundary.immersed.viscous","momentum","rhoU","immersed.ghost"}};
        }
        StateSymbol distance;distance.id="immersed.wallDistance";distance.name="immersed wall distance";
        distance.role=StateRole::Derived;distance.evaluation=StateEvaluation::Lazy;
        auto producer=std::make_shared<StateProducer>();producer->id="geometry.immersedWallDistance";
        static const Math::OperatorRule wallDistance{"Field.geometry.wallDistance",[](const auto& a){
            if(!a.empty())throw std::runtime_error("Wall distance projects the bound geometry owner");
            return Mathematics::signature("immersed.wallDistance");
        }};
        producer->expression=FormulaExpr::op(wallDistance,{});
        producer->bind=[](Field& field,const auto&,State::DistributedFieldView& view)->std::function<void()> {
            view.read=[&field](int cell,int) {
                int i=0,j=0,k=0;field.getIJK(cell,i,j,k);return field.wallDistance(i,j,k);
            };
            return {};
        };
        distance.producer=std::move(producer);
        distance.storageKey="geometry.wallDistance";distance.initializationRequired=distance.boundaryRequired=distance.restartEligible=false;
        distance.origin={OriginKind::Model,"immersed.ghost"};
        distance.signature=Mathematics::signature(distance.id);system.addState(std::move(distance));
    }
}
} // namespace SF::IBM::GhostIBM
