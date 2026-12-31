/// @file
/// @brief 将旋转参考系作用绑定为可供方程使用的源项。

#include "SF_frameProvider.h"

#include "SF_rotation.h"
#include "methods/numerics/structured/SF_iteration.h"

#include <algorithm>
#include <stdexcept>

namespace SF::Physics::MRF {
namespace {

struct CompiledRotation {
    std::string zone;
    Vector3 center;
    Vector3 omega;
    Vector3 frameVelocity;
};

std::vector<CompiledRotation> rotations(const std::vector<RotatingSetting>& settings) {
    if(settings.empty())throw std::runtime_error("MRF source is enabled but no rotating setting was loaded.");
    std::vector<CompiledRotation> result;
    result.reserve(settings.size());
    for(const auto& setting:settings)
        result.push_back({setting.zone,setting.center,Source::MRF::angularVelocity(setting),
            setting.hasVelocity?setting.velocity:Vector3()});
    return result;
}

bool selected(const Field& field,const std::string& zone,int i,int j,int k) {
    return zone.empty() || zone=="all" || zone=="All" || zone=="ALL"
        || Source::MRF::appliesToZone(field,zone,i,j,k);
}
} // namespace

std::vector<System::SourceTermProviderDescriptor> termProviders(
        const std::vector<RotatingSetting>& settings) {
    const auto conservative=[&](bool work) {
        return System::SourceTermProviderDescriptor{work?"source.mrf.work":"source.mrf.conservative",
            [work](const auto& context) {return work
                ?context.matchesSource(System::SourceBalance::TotalEnergy,"MRFWork","rhoE")
                :context.matchesSource(System::SourceBalance::Momentum,"MRF","rhoU");},
            FDM::builtInSourceRecipe(FDM::SourceKind::MRF),{},"models.physics.mrf",
            [settings,work] {
                return System::ConservativeSourceKernel{
                    [compiled=rotations(settings),work](Field& field,Residual& residual) {
                        Math::forFluidInterior(field,[&](int i,int j,int k) {
                            for(const auto& rotation:compiled)
                                if(selected(field,rotation.zone,i,j,k))
                                    Source::Rotating::addRotatingFrame(field,residual,i,j,k,rotation.center,
                                        rotation.omega,rotation.frameVelocity,work);
                        });
                    }};
            }};
    };
    return {conservative(false),conservative(true),
        {"source.mrf.primitive",
            [](const auto& c) {return c.matchesSource(System::SourceBalance::Velocity,"MRF","U");},
            FDM::builtInSourceRecipe(FDM::SourceKind::MRF),
            [settings] {
                return System::PrimitiveMomentumSource{
                    [compiled=rotations(settings)](const Field& geometry,int i,int j,int k,const Vector3& velocity) {
                        Vector3 acceleration;
                        const auto position=Source::MRF::cellPosition(geometry,i,j,k);
                        for(const auto& rotation:compiled)
                            if(selected(geometry,rotation.zone,i,j,k))
                                acceleration=acceleration+Source::Rotating::rotatingFrameAcceleration(
                                    position,velocity,rotation.center,rotation.omega,rotation.frameVelocity);
                        return acceleration;
                    }};
            },"models.physics.mrf"}
    };
}

} // namespace SF::Physics::MRF
