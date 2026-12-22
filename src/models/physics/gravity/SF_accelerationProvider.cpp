/// @file SF_accelerationProvider.cpp
/// @brief 将重力加速度转换为动量和能量方程可装配的贡献。

#include "SF_accelerationProvider.h"

#include "models/physics/mrf/SF_rotation.h"
#include "SF_gravity.h"
#include "methods/numerics/structured/SF_iteration.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace SF::Physics::Gravity {
namespace {

bool matches(const System::TermMatchContext& context,const char* unknown) {
    return context.expression.kind()==System::FormulaExpr::Kind::Operator
        && context.expression.operation()==Math::Op::Source
        && context.expression.arguments().size()==1
        && context.expression.arguments().front().name()==(context.output=="rhoE"?"gravityWork":"gravity")
        && context.output==unknown;
}

} // namespace

std::vector<System::SourceTermProviderDescriptor> termProviders(
        const std::vector<ZoneVectorSetting>& settings) {
    const auto conservative=[&](bool work) {
        return System::SourceTermProviderDescriptor{work?"source.gravity.work":"source.gravity.conservative",
            [work](const auto& context) { return matches(context,work?"rhoE":"rhoU"); },
            FDM::builtInSourceRecipe(FDM::SourceKind::Gravity),{},
            "models.physics.gravity",
            [settings,work] {
                if (settings.empty()) throw std::runtime_error(
                    "Gravity source is enabled but no acceleration setting was loaded.");
                return System::ConservativeSourceKernel{
                    [settings,work](Field& field,Residual& residual) {
                        Math::forFluidInterior(field,[&](int i,int j,int k) {
                            for (const auto& setting:settings) {
                                const auto& zone=setting.zone;
                                if (zone.empty() || zone=="all" || zone=="All"
                                    || zone=="ALL"
                                    || Source::MRF::appliesToZone(
                                        field,zone,i,j,k))
                                    Source::Gravity::addTranslation(
                                        field,residual,i,j,k,setting.value,work);
                            }
                        });
                    }};
            }};
    };
    return {conservative(false),conservative(true),
        {"source.gravity.primitive",
            [](const auto& context) { return matches(context,"U"); },
            FDM::builtInSourceRecipe(FDM::SourceKind::Gravity),
            [settings]() -> System::CompiledAcceleration {
                if (settings.empty()) throw std::runtime_error(
                    "Gravity source is enabled but no acceleration setting was loaded.");
                if(std::all_of(settings.begin(),settings.end(),[](const auto& entry) {
                    return entry.zone.empty() || entry.zone=="all";
                })) {
                    Vector3 uniform;
                    for(const auto& entry:settings) uniform=uniform+entry.value;
                    if(!std::isfinite(uniform.x) || !std::isfinite(uniform.y) || !std::isfinite(uniform.z))
                        throw std::invalid_argument("Nonfinite uniform gravitational acceleration");
                    return System::CompiledAcceleration(uniform);
                }
                return System::PrimitiveMomentumSource{
                    [settings](const Field& geometry,int i,int j,int k,
                               const Vector3&) {
                        Vector3 acceleration;
                        for (const auto& setting:settings)
                            if (Source::MRF::appliesToZone(
                                    geometry,setting.zone,i,j,k))
                                acceleration=acceleration+setting.value;
                        return acceleration;
                    }};
            },"models.physics.gravity"}
    };
}

} // namespace SF::Physics::Gravity
