/// @file SF_gravityConfig.cpp
/// @brief 读取重力及各区域的加速度。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include <cmath>

namespace SF {
using namespace IOPrivate;
using P = Model::Parameters;

void CaseAdapter::decodeGravitySection() {
    if (!sections_.hasGravity) return;
    const std::string context = "models/gravity.yaml";
    const P* text = &sections_.gravity;
    if(!modelEnabled(text,{"gravity"}))return;

    {
        const P* block = jsonBlockAfterKey(text, "gravity");
        if (!block) block = text;
        const auto acceleration=[&](const P* parameters) {
            if(parameters->contains("value") && parameters->contains("g"))
                throw std::runtime_error("Conflicting explicit gravity value/g selections.");
            if(parameters->contains("value"))return token(parameters->at("value"));
            if(parameters->contains("g"))return token(parameters->at("g"));
            return std::string();
        };
        std::string value=acceleration(block);
        Vector3 g;
        if (!value.empty()) {
            if(!valueVectorValue(value,&g) || !std::isfinite(g[0]) || !std::isfinite(g[1]) || !std::isfinite(g[2]))
                throw std::runtime_error("Invalid gravity acceleration vector.");
            ZoneVectorSetting setting;
            setting.zone = "all";
            setting.value = g;
            caseConfig_.solver.sources.gravity.push_back(setting);
        }
        for (const auto& [zone, zoneBlock] : jsonChildBlocks(block)) {
            value=acceleration(zoneBlock);
            if(!valueVectorValue(value,&g) || !std::isfinite(g[0]) || !std::isfinite(g[1]) || !std::isfinite(g[2]))
                throw std::runtime_error("Invalid gravity acceleration for zone: "+zone);
            ZoneVectorSetting setting;
            setting.zone = zone;
            setting.value = g;
            caseConfig_.solver.sources.gravity.push_back(setting);
        }
        if(caseConfig_.solver.sources.gravity.empty())throw std::runtime_error("Enabled gravity model requires a finite value/g vector or zone contributions.");
        return;
    }
}

} // namespace SF
