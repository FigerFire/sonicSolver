/// @file SF_mrfConfig.cpp
/// @brief 读取旋转区域与参考系参数。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"

namespace SF {
using namespace IOPrivate;
using P = Model::Parameters;

void CaseAdapter::decodeMRFSection() {
    if (!sections_.hasMrf) return;
    const std::string context = "models/MRF.yaml";
    const P* text = &sections_.mrf;
    if(!modelEnabled(text,{"MRF","rotate"}))return;

    {
        auto parseRotateBlock = [&](const P* block,
                                    const std::string& fallbackZone) {
            if (!block) return;
            RotatingSetting rotate;
            rotate.zone = fallbackZone.empty() ? "all" : fallbackZone;
            std::string value = jsonValueAfterKey(block, "zone");
            if (value.empty()) value = jsonValueAfterKey(block, "set");
            if (!value.empty()) rotate.zone = valueUnquote(value);
            Vector3 vec;
            value = jsonValueAfterKey(block, "center");
            if (valueVectorValue(value, &vec)) rotate.center = vec;
            value = jsonValueAfterKey(block, "axis");
            if (valueVectorValue(value, &vec)) rotate.axis = normalize(vec);
            value = jsonValueAfterKey(block, "omega");
            if (value.empty()) value = jsonValueAfterKey(block, "speed");
            if (!value.empty()) rotate.omega = valueDoubleValue(value, rotate.omega);
            value = jsonValueAfterKey(block, "velocity");
            if (valueVectorValue(value, &vec)) {
                rotate.velocity = vec;
                rotate.hasVelocity = true;
            }
            caseConfig_.solver.sources.rotating.push_back(rotate);
        };

        const P* block = jsonBlockAfterKey(text, "MRF");
        if (!block) block = jsonBlockAfterKey(text, "rotate");
        if (block) parseRotateBlock(block, "all");
        const P* zones = jsonBlockAfterKey(text, "zones");
        for (const auto& [zone, zoneBlock] : jsonChildBlocks(zones)) {
            parseRotateBlock(zoneBlock, zone);
        }
        if(caseConfig_.solver.sources.rotating.empty())throw std::runtime_error("Enabled MRF model requires MRF/rotate or zones parameters.");
        return;
    }
}

} // namespace SF
