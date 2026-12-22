/// @file SF_wallHeatConfig.cpp
/// @brief 读取模型声明的壁面热输入。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include <cmath>
#include "private/SF_casePath.h"

namespace SF {
using namespace IOPrivate;
using P = Model::Parameters;

void CaseAdapter::decodeWallHeatSection() {
    if (!sections_.hasWallHeat) return;
    const std::string context = "models/wallHeat.yaml";
    const P* text = &sections_.wallHeat;
    if(!modelEnabled(text,{"wallHeatSource","wallHeat"}))return;

    const P* block = jsonBlockAfterKey(text, "wallHeatSource");
    if (!block) block = jsonBlockAfterKey(text, "wallHeat");
    if (!block) block = text;

    std::string value = jsonValueAfterKey(block, "enabled");
    if (value.empty()) value = jsonValueAfterKey(block, "enable");
    const bool enabled = valueBoolValue(value, true);
    if (!enabled) return;

    std::vector<WallHeatSetting>& wallHeatSettings =
        caseConfig_.solver.sources.wallHeat;
    const size_t before = wallHeatSettings.size();

    auto patchNames = [](const std::string& text,
                         const std::string& fallback) {
        std::vector<std::string> patches;
        if (!text.empty()) patches = valueWordList(text);
        if (patches.empty() && !fallback.empty()) patches.push_back(fallback);
        return patches;
    };

    auto parseHeatBlock = [&](const P* heatBlock,
                              const std::string& fallbackPatch) {
        if (!heatBlock) return;

        std::string local = jsonValueAfterKey(heatBlock, "enabled");
        if (local.empty()) local = jsonValueAfterKey(heatBlock, "enable");
        if (local.empty()) local = jsonValueAfterKey(heatBlock, "active");
        if (!valueBoolValue(local, true)) return;

        WallHeatSetting base;
        local = jsonValueAfterKey(heatBlock, "type");
        if (local.empty()) local = jsonValueAfterKey(heatBlock, "mode");
        if (!local.empty()) base.mode = valueUnquote(local);

        local = jsonValueAfterKey(heatBlock, "coupleEnergy");
        if (local.empty()) local = jsonValueAfterKey(heatBlock, "energyCoupling");
        if (!local.empty()) base.coupleEnergy = valueBoolValue(local, true);

        std::string heatFlux = jsonValueAfterKey(heatBlock, "q");
        if (heatFlux.empty()) heatFlux = jsonValueAfterKey(heatBlock, "heatFlux");
        if (heatFlux.empty()) heatFlux = jsonValueAfterKey(heatBlock, "value");
        if (heatFlux.empty()) {
            fatalCaseConfig("WallHeat block for patch '" + fallbackPatch
                            + "' must provide q or heatFlux.");
        }
        base.heatFlux = valueDoubleValue(heatFlux, base.heatFlux);

        std::string patchText = jsonValueAfterKey(heatBlock, "patch");
        if (patchText.empty()) patchText = jsonValueAfterKey(heatBlock, "patches");
        if (patchText.empty()) patchText = jsonValueAfterKey(heatBlock, "set");
        if (patchText.empty()) patchText = jsonValueAfterKey(heatBlock, "zone");
        const std::vector<std::string> patches =
            patchNames(patchText, fallbackPatch);
        if (patches.empty()) {
            fatalCaseConfig("WallHeat block must name patch/patches.");
        }

        for (const std::string& patch : patches) {
            WallHeatSetting setting = base;
            setting.patch = patch;
            wallHeatSettings.push_back(setting);
        }
    };

    if (!jsonValueAfterKey(block, "q").empty()
        || !jsonValueAfterKey(block, "heatFlux").empty()
        || !jsonValueAfterKey(block, "value").empty()) {
        parseHeatBlock(block, "");
    }

    const P* sources = jsonBlockAfterKey(block, "sources");
    for (const auto& [name, heatBlock] : jsonChildBlocks(sources)) {
        parseHeatBlock(heatBlock, name);
    }

    const P* patchesBlock = jsonBlockAfterKey(block, "patches");
    for (const auto& [patch, heatBlock] : jsonChildBlocks(patchesBlock)) {
        parseHeatBlock(heatBlock, patch);
    }

    const P* namedSources = jsonBlockAfterKey(text, "wallHeatSources");
    for (const auto& [name, heatBlock] : jsonChildBlocks(namedSources)) {
        parseHeatBlock(heatBlock, name);
    }

    if (wallHeatSettings.size() == before) {
        fatalCaseConfig("WallHeat source file is enabled but no source "
                        "settings were parsed: " + context);
    }
}

} // namespace SF
