/// @file SF_sources.cpp
/// @brief 汇集注册源项与字段边界提供的热输入。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include "app/application/model/SF_configParser.h"
#include <algorithm>

namespace SF {
using namespace IOPrivate;

void CaseAdapter::decodeSourceSettings() {
    auto& sources=caseConfig_.solver.sources;
    sources.gravity.clear();sources.rotating.clear();
    sources.wallHeat=wallHeatBoundarySettings_;
    const auto requested = FDM::parseSourceKinds(
        optionText(optionBlock(&sections_.numerics, "sources"), "default"));
    const auto selected = [&](FDM::SourceKind kind) {
        return std::find(requested.begin(), requested.end(), kind) != requested.end();
    };
    if (selected(FDM::SourceKind::Gravity) && !sections_.hasGravity)
        throw std::runtime_error("Selected gravity source lacks a registered gravity model.");
    if (selected(FDM::SourceKind::MRF) && !sections_.hasMrf)
        throw std::runtime_error("Selected MRF source lacks a registered MRF model.");
    if(sections_.hasGravity)decodeGravitySection();
    if(sections_.hasMrf)decodeMRFSection();
    if(sections_.hasWallHeat)decodeWallHeatSection();
    for(std::size_t i=wallHeatBoundarySettings_.size();i<sources.wallHeat.size();++i)
        for(const auto& boundary:wallHeatBoundarySettings_)
            if(boundary.patch==sources.wallHeat[i].patch)
                throw std::runtime_error(boundary.patch+": wall heat supplied by both the field boundary and the wall heat model");
    if(selected(FDM::SourceKind::WallHeat) && !sections_.hasWallHeat
        && sources.wallHeat.empty())
        throw std::runtime_error("Selected wallHeat source lacks a registered model or active wall boundary.");
    // 活动列表由已解码的数据决定，直接保存枚举。
    sources.enabled.clear();
    if (!sources.gravity.empty()) sources.enabled.push_back(FDM::SourceKind::Gravity);
    if (!sources.rotating.empty()) sources.enabled.push_back(FDM::SourceKind::MRF);
    if (!sources.wallHeat.empty()) sources.enabled.push_back(FDM::SourceKind::WallHeat);
}

} // namespace SF
