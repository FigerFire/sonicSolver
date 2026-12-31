#pragma once

/// @file SF_vtkUtils.h
/// @brief VTK writer translation units shared private helpers.
///
/// @par 接口约定
/// 输出路径、字段描述和可读数据由写出端接收，分片文件与集合索引保留同一步的信息。写出仅采样当前状态。

#include "SF_resultWriter.h"

#include <algorithm>

namespace SF::IOPrivate {
inline std::string xmlEscape(const std::string& input) {
    std::string output;
    for(char c:input) {
        if(c=='&')output+="&amp;";else if(c=='<')output+="&lt;";
        else if(c=='>')output+="&gt;";else if(c=='"')output+="&quot;";
        else output+=c;
    }
    return output;
}


inline std::string fileNameOnly(const std::string& path) {
    const std::size_t pos = path.find_last_of("/\\");
    return pos == std::string::npos ? path : path.substr(pos + 1);
}

inline std::string outputPrefix(
        const std::string& jobName,
        const std::string& caseName) {
    return jobName.empty() ? caseName : jobName;
}

inline bool hasTemperatureBoundaryScalar(
        const std::vector<ResultWriter::ScalarField>& extraScalars) {
    return std::any_of(
        extraScalars.begin(), extraScalars.end(),
        [](const ResultWriter::ScalarField& scalar) {
            return scalar.writesTemperatureBoundaryId;
        });
}

/// @brief 结构和分片输出共用同一图例。新端面只追加，以保留普通边界原有编号。
inline std::vector<std::string> boundaryZoneNames(const ResultWriterConfig& config, bool includeTemperature) {
    std::vector<std::string> names;
    const auto append=[&](const std::string& name) {
        if (std::find(names.begin(),names.end(),name)==names.end()) names.push_back(name);
    };
    for (const auto& bc : config.densityBoundary) append(bc.name);
    for (const auto& bc : config.velocityBoundary) append(bc.name);
    for (const auto& bc : config.pressureBoundary) append(bc.name);
    if (includeTemperature)
        for (const auto& bc : config.temperatureBoundary) append(bc.name);
    for (const auto& name : config.prescribedStateBoundaries) append(name);
    return names;
}

/// @brief 依写入权标记三组点集。给定整态的端面在与对称、empty 相交时拥有物理点。
template<class Mark>
void markFlowBoundaryIds(const ResultWriterConfig& config, const Mark& mark,
                         std::vector<int>& density, std::vector<int>& velocity, std::vector<int>& pressure) {
    for (const auto& bc : config.densityBoundary) mark(density,bc.name);
    for (const auto& bc : config.velocityBoundary) mark(velocity,bc.name);
    for (const auto& bc : config.pressureBoundary) mark(pressure,bc.name);
    for (const auto& name : config.prescribedStateBoundaries) {
        mark(density,name);
        mark(velocity,name);
        mark(pressure,name);
    }
}

} // namespace SF::IOPrivate
