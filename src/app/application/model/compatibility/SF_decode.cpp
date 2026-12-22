/// @file SF_decode.cpp
/// @brief 按现有顺序驱动 native 配置解码。

#include "SF_compatibility.h"
#include "private/SF_decodeTools.h"
#include "core/interfaces/SF_log.h"
#include "private/SF_casePath.h"
#include <filesystem>

namespace SF {
using namespace IOPrivate;

void CaseAdapter::decodeNativeSections() {
    decodeRuntimeSection();
    decodeOutputSection();
    decodeAlgorithmSection();
    // 模型的 presence 由 typed section 的 has* 决定，不再由磁盘文件名探测
    // 是否存在决定。顺序保持：模型先于数值块，数值块先于 field。
    decodeTurbulenceSection();
    decodeThermoDynamicsSection();
    decodeIBMSection();
    // Source models are decoded once, after registered field boundary contributions.
    // wallHeat boundary settings 由 field 解码阶段收集，必须延后处理。

    decodeNumericsSection();
    decodeParallelSection();

    if (!caseConfig_.createMesh) decodeFields();
}

std::optional<CaseConfig> CaseAdapter::decodeNativeCase() {
    broadcast("Loading case: ", caseFilePath_);
    caseConfig_ = {};
    // 每个语义块覆盖这份 typed 基线；解码过程完全不读 parser 全局暂存值。
    caseConfig_.solver = FDM::defaultSolverConfig();

    // sections 已按角色整理。这里保持各配置消费者的解码顺序。
    decodeNativeSections();

    if (caseConfig_.createMesh) {
        // mesh generator 是 mesh.yaml 声明的格式适配器，不是 case 目录约定。
        if (!meshParameters_) {
            broadcast("Error: ",
                      "Missing mesh generator in mesh/mesh.yaml");
            return std::nullopt;
        }
    } else {
        for (const std::string& meshFile : meshFiles_) {
            const std::string meshPath = resolveCaseFile(caseDir_, meshFile);
            if (!fileExists(meshPath)) {
                broadcast("Error: ",
                          "Missing Sonic Fluid mesh file: " + meshPath);
                return std::nullopt;
            }
        }
    }

    if (!caseConfig_.createMesh) {
        decodeSourceSettings();
    }

    // VTK writer 保存独立快照，输出期间不再查询 parser 全局状态。
    densityOutputBC_ = caseConfig_.solver.boundaries.density;
    velocityOutputBC_ = caseConfig_.solver.boundaries.velocity;
    pressureOutputBC_ = caseConfig_.solver.boundaries.pressure;
    ibmOutputEnabled_ = caseConfig_.solver.ibm.enabled;

    // 保留现有输出路径准备与 ResultWriter 配置顺序。
    if (outputDir_.empty()) outputDir_ = "result";
    std::string fullOut = caseDir_ + "/" + outputDir_;
    std::filesystem::create_directories(fullOut);
    broadcast("Output dir: ", fullOut);

    buildCaseConfig();

    return caseConfig_;
}

} // namespace SF
