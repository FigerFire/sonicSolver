#pragma once

/// @file SF_runtimeConfig.h
/// @brief 将 case 数据与冻结的边界选择转换为 mesh/IBM 初始化输入。
///
/// 本文件不执行 solver、不选择 runner，也不生成日志或输出字段。

#include "SF_config.h"
#include "SF_meshConfig.h"
#include "SF_ibmConfig.h"
#include "SF_caseConfig.h"

namespace SF::System { struct ResolvedSimulationSystem; }

namespace SF::Application::Runtime {

/// @param[in] exterior 求解时使用已编译的外边界。仅建网格时由输入直接提供。
/// @param[in] requiredHaloWidth 已汇总空间算子与边界需求的最小层数。
MeshRuntimeConfig makeMeshRuntimeConfig(
    const CaseConfig& caseConfig,
    const FDM::BoundaryConfig& exterior,
    int requiredHaloWidth);
/// @brief 从已编译的系统取模板宽度和浸入闭合。返回自持的初始化快照，不借用 case 生命周期。
IBM::IBMRuntimeConfig makeIBMRuntimeConfig(
    const FDM::SolverConfig& solverConfig,
    const System::ResolvedSimulationSystem& system);

} // namespace SF::Application::Runtime
