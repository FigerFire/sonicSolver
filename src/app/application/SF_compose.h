/// @file
/// @brief 把 case 配置与物理模板组合成供编译和解释使用的 ResolvedSimulationSystem。

#pragma once

#include "solver/system/SF_resolvedSimulationSystem.h"

namespace SF {
struct CaseConfig;

namespace Application {
/// @brief 汇集内置关系、启用模型和用户声明，返回检查与求解共用的系统描述。
System::ResolvedSimulationSystem composeSystem(
    const CaseConfig& config, System::PhysicsTemplateKind physics);
}
}
