#pragma once
/// @file SF_sourceContribution.h
/// @brief 物理源对已有 WHAT 平衡式的贡献与校验。

#include "core/config/SF_configTypes.h"
#include "core/system/SF_systemContribution.h"

namespace SF::Physics::SourceContribution {
/// @brief 读取已选方程的受源角色，在 system 登记 RHS 贡献。不启动装配或推进。
void contribute(System::SystemContribution& system,const FDM::SourceConfig& config,
                const System::EquationRegistry& equations);
/// @brief 在组合及数学变换后核对启用的源、正向加法位置与唯一性，缺项或冲突直接拒绝。
void validate(const FDM::SourceConfig& config,const System::EquationRegistry& equations);
} // namespace SF::Physics::SourceContribution
