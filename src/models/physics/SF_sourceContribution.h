#pragma once

/// @file SF_sourceContribution.h
/// @brief Physical source models contribute terms to existing equations.

#include "core/config/SF_configTypes.h"

#include "core/system/SF_systemContribution.h"

#include <string_view>

namespace SF::Physics::SourceContribution {

/// @brief 源的单位属于具体目标等式，不能由全局主变量名字选择。
enum class Form { Acceleration, ForceDensity, EnergyDensity };
struct Target { std::string equation; Form form; std::string unknown; };
/// @brief 解析预制源角色与已选 predictor；由各目标左侧时间项判断源量纲。
std::vector<Target> targets(const System::EquationRegistry& equations,std::string_view predictor);
void contribute(System::SystemContribution& system,const FDM::SourceConfig& config,
                const std::vector<Target>& targets);

} // namespace SF::Physics::SourceContribution
