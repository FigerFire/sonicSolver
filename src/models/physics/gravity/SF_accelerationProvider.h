#pragma once

/// @file SF_accelerationProvider.h
/// @brief Gravity-owned numerical term registrations.

#include "core/system/SF_sourceProvider.h"

namespace SF::Physics::Gravity {

/// @brief 由模型参数构造守恒源项与速度加速度注册项。全域加速度 [m/s²] 编译为常量，分区项保留逐点读取。
std::vector<System::SourceTermProviderDescriptor> termProviders(
    const std::vector<ZoneVectorSetting>& settings);

} // namespace SF::Physics::Gravity
