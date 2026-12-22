#pragma once

/// @file SF_pressureProviderBinding.h
/// @brief 从已编译的压力操作、边界和数值输入绑定对应的压力工作区。

#include "solver/algorithm/pressure/SF_pressureOperators.h"
#include "solver/algorithm/pressureBased/SF_corrector.h"
#include "solver/system/SF_runtimeRequirements.h"

#include <memory>

namespace SF::SolverAlgorithm {

struct PressureProviderBinding {
    std::unique_ptr<Pressure::PressureOperators> constant;
    std::unique_ptr<PressureBased::Corrector> conservative;
};

/// @brief 返回由求解操作持有的工作区。编译系统及速度响应所需的面端口均由调用方保活。
PressureProviderBinding bindPressureProvider(const System::Program& program,FaceFluxExecution* faces);

} // namespace SF::SolverAlgorithm
