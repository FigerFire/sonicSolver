/// @file
/// @brief 描述一次耦合预制选择及用于展开其过程的输入。

#pragma once

#include "core/system/SF_equationIR.h"
#include "core/config/types/SF_pressureConfigTypes.h"

namespace SF::System {

/// @brief 一次 coupling preset 注册（来自 case 输入，不是运行时选择）。
struct CouplingPresetRequest {
    /// @brief 输入里的 preset 名字（SIMPLE/PISO/PIMPLE），只用于报告。
    std::string preset;
    FDM::PressureCouplingPreset presetKind = FDM::PressureCouplingPreset::PISO;
    int outerCorrectors = 1;
    int pressureCorrectors = 1;
    int nonOrthogonalCorrectors = 0;
    double iterationTolerance=1.0e-2,continuityTolerance=1.0e-10;
    Provenance origin;
};

} // namespace SF::System
