/// @file SF_couplingPreset.h
/// @brief 描述一次耦合预制选择及用于展开其过程的输入。

#pragma once

#include "core/system/SF_equationIR.h"
#include "core/config/types/SF_pressureConfigTypes.h"
#include <limits>
#include <stdexcept>

namespace SF::System {

/// @brief 一次 coupling preset 注册（来自 case 输入，不是运行时选择）。
struct CouplingPresetRequest {
    /// @brief 输入里的 preset 名字（SIMPLE/PISO/PIMPLE），只用于报告。
    std::string preset;
    FDM::PressureCouplingPreset presetKind = FDM::PressureCouplingPreset::PISO;
    int outerCorrectors = 1;
    int pressureCorrectors = 1;
    int nonOrthogonalCorrectors = 0;
    static constexpr int maxNonOrthogonalCorrectors=std::numeric_limits<int>::max()-1;
    double iterationTolerance=1.0e-2,continuityTolerance=1.0e-10;
    Provenance origin;

    /// @brief 展开前核对预制次数，含直接从 C++ 组合的声明。
    /// @return 每轮压力校正的求解次数，包含首次求解和声明的额外非正交校正。
    int pressurePassesPerCorrection() const {
        if(outerCorrectors<1 || pressureCorrectors<1)
            throw std::invalid_argument("Pressure HOW requires positive outer and pressure corrector counts.");
        if(nonOrthogonalCorrectors<0 || nonOrthogonalCorrectors>maxNonOrthogonalCorrectors)
            throw std::invalid_argument("nonOrthogonalCorrectors must be in [0, "
                +std::to_string(maxNonOrthogonalCorrectors)+"] to include the initial pressure solve.");
        return nonOrthogonalCorrectors+1;
    }
};

} // namespace SF::System
