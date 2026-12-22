/// @file SF_saturationProperties.cpp
/// @brief 从饱和性质及当前相状态计算质量传递贡献。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.07.07-----------*/

#include "SF_phaseChange.h"

#include <stdexcept>

namespace SF {
namespace Physics {
namespace PhaseChange {

void addSaturationPropertyRates(const ModelContext& ctx,
                                std::vector<double>& mdot) {
    (void)ctx;
    (void)mdot;
    throw std::runtime_error(
        "SaturationProperties is a property closure, not a standalone "
        "mass-transfer source.");
}

} // namespace PhaseChange
} // namespace Physics
} // namespace SF
