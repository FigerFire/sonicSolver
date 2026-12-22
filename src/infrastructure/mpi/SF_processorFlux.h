#pragma once

/// @file SF_processorFlux.h
/// @brief processor interface 上唯一守恒数值通量的装配能力。
///
/// @par 接口约定
/// 共享面的通量只有一个数值身份。组装时按分区映射传递给相邻块，不能独立计算两份再平均。

#include "SF_haloExchange.h"

namespace SF::Parallel {

class ProcessorFlux {
public:
    explicit ProcessorFlux(HaloExchange* halo = nullptr) : halo_(halo) {}
    void attach(HaloExchange* halo) { halo_ = halo; }

    void assemble(std::vector<MeshBlockField>& blocks,
                  const std::vector<FluxField*>& fluxes,
                  const std::vector<Residual*>& residuals) const {
        if (halo_) halo_->assembleCanonicalInterfaceFluxes(blocks, fluxes, residuals);
    }

private:
    HaloExchange* halo_ = nullptr;
};

} // namespace SF::Parallel
