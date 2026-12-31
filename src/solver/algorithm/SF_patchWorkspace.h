/// @file SF_patchWorkspace.h
/// @brief 一个 density-based patch 在一次算法生命周期内使用的临时数值工作区。
///
/// @par 接口约定
/// 流场仍由物理状态持有，阶段快照、面数组或残差属于求解工作区。发布的阶段通量只对相应 patch、stage 和代次有效。

#pragma once

#include "core/field/SF_field.h"
#include "core/flux/SF_flux.h"
#include "core/interfaces/SF_observer.h"
#include "core/residual/SF_residual.h"
#include "solver/algorithm/SF_stageFlux.h"
#include "solver/discretization/convection/SF_facePlan.h"
#include "solver/discretization/convection/SF_positivity.h"

#include <cstddef>

namespace SF::SolverAlgorithm {

/// @brief 不拥有物理 state 的 patch-local residual/face-flux scratch storage。
///
/// `SingleFluidStepper` 以 `StateBundle::patches` 的同一索引拥有此对象。
/// 它不进入 Field、StateBundle 或 ExecutionRuntime；后两者仅在同步阶段借用
/// 其中的具体 storage。
struct PatchWorkspace {
    PatchWorkspace()=default;
    PatchWorkspace(const PatchWorkspace&)=delete;
    PatchWorkspace& operator=(const PatchWorkspace&)=delete;
    PatchWorkspace(PatchWorkspace&& other) noexcept
        : faceFlux(std::move(other.faceFlux)),
          residual(std::move(other.residual)),
          facePlan(std::move(other.facePlan)),
          positivity(std::move(other.positivity)),
          selection(std::move(other.selection)) {
        other.massFlux->invalidate();
    }
    PatchWorkspace& operator=(PatchWorkspace&& other) noexcept {
        if (this != &other) {
            massFlux->invalidate();
            other.massFlux->invalidate();
            faceFlux = std::move(other.faceFlux);
            residual = std::move(other.residual);
            facePlan = std::move(other.facePlan);
            positivity = std::move(other.positivity);
            selection = std::move(other.selection);
        }
        return *this;
    }
    FluxField faceFlux; ///< 阶段内先写对流候选，再扣黏性面通量。完成 COPY 后的密度分量由标量只读借用。
    Residual residual;
    Flux::FacePlan facePlan;
    Flux::PositivityFactors positivity; ///< 仅启用凸限制时在阶段求值中填充。
    std::vector<FDM::FaceSelectionCount> selection; ///< 中心候选选择次数，由本次阶段对流求值覆盖。
    std::shared_ptr<StageFluxPublication> massFlux=std::make_shared<StageFluxPublication>();

    void ensureFor(const Field& field) {
        const auto faceCount = static_cast<std::size_t>(3)
            * static_cast<std::size_t>(field.TotalSize());
        if (faceFlux.faceCount() != faceCount
            || faceFlux.variableCount() != field.NVar()) {
            massFlux->invalidate();
            faceFlux.setup(faceCount, field.NVar());
        }
        if (!residual.isCompatibleWith(
                field.MX(), field.MY(), field.MZ(), field.NVar())) {
            residual.setup(field.MX(), field.MY(), field.MZ(), field.NVar());
        }
    }

    void clear() {
        massFlux->invalidate();
        faceFlux.clear();
        residual.clear();
        positivity.fluxTheta.clear();
        positivity.stateTheta.clear();
        selection.clear();
    }
};

} // namespace SF::SolverAlgorithm
