#pragma once

/// @file SF_workspace.h
/// @brief Eulerian 求解临时量与每相 canonical face flux。
///
/// @par 接口约定
/// 旧物理时间层与上一轮迭代值分别使用。固定时间求解中只能从同一步基值构造候选值；松弛使用上一迭代值。

#include "SF_phaseSystem.h"

#include <cstddef>
#include <vector>

namespace SF::EulerianEulerian {

/// @brief 每相唯一面通量；volume 和 mass 使用相同 canonical face 索引。
struct PhaseFaceFlux {
    std::vector<double> volume;
    std::vector<double> mass;

    void setupLike(const Field& field);
    static size_t index(const Field& field, int direction,
                        int i, int j, int k);
};

/// @brief 一个输运目标的固定物理旧时间层；physical 只借用模型的原数组。
struct TurbulenceTimeLevel {
    size_t phaseIndex;
    const ScalarField* physical;
    ScalarField previousConserved;
};

/// @brief 求解器临时量；不进入 Physics::PhaseSystem 的物理主状态。
struct PhaseSolverWorkspace {
    std::vector<Physics::PhaseSystems::PhaseVectorField> predictedVelocity;
    std::vector<Physics::PhaseSystems::PhaseVectorField> previousVelocity;
    std::vector<ScalarField> previousPhaseMass;
    std::vector<Physics::PhaseSystems::PhaseVectorField> previousMomentum;
    std::vector<ScalarField> previousPhaseEnthalpy;
    std::vector<ScalarField> momentumDiagonal;
    std::vector<PhaseFaceFlux> faceFlux;
    std::vector<TurbulenceTimeLevel> turbulenceOldTime;
    ScalarField turbulenceDiagonal;
    ScalarField pressureCorrection;
    ScalarField previousPressure;

    void setupLike(const Physics::PhaseSystems::PhaseSystem& system);
    void commitTimeLevel(const Physics::PhaseSystems::PhaseSystem& system);
};

} // namespace SF::EulerianEulerian
