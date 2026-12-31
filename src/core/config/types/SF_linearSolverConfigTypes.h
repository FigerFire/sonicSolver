#pragma once
/// @file SF_linearSolverConfigTypes.h
/// @brief 大型稀疏线性求解后端的强类型配置值对象。

#include <cstdint>
#include <cmath>
#include <stdexcept>
#include <string>

namespace SF::FDM {
/// @brief 大型稀疏系统后端。
enum class LinearBackend { Hypre, EigenSimplicialLDLT, Native };
/// @brief Krylov 方法，按后端校验实际可用组合。
enum class KrylovMethod { FlexGMRES, PCG };
/// @brief 预条件器族。Jacobi 使用本次矩阵的正对角。
enum class LinearPreconditioner { BoomerAMG, ILU, KKTBlockSchur, Jacobi };
/// @brief 送入线性后端前的显式代数平衡方式。
enum class LinearEquilibration { None, RowMax };
/// @brief 标量解的存储和分发精度。补偿模式要求下游按同一行接收高低两部分。
enum class SolutionPrecision { Double, Compensated };

/// @brief 单个方程族的大型线性求解配置。
struct LinearSolverConfig {
    LinearBackend backend = LinearBackend::Hypre;
    KrylovMethod method = KrylovMethod::FlexGMRES;
    LinearPreconditioner preconditioner = LinearPreconditioner::BoomerAMG;
    LinearEquilibration equilibration = LinearEquilibration::None;
    int maxIterations = 500;
    int krylovDimension = 50;
    double relativeTolerance = 1.0e-8;
    double absoluteTolerance = 1.0e-12;
    int structureRebuildInterval = 0;
    int preconditionerRefreshInterval = 10;
    int iluType = 0;
    int iluLevelOfFill = 0;
    /// @brief BoomerAMG 显式参数；也用于 KKT Schur 压力子块。
    int amgCoarsenType = 10;
    int amgRelaxType = 6;
    int amgSweeps = 1;
    int amgMaxLevels = 25;
    double amgStrongThreshold = 0.25;
    /// @brief 串行稠密约束 Schur 的容量限制，超限必须报错。
    int schurDenseLimit = 256;
    SolutionPrecision solutionPrecision = SolutionPrecision::Double;
    int schurPartitions = 1; ///< 实体图的固定块数。1 为整体分解，更多块用对称 Schur 消元，与进程数无关。
    int refinementSteps = 0; ///< 稀疏直接法固定求精次数。零表示普通回代及原矩阵残差验收。
};

/// @brief 校验线性求解配置，不允许无效容差或隐式算法替换。
///
/// 这是 typed 值对象的自校验，只依赖本文件声明的枚举与字段，因此属于 core，
/// 不属于 application 解析层。
/// @param config 待校验的线性求解配置。
/// @param context 诊断上下文（方程族名）。
inline void validateLinearSolverConfig(const LinearSolverConfig& config,
                                       const std::string& context) {
    if (config.backend == LinearBackend::EigenSimplicialLDLT) {
        if (config.schurPartitions < 1)
            throw std::invalid_argument(context + ": simplicialLDLT schurPartitions must be a positive integer.");
        if (config.solutionPrecision == SolutionPrecision::Compensated && config.refinementSteps < 1)
            throw std::invalid_argument(context + ": compensated solutionPrecision requires refinementSteps >= 1.");
        if (config.refinementSteps < 0)
            throw std::invalid_argument(context + ": simplicialLDLT refinementSteps must be nonnegative.");
        if (config.equilibration != LinearEquilibration::None
            || !std::isfinite(config.relativeTolerance) || config.relativeTolerance <= 0.
            || !std::isfinite(config.absoluteTolerance) || config.absoluteTolerance < 0.)
            throw std::invalid_argument(context +
                ": simplicialLDLT needs an unscaled SPD matrix, positive relative and nonnegative absolute tolerance.");
        return;
    }
    if (config.schurPartitions != 1)
        throw std::invalid_argument(context + ": schurPartitions requires the sparse direct solver.");
    if (config.backend != LinearBackend::Native && config.solutionPrecision != SolutionPrecision::Double)
        throw std::invalid_argument(context + ": compensated solutions require simplicialLDLT or native PCG.");
    if (config.refinementSteps != 0)
        throw std::invalid_argument(context + ": refinementSteps requires the sparse direct backend.");
    if (config.maxIterations <= 0 || config.krylovDimension <= 0
        || !std::isfinite(config.relativeTolerance)
        || config.relativeTolerance <= 0.0
        || !std::isfinite(config.absoluteTolerance)
        || config.absoluteTolerance < 0.0
        || config.structureRebuildInterval < 0
        || config.preconditionerRefreshInterval < 0
        || config.iluLevelOfFill < 0
        || config.amgSweeps <= 0 || config.amgMaxLevels <= 0
        || config.amgCoarsenType < 0 || config.amgRelaxType < 0
        || !std::isfinite(config.amgStrongThreshold)
        || config.amgStrongThreshold <= 0 || config.amgStrongThreshold > 1
        || config.schurDenseLimit <= 0) {
        throw std::invalid_argument(
            context + ": invalid Krylov iteration/tolerance controls.");
    }
    if (config.backend == LinearBackend::Native) {
        if (config.method != KrylovMethod::PCG || config.preconditioner != LinearPreconditioner::Jacobi
            || config.equilibration != LinearEquilibration::None)
            throw std::invalid_argument(context + ": native PCG needs a symmetric unscaled SPD system and Jacobi.");
        if (config.structureRebuildInterval != 0 || config.preconditionerRefreshInterval != 1)
            throw std::invalid_argument(context + ": native PCG refreshes Jacobi on changed values and the graph on invalidation.");
        return;
    }
    if (config.preconditioner == LinearPreconditioner::Jacobi)
        throw std::invalid_argument(context + ": Jacobi requires the native PCG backend.");
    if (config.method == KrylovMethod::PCG
        && config.preconditioner != LinearPreconditioner::BoomerAMG) {
        throw std::invalid_argument(
            context
            + ": PCG requires the symmetric boomerAMG preconditioner.");
    }
    if (config.method == KrylovMethod::PCG
        && config.equilibration != LinearEquilibration::None) {
        throw std::invalid_argument(
            context
            + ": rowMax scaling is not symmetric; use flexGMRES.");
    }
    if (config.preconditioner == LinearPreconditioner::ILU
        && config.iluType != 0 && config.iluType != 1
        && config.iluType != 10 && config.iluType != 11
        && config.iluType != 20 && config.iluType != 21
        && config.iluType != 30 && config.iluType != 31
        && config.iluType != 40 && config.iluType != 41
        && config.iluType != 50) {
        throw std::invalid_argument(
            context + ": unsupported HYPRE ILU type.");
    }
}
} // namespace SF::FDM
