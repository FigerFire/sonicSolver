#pragma once

/// @file SF_hypre.h
/// @brief HYPRE IJ/ParCSR 后端入口。
///
/// @par 接口约定
/// 区分求解器会话的结构、当前矩阵系数和每次右端项。重用后端对象时保持其使用的布局有效，结构变更须显式处理。

#include "solver/linearAlgebra/SF_linearAlgebra.h"

#include <memory>

namespace SF::LinearAlgebra {

/// @brief 本 binary 是否链接了真实 HYPRE ParCSR 后端。
///
/// 由两个互斥实现回答（真实后端 / 未链接占位实现），因此它反映的是
/// 二进制组成，而不是 case 或编译期假设。
bool hypreBackendLinked();

/// @brief HYPRE IJ/ParCSR 会话；实现重建、更新、求解三阶段生命周期。
class HypreSolverSession {
public:
    explicit HypreSolverSession(FDM::LinearSolverConfig config);
    ~HypreSolverSession();
    HypreSolverSession(HypreSolverSession&&) noexcept;
    HypreSolverSession& operator=(HypreSolverSession&&) noexcept;
    HypreSolverSession(const HypreSolverSession&) = delete;
    HypreSolverSession& operator=(const HypreSolverSession&) = delete;

    /// @brief 按各进程共同需要更新矩阵。初始残差已达标的求解不发布上传代次。
    /// @param[in] revision 仅在固定结构且与已上传系数同代时允许只更新向量。
    /// @param[in] preparationError 本地映射、输入校验或缩放异常。非空时不读未完成的行，所有分区一致退出。
    SolveResult solve(const SparseSystem& system, MatrixRevision revision = {},
                      std::exception_ptr preparationError = {});
    void invalidateStructure();
    const ReuseStatistics& statistics() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace SF::LinearAlgebra
