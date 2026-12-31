#pragma once

/// @file SF_globalDofResidual.h
/// @brief GlobalDof 残差的 owner 汇总与副本广播。

#include "SF_communicationPlan.h"
#include "backend/SF_communicationBackend.h"
#include "core/residual/SF_residual.h"
#include "methods/math/discrete/SF_compensatedDot.h"

#include <array>
#include <cstddef>
#include <vector>

namespace SF {
struct MeshBlockField;
class Field;

namespace Parallel {

/// @brief 把各结构 patch 的积分残差汇总为唯一 GlobalDof 残差。
/// @details 由 HaloExchange 持有。每次配置期间拓扑、共享组顺序和体积分片须保持不变。
/// 体积分片随静态计划存于行持有者。每阶段发送局部强度，持有者补偿求和 ΣVᵢrᵢ 后除以 ΣVᵢ。
/// 复用通信布局与缓冲区，不保留 Field 或 Residual 指针。同一实例不得并发装配。
class GlobalDofResidualAssembler {
public:
    /// @brief 执行 `contributors -> owner sum -> owner broadcast`。
    /// @param[in,out] residuals 与 blocks 对应的残差工作区，用于装配共享自由度贡献。
    /// @param plan 预计算的 GlobalDof ownership 与对偶体积片段。
    /// @param blocks 全局 patch 容器；每个 rank 只读取自己拥有的 patch。
    /// @param backend 可为空；为空时执行确定性的单 rank 装配。
    void assemble(
        const MeshCommunication::HaloExchangePlan& plan,
        std::vector<MeshBlockField>& blocks,
        const std::vector<Residual*>& residuals,
        const Backend::CommunicationBackend* backend);

    /// @brief 一块/每 rank 布局的同一装配语义。
    void assemble(
        const MeshCommunication::HaloExchangePlan& plan,
        Field& localField,
        Residual& residual,
        int localBlockId,
        const Backend::CommunicationBackend* backend);

private:
    /// 同一记录先放局部强度，SUM 完成后原位换成最终行值。记录间互不别名。
    struct Slot {
        std::size_t offset;
        bool local;
    };
    struct LocalPoint {
        int block, i, j, k;
        Slot slot;
    };
    struct Contribution {
        Slot slot;
        double weight; ///< 对偶体积片段乘该行公共的二次幂尺度。
    };
    struct Row {
        std::size_t end;
        Math::CompensatedDot volume{0.}; ///< 同一尺度下的总体积，几何不变时复用。
    };

    const MeshCommunication::HaloExchangePlan* plan_ = nullptr;
    int rank_ = -1, size_ = 0, components_ = 0, localBlock_ = -1;
    std::vector<int> blockOwners_;
    std::vector<std::array<int,4>> shapes_;
    std::vector<LocalPoint> localPoints_;
    std::vector<Contribution> contributionsByRow_;
    std::vector<Row> ownedRows_;
    std::vector<Backend::NeighbourSlice> gather_,scatter_; ///< 结果沿贡献的反方向回到相关副本。
    std::vector<double> local_,outgoing_,incoming_; ///< 本地自贡献、发给远程行、为本地行接收的分量。

    void build(const MeshCommunication::HaloExchangePlan& plan,
               const std::vector<MeshBlockField>* blocks, const Field* localField);
    void assembleImpl(const MeshCommunication::HaloExchangePlan& plan,
                      const std::vector<MeshBlockField>* blocks,
                      const std::vector<Residual*>* residuals,
                      const Field* localField, Residual* localResidual, int localBlockId,
                      const Backend::CommunicationBackend* backend);
};

} // namespace Parallel
} // namespace SF
