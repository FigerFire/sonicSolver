#pragma once

/// @file SF_distributedRowMap.h
/// @brief 网格持有行的后端编号与按网格实体顺序选择标量参考点。

#include "core/field/SF_field.h"
#include "core/interfaces/SF_executionRuntime.h"

#include <cstdint>
#include <vector>

namespace SF::LinearAlgebra {

/// @brief 当前 HYPRE SparseSystem 所需的本地 cell 到分布式 row 映射。
///
/// 这是压力基迁移期间的 legacy 适配类型，不是 GlobalDofId。新的方程装配不得
/// 读取 first/last/rank；目标接口是先按 GlobalDofId 形成 stencil，再由
/// DistributedLinearSystem 在 infrastructure 后端编号。
struct DistributedRowMap {
    std::vector<std::int64_t> global;
    std::vector<int> localCells;
    std::int64_t first = 0;
    std::int64_t last = -1;
    std::int64_t total = 0;
};

/// @brief 对给定的规范持有行一次编号，将整数行号 COPY 到共享点与 halo。非未知量保留 -1。
/// @param[in] cells 按本地装配顺序列出的规范持有行。所有分区都须至少有一行。
/// @param[out] global 按与 cells 相同的含 halo 下标读取后端行号。有效期至网格或活动行改变。
/// @param[in] xyPlane -1 表示整块网格下标。非负时指定从零计数的物理 xy 层，cells 与 global 使用 i+MX*j。
/// @return 后端为本分区持有行分配的连续区间和全域总行数，紧凑存储不改变编号顺序。
FDM::DistributedIndexRange numberOwnedCells(
    const Field& field,int blockId,FDM::IExecutionRuntime& runtime,
    const std::vector<int>& cells,std::vector<std::int64_t>& global,int xyPlane=-1);

/// @brief 从有效网格点中选择按全局网格实体升序的第 ordinal 个点（从零起算）。
/// @param[in] cells 串行时按源网格存储顺序，分区时只含本分区的规范持有行。
/// @param[in] xyPlane -1 表示整块网格下标。非负时 cells 使用指定物理 xy 层的紧凑下标。
/// @return 所有分区一致的网格实体号，串行仍为含 halo 的整块物理下标。后端重排与平面压缩不改变该身份。
std::int64_t referenceEntity(const Field& field,FDM::IExecutionRuntime& runtime,
    const std::vector<int>& cells,std::int64_t total,std::int64_t ordinal,int xyPlane=-1);

} // namespace SF::LinearAlgebra
