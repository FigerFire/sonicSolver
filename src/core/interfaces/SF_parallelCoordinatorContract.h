#pragma once

/// @file SF_parallelCoordinatorContract.h
/// @brief Solver-visible ownership, synchronization, and reduction port.
///
/// @par 接口约定
/// 调用者应按对象语义选择通信。共享状态和同一物理面的数值通量从 owner 复制；同一自由度的残差贡献要求和。串行接口保留相同的调用边界。

#include "core/interfaces/SF_executionRuntime.h"

#include <cstdint>
#include <string>
#include <vector>

namespace SF::FDM {

class IParallelCoordinator {
public:
    virtual ~IParallelCoordinator() = default;
    /// @brief 把协调器接到宿主的状态集合，字段与物理时钟仍由宿主持有。
    virtual void attachState(State::StateBundle& state) = 0;
    /// @brief 根据同步阶段及已登记的字段视图准备所需数据。
    virtual void synchronizeRegistered(State::HaloSyncStage stage) = 0;
    /// @brief 使具名字段在给定深度可读；相同代次且深度足够时可重用已准备的 halo。
    virtual void ensureHalo(const std::string& name, int requiredDepth) = 0;
    /// @brief 记录 owner 写入，先前代次的 halo 不能供后续空间操作继续使用。
    virtual void markModified(const std::string& name) = 0;
    /// @brief 按调用者传入的临时视图完成交换，不把工作区注册为第二份物理场。
    virtual void synchronizeTransient(
        const std::vector<State::DistributedFieldView>& fields) = 0;
    /// @brief 按网格块映射交换整型标识，保留其离散身份。
    /// @param[in] xyPlane -1 复制整块编号，否则只复制指定真实层的 MX×MY 个紧凑编号中的共享和外层目标。
    virtual void synchronizeIdentifiers(
        const Field& geometry, int blockId,
        std::vector<std::int64_t>& values, int xyPlane = -1) = 0;
    /// @brief 将接口面唯一 owner 的数值通量接到相邻块的面数组及方向残差。
    virtual void assembleCanonicalInterfaceFluxes(
        const std::vector<Field*>& fields,
        const std::vector<FluxField*>& fluxes,
        const std::vector<Residual*>& residuals) = 0;
    /// @brief 将共享自由度的残差贡献求和，各 patch 使用同一次组装结果。
    virtual void accumulateGlobalDof(
        const std::string& field,
        const std::vector<Field*>& fields,
        const std::vector<Residual*>& residuals) = 0;

    enum class Reduction { Minimum, Maximum, Sum };
    virtual double reduce(double localValue, Reduction operation) = 0;
    virtual std::int64_t reduce(std::int64_t localValue, Reduction operation) = 0;
    /// @brief 把各 rank 的同形向量按位置求和，原位返回结果。
    virtual void reduceSum(std::vector<double>& values) = 0;
    /// @brief 全部参与块以相同布局提供局部极值，原位返回逐列最大值。空布局也须全域一致。
    virtual void reduceMaximum(std::vector<double>& values) = 0;
    /// @brief 原位合并各分区的递增整数集合，返回有序并集。局部集合可为空。
    virtual void globalIdentifierUnion(std::vector<std::int64_t>& ids) = 0;
    /// @brief 按全局网格块表解析目的持有者，-1 指定日志输出者。原位接收按记录排列的编号和分量。
    virtual void routeEntities(const std::vector<int>& destinationBlocks, int components,
                               std::vector<std::int64_t>& ids, std::vector<double>& values) = 0;
    /// @brief 以稳定实体 ID 和 owner 标志定位源值，按同一实体写入副本。
    virtual void copyCanonicalEntities(
        const std::vector<std::int64_t>& entityIds,
        std::vector<double>& values,
        const std::vector<unsigned char>& ownerMask) = 0;
    /// @brief 根据本地实体个数分配连续全局编号，返回本地范围及总量。
    virtual DistributedIndexRange distributeIndices(
        std::int64_t localCount) = 0;
    virtual void broadcast(std::vector<double>& values, int root) = 0;
    virtual bool allRanksAgree(bool localValue) = 0;
    virtual bool active() const = 0;
    virtual int rank() const = 0;
    virtual int size() const = 0;
    virtual void barrier() = 0;
};

} // namespace SF::FDM
