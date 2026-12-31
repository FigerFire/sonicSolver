#pragma once

/// @file SF_communicationBackend.h
/// @brief infrastructure 并行模块使用的通信后端契约。
///
/// @par 接口约定
/// 归约、广播和 owner 复制是不同操作。跨 rank 调用必须就实体布局、根或归约种类达成一致；串行实现保留同一接口。

#include <cstddef>
#include <cstdint>
#include <vector>

namespace SF::Parallel::Backend {

/// @brief 一个邻居在紧凑收发缓冲中的两个连续区间，偏移和长度均以记录为单位。
struct NeighbourSlice {
    int rank;
    std::size_t sendOffset, sendCount;
    std::size_t receiveOffset, receiveCount;
};

/// @brief 局部通信和全局通信的最小后端接口。
///
/// Field、Mesh 和 Solver 均不依赖该接口的具体实现。MPI communicator 以及
/// request/status 等对象只能出现在 backend 实现中。
class CommunicationBackend {
public:
    virtual ~CommunicationBackend() = default;

    virtual bool available() const = 0;
    virtual bool active() const = 0;
    virtual int rank() const = 0;
    virtual int size() const = 0;

    virtual bool allRanksAgree(bool localValue) const = 0;
    virtual double allReduceMin(double localValue) const = 0;
    virtual double allReduceMax(double localValue) const = 0;
    virtual double allReduceSum(double localValue) const = 0;
    virtual std::int64_t allReduceMin(std::int64_t localValue) const = 0;
    virtual std::int64_t allReduceMax(std::int64_t localValue) const = 0;
    /// @brief 对同一长度的数值向量执行逐项 SUM；只用于显式 Runtime 边界。
    virtual void allReduceSum(std::vector<double>& values) const = 0;
    /// @brief 对所有参与者列数和列序相同的双精度候选执行一次逐项 MAX，原位返回结果。
    virtual void allReduceMax(std::vector<double>& values) const = 0;
    /// @brief 所有参与进程提供各自严格递增的实体编号（可为空），原位返回全局有序并集。
    virtual void globalIdentifierUnion(std::vector<std::int64_t>& ids) const = 0;
    /// @brief 将整条记录送往已解析的目标进程。即使本地无记录，也须参与宽度与布局核验。
    /// @param[in] destinations 进程号数组，块号和采样目的须已由协调层解析。
    /// @param[in] components 所有进程共用的每条记录双精度分量数。
    /// @param[in,out] ids 独立传输的非负整数身份，成功时替换为接收编号。
    /// @param[in,out] values 记录优先的连续分量，成功时同步替换，不做数值运算。
    virtual void routeEntities(const std::vector<int>& destinations, int components,
                               std::vector<std::int64_t>& ids, std::vector<double>& values) const = 0;
    /// @brief 按稳定 entity id 将 owner 值稀疏复制到所有 replicas。
    /// @param[in] entityIds 本地条目对应的稳定实体编号。
    /// @param[in,out] values owner 提供的值；同一实体的副本接收该值。
    /// @param ownerMask 由上层 ownership registry 给出的唯一 owner 标记。
    virtual void copyCanonical(
        const std::vector<std::int64_t>& entityIds,
        std::vector<double>& values,
        const std::vector<unsigned char>& ownerMask) const = 0;
    virtual std::int64_t exclusiveScanSum(std::int64_t localValue) const = 0;
    virtual std::int64_t allReduceSum(std::int64_t localValue) const = 0;
    virtual void broadcast(std::vector<double>& values, int root) const = 0;
    virtual void barrier() const = 0;

    /// @brief 每个邻居只交换其区间，返回时所有接收值可读。
    /// @param[in] send 按记录、分量排列的发送缓冲，调用期间保持不变。
    /// @param[in] slices 由同一静态计划生成的邻居区间，按 rank 递增，分别连续覆盖收发缓冲。
    /// @param[in] components 每条记录的双精度分量数。双方须对记录顺序及分量数达成一致。
    /// @param[in] tag 本次消息标识。
    /// @param[out] received 调用方按接收记录数和分量数预分配，与发送缓冲互不重叠。
    virtual void exchangeSlices(
        const std::vector<double>& send,
        const std::vector<NeighbourSlice>& slices,
        int components, int tag,
        std::vector<double>& received) const = 0;
    /// @brief 同一邻居区间契约，分量为有符号 64 位整数。编号及非活动标记均按原值复制。
    virtual void exchangeSlices(
        const std::vector<std::int64_t>& send,
        const std::vector<NeighbourSlice>& slices,
        int components, int tag,
        std::vector<std::int64_t>& received) const = 0;

    /// @brief 与给定邻居交换静态布局的双精度 payload。
    virtual void exchangeNeighbours(
        const std::vector<double>& send,
        const std::vector<int>& counts,
        const std::vector<int>& displacements,
        const std::vector<int>& neighbours,
        int tag,
        std::vector<double>& received) const = 0;

protected:
    /// @brief 先用除法核对记录布局，避免验证本身发生乘法溢出。分区间失败统一由后端处理。
    bool validRoute(const std::vector<int>& destinations, int components,
                    const std::vector<std::int64_t>& ids, const std::vector<double>& values) const {
        if (components <= 0 || ids.size() != destinations.size()
            || values.size() % components != 0 || values.size() / components != ids.size()) return false;
        const int ranks = size();
        for (std::size_t i = 0; i < ids.size(); ++i)
            if (ids[i] < 0 || destinations[i] < 0 || destinations[i] >= ranks) return false;
        return true;
    }
};

} // namespace SF::Parallel::Backend
