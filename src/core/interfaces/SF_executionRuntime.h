#pragma once

/// @file SF_executionRuntime.h
/// @brief 求解算法可见的确定性执行契约；不暴露 MPI、rank 或通信计划。
///
/// @par 接口约定
/// 调用者应按对象语义选择通信。共享状态和同一物理面的数值通量从 owner 复制；同一自由度的残差贡献要求和。串行接口保留相同的调用边界。

#include "SF_stateBundle.h"

#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace SF::Execution {

/// @brief 一个算子对分布式数据的访问语义。
enum class AccessMode {
    ReadOwned,             ///< 只读本地 owner 数据，不要求 halo。
    ReadHalo,              ///< 读取显式深度的最新 halo。
    WriteOwned,            ///< 写 owner 数据；完成后使该字段 halo 失效。
    AccumulateGlobalDof,   ///< 多个贡献累加到唯一 GlobalDof owner。
    WriteCanonicalFace     ///< 唯一 face owner 写通量，完成后装配 GlobalFace。
};

/// @brief 单个字段访问要求。
struct FieldAccess {
    std::string field;
    AccessMode mode = AccessMode::ReadOwned;
    int haloDepth = 0;

    void validate(const std::string& operation) const {
        if (field.empty()) {
            throw std::runtime_error(
                "Execution contract '" + operation
                + "' contains an empty field name.");
        }
        if (haloDepth < 0) {
            throw std::runtime_error(
                "Execution contract '" + operation + "' field '" + field
                + "' has a negative halo depth.");
        }
        if (mode == AccessMode::ReadHalo && haloDepth <= 0) {
            throw std::runtime_error(
                "Execution contract '" + operation + "' field '" + field
                + "' requires ReadHalo with an explicit positive depth.");
        }
        if (mode != AccessMode::ReadHalo && haloDepth != 0) {
            throw std::runtime_error(
                "Execution contract '" + operation + "' field '" + field
                + "' assigns haloDepth to a non-ReadHalo access.");
        }
    }
};

/// @brief 一个同步执行算子的完整数据契约。
struct OperatorContract {
    std::string name;
    std::vector<FieldAccess> accesses;

    void validate() const {
        if (name.empty()) {
            throw std::runtime_error(
                "Execution operator contract requires an explicit name.");
        }
        for (const auto& access : accesses) access.validate(name);
    }
};

/// @brief 声明本地 owner 读取。该声明不要求更新 halo。
inline FieldAccess readOwned(std::string field) {
    return {std::move(field), AccessMode::ReadOwned, 0};
}

/// @brief 声明读取指定深度的邻域，运行时在 prepare 阶段满足该需求。
inline FieldAccess readHalo(std::string field, int depth) {
    return {std::move(field), AccessMode::ReadHalo, depth};
}

/// @brief 声明修改 owner 状态，供 finalize 使其旧 halo 失效。
inline FieldAccess writeOwned(std::string field) {
    return {std::move(field), AccessMode::WriteOwned, 0};
}

/// @brief 声明同一自由度有多个残差贡献，需按所有权求和。
inline FieldAccess accumulateGlobalDof(std::string field) {
    return {std::move(field), AccessMode::AccumulateGlobalDof, 0};
}

/// @brief 声明有向面通量由唯一 owner 写入，供相邻方取得同一值。
inline FieldAccess writeCanonicalFace(std::string field) {
    return {std::move(field), AccessMode::WriteCanonicalFace, 0};
}

} // namespace SF::Execution

namespace SF { class FluxField; class Residual; }

namespace SF::FDM {

/// @brief 连续全局编号中当前执行单元拥有的区间。
struct DistributedIndexRange {
    std::int64_t first = 0;
    std::int64_t last = -1;
    std::int64_t total = 0;
};

/// @brief Algorithm 与数据分布实现之间的同步执行边界。
///
/// Algorithm 仍按数学顺序调用 `prepare -> operator -> finalize`。实现只根据显式
/// contract 和字段 freshness 决定是否交换 halo 或装配全局贡献；任何字段访问器
/// 都不会隐式触发通信。
class IExecutionRuntime {
public:
    virtual ~IExecutionRuntime() = default;
    virtual void attachState(State::StateBundle& state) = 0;
    /// @brief 按本次操作的读取契约使输入就绪，在数值核读取邻域之前调用。
    virtual void prepare(const Execution::OperatorContract& contract) = 0;
    /// @brief 处理本次数值操作已完成的写入，更新后续消费者所见的版本状态。
    virtual void finalize(const Execution::OperatorContract& contract) = 0;
    /// @brief 将共享面 owner 的通量供相邻 patch 复用；fluxes 和 residuals 与 fields 按 patch 对应。
    virtual void synchronizeCanonicalFaceFluxes(
        const std::vector<Field*>& fields,
        const std::vector<FluxField*>& fluxes,
        const std::vector<Residual*>& residuals) = 0;
    /// @brief 汇总同一数学自由度的局部贡献，供后续状态更新读取组装后的残差。
    virtual void accumulateGlobalDofResiduals(
        const std::vector<Field*>& fields,
        const std::vector<Residual*>& residuals) = 0;
    virtual double globalMinimum(double localValue) = 0;
    virtual double globalMaximum(double localValue) = 0;
    virtual double globalSum(double localValue) = 0;
    virtual std::int64_t globalMinimum(std::int64_t localValue) = 0;
    virtual std::int64_t globalMaximum(std::int64_t localValue) = 0;
    virtual std::int64_t globalSum(std::int64_t localValue) = 0;
    /// @brief 显式完成短生命周期数值向量的逐项 SUM，不注册为 Field。
    virtual void globalSum(std::vector<double>& values) = 0;
    /// @brief 逐列求和，同时收集局部失败次数。各分区必须按相同列序参与，包括没有局部贡献的分区。
    /// @param[in,out] values 仅含可加的局部贡献，返回同样列数的全局积分。操作可能改变容量。
    /// @param[in] localValid 本区在求和前已知的检查结果。归约后才可计算的量另在每个分区检查。
    /// @return 所有分区都通过局部检查时为真。失败仍完成同一次 SUM，调用者不得发布无效结果。
    [[nodiscard]] bool globalSumWithValidity(std::vector<double>& values,bool localValid) {
        values.push_back(localValid?0.:1.);
        globalSum(values);
        const bool valid=values.back()==0.;
        values.pop_back();
        return valid;
    }
    /// @brief 同一操作内已就绪的各个独立上界作逐项 MAX。仅归约工作量，不读写物理场版本。
    /// @param[in,out] values 所有分区按相同列序和长度提供局部候选，原位返回逐列的全局最大值。
    /// @details 不允许 NaN。负的下界可作独立列，返回后再取负。空列组必须全域一致。
    virtual void globalMaximum(std::vector<double>& values) = 0;
    /// @brief 汇集各分区的稀疏实体集合，不对整数身份求和。空集合也必须参与。
    /// @param[in,out] ids 本地严格递增编号，返回每个参与分区相同的全局严格递增并集。
    virtual void globalIdentifierUnion(std::vector<std::int64_t>& ids) = 0;
    /// @brief 按目的网格块转交移动实体、待组装的独立贡献或约束系数，也可投递只读采样。
    /// @param[in] destinationBlocks 每条记录的目的块号。-1 仅用于采样，送往日志输出者。
    /// @param[in] components 每条记录携带的双精度分量数。所有参与者必须使用相同正数。
    /// @param[in,out] ids 非负稳定实体号，返回仅本地收到的编号。唯一性由算法保证。
    /// @param[in,out] values 记录优先的数组，第 k 条记录从 k*components 开始，返回与 ids 对齐。
    /// @details 各分区按相同顺序调用，发送为空也须参加。不合并、排序或求和同号实体。
    /// 仅替换传入的数组，采样时调用方应传入独立工作区。接收顺序不能作为跨分区身份。
    virtual void routeEntities(const std::vector<int>& destinationBlocks, int components,
                               std::vector<std::int64_t>& ids, std::vector<double>& values) = 0;
    /// @brief 查询一个全局实体是否由当前执行单元负责其唯一标量输出。
    ///
    /// 用于 marker 诊断、刚体载荷和 owner-only matrix row；它不暴露 rank，
    /// 更不允许物理模型自行组织通信。实体编号必须稳定且非负。
    virtual bool ownsCanonicalEntity(std::int64_t entityId) const = 0;
    /// @brief 当前 Runtime 是否连接到活动的分布式执行后端。
    virtual bool distributed() const = 0;
    /// @brief 将 owner 写入的 canonical 向量显式稀疏复制到所有 replicas。
    ///
    /// 调用者必须只在 `ownsCanonicalEntity(id)` 为真时写入非零值；Runtime
    /// 会在通信边界校验该契约并完成 owner-to-copy。该操作不触发 Field 访问器。
    virtual void copyCanonicalEntities(
        const std::vector<std::int64_t>& entityIds,
        std::vector<double>& values) = 0;
    /// @brief 为 owner 自由度分配连续、无重叠的分布式编号区间。
    virtual DistributedIndexRange allocateDistributedIndices(
        std::int64_t localCount) = 0;
    /// @brief 同步短生命周期算法 workspace，不把它注册为长期 Field。
    virtual void synchronizeTransient(
        const std::vector<State::DistributedFieldView>& fields) = 0;
    /// @brief COPY integer workspace IDs from canonical mesh owners without a floating-point payload.
    /// @param[in,out] values 全块按网格格号，单层按 i+MX*j 存储。标签为 int64，保留原持有者的整数。
    /// @param[in] xyPlane -1 选整块。非负值为全域同向、z 不切分的真实层号，含 xy 外层，不含 z 外层。
    virtual void synchronizeIdentifiers(
        const Field& geometry, int blockId,
        std::vector<std::int64_t>& values, int xyPlane = -1) = 0;
};


} // namespace SF::FDM
