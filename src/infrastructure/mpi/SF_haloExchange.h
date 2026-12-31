/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.08.21-----------*/

#pragma once
#include "core/state/SF_distributedField.h"

/// @file SF_haloExchange.h
/// @brief 基于 Mesh communication plan 的 Field halo 与 processor-face 通量通信。
///
/// @par 接口约定
/// 调用者应按对象语义选择通信。共享状态和同一物理面的数值通量从 owner 复制；同一自由度的残差贡献要求和。串行接口保留相同的调用边界。

#include "SF_communicationPlan.h"
#include "SF_globalDofResidual.h"
#include "core/field/SF_field.h"
#include "core/flux/SF_flux.h"
#include "core/residual/SF_residual.h"
#include "backend/SF_communicationBackend.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace SF {
struct MeshBlockField;
namespace Parallel {

/// @brief 一个与结构块 Field 同尺寸的标量数组视图。
struct ScalarBlockValues {
    int blockId = -1;
    const Field* field = nullptr;
    std::vector<double>* values = nullptr;
    std::string name;
};

/// @brief MPI 无关的局部通信能力；实际传输由 backend 注入。
class HaloExchange {
public:
    /// @brief 绑定已完成分组和分区的只读网格与后端，固定邻居顺序并使旧布局失效。
    /// @details 重分块、面及方向、持有者或体积分片变化时须重新配置，即使计划地址不变。
    void configure(
        const MeshCommunication::HaloExchangePlan* plan,
        int localBlockId,
        const Backend::CommunicationBackend* backend);

    bool active() const {
        return backend_ && backend_->active()
            && plan_ != nullptr && localBlockId_ >= 0;
    }
    int localBlockId() const { return localBlockId_; }
    /// @return 持久视图按本拓扑一次 COPY 可提供的深度，-1 表示计划缺少盒式支撑或容量不足。
    /// @details 只读元数据。协调器须在任何进程开始交换前全局核对该返回值。
    /// @details 普通状态和编号用直接面映射，盒式状态取全域持有者。瞬时局部模板不发布版本。
    int registeredDepth(const State::DistributedFieldView& field) const;

    void exchange(Field& field) const;
    void exchange(std::vector<MeshBlockField>& blocks) const;
    /// @brief 对单向共形切分的普通单元状态，或显式请求矩形、长方体邻域的单元视图执行紧凑 COPY。
    /// @param[in] blocks 与 configure 同一网格版本的全局结构块，每个 rank 持有对应编号的一块。
    /// @param[in] view 借用本 rank 已验证的视图。各 rank 须按相同字段、分量、交换语义和次序调用。
    /// @return 完成紧凑 COPY 时为 true。普通 State 的拓扑不适用或其任一进程使用自定义访问器时，
    /// 全体返回 false，未读写数值，交给协调器执行逐分量协议。BoxState 缺少支撑时直接报错。
    /// @details BoxState 支持同源同向 xyz 切分。xyPlane>=0 时要求 z 不切分，只覆盖指定的真实平面。
    /// 各进程须请求相同范围和层号。sharedOnly 仅更新真实格副本，否则还复制指定深度的域内面、棱、角外层。
    /// @details 单个 BoxState 可借用标准工作数组或一对按三维绝对格号访问的回调，例如 conservativeView。
    /// 回调须能重复读取真实点并就地写回计划目标，不推进版本或触发通信。物理域外的值由边界闭合另行发布。
    /// 写回借用的 Field 后由协调器使派生的热力缓存失效。
    /// @details 配置期后首次调用编译固定拓扑，后续顺序复用缓冲。数值或布局失效直接报错。
    bool exchangeDirectState(
        const std::vector<MeshBlockField>& blocks,
        const State::DistributedFieldView& view) const;
    /// @brief 同一块上同时就绪的多个标准 BoxState 共享一份邻域收发计划。
    /// @param[in] blocks 与 configure 对应的单源同向分区，每进程一块。
    /// @param[in] fields 按全体一致顺序和同一 sharedOnly、boxDepth、xyPlane 借用的独立工作区，各字段可有不同分量数。
    /// @details 仅读取持有者并写回各原数组的副本和外层，不保存工作区地址。
    /// 同层可混用全块和单层数组。收发计划存三维绝对格号，各列按自身的步距及首格读写。
    void exchangeBoxStateBatch(
        const std::vector<MeshBlockField>& blocks,
        const std::vector<State::DistributedFieldView>& fields) const;
    void exchangeScalarValues(
        const Field& field, std::vector<double>& values) const;
    void exchangeScalarValues(
        const std::vector<ScalarBlockValues>& views) const;
    void exchangeScalarIdentifiers(
        const std::vector<ScalarBlockValues>& views) const;
    /// @brief 以完整的 int64 复制算法行号。共享副本和直接映射的外层均从真实持有者读取。
    /// @param[in] geometry 本进程唯一结构块的网格，须与 configure 时的通信拓扑一致。
    /// @param[in] blockId 本地块号，每个进程持有一块。
    /// @param[in,out] values 含外层的整数数组。调用前准备持有点，返回后共享副本和轴向外层可读。
    /// @param[in] xyPlane -1 传全块数组，否则传 MX*MY 个元素，只发布 k=NG+xyPlane 的真实层。
    /// @details 各进程须选择同一层。单层要求同向共形 xy 切分，整数下标为 i+MX*j。
    /// @details 每个邻居对同一持有点只收一次，多个目标共享接收槽。本地映射也取写回前的快照。
    /// 首次使用编译收发区间、索引并分配缓冲，顺序复用到重新 configure，不持有调用方数组。
    void exchangeIdentifiers(
        const Field& geometry, int blockId,
        std::vector<std::int64_t>& values, int xyPlane = -1) const;
    /// @brief 取各共享面唯一持有者的本次数值，写回所有本地副本。通量按方向转换，系数原值复制。
    /// @param[in,out] fields 本次借用的面工作区，每块三个计算方向。所有进程按同一顺序调用。
    /// @details 同一实例顺序复用索引和缓冲，不保存视图地址。持有值、方向、几何或布局无效时报错。
    /// 单轴或单层传输要求一进程一块。单层选择只传该层 x、y 面，要求同向共形 xy 分块。
    /// 所有进程须声明相同 faceAxis 和 xyPlane，方向符号仍由各自映射决定。
    void synchronizeCanonicalFaceFlux(
        const std::vector<State::DistributedFieldView*>& fields) const;
    /// @brief 同一就绪点的多份独立面数组合并传输。一个进程持有一个块。
    /// @param[in] fields 本地同一块、不同名且互不重叠的三方向 Face 工作数组视图。
    /// @details 各进程按同一次序传入相同字段及交换语义，同一批共用 faceAxis 和 xyPlane。通量按各面方向转号，
    /// 系数原值复制。只写回本地共享面，返回后才可读取副本。不留存本次视图或数组地址。
    /// 同层的每列可各自选择全块或单层存储，均以三方向槽表示，只传当前面的值。
    void synchronizeCanonicalFaceBatch(
        const std::vector<State::DistributedFieldView>& fields) const;
    void assembleCanonicalInterfaceFluxes(
        std::vector<MeshBlockField>& blocks,
        const std::vector<FluxField*>& fluxes,
        const std::vector<Residual*>& residuals) const;
    /// @brief 汇总各 patch 的 GlobalDof 积分残差并广播唯一结果。
    void assembleGlobalDofResiduals(
        std::vector<MeshBlockField>& blocks,
        const std::vector<Residual*>& residuals) const;
    void assembleGlobalDofResiduals(Field& localField, Residual& residual) const;

private:
    /// 邻居片段按记录计数，字段的分量数只影响本次缓冲大小。
    struct StateCopyPlan {
        bool compiled = false;
        bool supported = false; ///< 全局拓扑允许紧凑传输。无本地邻居的进程也须参加普通状态协商。
        int boxDepth = 0; ///< 矩形计划的实际外层数，0 仅含共享副本。普通状态沿原映射，不消费此值。
        std::array<int,4> shape{};
        std::vector<int> producers, targets; ///< 本块三维绝对格号，独立于每次借用的数组布局。
        std::vector<Backend::NeighbourSlice> slices;
        std::vector<double> send, received;
    };
    StateCopyPlan makeStateCopyPlan(const std::vector<MeshBlockField>& blocks, State::ExchangeKind kind,
                                    int boxDepth, int xyPlane) const;
    StateCopyPlan& stateCopyPlan(const std::vector<MeshBlockField>& blocks,
                                const State::DistributedFieldView& view) const;
    void transferState(StateCopyPlan& copy, const Field& field,
                       const State::DistributedFieldView* fields, std::size_t count) const;
    mutable StateCopyPlan stateCopy_;
    mutable std::map<std::pair<int,int>,StateCopyPlan> boxCopies_; ///< (实际深度, xyPlane) 按需建表。

    /// @brief 整数记录按邻居、持有点真实下标排序。缓冲只在本次快照至写回之间有效。
    struct IdentifierCopyPlan {
        struct Target { int cell; std::size_t record; bool local; };
        std::array<int,4> shape{};
        std::vector<int> sendFrom, localFrom; ///< 本块三维绝对格号，读写整数数组时减去对应层首格。
        std::vector<Backend::NeighbourSlice> slices;
        std::vector<Target> targets;
        std::vector<std::int64_t> send, received, local;
        bool compiled = false;
    };
    IdentifierCopyPlan makeIdentifierCopyPlan(const Field& geometry, int xyPlane) const;
    mutable std::map<int,IdentifierCopyPlan> identifierCopies_; ///< -1 为全块，非负数按真实层号缓存。

    /// 仅记录本进程需要读写的面。块的视图次序可变，下标按本次借用重新匹配。
    struct FaceCopyPlan {
        struct Block {
            int id;
            std::array<int,4> shape;
            std::size_t view;
        };
        struct Face {
            std::size_t block;
            int cell, direction, offset;
            double orientation;
        };
        std::vector<Block> blocks;
        std::vector<Face> replicas;
        std::vector<std::size_t> producers; ///< 按发送顺序指向 replicas 内的持有面。
        std::vector<int> counts, displacements;
        std::vector<double> send, received;
    };
    FaceCopyPlan makeFaceCopyPlan(const std::vector<State::DistributedFieldView*>& fields) const;
    mutable FaceCopyPlan faceCopy_;
    /// @brief 每个共享面向实际接收进程各发一条记录。多副本共享接收槽，宽度取本次字段数。
    struct FaceBatchPlan {
        struct Face { int cell, direction; double orientation; }; ///< cell 为三维绝对格号。
        struct Target { Face face; std::size_t record; bool remote; };
        std::array<int,4> shape{};
        std::vector<Face> owners;
        std::vector<Target> targets; ///< 保持原全局面组内的写回次序，独立于接收段排序。
        std::vector<std::size_t> sendFrom;
        std::vector<Backend::NeighbourSlice> slices;
        std::size_t receiveCount = 0;
        std::vector<double> canonical, send, received;
        bool compiled = false;
    };
    FaceBatchPlan makeFaceBatchPlan(const Field& field, int axis, int xyPlane) const;
    void transferFaces(const State::DistributedFieldView* fields, std::size_t width) const;
    mutable std::map<std::pair<int,int>,FaceBatchPlan> faceBatches_; ///< (faceAxis, xyPlane) 按需建表。
    int soleFaceBlock_ = -1; ///< 全局块与进程双射时为本进程唯一的块号，其他拓扑维持多块协议。
    std::vector<int> communicationRanks_;
    /// 共享自由度的顺序与容量属于此交换实例，不跨 configure 复用。
    mutable GlobalDofResidualAssembler residualAssembler_;
    const MeshCommunication::HaloExchangePlan* plan_ = nullptr;
    const Backend::CommunicationBackend* backend_ = nullptr;
    int localBlockId_ = -1;
    int rank_ = 0;
    int size_ = 1;
    // 以下三个值是通信计划算法的本地执行上下文，不是 MPI 对象。
    int mpiRank_ = 0;
    int mpiSize_ = 1;
    bool mpiEnabled_ = false;

    int ownerRank(int blockId) const;
    const MeshCommunication::HaloBlockPlan* localPlan() const;
    const MeshCommunication::HaloBlockPlan* blockPlan(int blockId) const;
    std::vector<int> buildCommunicationRanks() const;
    std::vector<int> rankInteriorCounts(int components) const;
    void exchangeNeighbourPayload(
        const std::vector<double>& send,
        const std::vector<int>& counts,
        const std::vector<int>& displacements,
        int tag,
        std::vector<double>& received) const;
    void exchangeScalarBlockValues(
        const std::vector<ScalarBlockValues>& views,
        bool synchronizeSharedPoints) const;
};

} // namespace Parallel
} // namespace SF
