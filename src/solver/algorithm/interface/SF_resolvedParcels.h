#pragma once
/// @file SF_resolvedParcels.h
/// @brief 按完整 PLIC 形状在普通气相与共速有限面积泡之间交接，保留唯一气量和持久整数编号。

#include "SF_geometricTransport.h"
#include "core/state/SF_stateBundle.h"
#include <map>
#include <set>

namespace SF::SolverAlgorithm {

/// @brief 每个物理格的气量只在 eulerGas 或 parcelGas 中持有。共享速度、几何和总气量方程不分裂。
/// @details 持有跨步的根标签到持久泡号的整数对应、待提交分片和本步收支。借用两份互斥的
///          注册物理数组与固定网格。气泡不独立漂移，分片随原来的两向 PLIC 条带运动。
class ResolvedParcels {
    using Id=std::int64_t;
    using Array=GeometricTransport::Array;
    using Labels=GeometricTransport::Labels;
    using Frame=GeometricTransport::GasFrame;
    using Region=GeometricTransport::GasRegion;
    using View=State::DistributedFieldView;
public:
    /// @param[in,out] euler,parcel 每格中普通与分片气体各自占整个控制体的份额，无量纲。
    ResolvedParcels(const PlanarGrid& grid,View& euler,View& parcel);
    /// @brief 步首先在规范格从两份互斥存储恢复唯一总量。邻区由共用的步首 COPY 准备。
    void read(Array& total,const View& published) const;
    /// @return 当前是否持有至少一个气泡，所有分区相同。仅延续持有时需要时间连通图。
    bool occupied() const {return !current_.empty();}
    /// @brief 只生成分配候选。不得修改已接受量、重建面通量或推进时间。
    /// @param[in] geometry 两向真实条带仍在工作区。初始化步号为零，没有条带。
    /// @param[in] old,total 本步两端的总气量。初始时二者为同一版本。
    /// @param[in] points 同一端点的排液份额，无量纲。初值使用已沉积的占位，后续使用本步候选。
    ///          无有限占位时为空指针。只读规范格并分列载液和点面积，不参与气区或编号选择。
    /// @param[in] before,after 已接受与候选端的气区。仅在持有或需要判定新分片时使用。
    /// @param[in] groups 有旧分片且下步仍在启用区间时，需由真实两向条带连接两端气区。
    /// @param[in] step,time 候选接受步号及物理时刻 [s]，不会截断时间步。
    void prepare(const GeometricTransport& geometry,const Array& old,const Array& total,const Array* points,
                 const Frame& before,const Frame& after,const Labels& groups,int step,double time);
    /// @brief 在统一接受操作中写入两份注册存储、交换泡号表，发布几何量和收支。
    /// @details 所有分区在 prepare 中已经完成整体验收。本操作标记两份注册数组的新版本。
    void accept(State::StateBundle& state,const Array& total,const Frame& before,const Frame& after,
                int step,double time);

private:
    const PlanarGrid& grid_;
    const FDM::ImmiscibleInput::ResolvedParcels& policy_;
    View& euler_;
    View& parcel_;
    std::map<Id,Id> current_,pending_; ///< 全域相同的稀疏标签索引。气量本体仍只归各规范格。
    Id last_=0,next_=0;
    std::map<Id,const char*> releases_; ///< 步首交回的泡号对应的旧根标签与判据。
    std::set<Id> carried_; ///< 整个区间由同一个泡持有的时间连通组。
    Array beta_,sums_; ///< 候选泡份额与各规范格贡献的全域积分。仅 sums_ 使用 GasIntegral::scale。

    void match(const GeometricTransport&,const Frame&,const Frame&,const Labels&,std::set<Id>& blocked);
    void report(const Frame&,const Frame&,int step,double time,double oldTime) const;
};
} // namespace SF::SolverAlgorithm
