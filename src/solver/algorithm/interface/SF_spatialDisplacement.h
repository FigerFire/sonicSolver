#pragma once
/// @file SF_spatialDisplacement.h
/// @brief 真实三维小球记录、格心占位与面扫量。粒子宿主持有记录，体积计划借用沉积结果。
#include "SF_spatialSampling.h"
#include "core/config/types/SF_particles.h"
#include "solver/algorithm/pressure/SF_faceProjection.h"
#include <array>
#include <cstdint>
#include <vector>

namespace SF::SolverAlgorithm {

/// @brief 一个三维点的唯一宿主记录。运动候选迁移前保留旧 at，禁止据此读取新位置的支撑。
struct SpatialRecord {
    std::int64_t id;
    SpatialSampling::Vec x,v; ///< 全域位置 [m]、速度 [m/s]。示踪点在输出时取同代流速。
    SpatialSampling::Stencil at;
    double fraction=0.; ///< 代表的真实体积除以整格体积 h³。占位模型要求为正，普通点为零。
    int groupOffset=0; ///< 同一批捕获中，本点 ID 减所属气区的最小点 ID。初始点各自为组。
    int units=1; ///< 等代表数黏结下的初级球体积倍数。交出体积的父记录端点为 0，仍须完成整段排液。
    std::int64_t captureRoot() const {return id-groupOffset;}
};

/// @brief 等体积球交回在一个规范格上的几何和热量交接数据。仅在该投影端点有效。
struct SpatialRelease {
    int cell;
    SpatialSampling::Vec radial; ///< 从球心指向格心的向量除以 h。
    double radius; ///< 本组等体积球半径除以 h。与拖曳模型的单点直径无关。
    double before; ///< 撤销的点相占比。交回量从 alpha 读取。
    double gasGain; ///< 各来源正气量增量之和。液体流入量按格内净差计算，二者可以同时为正。
    double gasTemperature,liquidTemperature; ///< 各相流入平均温度 [K]，仅热输运且该相有流入时读取。
};

/// @brief 在同一区间为点相占位约束组装格心和面量。不写物理场，不迁移点，不推进时钟。
/// @details 由点工作区持有。格槽含全部外层，向量按分量分列。面槽为 d*N+lower，正向从低到高。
///          所有分区同序调用。全格心列已 COPY 一层含角，面量已按面持有者 COPY。
///          唯有热输运需要的中间构形按持有行存放，不发布邻区。
class SpatialDisplacement {
public:
    using Array=SpatialSampling::Array;

    /// @brief 借用固定等宽网格、规范面表、与点运动相同的插值器及执行服务，均须比本对象长寿。
    /// @param[in] quadratic 真为每轴三格二次 B 样条，否则为每轴两格线性帽函数。
    /// @param[in] opening 端点面占位和体积速度的离散，独立于整步累计扫量。
    /// @param[in] maximumFraction 首尾及两个分向构形的格心占位上限，严格在 (0,1) 内。
    /// @param[in] keepStages 仅共同温度输运需要保留前两向实际沉积，未启用时不分配相应工作列。
    SpatialDisplacement(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const CartesianBox& grid,
                        const SpatialSampling& sampling,const std::vector<Pressure::FaceProjection::Face>& faces,
                        bool quadratic,FDM::ParticleInput::FaceOccupancy opening,double maximumFraction,bool keepStages=false);

    Array old,next; ///< 步首与候选格心占位 β，按整格体积计。仅上层接受时交换二者。
    Array sweep; ///< 三向有符号点体积扫量 J，已除以 h³，含整步位移；端点重映射不改写。
    Array rate; ///< 三向有符号端点点相体积速度 j [m/s]，供总容积速度投影使用。
    Array faceFraction; ///< 累计导数的端点面占位 βf，无向。格心插值时为空，开度由相邻格心占位给出。
    Array momentum; ///< 三列端点格心 Σ β_pc V_p [m/s]，不含材料密度或格容。
    /// @brief move 结束至接受或交接前有效。middle[i] 为 grid.owned[i] 在第一、第二向后的整步占位。
    /// @details firstAxis 为本步首向，后两向按轴号循环。未请求保留时 middle 为空，首向为 -1。
    std::vector<std::array<double,2>> middle;
    int firstAxis=-1;

    /// @brief 返回规范内面的剩余开度。cell 为与 rate 同版的格心占位，l、r 是面 f 的两端。
    double opening(const Array& cell,int f,int l,int r) const {
        return 1.-(faceFraction.empty()?.5*(cell[l]+cell[r]):faceFraction[f]);
    }

    /// @brief 非分向载流体以 J/count 分摊扫量。求格 c 在子段边界 0 ≤ sub ≤ count 的占位。
    /// @details count 为正，仅在 move 完成且尚未作端点重映射时使用。分向构形不表示中间时刻。
    double occupancy(int c,int sub,int count) const {
        if(sub==0)return old[c];
        if(sub==count)return next[c];
        return sub<=count-sub?old[c]+(next[c]-old[c])*(double(sub)/count):
                              next[c]+(old[c]-next[c])*(double(count-sub)/count);
    }

    /// @brief 初始记录均在其真实宿主上。写 old、rate、faceFraction 和 momentum。
    void initialize(const std::vector<SpatialRecord>& current);
    /// @brief 迁移前按稳定 ID 配对，重新定位候选坐标，写 next、sweep 和端点面量、动量。
    /// @param[in] current,pending 旧宿主上同序的两端记录。黏结前的父体积各自扫至共同中心，只有存活者计入最终占位。
    /// @param[in] first 第一向 0、1 或 2，再按轴号循环。按各轴独立核对占位变化和净出流。
    /// @param[in] merged 全域一致的本步黏结标志。为真时独立传递两端体积，并核对每向守恒。
    /// @throws std::runtime_error 旧占位重算不一致、支撑不全、容量越界或收支不相容时同步拒绝。
    void move(const std::vector<SpatialRecord>& current,const std::vector<SpatialRecord>& pending,int first,bool merged);
    /// @brief 用迁移或体积交接后的真实宿主记录重建 next、rate、faceFraction、momentum。
    /// @details 允许空集。保留步首 old 和交接前已经发生的 sweep。
    void rebuild(const std::vector<SpatialRecord>& pending);

private:
    Field& mesh_;
    const int block_,n_;
    FDM::IExecutionRuntime& runtime_;
    const CartesianBox& grid_;
    const SpatialSampling& sampling_;
    const std::vector<Pressure::FaceProjection::Face>& faces_;
    const bool quadratic_,derivativeOpening_,cellMoments_;
    const double maximum_;
    void deposit(const std::vector<SpatialRecord>& source,const std::vector<SpatialRecord>* pending,
                 int first,Array& endpoint,bool merged=false);
};

} // namespace SF::SolverAlgorithm
