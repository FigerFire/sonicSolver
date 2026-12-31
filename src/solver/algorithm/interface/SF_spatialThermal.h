#pragma once
/// @file SF_spatialThermal.h
/// @brief 三维共同温度工作区。按气液实际扫量及可选的有序点相扫量输运显热，按段末库存恢复温度。
#include "core/config/types/SF_immiscible.h"
#include "core/state/SF_distributedField.h"
#include "solver/algorithm/pressure/SF_cartesianBox.h"
#include "solver/algorithm/pressure/SF_faceProjection.h"
#include <optional>
#include <vector>

namespace SF::SolverAlgorithm {

class SpatialDisplacement;
struct SpatialRelease;

/// @brief 一个三维体积区间持有一份。读取已接受的物理温度，不写注册场或推进时钟。
/// @details 完整等边正交格。本工作区的格数组各分量跨度 N=mesh.TotalSize()，
///          正轴面槽为 axis*N+lower。仅在规范面计算，COPY 后按相反符号装入两侧格。
class SpatialThermal {
    using Array=std::vector<double>;
    using View=State::DistributedFieldView;
    using Face=Pressure::FaceProjection::Face;
    using Heat=FDM::ImmiscibleInput::Thermal;
public:
    /// @brief 借用固定网格、块号、执行服务、已启用温度的模型、度量及投影的规范面表。
    /// @details 除块号外上述对象须比本工作区长寿。初始候选为配置的共同温度 [K]。
    /// @param[in] volume 可选的点占位工作区，须保留两次中间沉积，所属网格和持有行次序相同。
    /// @param[in] particleDensity 仅有限占位时需要的点材料密度 [kg/m³]。
    SpatialThermal(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const FDM::ImmiscibleInput& model,
                   const CartesianBox& grid,const std::vector<Face>& faces,
                   const SpatialDisplacement* volume=nullptr,std::optional<double> particleDensity=std::nullopt);

    /// @brief 在步首气量 alpha 和冻结正轴面速 speed [m/s] 上形成一次全步导热的面系数 [W/K]。
    /// @param[in] alpha,speed 两端真实格的气量、可选步首占位和规范面速度已就绪。仅定压面按流向选热边界。
    /// @return 与 maximum 取小后的本区时间上限 [s]。调用方统一归约，实际步长可因事件再缩短。
    double stepLimit(const Array& alpha,const Array& speed,double maximum);

    /// @brief 消费本段的气液有向面量。首段先做一次全步显热源更新，中间段恢复并 COPY 下一段给体。
    /// @details 有排液时，move 已完成，本段按其三向次序转移整步点扫量的 1/sweepSubcycles。
    /// @param[in] oldT,oldHeating 步首注册温度 [K]、可选的步首焦耳体热源 [W/m³]，只读持有格。
    /// @param[in] oldAlpha,finish 物理步首和当前段末的气相体积分数，整步内 oldAlpha 不变。
    /// @param[in] gas,liquid 本段气、液扫过的体积除以单格体积，有符号，已含段时长，须在覆盖前调用。
    /// @param[in] dt,sub 实际物理步长 [s] 和从 0 开始的连续段号。每个物理步先调用 stepLimit。
    void sweep(const View& oldT,const View* oldHeating,const Array& oldAlpha,const Array& finish,
               const Array& gas,const Array& liquid,double dt,int sub);

    /// @brief heat.transport 按步首温度与两端气量、占位恢复末段共同温度。须在投影和点交接前结算。
    /// @details 候选 COPY 后供端点交接与 accept 发布。跨格表示变化须在接受前执行 counterflow。
    void finalize(const View& oldT,const Array& oldAlpha,const Array& alpha);
    /// @return 初始化后或 finalize 后真实格 c 的候选温度 [K]。步内槽位复用作给体。
    double temperature(int c) const {return temperature_[c];}
    /// @return 借出交回前共同温度 [K]，只读规范格。counterflow 会原位改写。
    const Array& temperatures() const {return temperature_;}
    /// @brief 球形交回时按各来源气量流入与液体净流入混合显热。只写本区温度与显热账，随后 COPY。
    /// @param[in] sites 本区全部已选点相支撑格，含不再有气量的原支撑，alpha 为交回后的气相占比。
    void counterflow(const std::vector<SpatialRelease>& sites,const Array& alpha);

    /// @brief 本区显热账 [J]。仅对持有格和物理外面计数，流出为正，焦耳输入为正。
    struct Balance {
        double energy=0.,change=0.,advectionOut=0.,conductionOut=0.,jouleInput=0.,defectL1=0.;
    };
    /// @return finalize 后至下一步首段前有效，外层随流动诊断一起求全域和。
    const Balance& balance() const {return balance_;}
private:
    Field& mesh_;
    const int block_;
    FDM::IExecutionRuntime& runtime_;
    const FDM::ImmiscibleInput& model_;
    const Heat& input_;
    const CartesianBox& grid_;
    const std::vector<Face>& faces_;
    const SpatialDisplacement* const volume_;
    const int n_;
    const Heat::Properties capacity_; ///< 液、气、可选点相各自的 ρ cp [J/(m³ K)]。
    Array face_; ///< 依次存热导 [W/K]、导热功率 [W]、气液显热密度 [J/m³]、可选点相温度矩 [K]。
    Array temperature_,increment_; ///< 共同温度或分向点给体 [K]、步首以来的累计显热密度增量 [J/m³]。
    Balance balance_;
    int nextSub_=-1; ///< 面列可供下一段消费的顺序，-1 表示尚未选步或已结算。
    void require(bool valid,const char* why) const;
    void copyTemperature(const char* name);
    void copyFaces(const char* name,State::ExchangeKind kind,int axis=-1);
    double initialProperty(const Heat::Properties& field,const Array& alpha,int c) const;
    double netIn(int c) const;
    void prepareSource(const View& oldT,const View* oldHeating,const Array& oldAlpha,double dt);
    void sweepPoints(int sub);
    void recover(const View& oldT,const Array& oldAlpha,const Array& alpha,bool final);
};

} // namespace SF::SolverAlgorithm
