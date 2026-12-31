#pragma once
/// @file SF_planarThermal.h
/// @brief 共享温度的守恒显热工作区。以两相实际扫掠量作给体输运，以两半格热阻求显式热通量。
#include "SF_geometricTransport.h"

namespace SF::SolverAlgorithm {
/// @brief 随体积区间创建并复用。温度物理存储归注册场，工作区只保存面响应、中间给体和本步候选。
class PlanarThermal {
public:
    using Array=std::vector<double>;
    /// @brief 借用固定网格和已启用的热参数。初始候选为显式配置的均匀绝对温度 [K]。
    /// @param[in] volume 排液点相工作区，可空。该借用在体积区间内持续有效，点相在接受后轮换端点。
    /// @param[in] particleDensity 仅占位时提供已声明的材料密度 [kg/m³]。
    PlanarThermal(const PlanarGrid& grid,const PlanarGrid::Displacement* volume,std::optional<double> particleDensity);
    /// @brief 选步时构造有向面热导 [W/(m K)] 并 COPY。流动操作对返回的本地上限作全局最小值。
    /// @param[in] alpha,speed 步首相量和投影面速度，含一层相量及已复制的规范面。
    /// @param[in] maximum 其他过程给出的已有上限 [s]。关闭热扩散时直接沿用。
    double stepLimit(const Array& alpha,const Array& speed,double maximum);
    /// @brief 消费当前段的两相有向面量。在 finishSweep 覆盖面数组前调用，不改物理场。
    /// @param[in] oldT,oldHeating 仍未覆盖的步首 T [K]、选配的焦耳热源 [W/m³]；后者没有选择时传空指针。
    /// @param[in] oldAlpha,transport 物理步首体积分数及本段相工作区。面量已含本段时长，禁止再除段数。
    /// @param[in] dt,first 物理步长 [s] 和分向首轴。导热须先调用 stepLimit，导热与热源只在首段施加一次。
    /// @param[in] sub 零起始段号。后续段使用上段 equilibrate 发布的给体温度。
    void sweep(const State::DistributedFieldView& oldT,const State::DistributedFieldView* oldHeating,
               const Array& oldAlpha,const GeometricTransport& transport,double dt,int first,int sub);
    /// @brief 加入最近一段的面热量，按段末真实热容从步首显热和累计增量恢复共同温度。
    /// @param[in] oldT,oldAlpha 步首物理温度和气相份额，整个物理区间保持不变。
    /// @param[in] alpha 本段末气体份额。只读规范格，无需再从面量重算。
    /// @param[in] end 当前段末的序号 1..N，决定占位版本。末段后可按需读取交接前温度。
    void equilibrate(const State::DistributedFieldView& oldT,const Array& oldAlpha,const Array& alpha,int end);
    /// @return 步末交接前温度 [K]，一层 COPY 已完成，只读至 finalize。
    const Array& donorTemperature() const {return temperature_;}
    /// @brief 按最终接受的相量与全部有向显热增量收账。须在点占位交换和物理温度提交前调用。
    /// @param[in] exchanged 非空时为气体、液体的净交接温度矩 [K]，分别占连续两列，按整格面积归一。
    /// @param[in] oldT,oldAlpha,alpha 分别为物理步首温度、步首解析气量和交接后的解析气量。
    void finalize(const State::DistributedFieldView& oldT,const Array& oldAlpha,const Array& alpha,const Array* exchanged);
    /// @return 初始值或最终可向两层注册场发布的温度 [K]，步内须先完成 finalize。
    double temperature(int c) const {return temperature_[c];}
    /// @brief 单位空向厚度的局部热量收支 [J/m]。规范格和规范面各自求和，借用流动已有的归约。
    struct Balance {
        double energy=0.,change=0.,advectionOut=0.,conductionOut=0.,jouleInput=0.,defectL1=0.;
        double exchange=0.,exchangeL1=0.; ///< 交接引起的显热净搬运及其逐格绝对值之和 [J/m]。
    };
    const Balance& balance() const {return balance_;}
private:
    using Heat=FDM::ImmiscibleInput::Thermal;
    const PlanarGrid& grid_;
    const Heat& input_;
    const PlanarGrid::Displacement* const volume_;
    const Heat::Properties capacity_; ///< 各相 ρ cp [J/(m³ K)]。
    Array conductive_; ///< 选步后为面热导，推进后为轴正向热流 [W/m]。无导热时不分配。
    Array temperature_,gasFace_,liquidFace_; ///< 步内温度及两相的扫掠量乘给体温度，面量已除 h₀²。
    Array pointFace_,pointDonor_; ///< 排液点相独有。各向的 J T 与该段第一向后的点股给体 [K]。
    Array increment_; ///< 本地规范行自物理步首开始的显热密度增量 [J/m³]，含一次全步源和已消费段的收支。
    Array intermediate_; ///< 仅用于分向。前列为气，后列为液，只有次向有真实流出的给体可读。
    Balance balance_;
    int side(const PlanarGrid::Face& face) const;
    void prepareSource(const State::DistributedFieldView& oldT,const State::DistributedFieldView* oldHeating,
                       const Array& oldAlpha,double dt);
    double netIn(const Array& face,int c) const;
    double initialProperty(const Heat::Properties& field,const Array& alpha,int c) const;
    void sweepPoints(int first,int sub);
    void prepareSecond(const Array& oldAlpha,const GeometricTransport& transport,int first);
};
} // namespace SF::SolverAlgorithm
