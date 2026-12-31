#pragma once
/// @file SF_electric.h
/// @brief 稳态电流的欧姆定律和材料闭合，及可选的三维自磁场、焦耳导热边值问题。
#include "core/config/types/SF_linearSolverConfigTypes.h"
#include <array>
#include <optional>

namespace SF::FDM {
/// @brief 以电势 [V] 约束电流密度 [A/m²] 的散度。给定三维导体、三维及平面两相载流体共用电流定向及电势标定。
struct ElectricInput {
    enum class Law { Electrostatic, Inductionless };
    Law law; ///< 后者在欧姆定律中计入 U × B。B 为外场，选择 totalField 后再加同代的磁静力自场。
    enum class Velocity { Cell, OppositeFaces };
    Velocity carrierVelocity=Velocity::Cell; ///< 欧姆定律和功共用同一速度。后者从已投影的相对两面取平均。
    enum class FloatingReference { LowestCell, MaxDiagonal };
    FloatingReference floatingReference=FloatingReference::LowestCell; ///< 无电极也无指定参考的导电片，按格号或最大未定标对角元选零点。
    bool weightedReference() const {return floatingReference==FloatingReference::MaxDiagonal;}
    /// @brief 向量或面列的不动点。用未松弛的映射缺陷验收，松弛仅用于形成下一次初猜。
    struct Picard {
        int maxIterations;
        double relativeTolerance; ///< 乘本轮映射结果分量的全域最大绝对值。
        double absoluteTolerance; ///< 自场单位 T，定势供气法速单位 m/s。
        double relaxation=1.;
    };
    std::optional<double> relativeSupplyTolerance; ///< 逐个通电气口面的相对产气缺陷上限。与法速收敛条件同时满足。
    std::optional<Picard> electrodeIteration; ///< 定势供气且有 U × B 时按法速迭代，压力与电荷同代收敛。
    /// @brief 常磁导率的磁静力约束，n × A = 0、∂n A_n = 0。可由流体模型显式选取自场反馈。
    struct SelfField {
        enum class Coupling { OneWay, TotalField };
        Coupling coupling=Coupling::OneWay; ///< 单向输出，或在流体的洛伦兹力和所选动生电压中加上自场。
        std::optional<Picard> iteration; ///< 只有总场动生电流存在闭环。静电电流与自场无关。
        double permeability; ///< 磁导率 [H/m]，必须有限且为正。
        std::array<double,3> initial; ///< 各分量对面均值的线性初猜 [T m]，常矢量的面对半差为零。
        LinearSolverConfig linear; ///< 标量均值与半差共用同一种线性求解配置，独立于电势。
        bool staggeredSamples=false; ///< 输出每个规范格六个面电流及磁矢势和十二条棱的 B，仅供小网格复核。
    };
    /// @brief 给定三维导体的稳态导热，仅由电流已发布的体焦耳热驱动，无温度反馈。
    struct HeatConduction {
        /// @brief 温度端 [K]。有换热系数 [W/(m² K)] 时给环境温度，否则直接给表面温度。
        struct Bath {
            double temperature;
            std::optional<double> heatTransferCoefficient;
        };
        double thermalConductivity; ///< 常导热系数 [W/(m K)]，与电导率无关。
        double initial; ///< 常温度初猜 [K]，不表示瞬态初值。
        std::array<std::optional<Bath>,6> boundary; ///< −x,+x,−y,+y,−z,+z。空项为绝热，至少一侧接温度端。
        LinearSolverConfig linear; ///< 温度的独立线性配置。
    };
    /// @brief 给定三维导体，不从相状态查物性。σ(x)=σ₀+grad(σ)·x [S/m]，按真实格心坐标 [m] 求值。
    struct Conductor {
        double conductivity;
        std::optional<HeatConduction> heatConduction;
        std::array<double,3> conductivityGradient{}; ///< [S/m²]，原点在物理坐标零点。
        std::array<double,3> magneticField; ///< 给定磁感应强度 [T]。
        std::array<double,3> velocity{}; ///< 仅动生电压使用的给定速度 [m/s]，不参加流体时间推进。
    };
    std::optional<SelfField> selfField; ///< 电流的可选磁静力约束，给定导体与三维流体共享一套磁绝缘方程。
    bool totalField() const {return selfField && selfField->coupling==SelfField::Coupling::TotalField;}
    std::optional<Conductor> conductor; ///< 与相混合闭合互斥。存在时求解三个方向的有向电流。
    double liquid=0.,gas=0.; ///< 流体按体积分配的电导率 [S/m]，严格为零的区域为理想绝缘体。
    std::optional<double> dispersed; ///< 排液球所占份额的有效电导率 [S/m]。与解析气量交接时等于气体电导率。
    /// @return 相组成允许整格绝缘时按端点正电导支撑分片定标。点占位上限小于 1，不会单独占满一格。
    bool insulatingPhase() const {return !conductor && (liquid==0. || gas==0.);}
    std::optional<std::array<double,3>> spatialField; ///< 三维体积分数相流的均匀外磁感应强度 [T]。给定导体另由 conductor 提供。
    double magneticZ=0.; ///< 平面原点的面外磁感应强度 [T]，无梯度时全域相同。
    std::optional<std::array<double,2>> magneticZGradient; ///< 给定 dBz/dx、dBz/dy [T/m]。坐标为网格的物理坐标。
    std::array<std::optional<double>,6> potential; ///< −x,+x,−y,+y,−z,+z。固定电极端电势 [V]，与同侧 normalCurrent 互斥。平面仅用前四项。
    std::array<std::optional<double>,6> normalCurrent; ///< 按单位面积规定外向电流 J·n [A/m²]。两种电极条件均空时绝缘。
    /// @return 需要核对浮置导电片的给定非零电流相容性。固定电势的连通片可通过定势端返回。
    bool drivenCurrent() const {
        for(const auto& j:normalCurrent)if(j && *j!=0.)return true;
        return false;
    }
    /// @brief 电极面比接触电阻 [Ω m²]，与 potential 同序。平面仅使用前四项，全部为零则不分配功率列。
    /// @details 外向电流 Jn 满足 φ导体表面 − φ电极端 = R Jn。静止接触层的耗散独立于体积焦耳热。
    std::optional<std::array<double,6>> contactResistance;
    double initial; ///< 第一次线性求解的初猜 [V]，初始输出由求解结果给出。
    int referenceCell=-1; ///< 无定势电极时的规范活动行，定势情形下没有额外定标。
    double referenceValue=0.; ///< 参考行的指定电势 [V]。
    LinearSolverConfig linear; ///< 与流体压力独立选择，按活动单元唯一持有者建行。
};
}
