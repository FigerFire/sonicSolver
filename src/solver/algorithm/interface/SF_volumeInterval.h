#pragma once
/// @file SF_volumeInterval.h
/// @brief 共享的体积分数、距离、动量和压力步首状态与区间次序。几何维度只决定空间工作区。
#include "solver/algorithm/SF_equationBinding.h"
#include "SF_fluxSections.h"
#include "solver/system/SF_numericalSystem.h"
#include <iosfwd>
#include <vector>

namespace SF::SolverAlgorithm {

/// @brief 由 bindVolumeOperator 在首个体积操作创建一份，由同一计划的回调共同持有。
/// @details 格心 STATE 归物理场注册表。可选电极面密度按规范面稀疏持有。old_、velocity_ 借用同代邻区，
///          pressure_ 是压力求解工作值，candidate_ 在投影成功时才可提交。
///          两层空向格用单层临时布局，物理三维用整块布局。没有独立的步号、时钟或 MPI 通信器。
class VolumeInterval {
public:
    virtual ~VolumeInterval()=default;
    /// @return 本区间允许的正时长 [s]。外层时间配方还会按写出与终点缩短。
    virtual double stepSize()=0;
    /// @brief 绑定外层已确定的时长并记录步首版本。附加模型可在此生成与本区间一致的冲量。
    virtual void snapshot();
    /// @brief 以步首面法速形成唯一有向的气液及质量扫掠量，并写候选气量。
    virtual void sweep()=0;
    /// @brief 仅当声明显热输运时，按累计热量和末端相量恢复共同温度候选。
    virtual void transportHeat()=0;
    /// @brief 仅 levelSetTransport 活动时预测距离，再以输运体积约束切面并重测距。
    virtual void transportDistance()=0;
    virtual void correctDistance()=0;
    /// @brief 未输运距离时，由已扫掠的气体分数直接确定切面、距离及曲率。
    virtual void rebuild()=0;
    /// @brief 消费同一组面质量形成格心动量。前置交接时先返回，否则继续组装预测面速和压力响应。
    virtual void predict()=0;
    /// @param[in] anotherCorrection 本次投影后是否仍有同一物理区间的压力校正。
    /// @details 前置交接时先按新相量组装面速与响应。返回时压力及工作速度已校正，动生供气的试算留给电流迭代，均尚未提交。
    virtual void project(bool anotherCorrection)=0;
    /// @brief 按步首速度推进无惯性点，或分开计算小球的位移与速度。两者在完整候选就绪时迁移。
    virtual void trace()=0;
    virtual void drift()=0;
    virtual void accelerate()=0;
    /// @brief 读取投影后的纯液终速，沿未扰动液体特征线计算附加质量响应。候选球在写完速度后迁移。
    virtual void accelerateInLiquid()=0;
    /// @brief 二体完全黏结约束。读取未迁移的速度与位置候选，后续两条轨迹仍由旧宿主持有。
    virtual void coalesce()=0;
    /// @brief 仅有限占位时执行。把点扫量及端点体积速度发布到规范面，再按新宿主转交候选。
    virtual void displace()=0;
    /// @brief 在 HOW 选定的格心速度版本上交接气量和动量，重建受影响的几何。
    /// @details 前置时就地改写惯性预测，若面插值或采样单独读取其中的黏性增速，该分量也随同一配额更新。
    /// 后置时改写投影候选，保持已投影的总面速度与投影时刻的应力样本。
    virtual void transferGas()=0;
    /// @brief 按计划求端点电流。定势供气先取有向面电流，再由投影后的速度完成力和功的核算。
    virtual void charge()=0;
    /// @brief 检查终态顺序，发布物理场和代次，记录收支，最后轮换步首工作区。时钟由外层提交。
    virtual void accept()=0;

protected:
    explicit VolumeInterval(const EquationBindingInput& input);
    using Array=std::vector<double>;
    using View=State::DistributedFieldView;
    // LocalProjected 仅持有行有效，只允许下一轮使用另外同步的动量迭代值。
    enum class Version {
        Accepted,Old,Swept,Heated,Transported,Geometry,Inertial,Predicted,FaceCurrent,ElectrodeTrial,LocalProjected,Projected,
        Drifted,Accelerated,Collided,Displaced,Routed,Partitioned,Exchanged,Charged,Magnetized
    };
    State::StateBundle& state_;
    FDM::IExecutionRuntime& runtime_; ///< 借用执行服务的全域归约与副本交换。
    const FDM::ImmiscibleInput& model_;
    std::vector<std::vector<SectionFace>> sections_; ///< 每个截面只持有规范内面的槽和当前步累计量，下一次 sweep 覆写。
    /// @brief 逐面分离正反量并加入本步 SUM。measure 为参考面积 [m²] 或格体积 [m³]。
    /// @param[in] pointSweep 需要排液时借用整步点体积扫量。其物理体积另计，不加入载流体质量。
    /// @param[in,out] sums 追加气、液正反量和有向载流质量，排液时另附点正反量。
    /// @return 新列在 sums 中的起始位置。空截面不追加列。
    std::size_t appendSections(Array& sums,double measure,const Array* pointSweep) const;
    /// @brief 仅由日志发布端读取同一次接受操作已 SUM 的截面列。按正轴输出，平面按单位空向长度计量。
    void writeSections(const Array& sums,std::size_t offset,bool displaced) const;
    const System::TimeStepPolicy limit_;
    const bool advectsDistance_; ///< 绑定时由实际 distance.advect 操作确定。仅限制对应旧面的寿命和选步。
    const bool transferPredictor_; ///< HOW 已选择在单元预测后交接。面预测读取该次交接的结果。
    /// 仅按面动生供气借用解析后的唯一电磁迭代参数，静电供气则为空。
    const FDM::ElectricInput* feedCoupling_;
    const bool currentFeedback_,storedFeed_; ///< 全域一致。直接定势反馈和面库存可分属不同端子。
    struct FeedFace {
        int axis,exterior,cell; ///< 正坐标轴、外向符号及贴壁格的本地槽号。
        std::size_t slot; ///< 与面工作区下标同宽，三维槽号含轴向偏移。
        double next=0.; ///< 正轴候选法速 [m/s]。直接动生入口可迭代，库存给出的端点值在整个校正内固定。
        std::size_t side() const {return 2*axis+(exterior>0);}
    };
    std::vector<FeedFace> feedFaces_; ///< 只含直接定势供气的规范面。
    struct SurfaceGas {
        FeedFace face;
        double area; ///< 物理边界面积 [m²]，平面按单位跨距取切向宽度 [m]。
        double inventory,pending; ///< 面密度 [kg/m²]。唯一已接受值及本步候选，后者在扫掠前写入。
    };
    std::vector<SurfaceGas> storedFaces_; ///< 仅按实际持有的暂存面分配。给定电流与定势电极共用。
    /// @brief 网格绑定时登记一个变法速面的槽与度量，读取编译的初始面密度和释放律。
    void bindFeedFace(FeedFace face,double area);
    /// @return 与本步其他限制共同使用的时间上界 [s]，一阶面释放要求 dt 不大于停留时间。
    double surfaceStepLimit() const;
    /// @brief 用步首正轴面电流 [A/m²] 和状态时钟的实际 dt 形成唯一候选，不提交、不改面扫量。
    void advanceSurface(const Array& current);
    /// @brief 验收前全域核准端点面电流的生成方向和可表示性，含初始端点。
    void checkSurfaceCurrent(const Array& current) const;
    /// @brief 仅在物理接受且所有收支消费者读完后，以候选替换该面唯一的已接受库存。
    void commitSurface();
    /// @brief 逐面核对实际压力边界和动生电流，归约全局未松弛误差。只在需重算时写下一次猜测。
    /// @param[in] current,speed,base 同一轮规范面的正轴电流密度 [A/m²]、投影速度和无压法速 [m/s]。
    /// @param[in] initial,count 是否初始投影和从一开始的试算轮次。
    /// @param[in,out] first 记录本端点第一轮的无穷范数 [m/s]。耗尽轮次或反向反应则全域失败。
    bool electrodeConverged(const Array& current,const Array& speed,const Array& base,
                            bool initial,int count,double& first);
    /// @return 面电流密度 [A/m²] 经外向投影、反应和速度约束，回到正轴速度 [m/s]。
    /// @param[in] axis,exterior 正坐标轴编号，及由流体指向电极的外法线符号 −1 或 +1。
    /// @param[in,out] valid 累积反应方向和可表示性检查。调用者在读取结果前对全域核准。
    double mappedSpeed(int axis,int exterior,double current,bool& valid) const;
    const System::GasInletLaws& gasInlets_; ///< 编译数值系统所有。面电流试算和接受后的独立积分核对共用。
    View &a_,&u_,&p_,&rho_,&mu_,&rhoU_,&distance_,&curvature_;
    View* cutNormal_; ///< 单位格中朝向液相的切面或截线法向，仅在有相应登记时写出。
    View* heightWeight_; ///< 高度曲率份额，与同一步曲率共用发布时刻。
    Array old_,velocity_,pressure_,candidate_;
    EquationInterval stamp_;
    Version version_=Version::Accepted;
    /// @brief 新的步长提议前验证已接受版本。外部改写会使切面、投影面速和工作区邻区同时过期。
    void requireAccepted() const;
    /// @brief 将本侧实际扫入体积 [m³]、可选的步首与候选库存和应释放量 [kg] 加到已有 SUM 批次末端。
    void appendFeedBudget(Array& sums,std::size_t side,double gas) const;
    /// @brief 以步首电流独立核算扫入质量与库存增量。平面各积分按单位跨距。
    /// @param[in] side,amps 物理侧编号和步首全域外向电流 [A]。
    /// @param[in,out] offset 在全域归约后的 sums 中顺序读取本端子各量，移至下一端子首项。
    void writeFaradaicBalance(std::ostream& out,std::size_t side,double amps,const Array& sums,std::size_t& offset) const;
    /// @brief 只在本端点各物理场完整写回后保存相分数和速度代次。
    void rememberAccepted();
    void check(Version expected,const char* operation) const;
private:
    unsigned long long alphaGeneration_=0,velocityGeneration_=0;
};

} // namespace SF::SolverAlgorithm
