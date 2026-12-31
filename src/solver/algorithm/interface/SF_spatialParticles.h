#pragma once
/// @file SF_spatialParticles.h
/// @brief 真实三维格心点相的运动、旧宿主取样、接受时刻的距离观测与跨块迁移。
#include "SF_spatialDisplacement.h"
#include "SF_dragRows.h"
#include "SF_liquidResponse.h"
#include "SF_particleCoalescence.h"
#include <memory>
#include "core/config/types/SF_particles.h"
#include "core/config/types/SF_immiscible.h"

namespace SF::SolverAlgorithm {

/// @brief 离散点的唯一运行态由宿主格持有。参与同一体积计划，不持有时钟或流场。
/// @details current_ 只在完整候选接受时轮换，pending_ 的宿主信息在位移至迁移之间保持旧值。
class SpatialParticles {
    using Vec=SpatialSampling::Vec;
    using Array=SpatialSampling::Array;
    using Input=FDM::ParticleInput;
    using Model=FDM::ImmiscibleInput;
public:
    /// @brief 由所有分区同时建立。借用固定格拓扑、执行接口和冻结的模型，核对每个初值的唯一持有者。
    /// @param[in] inlets 由体积工作区持有。点样本、交回和试删后捕获的距离均读取相同的物理入口。
    SpatialParticles(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const CartesianBox& grid,
                     const SpatialInlets& inlets,const Model& carrier,const Input& input,
                     const std::vector<Pressure::FaceProjection::Face>& faces);
    /// @brief 同步旧宿主的插值有效性，保存本步速度与响应，给出本区的限步 [s]。由外层取全域最小值。
    /// @details 纵向约束仅作用于全域步首存在的点，本区无点时仍遵守同一全域约束。
    /// @param[in] alpha,u 同一已接受时刻的气量和三列速度，读一层含角 COPY。
    double stepLimit(double cfl,double maximum,const Array& alpha,const Array& u);
    /// @brief 反作用冲量与力矩本地和 [N·s, N·m·s]，功和耗散 [J]。仅在 snapshot 和动量预测后完整。
    struct Balance {
        Vec reaction{},pointDrag{},body{},change{},fluidMoment{},pointMoment{};
        double fluidWork=0.,pointWork=0.,dissipation=0.;
        int iterations=0;
        double residual=0.;
    };
    /// @brief 仅当声明反作用时返回本区预算，跨区全域和由体积收支统一形成。
    const Balance* balance() const {return drag_?&drag_->balance:nullptr;}
    /// @brief 按实际区间冻结响应。隐式时求解双向阻力，保留统一冲量及球速差，不写入物理状态。
    void snapshot(double dt,const Array& u);
    /// @brief 以输运后真实格质量将 -W I 累加至格心速度候选 [m/s]，不触及副本。
    void applyImpulse(const Array& alpha,Array& prediction) const;
    /// @brief 无惯性点按旧流速位移 [m] 后转交候选，状态尚未发布。
    void trace(double dt);
    /// @brief 球先写位置候选再更新速度，最后一起转交。两次调用使用同一时长 [s]。
    void drift(double dt);
    void accelerate();
    /// @return 投影速度含角 COPY 的最小层数。液体特征线跨入邻块后样条还会再读一层。
    int projectedDepth() const {return liquid_?2:1;}
    /// @brief 液体路径取旧速度漂移，球另按自身旧速度漂移。本次调用计算球的速度并转交完整候选。
    /// @param[in] dt 已接受的区间长度 [s]。transported 是扫掠后气量，projected 是投影后的三列格心速度。
    /// @details 旧宿主计算，两个端点均需两层角点 COPY。任一模板含气体或不完整时全部分区共同拒绝。
    void accelerateInLiquid(double dt,const Array& transported,const Array& projected);
    bool hasCoalescence() const {return bool(merges_);}
    bool limitsByContact() const {return input_.binarySticking==Input::Detection::FrozenEntry;}
    /// @brief 所有分区按相同稳定区间隔离首次入射，保存本批候选，不提交运动。返回全域上界 [s]。
    double contactLimit(double stable);
    /// @brief 按实际步长 [s] 配对。只写旧宿主上的两份候选和事件账，父体积仍由步首记录供扫掠。
    void coalesce(double dt);
    /// @brief 按三轴轮换顺序沉积占位与面通量，然后将点对迁至新宿主。
    void displace(int first);
    /// @return 借用已发布的点体积和面工作区，仅有限占位时非空。
    const SpatialDisplacement* displacement() const {return volume_.get();}
    /// @return 本步点扫量的速率上界 [m/s]，在 stepLimit 后可读。
    double sweepSpeed() const {return sweepSpeed_;}
    /// @return 占位模式允许的最小载流体体积份额，给出容量和稳定步的下界尺度。
    double capacity() const {return 1.-*input_.maximumFraction;}
    /// @brief 端点交接。gas 为欧拉气相分数变化，积分前的动量、动能转入以体积密度计。
    /// @details 记录数是全域整数，收支只在规范格或持有者上加和。与本次端点候选同寿命。
    struct Transfer {
        Array gas;
        Vec momentum{};
        double kinetic=0.,pointKinetic=0.,gasL1=0.,momentumL1=0.;
        std::int64_t before=0,captured=0,released=0,last=-1;
        int captureGroups=0,releaseGroups=0,gapRounds=0;
        int apertureGroups=0,jointRejected=0; ///< 启用开口判据时的初始组数与排液耦合额外否决数。
        bool spherical=false; ///< 全体分区在实际球形交回时一致为真，局部行可以为空。
        std::vector<SpatialRelease> cells;
        bool changed() const {return captured || released;}
    };
    const Transfer* exchange() const {return transfer_?&*transfer_:nullptr;}
    /// @brief 端点全部交接完成后，将规范格的气量变化 COPY 至共享副本。
    void publishExchange();
    /// @brief 对已迁移的完整点支撑交回气体。准备本轮交换工作区，返回是否到达捕获时刻。
    /// @param[in,out] alpha,u 本轮端点欧拉气量和三列载流体速度，后者由 HOW 选择预测或投影候选。只改规范格，调用方在返回后 COPY。
    /// @param[in] normal,intercept 交回前有限切面，三层含角 COPY。begin,end 为区间两端的秒数。
    /// @param[in] temperature 若有共同温度，读取交回前已完成输运的规范格候选值 [K]。
    /// @param[in,out] viscous 仅前置且独立选择黏性面权时，借用预测中的三列黏性增速 [m/s]。
    /// 按同一交回配额改写规范行，由面装配同步。三线性格心捕获保持本征速度及此分量不变。
    bool releaseGas(Array& alpha,Array& u,const Array& normal,const Array& intercept,const Array* temperature,
                    Array* viscous,double begin,double end,std::int64_t step);
    /// @brief 捕获符合条件的完整六邻接气区。气量转为格心求积记录，保留其独立体积和交接时的载流体速度。
    /// @param[in,out] alpha 已完成本端点交回与 COPY 的欧拉气量。捕获后由调用方重测距。
    void captureGas(Array& alpha,const Array& u,const Array& normal,const Array& intercept);
    /// @brief 全部方程成功后接收新宿主的记录。初值不需要此步。
    void accept();
    /// @brief 仅在规定的已接受时刻观测，统一按整数 ID 发往日志持有者。
    /// @details 速度和距离读一层，气量、切面法向及小相深度对有限边界查询读三层。
    void report(std::int64_t step,double time,const Array& u,const Array& alpha,const Array& phi,
                const Array& normal,const Array& intercept) const;
private:
    using Record=SpatialRecord;
    /// @brief 只路由被选中支撑的持有行，写回体积分数、速度和本区交接账。调用者负责更新热与界面。
    /// @param[in,out] viscous 可选的格心黏性增速 [m/s]，与载流体速度一同交付组持有者，按液体净差混合并返回原格。
    /// @param[in] component 各来源的共同排液组号。空表表示本次没有共用格。
    /// @param[in] keys 共用格出现时用有序原组最小点号定位来源。重排前 pending_ 仍保留全部记录。
    void returnSpheres(Array& alpha,Array& u,const Array* temperature,Array* viscous,Array owners,
                       const std::vector<std::vector<int>>& cells,const Array& mark,
                       const std::vector<int>& component,const std::vector<std::int64_t>& keys);
    struct Motion {
        Vec u{},drag{},body{},increment{}; ///< 步首流速、阻力和浸没重力加速度、区间球速差。
        double tau=0.; ///< 球的动量松弛时间 [s]。
    };
    struct Drag {
        struct Point {
            std::int64_t id;
            SpatialSampling::Stencil at;
            Vec slip,body; ///< 步首相对速度 [m/s] 和浸没重力 [m/s²]。隐式时在消元前扣除 dt b。
            double tau,mass; ///< 本记录的松弛时间 [s] 和代表质量 [kg]，捕获后可以逐点不同。
            double factor=0.; ///< 隐式消元质量 m dt/(tau+dt) [kg]。
            Vec impulse{}; ///< 本次点阻力冲量 [N·s]。
        };
        std::vector<Point> points; ///< 先列旧宿主，再列本块规范行需要的只读系数，每对 (ID,块) 一份。
        std::vector<DragLink> links;
        std::vector<DragRow<3>> rows;
        Array increment; ///< 隐式搜索方向或增量，按 x,y,z 分列。仅正权重格和所需邻区有效。
        double mass=0.,distance=0.; ///< 代表球总质量 [kg]，本步漂移的 1 范数预算 [m]。
        bool remote=false;
        Balance balance;
    };
    std::optional<Drag> drag_;
    std::optional<ParticleContacts<3>> merges_;
    void contactPairs(double duration,bool proposing);
    void publishMerges(std::int64_t step,double time) const;
    double diameter(int units) const {return aggregateDiameter(input_.sphere->diameter,units);}
    std::optional<Transfer> transfer_;
    std::int64_t lastAssigned_=-1,population_=0; ///< 唯一编号水位和已接受的全域记录数，不保留跨区点表副本。
    double sweepSpeed_=0.; ///< 任何规范格出入点扫量的速率上界 [m/s]，不包括总面速度。
    Field& mesh_;
    const int block_,n_;
    FDM::IExecutionRuntime& runtime_;
    const CartesianBox& grid_;
    const Model& carrier_;
    const Input& input_;
    SpatialSampling sampling_;
    std::optional<LiquidResponse> liquid_; ///< 单向附加质量使用的常量，运行时不持有第二份物理场。
    std::unique_ptr<SpatialDisplacement> volume_;
    std::vector<Record> current_,pending_;
    std::vector<Motion> motion_;
    Vec velocity(const Record& p,const Array& u) const;
    void migrate();
    /// @brief 只装配步首实际非零的转置支撑，返回显式/冻结交换的安全区间 [s]。
    /// @param[in] minimumTime 步首冻结球速松弛时间的全域下界 [s]，双向隐式交换不使用本限步量。
    double prepareRows(double maximum,const Array& alpha,double minimumTime);
    /// @return 使用端点球速时满足漂移限制的时间上界 [s]，步首质量、模板和松弛参数必须就绪。
    double endLimit(double maximum,const Array& alpha,double& upper) const;
    void require(bool valid,const char* why) const;
};
} // namespace SF::SolverAlgorithm
