#pragma once
/// @file SF_conductorCurrent.h
/// @brief 给定导体与载流三维流动共用电流和磁静力约束。固定导体另可选稳态导热。
#include "SF_cartesianBox.h"
#include "SF_faceProjection.h"
#include <array>
#include <cstddef>
#include <memory>
#include <optional>
#include <vector>

namespace SF {
namespace FDM { struct ElectricInput; }
namespace Math { struct Vector3; }
namespace State { struct StateBundle; }

namespace SolverAlgorithm {
class SpatialMagnetic;
/// @brief 同一稳态计划中由电荷约束交付的直角网格及可选面电流，供磁场和导热借用。
/// @details 沿用 CartesianBox 的完整几何与格号。自场还保留已同步的正向面电流密度 [A/m²]，
///          current[d*N+c] 是格 c 的正侧面，低端边界使用外层槽号。仅导热时 current、natural 为空。
struct ConductorFaces : CartesianBox {
    std::vector<double> current;
};

/// @brief 从给定的 σ、B 及可选 U 求一次 div J = 0，并以同一组规范面电流求力、热和功率。
/// @param[in] mesh,block 每进程一个同向非周期块。使用全部实际格心 [m]，各轴格距独立，至少一层外区。
/// @param[in] runtime 全体参与者按同序进入。共享格和有向面由持有者 COPY，积分只计持有者并全局 SUM。
/// @param[in] input 含 conductor 物性、六面绝缘或定势闭合、全绝缘参考及电势线性求解配置。
///                  定势给定金属端电压 [V]。各定势面可串联非负面比接触电阻 [Ω m²]，缺省为零。
/// @param[in,out] state 写回并标记登记的电势、电导率、磁感应强度、电流密度、洛伦兹体积力和焦耳热源，
///                      动生项启用时还发布给定速度。仅真实格可读，不更新时间、步数或 halo 深度。
/// @param[out] accepted 有下游约束时转交格网，只有自磁场还需已 COPY 的规范面电流。空指针时不保留。
/// @details 除下游借用的面量，工作区仅本次调用有效。接触损耗按规范外面分别积分并全局求和 [W]，不加入 jouleHeating。
///          非均匀或错配网格、非正电导率及不可表示的电量均报错。
void solveConductorCurrent(Field& mesh,int block,FDM::IExecutionRuntime& runtime,
                           const FDM::ElectricInput& input,State::StateBundle& state,ConductorFaces* accepted);

/// @brief 同一固定三维网格上的电势约束工作区。每个规范格一条代数行，与机械压力分开求解。
/// @details 用已同步的端点相量及速度准备三向规范面电流，核算体积力、体热和六端电功。
///          所有进程同序求解和发布。临时量仅随本次成功求解有效，下一次求解开始即失效。
///          随相导电支撑变化时按六邻面重建整数分片，电极或片内单一参考格确定相对电势。
class SpatialCurrent {
public:
    using Array=std::vector<double>;
    /// @param[in] mesh,block,runtime 本地物理块、块号和统一运行服务。每进程一个同向非周期块。
    /// @param[in] input 两相非负电导、均匀外场、六端电势或绝缘、可选接触电阻与独立的电势线性配置。
    /// @param[in] grid 同一流体区间已核对的完整直角网格。借用以上对象，生存期须覆盖本工作区。
    SpatialCurrent(Field& mesh,int block,FDM::IExecutionRuntime& runtime,
                   const FDM::ElectricInput& input,const CartesianBox& grid);

    /// @brief 定势产气在压力投影前只求 div J = 0。只接受不含动生项的流体，借用相量至同一端点的 solve。
    /// @param[in] alpha,occupied 运输终态的气量与可选点占位。两者各有 N 个槽，真实格已就绪。
    /// @return 本对象持有的三列有向面电流密度 [A/m²]，已完成 COPY。下一次求电势时失效。
    /// @param[out] predicted 暂借已经完成的相候选三列，求解时存有向电流预测 [A/m²]，返回后即可复用。
    /// @details 须先消费步首热源。两种载流速度都保留步首洛伦兹力，直到最终投影与功率闭合。
    const Array& projectInlet(const Array& alpha,const Array* occupied,Array& predicted);

    /// @brief 端点电流及功率闭合。已调用 projectInlet 时复用同代 J，否则先求 div J = 0。
    ///          外场闭合直接形成预算。总场闭合只产生电流初猜，等待同代自场。
    /// @details 总场时借用端点速度等输入到 completeMagnetic 完成，期间不能修改它们或发布电磁场。
    /// @param[in] alpha 气相体积分数，N = mesh.TotalSize() 个槽。存在正份额导电材料时混合值必须可表示为正。
    /// @param[in] u 同代格心速度 [m/s]，三列各长 N，已有真实副本及一层域内邻格。
    /// @param[in] speed 对面模式读取已 COPY 的载流体本征法速 [m/s]。正侧面在 axis*N+cell，格心模式不读。
    /// @param[in] occupied 选择排液时借用端点点相体积分数，与 alpha 同代。每格按液、气、点三相体积加权。
    /// @param[in] step,time 所求端点的步号、时刻 [s]，仅用于标明发布记录，不推进物理时钟。
    /// @param[in] fixedNormal −x,+x,−y,+y,−z,+z 各外侧是否约束法速。仅对面平均速度的力与功分账使用。
    void solve(const Array& alpha,const Array& u,const Array& speed,int step,double time,
               const std::array<bool,6>& fixedNormal,const Array* occupied);

    /// @brief 电流之后的磁静力约束与可选的同端点反馈。只写候选，不提交场。全体进程共同判收敛。
    /// @param[in,out] magnetic 共用同一电流网格的安培方程工作区。收敛时其输入面电流仍是当前电流。
    void completeMagnetic(SpatialMagnetic& magnetic);
    /// @brief 将已求解的电势、电导率、外场、电流、体积力、体热及可选对面平均速度写入已登记的真实格。
    /// @param[in,out] state 同一端点的流体状态应先发布。更新电磁字段版本并记录收支，不改时钟与外层。
    /// @details 绝缘格填共同电势零位，仅为显示约定，所有相邻面电流、体热及洛伦兹力均为零。
    void publish(State::StateBundle& state) const;
    /// @return 格心洛伦兹体积力分量 [N/m³]。本地真实格及一层域内副本可读。
    /// @param[in] cell,axis 含外层的本地槽号及正轴分量 0、1、2。上一次 solve 成功后可读，含静电供气等待压力的对面配对阶段。
    double force(int cell,int axis) const;
    /// @return 同一端点的体焦耳热 [W/m³]。仅在端点闭合后、下一次电流预测前可读，不含外部接触层损耗。
    double heating(int cell) const;
    /// @return 完成当前电荷与可选自场迭代后某一物理侧的全域外向电流 [A]，按 −x,+x,−y,+y,−z,+z 排列。
    double terminalCurrent(std::size_t side) const {return sums_.at(side);}
    /// @return 与最近电荷解一致的三列有向面电流密度 [A/m²]。借用至下次 solve，禁止从格心值重建。
    const Array& faceCurrent() const;
    /// @return 由当前载荷估计位移上限，动生时再计磁阻尼。返回本地时间上限 [s]，由流体统一取全域最小值。
    /// @param[in] cfl,maximum,minimumDensity 当前 Courant 限额、已有上限 [s] 和两相最小密度 [kg/m³]。
    double stepLimit(double cfl,double maximum,double minimumDensity) const;
private:
    // 给定导体只求一次，结束时可向自场移交同一份规范面电流。
    friend void solveConductorCurrent(Field&,int,FDM::IExecutionRuntime&,const FDM::ElectricInput&,
                                      State::StateBundle&,ConductorFaces*);
    SpatialCurrent(Field&,int,FDM::IExecutionRuntime&,const FDM::ElectricInput&,const CartesianBox&,double origin,State::ExchangeKind copy);
    struct Flow {
        const Array& alpha;
        const Array& cells;
        const Array& speed;
        const std::array<bool,6>& fixedNormal;
        const Array* occupied;
    };
    Math::Vector3 carrier(const Flow* flow,int cell) const;
    State::DistributedFieldView column(const char* name,Array& data,int components) const;
    void evaluate(const Flow* flow);
    bool gatherVelocity(int cell,const Array& speed);
    void assemble(const Array* alpha,const Array* occupied,const Flow* flow,Array& predicted);
    // 投影前的电流只依赖相量。此借用阻止求功时把同一份 J 与另一组气量或点占位配对。
    struct MaterialState {const Array& alpha; const Array* occupied;};
    std::optional<MaterialState> inlet_;
    void projectCurrent(const Flow* flow,bool changed,Array& predicted);
    void balance(const Flow* flow,const SpatialMagnetic* feedback);
    std::optional<Flow> pending_; ///< 总场闭合在两条方程调用间借用的端点数据。完成预算后失效。
    Array trial_; ///< 三列动生项的自场初猜。成功后用本次同端点磁场更新下次初猜，仅 Picard 分配。
    int iterations_=0;
    double residual_=0.,scale_=0.,lagPower_=0.;
    Field& mesh_;
    const int block_;
    FDM::IExecutionRuntime& runtime_;
    const FDM::ElectricInput& input_;
    const CartesianBox& grid_;
    const std::size_t n_;
    const double origin_; ///< 第一电极端势或全绝缘参考值 [V]。矩阵只解相对电势。
    Pressure::FaceProjection projection_;
    Pressure::FaceProjection::ElectricalRegions regions_; ///< 仅理想绝缘相分配行分类，正电导支撑不变时复用。
    Array sigma_,phi_,flux_,pairedVelocity_;
    Array products_; ///< 七列同代结果。前三列 J，再三列 J × B，最后一列各半格平方的体热。
    Array sums_; ///< 规范格与电极外面贡献一次全域求和。接触和对面速度分账按需分配。
    double minimum_=0.,maximum_=0.,divergence_=0.,net_=0.,contact_=0.,defect_=0.;
    double maxForce_=0.,damping_=0.;
    int step_=0;
    double time_=0.;
    bool ready_=false;
};

/// @brief 从不可分割的面电流解求磁矢势。固定导体可立即发布，流体只在整个端点被接受时发布。
/// @details 借用绑定时的物理网格、运行接口和磁场参数。固定盒上复用四个标量矩阵的会话。
class SpatialMagnetic {
public:
    using Array=std::vector<double>;
    /// @param[in] grid 与电流相同的已核验直角盒，含真实格及六邻面自然格号。
    /// @param[in] input 已启用 selfField 的电流模型及单独的磁场线性配置。
    SpatialMagnetic(Field& mesh,int block,FDM::IExecutionRuntime& runtime,
                    const FDM::ElectricInput& input,const CartesianBox& grid);
    /// @param[in] current 已完成规范面 COPY 的正向面电流密度 [A/m²]，三列，各长 mesh.TotalSize()。
    /// @details 全体进程使用同代电流，替换上次候选。只写工作区，不提交状态或推进时钟。
    void solve(const Array& current);
    /// @return 最新候选的格心自感应强度 [T]。只允许在 solve 完成后读取持有格与域内面邻点。
    double induction(int cell,int axis) const;
    /// @brief 将同一代的矢势、自感应强度、自场力和能量密度写到真实格并标记为有效。
    /// @param[in] current 最近一次 solve 的面电流，仅在要求交错采样时读取。流体步号和时间 [s] 只用于记录。
    /// @param[in,out] state 已发布电势和电流的物理状态。
    void publish(State::StateBundle& state,const Array& current,int step,double time) const;
private:
    Field& mesh_;
    int block_;
    FDM::IExecutionRuntime& runtime_;
    const FDM::ElectricInput& input_;
    const CartesianBox& grid_;
    std::array<std::unique_ptr<Pressure::FaceProjection>,4> sessions_;
    Array products_,sums_,maxima_; ///< 十列格心候选、全域积分、无重复端点的峰值。
    Array faces_,edges_; ///< 仅当配置采样，保留面 A 和棱 B 到发布为止。
    bool ready_=false;
};

/// @brief 从同次电势约束的正向面电流求三维磁矢势，再按格面旋度和格棱能量写出自场。
/// @param[in] mesh,block,runtime 与电势约束同一网格、块号和统一通信接口，所有进程同时进入。
/// @param[in] input 含恒定正磁导率、常矢量初猜和独立线性配置。六边均为磁绝缘。
/// @param[in] grid 已发布的面电流和活动邻区，必须在同一次计划的 electric.charge 之后使用。
/// @param[in,out] state 写回并标记 A、B_self、自场力和能量密度，仅真实格可读，不修改外场、电势和物理时钟。
void solveConductorMagnetics(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const FDM::ElectricInput& input,
                             const ConductorFaces& grid,State::StateBundle& state);

/// @brief 从同次电荷约束提供的体焦耳热求解 -div(k grad T) = jouleHeating，仅计算导体内部的稳态导热。
/// @param[in] mesh,block,runtime 与电势约束同一正交网格、块号和统一运行服务。各进程同时进入。
/// @param[in] input 含正的常数导热系数、初猜和六侧温度边界，全绝热不构成可定解问题。
/// @param[in] grid 已提交的规范格及度量。无需重建或读取面电流，不引入接触层热源。
/// @param[in,out] state 仅读已发布的规范格 jouleHeating [W/m³]。写回 T [K] 和格心 heatFlux [W/m²]，
///                      标记真实格有效，外层失效，不修改电磁场、步数或时间。
void solveConductorHeat(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const FDM::ElectricInput& input,
                        const ConductorFaces& grid,State::StateBundle& state);
} // namespace SolverAlgorithm
} // namespace SF
