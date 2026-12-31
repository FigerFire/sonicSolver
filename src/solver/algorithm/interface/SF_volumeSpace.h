#pragma once
/// @file SF_volumeSpace.h
/// @brief 真实三维立方格上的切面、面时空体积、相容动量与压力工作区。每个物理区间共用原体积投影计划。
#include "SF_volumeInterval.h"
#include "SF_spatialThermal.h"
#include "SF_spatialParticles.h"
#include "SF_spatialInlets.h"
#include "solver/algorithm/pressure/SF_conductorCurrent.h"
#include "solver/algorithm/pressure/SF_faceProjection.h"
#include "methods/math/geometry/SF_boxCut.h"
#include "methods/math/geometry/SF_channelWindow.h"
#include "methods/math/discrete/SF_localFluxBounds.h"
#include <cstdint>
#include <initializer_list>

namespace SF::SolverAlgorithm {

/// @brief 对六面体的每个编译操作实现 VolumeInterval 契约。体积候选、面通量、压力矩阵只归本对象。
/// @details 等边正交格、非周期、一个源区、三层含棱角的邻区。掩码外不分配方程行，每个活动格一个物理状态。
///          所有面数组的槽号为 d*N+lower，正向从低坐标指向高坐标。只在投影面表的规范面求值。
///          气量以体积为权威。距离 φ 在气侧为负，PLIC 法向指向液侧。
class SpatialVolume final : public VolumeInterval {
public:
    /// @brief 从注册场与物性建立几何、压力会话和启动面约束。初次发布不推进时钟或给定格心速度。
    explicit SpatialVolume(const EquationBindingInput&);
    double stepSize() override;
    void snapshot() override;
    void sweep() override;
    void transportHeat() override;
    void transportDistance() override;
    void correctDistance() override;
    void rebuild() override;
    void predict() override;
    void project(bool anotherCorrection) override;
    void trace() override;
    void drift() override;
    void accelerate() override;
    void accelerateInLiquid() override;
    void coalesce() override;
    void displace() override;
    void transferGas() override;
    void charge() override;
    /// @brief 在同一端点求磁静力。总场动生供气时还闭合压力与电荷的外迭代，最终由 accept 提交。
    void magnetize();
    void accept() override;
private:
    using Vec=std::array<double,3>;
    using Index=std::array<int,3>;
    using Patch=FDM::InterfacePatch;
    using Model=FDM::ImmiscibleInput;
    using Cut=Math::Geometry::BoxCut;
    using Face=Pressure::FaceProjection::Face;
    using Kind=Patch::Kind;
    Field& mesh_;
    View& cutArea_;
    CartesianBox grid_;
    const int n_; ///< 每个工作分量的整块跨度，含三轴所有 halo。
    const double h_; ///< 核对过三个方向后的格宽 [m]。
    Pressure::FaceProjection projection_; ///< 面拓扑、标量代数行、压力初始投影与真实投影共用。
    View *temperature_=nullptr,*heating_=nullptr; ///< 只在启用热方程（及相应热源）时借用。
    SpatialInlets inlets_; ///< 先于点相绑定，晚于点相释放。几何与点查询共用这份入口拓扑。
    std::unique_ptr<SpatialParticles> particles_; ///< 点状态只在宿主持有，候选与格心状态同一步提交。
    const SpatialDisplacement* volume_=nullptr; ///< 借用点相提供的唯一占位、扫量和体积速度，非排液模式为空。
    std::unique_ptr<SpatialThermal> thermal_; ///< 持有本段热量和温度候选，T 和 qJ 的权威存储属于注册场。
    View* conversion_=nullptr; ///< 本次交回为正、捕获为负的欧拉气相体积分数增量。未发生事件时为零。
    View* occupancy_=nullptr; ///< 仅当声明粒子占位约束时借用物理场。
    std::unique_ptr<SpatialMagnetic> magnetic_; ///< 只在三维自场方程已登记时持有投影会话及候选。
    std::unique_ptr<SpatialCurrent> current_; ///< 仅当电流连续性已登记。面力保留至本轮压力面装配完毕。
    std::array<bool,6> fixedNormal_{}; ///< 外法速是否给定，约束面上的力不再分配给可动半格。
    /// 仅定势供气。在外面相邻格保存正轴法速 [m/s]，每轴一列。读到下一步动量预测结束。
    Array electrodeSpeed_;
    /// @brief 在同一时刻重新投影压力并求电流，必要时内迭代自场。只在收敛后记录一次冲量和迹。
    void closeElectrode(bool initial);
    /// 下一使用者决定发布工作速度还是物理候选。电极试算只在法速相容后记一次压力与迭代变化。
    enum class ProjectionUse { Reassemble, Electrode, Final };
    /// @brief 用当前压力解恢复格心速度，按 use 准备下一操作所需的邻格和同代回流标签。
    void recoverProjection(ProjectionUse use);
    /// @brief 只在确定最终压力、表面力和外推速度后可调用一次，不更改预测面。
    void bookProjection();
    bool faceForce_=false; ///< 选择 oppositeFaces 时旧力以同一对半格的压力响应加入面预测。
    std::vector<unsigned char> phaseBits_; ///< 两个方向的相存在位。只在重测距内有效，按当前三层 alpha 逐次重建。
    Array alpha_,phi_,kappa_,height_,normal_,area_,intercept_;
    int opposingCuts_=0; ///< 最近一次几何重建中使用两侧高度的本区持有混合格数，用于端点报告。
    int gapCuts_=0,partialCuts_=0; ///< 最近一次投影前直接高度份额为零或介于零和一之间的混合格，分别计数。
    double minPatchMeasure_=0.; ///< 有欠覆盖格时的最小无量纲投影分母。只作诊断，空集不发布。
    /// 每个规范格一条方向建议，顺序与 grid_.owned 相同。仅 normalHistory 启用时在子段发量后写入。
    /// 保留量沿用该段步首切面方向，进入的少数相按所在面定向。拟合后只发布正式法向，不交换建议。
    std::vector<Vec> advectedDirection_;
    Array distanceShift_; ///< 选用距离预测时的迎风增量 [m]，与一层已就绪的旧 phi_ 共同表示预测。重测距后失效。
    // 三向速度、气液及质量面量。单步气液体积除以格体积，质量除以格体积 [kg/m³]。
    Array speed_,gas_,liquid_,massFlux_;
    Array backflow_; ///< 有压力回流切速约束时，一个格的六个方向用六位精确表示。端点投影后与速度同代发布。
    /// @brief 从持有格的端点面速更新切向约束位，仅供横向梯度。跨区副本由调用者与速度一起 COPY。
    void classifyBackflow();
    struct OpeningSample {
        Face face;
        double gas=0.,liquid=0.,mass=0.; ///< 本次整步扫量，按单格体积归一化，向外为正。
        double outward=0.,rho=0.,traceRho=0.,pressure=0.,base=0.; ///< 步首法速、两种密度、边界静压、面预测基值。
        Vec predictor{}; ///< 半格压差之前的格心无压力速度 [m/s]。
    };
    std::vector<OpeningSample> openings_; ///< 只为显式请求的压力开口保存规范面次序，不被数值核读取。
    bool sampleOpening() const {return model_.openingSampleInterval && (state_.step+1)%*model_.openingSampleInterval==0;}
    /// @brief 以自然格号归集初始投影或本步接受端点的逐开口量，报告前后流向、已消费边界与实际扫量。
    void publishOpenings(bool initial) const;
    /// @return 本子段是否实际读取同代切面。第一段使用步首几何，后续按输运、环量或方向历史的依赖重建。
    bool sweepCut(std::size_t sub) const {
        return !sub || !model_.algebraicNormal() || model_.sweptSupport() || model_.tangentialExchange() || model_.normalHistory>0.;
    }
    struct PhaseRows {std::vector<std::int64_t> ids; Array values;};
    std::vector<PhaseRows> phaseRows_; ///< 每个相子段独立保存混合、气量变化或点排液触及的格。显式采样时分配。
    /// @brief 整步通过核验后按子段和自然格号归集，out、gas、liquid 沿本格外法向，mass 为 kg/m³。
    void publishPhaseRows();
    Array intrinsic_; ///< 按距离、面历史或电流的实际需求，从总面速度、同代点通量与开度恢复的本征法速 [m/s]。
    Array freeLimits_; ///< 逐面库存核准独占，气相损失和增益的极值许可随原有行 COPY。
    Array target_,factor_,motion_; ///< 面候选、逐格分配系数、在截面质心求出的无量纲位移。
    std::vector<Math::LocalFluxBounds<6>::TrialBudget> trialBudgets_; ///< 仅 MULES 使用的固定六面预算，按持有行紧排。
    Array partial_,integral_,convected_; ///< 子段步首气量。整步累计面质量或同步对流预估速度二选一。
    // 投影对流选线性迎风时，相扫掠完成后借用 gas_、liquid_、integral_ 三列保留各面步首外推修正。
    // 有相间切向交换时，response_ 从步长提议到最后一个扫掠子段借给格心积分涡量。随后面预测覆盖。
    Array predicted_,response_,base_,capillary_,inertial_;
    Array stressDelta_; ///< 显式黏性增速 [m/s]。独立面权使用时，随前置交接更新到与 inertial_ 相同的载流质量。
    View* shearRate_=nullptr; ///< 激活相流变时才借用已注册的剪切率场 [s⁻¹]。
    Array rate_,phaseMu_; ///< 已接受端点的剪切率与液、气两列黏度 [Pa·s]。下次提交前保持冻结。
    double tangentScale_=1.; ///< 各相应力割线到局部切线的最大倍率，进入显式黏性限步。
    double divergence_=0.;
    struct Ledger {
        double gasOut=0.,liquidOut=0.,massOut=0.,displacementL1=0.,sweepL1=0.;
        std::array<double,6> spentCurrent{}; ///< 产气实际使用的步首全域电流 [A]。不重复归约。
        std::array<double,6> inletGas{}; ///< 本区各进气电极子步累计的气量除以格体积，合并入端点 SUM。
        Vec advOut{},continuity{},viscous{},gravity{},surface{},pressure{},lorentz{},buoyancy{};
        double massL1=0.,gasL1=0.,volumeL1=0.;
        double tangentialL1=0.,tangentialDemand=0.,opposedL1=0.,limitedPairs=0.;
        double discreteRows=0.,discretePaid=0.,discreteEmpty=0.; ///< 按子步计次正规给体、实际有流出及全部流出的行数。
        // 封闭支撑的计数和逐组范数最大值已是全域量。力矩关于每组的最低自然号格心。
        double closedGroups=0.,boundaryGroups=0.,closedFaces=0.,singleGroups=0.,lineGroups=0.;
        double closedForce0=0.,closedForce1=0.,closedTorque0=0.,closedTorque1=0.,jumpCorrectionMax=0.;
    } ledger_;
    /// 仅重复压力校正持有。冻结量属于本步工作区，既不发布，也不在下个物理步继承。
    struct MomentumIteration {
        Array advected;     ///< 尚未加任何应力和体力的速度 [m/s]，只消费本区持有格。
        Array linearization; ///< 与 advected 互斥。重装对流时提供带对角迭代的速度 [m/s]，不发布为物理终值。
        Array diagonal;     ///< 可选的冻结动量对角 D [kg/m³]。首轮由规范面装配，随后与相同的端点密度配对。
        Array faceStart;    ///< 步首有向面速度 [m/s]，用于面历史和总压开口的流向分类。
        Array momentStart;  ///< 仅 endpointIntegral 保存旧几何积分矩，不能让第一次投影覆盖它。
        Ledger transport;   ///< 各轮共同起点的积分。重装对流时取相输运末，否则取对流后。只接受一次。
        Array residuals;    ///< 投影对流时逐轮记录物理候选与本轮线性化速度的模差平方和。
        Array changes;      ///< 每轮相邻速度候选的模差平方和，步末随原有统计 SUM。
    };
    std::optional<MomentumIteration> iteration_;
    /// @return 第一轮的步首速度或下一轮使用的格心速度。须已保存面历史并清空旧轮数。
    const Array& momentumEvaluation() const {
        if(!iteration_ || iteration_->changes.empty())return velocity_;
        return model_.projectedConvection()?iteration_->linearization:candidate_;
    }
    /// @brief 面预测完成后，借已消费的应力列记录上一轮候选，并保留步首界面积分矩。
    void startCorrection();
    /// @brief 记录物理候选的相邻改变量。重装对流时另记未平衡量，仅按需更新下一轮工作速度。
    /// @param[in] repeat 压力校正是否仍有下一轮。末轮只接受守恒候选。
    void recordCorrection(bool repeat);
    struct FieldColumn {
        const char* name;
        Array& data;
        int components=1;
        State::ExchangeKind kind=State::ExchangeKind::CanonicalFaceFlux;
    };
    void copy(std::initializer_list<FieldColumn> columns,int depth) const;
    void copyFaces(std::initializer_list<FieldColumn> columns) const;
    void require(bool valid,const char* why) const;
    Index index(int c) const;
    Vec centre(int c) const;
    int slot(int c,int d,int side) const {return d*n_+c-(side<0?grid_.stride[d]:0);}
    /// @return 与真实单边面相邻的流动边界。掩码内壁继承同一静止壁的接触角，法向仍取当前面方向。
    const Patch& wall(int c,int axis,int side) const {return model_.boundary[grid_.patch(mesh_,c,axis,side)];}
    const Patch& wall(const Face& face) const {return wall(face.interior(),face.axis,face.exterior);}
    static bool mixed(double a) {return a>0. && a<1.;}
    Cut cut(int c,double a) const;
    /// @brief 按 owned 顺序缓存已核对的通道截面。只在流体内测距且确有内壁时分配。
    std::vector<Math::Geometry::ChannelWindow> distanceWindows_;
    /// @brief 用已 COPY 的三层掩码验证 7³ 活动表并冻结几何。无法确定局部最短路时全域拒绝。
    void bindDistanceWindows();
    static constexpr double band=3.5; ///< 重测距窄带半宽，格距单位。
    void initialize();
    /// @brief 按同代 beta、端点 j 和开度还原本征面速。对面电流使用前必须 COPY，历史只需规范面。
    void recoverIntrinsic(const Array& beta,bool publishFaces);
    /// @brief 以输运及前置交接后的气量和点占位求静电流，检查每张供气面的反应方向并暂存候选法速。
    /// @param[in] initial 真时使用初态。候选与已接受迹分离，步首应力仍读上一步的边界。
    void prepareElectrode(bool initial);
    /// @brief 投影前写入已知的端点静电和库存法速，合并 COPY 两层。动生直供收敛后发布最终迹。
    void installInletSpeeds();
    /// @return 步首或已发布端点的定速迹分量 [m/s]。c 是外侧面相邻格，axis 为外面轴。
    double boundarySpeed(const Patch& b,int c,int d,int axis) const {
        return d==axis && b.variableFeed()?electrodeSpeed_[axis*n_+c]:b.velocity[d];
    }
    /// @brief 在定速边界就绪后发布面预测，校正压力和无散速度。初始和后续投影使用同一份拓扑。
    void projectSpeed();
    /// @brief 按电流配方求端点电势或复用投影前电流，以端点速度完成力和功。只写工作区。
    void solveCurrent(bool initial);
    /// @brief 在两格共同的纯相截面上，用单边积分高度求气相外法向。读取三层含角 alpha。
    /// @param[out] gradient 仅在唯一相向切面对成立时写入。其余点属于格心模板的定义域。
    /// @return 公共面局部轴向、符号与纯相。separatedSlabs 将此面作为拟合模板的边界。
    std::optional<Cut::PureTrace> opposingNormal(const Array& a,int c,Vec& gradient) const;
    // spheres 只供交回端点读取，按三列 (x−X)/h 和一列 R/h 排列，零半径表示非球形交回格。
    /// @details constrainedPLIC 以未约束平面的两相壁迹选择接触面，同时限制相应分量，再按不变的格气量反演截距。
    /// @param[in] shift 非空时为与步首 phi_ 同网格的迎风位移 [m]，两者各有一层 COPY。空时只用相量。
    void fitPlanes(const Array& a,const Array* shift,const Array* spheres=nullptr);
    void redistance(const Array& a,const Array* spheres);
    /// @brief 从已发布的相量、有限切面和距离计算曲率 [1/m]。壁面用液侧接触角给定面法向通量。
    /// @details 只写本次几何工作区，完成持有者到邻格的曲率及可选高度份额 COPY。
    void surfaceCurvature(const Array& a);
    /// @brief 只投影未被本格高度覆盖的部分。tangentPatch 用两层，normalizedPatch 用三层并要求正高度面积。
    /// @details 法向与气量的三层盒角必须就绪。仅从原始高度分子出发，不递归使用其他格的投影结果。
    /// @param[in] divergence 由面法向求得的散度 [1/m]，未参与邻区高度平均。
    /// @param[in,out] traces 启用三维 wettingTrace 时，每个坐标有法向矩、法曲率矩与测度三列。同步投影至近壁的缺测份额。
    void projectTangents(const Array& a,const Array& divergence,Array& traces);
    /// @brief 按两相壁面迹将高度曲率中原有的外推法向替换为接触角通量。散度份额已使用给定值。
    /// @details 在投影之后、曲率发布之前就地改变混合格的曲率，不修改角度、PLIC、相量或高度测度。
    void applyWallFlux(const Array& a,const Array& traces);
    /// @brief 先从新气率及可选的步首距离与增量确定切面，才能覆盖 phi_ 并计算曲率。
    void reconstruct(const Array& a,const Array* shift,const Array* spheres=nullptr);
    /// @return 第 sub 个相子区间边界的载流体质量密度 [kg/m³]，相分数和占位必须同代。
    double density(double a,int c,int sub) const {
        return volume_?model_.carrierDensity(a,volume_->occupancy(c,sub,model_.sweepSubcycles)):model_.density(a);
    }
    /// @brief 读 base_ 中已同步的正向面速度或面增量，在 response_ 形成两层环量之和 [m/s] 并复制一层。
    void prepareCirculation();
    /// @return 未限流气相相对通量乘 scale。传 1 得速度 [m/s]，传 Δt/h 得体积分数。正号沿坐标轴。
    double exchangeVelocity(const Array& a,int lower,int upper,int axis,double scale) const;
    /// @brief 从面环量恢复混合格折线积分，成对装配，不修改已经投影的面速度。
    /// @param[in] start 为真时，借 candidate_ 冻结步首单位体积冲量 [kg/(m² s)]，保留步首环量供输运。
    /// @details 端点读取面增速或两个端点各自的完整矩。借用已耗尽的面预测、响应、毛细压差和扫掠区。
    ///          端点法暂用 inertial_ 存放投影均值，扣去旧矩并加新矩后才写入 candidate_ [m/s]。
    void integrateVelocity(bool start);
    /// @brief 按两端各自的气、液余量限制本子段切向交换。写规范面 gas_、liquid_ 和 massFlux_。
    /// @param[in] a 同一子段步首气量。截面法向已同步，基础扫量的给体限制已经完成。
    /// @param[in] scale 子段时长除以格宽 [s/m]。
    /// @param[in] retained 净库存分配后的解析留量，普通给体分配不读取。耗尽行只接受实际退回量。
    void tangentialSweep(const Array& a,double scale,const Array& retained);
    /// @return 总投影扫量扣除该子段的点排液，沿正轴，单位为格体积。
    double carrierSweep(int f,double scale) const {
        return scale*speed_[f]-(volume_?volume_->sweep[f]/model_.sweepSubcycles:0.);
    }
    /// @brief 给体法分配已同步的目标，发布 factor_ 和按需的次正规离散配额，净分配还写 finish 的留量。
    /// @return 任一分区是否需要整数量子配额。双侧极值法有自己的逐面核准，不经过本函数。
    bool limitDonors(const Array& a,Array& finish,double scale,int sub);
    using Trace=Model::FractionWall;
    using WallValues=std::array<double,6>;
    struct ContactCell {
        int cell; ///< 只有拥有规范格的分区维护迹，棱角上所有壁面共用同一个切向梯度。
        WallValues cosine{}; ///< 每轴先低后高。非壁面、90° 壁为零，不对 Gauss 梯度贡献增量。
    };
    std::vector<ContactCell> contacts_;
    std::vector<int> contactIndex_; ///< 从本区持有格号映到紧排壁格号，内点为 −1。
    std::vector<WallValues> wallIncrement_,wallViscosity_; ///< 可选的湿润历史和无滑移面应力黏度 [Pa·s]。
    std::vector<Vec> staticGradient_; ///< 当前气量的瞬时有界梯度，不参与历史推进。
    /// @brief 按实际外壁和掩膜壁建立所有权，验证角点模长的收缩性。只为实际读者分配工作列。
    void bindWetting();
    /// @brief 固定每一个湿润面与格心之间的液相增量。before 非空才经过一个时间层，同一端点换相只恢复可行性。
    /// @param[in] after 相量已 COPY 一层，角点上的所有面同时读取进入本次操作前的梯度。
    void updateWetting(const Array* before,const Array& after);
    /// @brief 用当前已求壁面迹计算无滑移面黏度。按 viscosityTime 选在限步或相输运后求一次。
    /// @return 本区各面迹和有效黏度是否可用，随限步或应力一起全域核验。
    bool prepareWallViscosity(const Array& a);
    /// @return 实际接触面的气相率，按给定角色读同一子段的历史或静态梯度。仅持有格读取。
    double wettingFraction(const Array& a,int c,int side,Trace trace) const;
    /// @return 从基础 Gauss 差和选定壁面迹形成 −h∇α。仅在请求时求同格的三轴给体剖面参数。
    Vec fractionGradient(const Array& a,int c,Trace trace,double* slope=nullptr) const;
    /// @return 无量纲气量负梯度分量 −h∂α/∂x_d，入口用半格定值，其他物理面用本格迹。
    /// @param[out] slope 非空时写入 van Leer 气率斜率，endpoint 时改存少数相最小端值。气量须含一层相邻格。
    double fractionDifference(const Array& a,int c,int d,double* slope) const;
    /// @brief 两种互斥的规范面候选。scale 为子段时长除以格宽，均只写 target_ 及暂用工作列。
    /// @details 几何法读取当前截面。代数法按需把负梯度和线性剖面参数从持有格 COPY 一层。
    void geometricDemand(const Array& a,double scale);
    void algebraicDemand(const Array& a,double scale);
    /// @brief 在同一次 COPY 后分配目标，组装气、液和质量面量，再守恒更新子段末气量 finish。
    void gasSweep(const Array& a,Array& finish,double dt,int sub);
    /// @return 原始毛细压差 [Pa]，由低端格 l 指向高端格 r。两端的曲率及面积必须同代就绪。
    double capillaryJump(const Array& a,int l,int r) const;
    /// @brief 在已有规范面压差上叠加三组完整四格回路的转置。借用已失效的 target_。
    /// @param[in] a 扫掠结束且已经重建曲率的气量，含相邻格。此处只复制工作区，不提交状态或推进时间。
    void balanceCirculation(const Array& a);
    /// @brief 对规范内面的原始毛细压差 [Pa] 作分组力与力矩投影，原位修改 capillary_ 和全域台账。
    /// @param[in] a 同一端点的气相体积分数，邻格已 COPY。接触外边界的正指示量组不作投影。
    /// @param[in] paired 非空时借用配对切向项的三列格心量 [Pa]，其面回写留给 balanceCirculation。
    /// @details 各区同序参与标签 COPY 与矩 SUM。只在压力响应之前调用，随后与预测速度一起 COPY。
    void balanceClosed(const Array& a,const Array* paired);
    /// @brief 对规范点通量逐面核对两侧液相，交接不能掩盖原端点的占位冲突。
    void checkPointFlux(const Array& a) const;
    /// @brief COPY 当前单元预测，按同一版气量、点通量及开度装配压力面，再将工作区标为可投影。
    void predictFaces();
    /// @brief 以真实惯性速度 u [m/s]、端点相量 a 和已选的动量对角，生成规范面基速、预测和压力响应。
    /// @details 初始投影只取物理质量。物理步内需先 COPY 一层格心预测、应力差、所选迭代速度及对角。
    void formPrediction(const Array& a,const Array& u,double dt,bool initial);
    /// @return 面持有者所需的含角速度层数。线性迎风还要访问相邻给体外侧的格心。
    int convectionDepth() const {return model_.linearUpwind()?2:1;}
    /// @brief 从区间 [from,to] 两端的气量、步首或子步首速度 u 与同代有向质量，写入对流后速度 result。
    /// @details 内面动量只在规范面计算，COPY 后两侧反号装配。速度 u 需有 convectionDepth() 层。
    /// 投影对流时 u 仍为物理步首速度，迭代给体另读一层 linearization。边界流入与线性外推冻结在步首。
    void advection(const Array& start,const Array& finish,const Array& u,Array& result,int from,int to);
    /// @return 格心 ∂u_d/∂x_j [s⁻¹]。给体外推、面横导数和端点流变共用同一物理边界。须备齐 c 周围一层速度。
    double velocityGradient(const Array& u,int c,int d,int j) const;
    /// @brief 由同一待提交端点的气量和速度检查混合黏度，更新 rate_、phaseMu_ 并同步一层。
    /// @details 初始或投影后调用，传入速度须已完成含角 COPY。物理场只在 publish 中写回。
    void prepareRheology(const Array& a,const Array& u);
    /// @return 给定格号的冻结相黏度。无相流变时直接用材料值，不分配工作列。
    Model::PhaseViscosity phaseViscosity(int c) const {
        return phaseMu_.empty()?model_.referenceViscosity():Model::PhaseViscosity{phaseMu_[c],phaseMu_[n_+c]};
    }
    /// @brief 以给定的步首或上轮投影速度计算对称应力，给 inertial_ 加入本轮应力冲量。
    /// @param[in] evaluation 已 COPY 一层含角，切向回流标记与此速度同代。
    /// @details 选择压力对角时首轮借用 target_、response_ 存法向和切向系数，规范面 COPY 后只在持有格累加。
    void stress(double dt,const Array& evaluation);
    void publish(const Array& a,const Array& u);
    void report() const;
};

} // namespace SF::SolverAlgorithm
