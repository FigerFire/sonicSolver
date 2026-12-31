#pragma once
/// @file SF_planarMomentum.h
/// @brief 与相输运共用有向质量通量的守恒动量预测和面压差校正。
#include "SF_geometricTransport.h"
#include "solver/algorithm/pressure/SF_faceProjection.h"
#include <optional>

namespace SF::SolverAlgorithm {
/// @brief 一次网格绑定对应一套压力行。速度按分量存放，压力是实际机械压强 [Pa]。
class PlanarMomentum {
public:
    using Array=std::vector<double>;
    explicit PlanarMomentum(const PlanarGrid&);
    /// @brief 以步首电极速度初始化本端点压力边界，保留同版邻区给应力校正。
    void startInletTrial() {candidateNormal_=electrodeSpeed_;}
    /// @brief 仅更新给定电极的法速猜测 [m/s] 和冻结预测的定速槽，压力响应仍为零。
    /// @param[in] axis,cell,slot 正轴序号、贴壁格和规范面槽，均来自本区拥有的外边界。
    void prescribeInlet(int axis,int cell,std::size_t slot,double speed);
    /// @brief 全部供气面赋值且方向已核准后，COPY 两层候选迹，供投影速度的应力重算。
    void copyInlet();
    /// @brief 初始或末次投影后才更换已接受的入口迹。下一次扫掠与流变更新读取此版。
    void commitInlet() {electrodeSpeed_.swap(candidateNormal_);}
    /// @return 每轮在本区规范格累加的 Σ A |ΔU|² [m⁴/s²]。接受报告与面积一起归约，不用于隐式终止。
    const Array& correctionChanges() const {return correctionChanges_;}
    /// @return 各轮守恒候选与该轮方程取值速度之差的本区 Σ A |R|² [m⁴/s²]。仅在重新装配对流时记录。
    const Array& iterationResiduals() const {return iterationResiduals_;}
    /// @return 步首与首向扫掠后速度的矩形 COPY 深度。迎风供体最多一层，受限斜率还需供体外一格。
    int convectionDepth() const;
    /// @brief 选用正则幂律时，用接受端速度和已投影面流向更新梯度、剪切率及两相动力黏度。
    /// @param[in] velocity 两分量格心速度 [m/s]，至少一层副本。初值时先完成 initialFlux。
    /// @details 在发布初值或接受候选时调用。就地写工作列并同批 COPY 一层，供下一次选步和预测使用。
    void prepareRheology(const Array& velocity);
    /// @return 当前已准备的格心剪切率 [s⁻¹]。只在注册了剪切率且已准备后读规范格或一层副本。
    double shearRate(int c) const {return shearRate_[c];}
    /// @return 对应格号的冻结相黏度 [Pa·s]。常黏度相系直接使用材料值，不分配额外场。
    FDM::ImmiscibleInput::PhaseViscosity phaseViscosity(int c) const {
        return phaseMu_.empty()?grid_.model.referenceViscosity():
            FDM::ImmiscibleInput::PhaseViscosity{phaseMu_[c],phaseMu_[grid_.total+c]};
    }
    /// @brief 初值仅作一次通量投影使入口与内部相容。压力冲量不写入物理初值。
    /// @param[in] volume 非空时借用点相的排液工作区至本动量对象销毁。首次投影使用其初始占比与瞬时面量。
    void initialFlux(const Array& a,const Array& velocity,const PlanarGrid::Displacement* volume);
    /// @return 选步是否以传入的时间上限估计输运后黏度。为真时须先统一各区的上限，再计算格内可达相量。
    bool needsCommonStepBound() const {return !viscosityUpper_.empty();}
    /// @return 以投影面通量、应力和毛细波限制的最大可用间隔 [s]，不推进时钟。
    /// @param[in] maximum 外部时间上限 [s]。needsCommonStepBound() 为真时须与各分区相同。
    /// @param[in] forces 非空时进一步限制受载行中对流、黏性主对角项与阻力占用的同一显式步长。
    /// @param[in] geometry,step 已接受的步首截线和步号。在相扫掠覆盖法向前保存所选壁面和内面切应力系数。
    double stableStep(const Array& a,const Array& velocity,const GeometricTransport& geometry,int step,
                      double cfl,double maximum,const std::vector<PlanarGrid::CellForce>* forces);
    /// @brief 统一接受后，用真实壁面应力槽补全步首样本。按规范格、方向和侧输出，不重新装配。
    void publishWallTraction(int step,double time);
    /// @brief 接受后按全局面号输出步首两侧几何、实际计算的速度梯度与内面切应力，单位依次为格距、1/s、Pa。
    void publishInteriorShear(int step,double time);
    /// @brief 接受后按全局低端格和正坐标轴输出已取样的内面。记录载流密度与黏性增速，矩形格附带两侧格宽与切向面长 [m]。不执行第二次预测。
    void publishStressTransfer(int step,double time);
    /// @brief 在非分向相扫掠和面量累加之间推进本段对流动量。其他源与物理场保持原版本。
    /// @param[in] before,velocity 本段起点气相分数、物理步首格心速度 [m/s]。后续段使用已同步的段末速度。
    /// @param[in] geometry 本段末气量及本段有向面质量，调用前须完成 COPY。
    /// @param[in] dt,sub 物理步长 [s]、从 0 开始的本段编号。本段惯性速度与累计边界冲量由本对象持有。
    /// @param[in] step 已接受的物理步数。第 step+1 步的排液面采样需在每段惯性速度被覆盖前完成。
    void convectSubcycle(const Array& before,const Array& velocity,const GeometricTransport& geometry,double dt,int sub,int step);
    /// @brief 读取同一步的扫掠质量与几何，装配单元无压力动量。只写持有行的预测速度和工作区。
    /// @details 逐段对流时全部 convectSubcycle 已结束，此处从最后一段的惯性速度开始加力。
    /// @details 选择 wallMomentum: linearNoSlip 时，切向动量读取同一步条带的距壁加权质量和轴向矩。
    /// @param[in] step 已接受步数，奇偶决定分向次序。步零仅做初始面约束，尚无成对的投影单元速度。
    /// @param[in] forces 已在规范行 SUM 的可选格心力 [N/m]，仅在步首力率就绪后读取。按新质量更新惯性速度，再插值到面。
    /// @param[in] projected 空表示首次预测。后续轮传入前次投影候选。仅重算应力时需要至少一层 COPY，联立对流时仅作轮次标记，梯度另读已同步的对角迭代值。
    /// @details 冻结几何、相量、物性、开口方向及面速历史。按所选对流时间层复用冲量或以本轮给体重装。
    /// 固定外力每轮从同一基准加入，只有末轮冲量随解接受。
    void predictCells(const Array& a,const Array& velocity,const GeometricTransport&,double dt,int step,
                      const std::vector<PlanarGrid::CellForce>* forces,const Array* projected);
    /// @return 本对象持有的惯性候选 [m/s]，供气体交接逐格守恒改写。仅在 predictCells 后、predictFaces 前有效。
    Array& predictedVelocity() {return inertial_;}
    /// @return 与惯性候选同版的两列格心黏性增速 [m/s]。仅在前置交接时借出，按同一液体配额改写规范格。
    /// @details 两种面权相同且本步不取样时没有独立消费者，返回空指针。predictFaces 负责统一发布邻格副本。
    Array* predictedStressChange() {return stressChange_.empty()?nullptr:&stressChange_;}
    /// @brief 按交接后的载流质量和几何装配有向面速度及压力响应。先 COPY 候选，再读相邻持有行。
    /// @param[in] velocity,geometry,dt,step 步首速度、当前界面与同一时间区间。只读。
    /// @param[in] lorentz 可选步首 J × B [N/m³]，xy 各一分量，含一层已同步的邻格。仅作用于可校正法向的面。
    /// @param[in] projected 同一轮 predictCells 的输入。使用前置交接时只允许一次预测，即空指针。
    void predictFaces(const Array& velocity,const GeometricTransport& geometry,double dt,int step,
                      const Array* lorentz,const Array* projected);
    /// @brief 每次动量预测后求解无散面速。交换一次冻结历史，pressure 为持续到本轮结束的压力工作值 [Pa]。
    void project(Array& pressure);
    /// @brief 供气试算只重解压力，不交换历史、不重复装配动量，不记录冲量。
    /// @param[in,out] pressure 物理步内为压力工作值 [Pa]，初始化时为独立的面约束冲量初猜。
    void reproject(Array& pressure,bool initial);
    /// @param[in] pressure 同一轮已投影的压力 [Pa]，仅用于取样。
    /// @param[in] start 为空时只还原电流试算所需的格心速度，禁止更新校正序列、冲量和功。
    ///                  非空时为区间步首速度 [m/s]，用作首次校正和对角迭代基准，不能与 velocity 共用。
    /// @param[in,out] velocity 首轮只写，后续轮以持有行的上一轮守恒候选记录改变量，再写入本轮速度 [m/s]。对角迭代工作值另存。
    /// @details 末轮投影面速度保留至下一次相输运。中间轮的面速度不改变本步已完成的相输运或历史修正。
    /// @param[in] velocityDepth 步末点相消费者与下一步动量重构所需的最大矩形模板层数。
    /// 仅在下轮确定改读对角迭代值时可为空，此时 velocity 只写持有行，严禁作为已同步速度读取。
    /// @param[in] geometry,dt 本步相分数、曲率和时间间隔，供独立按规范面记账。
    void recoverProjection(const Array& pressure,const Array* start,Array& velocity,const GeometricTransport& geometry,
                           double dt,std::optional<int> velocityDepth);
    /// @brief 保留无散总面速，按最新占位和端点点体积速度恢复本征面速，按规范面 COPY。
    /// @param[in] occupied 体积投影或表示转换后的占位，包含相邻副本。仅有限排液可调用。
    void recoverCarrier(const Array& occupied);
    /// @brief 仅在取样步统一接受后调用。按全局面号输出末轮投影完成时的规范面样本，不含其后的交接。
    /// @param[in] step,time 已接受的正步号与终点时刻 [s]。消息由执行服务路由，不改变解。
    void publishParticleFaces(int step,double time);
    /// @brief 统一接受后发布有向内面的压力响应、两端半格增量、气相分数、曲率 [1/m] 与物理截线长 [m]，均取本轮投影实际使用的气体表示。
    void publishPressureResponse(int step,double time);
    /// @brief 从无压预测到投影端点的载流体动能差，按单位跨距 [J/m]。不含步末气量转换。
    /// @details cell + variance = face + mismatch + distribution。左右端由规范格与规范面独立累加。
    struct ProjectionWork {
        double cell=0.,face=0.,variance=0.;
        double mismatch=0.,mismatchL1=0.; ///< 质量权速度与实际基准面速之差乘面冲量，有符号和与绝对值和。
        double distribution=0.; ///< 两端格增速不同于本征面增速时的额外功。仅以物理双半格质量响应时为零。
        /// 同一格心动能差，按实际半格冲量拆成张力、未知势差校正、其余已知预测载荷（含外压）。
        double capillaryCell=0.,correctionCell=0.,prescribedCell=0.;
        /// 端点张力压差分别乘真实气液总扫掠面积和端点本征面速积分，校正压差乘端点无散总量。
        double capillarySweep=0.,capillaryEnd=0.,correctionEnd=0.;
    };
    /// @return 压力响应采样步的本地和，接受时并入同一批全域 SUM。下次预测前有效。
    const std::optional<ProjectionWork>& projectionWork() const {return work_;}
    /// @brief 本分区每单位跨距的离散冲量 [kg/s]。advective 是净流出，其余以作用于流体为正。
    struct Impulses {
        std::array<double,2> advective{},dilatation{},stress{},gravity{},capillary{},pressure{},reaction{},buoyancy{},lorentz{};
        /// 接收格参考速度乘带符号质量缺陷及其绝对贡献 [kg/s]，按单位厚度逐段累加。
        std::array<double,2> continuity{},continuityL1{};
        double convectiveExcessMass=0.; ///< 各对流区间流出质量超过相应区间初值的正部之和 [kg/m]。
        double momentLimitedCells=0.; ///< 本地斜率系数小于 1 的规范格次数，多段分别计数。
        double backflowTangent=0.; ///< 各开口回流携带的切向动量绝对值之和 [kg/s]，已计入对流收支。
    };
    /// @brief 闭合支撑面压差投影的全局记录。力 [N/m]、力矩 [N] 和压差 [Pa] 均对应本步新几何。
    struct Balance {
        std::size_t interior=0,boundary=0;
        std::size_t remoteFaces=0; ///< 异地交给内域支撑根的规范面数，全域统计。为零时所有分区都无需投递。
        double forceBefore=0.,forceAfter=0.,torqueBefore=0.,torqueAfter=0.,change=0.;
    };
    /// @return 仅在选择闭合支撑投影时使用，每项按各闭合支撑的最大绝对值报告。
    const Balance& capillaryBalance() const { return balance_; }
    /// @return 投影后有效的本步贡献，必须在下一次 predictCells 前按分区求和。
    const Impulses& impulses() const {return impulses_;}
    /// @return 无散总面速度 [m/s]。点体积有限时由流体与球的体积速度共同组成。
    const Array& speed() const {return speed_;}
    /// @return 与当轮面投影共用的无压法速 [m/s]。定速面上等于实际施加的供气，供闭合核对。
    const Array& baseSpeed() const {return base_;}
    /// @return 投影后的流体本征面速度 [m/s]。用于距离预测及本征速度的历史校正。
    const Array& fluidSpeed() const {return volume_?intrinsic_:speed_;}
    /// @return 最近一次投影后，所有活动行中按各自格宽计算的最大绝对体积散度 [1/s]。
    double divergence() const {return divergence_;}
    /// @return 本步未加重力、毛细与压力冲量的基准面速度散度 [1/s]，只在已装配的规范行上查询。
    double baseDivergence(int cell) const;
    /// @return 动量工作区持有的投影。最近一次成功投影后可读迭代、真残差和会话传输记录。
    const Pressure::FaceProjection& pressureProjection() const {return projection_;}
private:
    const PlanarGrid& grid_;
    Pressure::FaceProjection projection_;
    void solvePressure(Array& pressure,bool initial);
    Array speed_,predicted_,response_,base_,intermediate_,inertial_,gradient_;
    Array electrodeSpeed_,candidateNormal_; ///< 仅逐面产气分配，按轴和贴边格号读法速 [m/s]。
    /// @return 与所选格心速度同一时刻的定值速度，切向与未选逐面供气的入口读取常量。
    double boundarySpeed(const PlanarGrid::Patch&,int cell,int component,int normal,const Array& trace) const;
    /// @return 电极上正轴速度沿正切向的导数 [s⁻¹]，读取已 COPY 的三个连续样点。
    double electrodeGradient(const PlanarGrid::Face&,const Array& trace) const;
    /// D [kg/m³] 仅在含黏性对角的响应下分配。首轮累加规范面牵引的对角项，有隐式对流时再计整步外流质量。
    Array momentumDiagonal_;
    std::array<Array,2> tractionCoefficients_; ///< 两个速度分量沿各规范面的非负系数 [Pa s/m]，首轮装配后失效。
    Array viscosityUpper_; ///< 选步时的终点格心混合黏度上界 [Pa s]，按真实相量可能的变化估计。仅该次选步有效。
    Array shearRate_,phaseMu_; ///< 当前端点速度第二不变量的平方根及液、气两列动力黏度。仅选用流变模型时存在。
    double tangentScale_=1.; ///< 时间提议用的局部本构切线相对割线上界，两相取大。物理应力不乘此系数。
    /// @brief 读取一层格心速度与面流向，只更新持有格上的四列梯度，由调用者决定与哪些列同批 COPY。
    /// @param[out] gradient 四列格心速度导数 [s⁻¹]，使用者决定同步范围与生存期。
    /// @param[in] trace 与速度同版的电极法速，未启用逐面供气时为空。
    void velocityGradient(const Array& velocity,Array& gradient,const Array& trace) const;
    const PlanarGrid::Displacement* volume_=nullptr;
    Array intrinsic_; ///< 排液时由规范面从总量扣除端点 j，再除剩余面积，保留至下一次预测。
    Array stressChange_; ///< 两分量显式黏性增速 [m/s]，两种权不同或取样时，与无压速度同批 COPY 到规范面端点。
    std::optional<ProjectionWork> work_;
    std::vector<std::int64_t> responseKeys_; ///< 每个密度或宽度不等的内面只取一次，键为低端全域格号乘二加轴号。
    Array responseSamples_; ///< 本步已接受前的压差、开度、总面速度及中心增量，下一次预测时失效。
    /// @return 本格一侧的完整法向增速 [m/s]，两面各乘 1/2 后进入格心。输入为投影前后总面量和已输运的载流密度。
    /// @param[in] alpha 两侧已输运气相分数。双侧惯性含黏性对角时由其恢复真实的两个半格质量。
    double cellJump(int f,int c,int adjacent,int axis,double rho,double dt,const Array& alpha) const;
    bool sampleStress_=false; ///< 仅当次预测到接受之间有效。
    std::vector<std::int64_t> stressKeys_; ///< 全局低端格号乘二加逻辑轴，仅规范内面。
    Array stressSamples_; ///< 本次采样的载流密度、黏性增速与几何黏性对照和实际本征面速度，分段格另存 L、R、span。
    struct Shear {
        double viscosity,arm; ///< 等效黏度 [Pa s]，两端切向速度的质量中心间距除以 h。
    };
    std::vector<Shear> interiorShear_; ///< 选步前的规范内面系数，至本步黏性残差装配为止有效。
    std::vector<const PlanarGrid::Face*> shearFaces_; ///< 仅本次取样，一端为混合格的规范内面。
    Array shearSamples_; ///< 旧态几何、格宽、速度、系数及可选剪切率。应力就绪时补齐导数和应力，接受时汇集输出。
    /// @brief 将当前应力求值所用速度、梯度与两个应力分量写入样本。采样的相分数与黏度不变，最后一轮覆盖上轮记录。
    void captureInteriorStress(const Array& velocity);
    /// @brief 按黏度时间层读取相分数和截线。使用分层剪切时只在步首缓存切应力系数。用暂空的 x 动量面槽 COPY 选步上界。
    void prepareInteriorShear(const Array& a,const Array& velocity,const GeometricTransport& geometry,int step);
    /// @return 等宽两半格的串联动力黏度 [Pa s]，也用于分层剪切的两侧阻力。
    static double harmonic(double a,double b);
    struct FaceViscosity {
        double normal,tangent; ///< 内面两类牵引的动力黏度 [Pa s]，层状剪切在混合面单独替换切向系数。
    };
    /// @brief 按指定时刻两侧格黏度及真实格宽选取面系数，选步、应力和观测共用。
    /// @param[in] l,r 同一内面两侧的本地格号，left、right 为对应动力黏度 [Pa s]。
    /// @param[in] axis 法向坐标轴，水平为 0、竖直为 1。
    FaceViscosity faceViscosity(int l,int r,int axis,double left,double right) const;
    std::vector<const PlanarGrid::Face*> walls_; ///< 固定网格中本块持有的无滑移壁面。绑定后不移动面表。
    Array wallViscosity_; ///< 无滑移壁等效动力黏度 [Pa s]。接触混合用于两个分量，分层剪切只用于切向。
    std::vector<const PlanarGrid::Face*> sampledWalls_;
    /// @brief 采样步将壁面切向速度改为本轮真正用于应力的候选值。几何与黏度保留所选时刻。
    void refreshWallSamples(const Array& velocity,int step);
    Array tractionSamples_; ///< 采样时保存所选版本几何、切向速度和系数，到接受时与真实面应力配对。
    /// @return 每个混合壁格的分层积分是否可表示。失败经已有步长最小值统一报告。
    bool prepareWalls(const Array& a,const Array& velocity,const GeometricTransport& geometry,int step);
    Array capillary_; ///< 规范内面低侧至高侧的待投影毛细压差 [Pa]，选 firstCircle 时已扣除已知势差。
    Array knownPressure_; ///< 可选格心压力分量 [Pa]，由本轮气率逐格计算。首步冲量投影前为空，物理步内各次校正共用。
    Array meanCirculation_; ///< 仅回路修正使用。每格四角平均的环量乘格内权和 h₀²/A [Pa]，含两层角副本。
    double capillaryStepFactor_=1.; ///< 由全域几何决定的毛细步长乘子，各块在估计输运后黏度前已一致。
    /// @brief 由当前界面求规范面毛细压差。局部或环量方式在一次物理区间内只求一次。
    void prepareCapillary(const GeometricTransport& geometry);
    /// @brief 在压力响应装配前，按完整内回路修正 capillary_。无物理场写回。
    /// @details 先发布原有向面，按低端格寻址复制到一层含角邻区，再复制两层格心平均环量。
    /// @param[in] geometry 与当前曲率对应的气相体积分数、截线及一层邻区。配对交换使用一致的切向权。
    void balanceCirculation(const GeometricTransport& geometry);
    std::array<Array,2> momentumFace_; ///< 选步时 x 槽可暂存内面剪切上界，之后依次为 x、y 动量面通量与应力，在同一算子内成对发布。
    /// 沿全局坐标正向编码的规范排液面号、对应槽与逐面数据。只在选定的物理步暂存。
    std::vector<std::int64_t> particleKeys_;
    std::vector<int> particleSlots_;
    Array particleFaces_;
    /// @brief 在应力复用动量面存储以前保存分向输入、输运系数及实际通量。所有参数为已就绪版本。
    /// @param[in] sub,count 本次动量积分的起点编号和等长段数。分向或全步动量分别用 0、1。
    void captureParticleFaces(const Array& a,const Array& velocity,const GeometricTransport&,double dt,int first,int sub,int count);
    /// @brief 每轮覆盖规范面的总面速和本征面速，仅发布末轮投影的值。发布前保留本地槽索引。
    void captureProjectedFaces();
    double divergence_=0.;
    Impulses impulses_;
    /// @brief 压力校正间不变的无应力对流结果和步首面历史。仅有重复校正时存在。
    struct FrozenTransport {
        Array advectedVelocity; ///< 固定对流时按 owned 顺序存两分量 [m/s]，预测只恢复持有格，受力后再发布。
        /// 投影前交换以保留步首，重算前交换回来。投影后此处是历史，成员 speed_、intrinsic_ 是本轮结果。
        Array volumeSpeed,carrierSpeed;
        Impulses advection;
    };
    std::optional<FrozenTransport> frozen_;
    Array correctionChanges_,iterationResiduals_;
    Array linearization_; ///< 区间内给体和应力的共享迭代取值。与实际接受的守恒速度分开，仅按需分配。
    Array deferredGradient_; ///< 每个对流区间起点的速度导数 [s⁻¹]，线性迎风在校正内显式冻结。
    Array momentScale_; ///< 每个给体的两向共同斜率系数，规范格计算后 COPY 到规范面端点。
    /// @brief 核对和限制本次实际对流的流出量及其一阶矩。before 取相同区间的气相分数。
    /// @details 两向有向质量须已 COPY。限制矩时还需要两向质量矩副本，无需同步格心速度。
    /// @param[in] sub,count 本次动量更新的起点及分段总数，决定扣除的点占位。
    void budgetMomentum(const Array& before,const GeometricTransport& transport,int sub,int count);
    Balance balance_;
    /// @brief 在规范面上按绝对相跳跃加权，约束闭合支撑的合力和力矩。仅在 COPY 前修正内域支撑的毛细压差和面预测。
    void balanceClosed(const GeometricTransport& geometry,double dt);
    /// @param[in] donorVelocity 非空时只替换动量通量的给体速度。时间导数和体积散度修正依旧读取区间起点 velocity。
    /// @param[in] step,sub 已接受的物理步数与当前对流段序号。全步动量的段序号为 0。
    void convect(const Array& a,const Array& velocity,const GeometricTransport&,double dt,int step,int sub,const Array* donorVelocity=nullptr);
    /// @brief 按冻结混合系数装配规范面应力，COPY 后向无压候选加入散度。分量对角只在首轮形成。
    /// @param[in] a 步首相分数。next 为输运后相分数，两者都已准备内面邻格。
    /// @param[in] velocity 当前扩散取值速度。oldVelocity 仅用于延迟转置应力的步首边界法向差。
    void stress(const Array& a,const Array& velocity,const Array& oldVelocity,const Array& next,double dt);
    /// @details 内面重力、毛细和压力共用选定响应，开口只由内侧半格响应。初始投影不含黏性增量。先按所选速度权预测，再仅对权重不同的黏性增量修正一次，最后施加共面力。
    /// @param[in] oldVelocity 非空表示步首已有同步的单元和面速度。按选定速率估计或动量时间项占比衰减旧的插值差。
    /// fluxLimitedTransient 按旧面流量限制历史，mismatchCourant 用面速差在 dt 内跨越的格距衰减。
    /// 无压开口选择 followFaces 才使用同一预测，取内格全宽。历史不改变压力响应。
    /// @param[in] lorentz 若提供，按压力面两侧半格载荷施力，映射到总容积前完成。初始化冲量不带此项。
    /// @param[in] stressVelocity 非空时由当前应力求值速度和无压候选形成去除本格已组装动量对角的面预测。
    /// 仅改变面预测和面响应。物理单元仍累加完整应力与面力，有限轮时不丢弃动量残差。
    void assemble(const Array& a,const Array& velocity,const GeometricTransport* geometry,double dt,
                  const Array* oldVelocity,const Array* lorentz,const Array* stressVelocity);
};
}
