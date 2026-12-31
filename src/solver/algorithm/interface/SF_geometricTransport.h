#pragma once
/// @file SF_geometricTransport.h
/// @brief 分向条带或非分向通量修正，有限截线的窄带有符号距离和曲率。
#include <optional>
#include "SF_planarGrid.h"
#include <cstdint>
#include <functional>
#include <iosfwd>
#include <map>
#include "methods/math/discrete/SF_localFluxBounds.h"
#include "methods/math/geometry/SF_planarCut.h"
#include "methods/math/geometry/SF_pathDirection.h"
#include "methods/math/geometry/SF_channelWindow.h"

namespace SF::SolverAlgorithm {
/// @brief 一份几何工作区。所有数组仅在对应操作执行后可读，不持有物理场或时钟。
class GeometricTransport {
public:
    using Array=std::vector<double>;
    static constexpr double distanceBand=3.5; ///< 窄带半宽，单位 h。平台值只保留相侧信息。
    static constexpr double pointBand=3.; ///< 点在宿主的任意位置都可由三层邻区证明的测距半宽，单位 h。
    explicit GeometricTransport(const PlanarGrid&);
    /// @brief 窄带内求真实格内截线及两格气相覆盖差集到点的最短域内距离，负值在气相。
    /// @param[in] fraction 与当前法向同版本的已接受气相分数，含三层矩形邻区。
    /// @param[in] host 本块持有的活动格在工作区中的索引，不能传入邻区副本。
    /// @param[in] offset 相对宿主中心的点坐标，单位为各自方向的格宽，各分量属于 [-0.5,0.5)。
    /// @return 有符号距离 [m]。绝对值达到 pointBand*h 仅表示下界，禁止从平台推断实际间隙。
    /// @param[out] paths 启用最短路法向时传入本点独占的空容器。候选长度与首段位移均以 h 归一。
    double pointDistance(const Array& fraction,int host,Math::Geometry::Point2 offset,
                         Math::Geometry::PathDirection<2>* paths=nullptr) const;
    /// @brief 给定独立气泡的圆心、半径和速度时，以圆盘交面积初始化，不将它们作为第二份质量保留。
    /// @details 也支持外气内液的单圆和上气下液的余弦初界面，均按控制体面积积分。
    /// @param[out] initial 已同步的气相面积分数。圆盘按实际网格矩形积分，截线方向、窄带距离与曲率写入工作区。
    /// @param[out] velocity 已同步的两分量单流体速度 [m/s]。仅可在首次投影前使用。
    /// @param[in] velocityDepth 首次动量重构所需的矩形邻区层数。初始投影只更新面速。
    void initialize(Array& initial,Array& velocity,int velocityDepth);
    /// @brief 以面上气体覆盖的正长度交集区分物理气团，或以相邻两格均有气量区分离散力的支撑。
    using GasConnectivity=FDM::ImmiscibleInput::GasConnectivity;
    /// @param[in] fraction 已同步的本次气相分数。Aperture 还要求同一版本截线已就绪。
    /// @return 每个支撑用最小全局格号加一标识，纯液为零。规范行和共享面端点有效，仅属于这次几何。
    std::vector<std::int64_t> gasLabels(const Array& fraction,GasConnectivity connection) const;
    using Labels=std::vector<std::int64_t>;
    /// @brief 筛选当前 alpha 中格数有限且每格都合格的四邻接气区。不修改气量和几何。
    /// @param[in] connection 选用同一端点的公共面气相正交长或仅正气量。前者要求截线已就绪。
    /// @param[in] maxCells 全局支撑格数上限，正整数。
    /// @param[in] allowed 仅读取已就绪几何和邻域的纯判据，参数是本块规范格下标，不得启动通信。
    /// @param[out] groups 以最小全局格号加一为键，值只含本块规范格，按原遍历顺序排列。
    /// @return 全域合格支撑数。远端有合格组时本地容器可以为空，所有分区仍须参加后续筛选。
    std::size_t selectGasSupports(GasConnectivity connection,int maxCells,const std::function<bool(int)>& allowed,
                                 std::map<std::int64_t,std::vector<int>>& groups) const;
    /// @brief 输出气区、分片和区间积分的量纲数值。内部量统一乘 2^256，先放大覆盖率再乘格面积。
    /// @details 仅改变统计积分的指数范围，不写回气量。流输出在双精度次正规范围仍保留十进制指数。
    struct GasIntegral {
        static constexpr double scale=0x1p256;
        static constexpr double rootScale=0x1p128;
        double scaled;
        friend std::ostream& operator<<(std::ostream&,GasIntegral);
    };
    /// @brief 同一时刻按指定邻接关系识别的区域。积分量在 SUM 前后都保留同一二进制尺度。
    struct GasRegion {
        std::int64_t label; ///< 当前根格号加一，不是持久气泡号。
        double scaledArea,scaledX,scaledY,scaledU,scaledV; ///< 乘 GasIntegral::scale 的面积 [m²]、位置矩 [m³]、速度矩 [m³/s]。
        /// @brief 以物理单位写出从面积到两向动量的共同列。rho 为气相密度，radius 表示同时输出等面积半径。
        void writeMoments(std::ostream& out,double rho,bool radius) const;
        double wall,opening; ///< 非零的固壁与入口或出口气体接触长度 [m]。
        std::int64_t cells;
        bool adjacent; ///< PLIC 气区是否与其他气区在正气量支撑上共面。仅按开口分配时需要。
    };
    struct GasFrame {
        Labels labels; ///< 当前所有规范格和相邻副本上的标签。
        std::vector<GasRegion> regions; ///< 所有分区相同的稀疏统计，按标签升序。
    };
    /// @brief 在候选或已接受的同一版几何上积分。速度按分量排列 [m/s]，输入均已同步。
    /// @return 本次真实气区及标签。供分片交接、接受采样和下步收支共用，不改变物理场。
    /// @param[in] connection 输出气区一律按面开口。分片持有可选择按正气量支撑共同记号。
    GasFrame measureGas(const Array& fraction,const Array& velocity,GasConnectivity connection) const;
    /// @brief 只读发布已核验的同一接受态气区，step 为步号，time 为秒。
    void publishBubbleComponents(const GasFrame& frame,int step,double time) const;
    /// @brief 按两端连通及中间态和两向实际扫过的气量合组。本次两向通量必须仍在工作区。
    /// @return 规范格与相邻副本上的区间标签，每次只对当前这一步有效。
    /// @param[in] change 当前端点欧拉气相分数增量，正为交回，负为捕获。只取规范格，无事件时传空指针。
    Labels sweptRegions(const Labels& before,const Labels& after,const Array* change) const;
    /// @return 规范持有格沿某一外向的无量纲气量，乘 h² 为该步有向面积。只在两次扫掠后读取。
    double gasOut(int cell,int axis,int sign) const {
        return sign*gas_[axis*grid_.total+(sign>0?cell:cell-grid_.stride[axis])];
    }
    /// @return 本步已经发布的气、液有向面扫掠量，各除以 h₀²。只在 sweep 完成后至下次 sweep 前读取。
    /// 入口可能位于低坐标端，传入规范面的 slot 可直接取得两相量，避免由质量差反解小相量。
    double sweptGas(int slot) const {return gas_[slot];}
    double sweptLiquid(int slot) const {return liquid_[slot];}
    /// @brief 按同一实际区间内的气体输运和两端连通性分组，只读核算面积 [m²]。
    /// @param[in] initial 步首气相分数。步末取本工作区 alpha，gas_ 仍须保存两向真实条带。
    /// @param[in] before,after 此区间两端的 PLIC 连通标签，含相邻副本。禁止用较早采样步的标签代替。
    /// @param[in] step,time 本次接受步及其末时刻 [s]。所有分区共同参加。
    /// @param[in] group 由上述同版本标签和本步通量生成的区间标签。
    /// @param[in] change 与 sweptRegions 同一版本，按整格计。排开的液量不属于气相源。
    void publishGasBudget(const Array& initial,const Labels& before,const Labels& after,
                          const Labels& group,const Array* change,int step,double time) const;
    /// @param[in] initial 步首气相体积分数，已同步。
    /// @param[in] faceSpeed 上次投影后的无散度面速度 [m/s]，由低向高为正。本物理步各段必须相同。
    /// @param[in] dt 实际物理区间 [s]。分段时采用 dt/sweepSubcycles，投影面速、全局时钟和物理场版本不变。
    /// @param[in] step 当前在求的终点步号，从 1 起。分向时奇步先 x，偶步先 y。决定保留哪一组通量样本。
    /// @param[in] sub 区间内按 0 到 sweepSubcycles−1 连续调用，分向为 0。每次之后必须调用 finishSweep。
    /// @return 本段起点的气相分数引用，下次 sweep 前有效。终点在 alpha，本段质量已发布到 massFlux。
    /// @param[in] volume 可选的有限占位及本区间真实点体积通量。在纯液支撑上扣除排量，非分向每段使用同一份全步排量的等份。
    const Array& sweep(const Array& initial,const Array& faceSpeed,double dt,int step,int sub,
                       const PlanarGrid::Displacement* volume);
    /// @brief 累积本段通量。在最后一段恢复全区间有向总量并统计边界收支。
    /// @param[in] initial,before 物理步首和刚完成的 sweep 返回的分数。step、sub 须与本次扫掠一致。
    /// @details 由耦合层在本段各消费者用完通量后调用。规范面先求和再 COPY，末段结束才可读取总量。
    void finishSweep(const Array& initial,const Array& before,int step,int sub);
    /// @brief 供动量散度修正调用。返回本次扫掠各等长子区间多数相密度的均值 [kg/m³]。
    /// @param[in] old 本物理步的初始气相分数。单次或分向时依据它确定统一的压缩系数。
    /// @param[in] cell 已完成 sweep 的规范格号，计数只在规范格有效。
    double dilatationDensity(const Array& old,int cell) const;
    /// @brief 纯液支撑检查使用的物理版本。初始与交接仅验一个端点，分向还须验中间态，非分向逐段验气液面量与可用体积。
    enum class LiquidStage {Initial,Swept,Exchanged};
    /// @brief 在规范格核验点占位和非零点通量两端的纯液支撑。全分区共同检查，失败时不发布状态。
    /// @details 外面的点通量和点覆盖必须已验证为零。允许贴近纯液开口，任何气体扫量进入支撑都会失败。
    /// @param[in] a 扫掠时传本段起点分数，初始、交接时传相应端点分数。
    /// @param[in] volume 同版的格点占位和规范面瞬时点通量已就绪。交接后仅读 next 与 rate。
    /// @param[in] sub 非分向扫掠的等长子区间编号，从 0 开始。其余调用为 0。
    /// @throws std::runtime_error 违反约束时报告最小全局格号和该格首个违规量。面面积按 h² 归一。
    void checkLiquidSupport(const Array& a,const PlanarGrid::Displacement& volume,LiquidStage stage,int sub=0) const;
    /// @brief 统一接受后集合发布当前区间保存的有向壁邻扫掠，不再重建条带。面量以 h₀² 归一，矩形格同时给出格宽与面积比。
    void publishWallSweeps(int step,double time);
    /// @brief 统一接受之后按规范格号输出中间态截线和已经生成的两向面量。只在采样步使用跨块归集。q、g 除以面积比后才是相对本格的量。
    void publishSplitNormals(int step,double time);
    /// @brief 按全局格号、轴、外侧符号发布规范压力开口记录。只读取端点状态和本次实际扫掠。
    /// @param[in] speed 刚完成投影的有向面速度 [m/s]，低坐标指向高坐标。决定下一步开口流向。
    /// @param[in] velocity 同端点格心速度 [m/s]。切向列沿另一正坐标，法向列转为向外为正。
    /// @param[in] step,time 端点物理步号与时刻 [s]。需已启用 openingFluxSamples。
    /// @param[in] dt 为 0 时仅取初始化投影。正值为刚结束的物理区间 [s]，同时发布向外相面积 [m²] 和质量 [kg/m]。
    void publishOpeningFlux(const Array& speed,const Array& velocity,int step,double time,double dt) const;
    /// @brief 接受后按子区间和规范格号发布非分向样本，面量均以坐标递增为正、按 h₀² 归一。
    /// @details 多次积分时同时发布累计面量及散度修正密度，采样时刻为全步终点，子区间从 1 编号。
    void publishSweepSamples(int step,double time);
    /// @return 给定规范面槽的本次有向液量 L [面积/h²]，含排液反流。仅在两向扫掠后有效。
    double liquidSweep(int slot) const {return liquid_[slot];}
    /// @return 已配置贴壁带或动量重构时，给体的横向无滑移边号。零表示本次不应用贴壁剖面。
    int momentumWall(int cell,int axis) const {return tangentWall_.empty()?0:tangentWall_[axis*grid_.total+cell];}
    /// @brief 以投影面速度推进步首距离。输出仅是方向预测，不为体积分数提供质量。
    void transportDistance(const Array& faceSpeed,double dt);
    /// @brief 按当前气体面积约束重建截线并发布下一次扫掠的法向、距离 [m] 和曲率 [1/m]。
    void rebuild(const Array& fraction);
    /// @brief 利用已输运的距离梯度与 alpha 联合拟合，再按真实截线重置距离。
    /// @details relativeFit 读取步首切面及拟合方向，只对两端均为混合格的截线转动旧法向。
    ///          新截线直接取预测拟合。统一执行壁面相容约束、方向 COPY、测距和曲率发布。
    void correctDistance();
    /// @brief 在气体表示改变后只给新成为混合格的交接格重新确定法向，再统一恢复截线距离和曲率。
    /// @param[in] change 已归并的有向格内气量交换，正号为点转欧拉。alpha 已更新并发布三层邻区。
    /// @param[in] radial 若交回的是圆盘，给出每个新生规范混合格从圆心到格心的向量 [h]。
    /// 未指定圆盘时按相分数拟合。两者都在入口和润湿约束后用面积决定截距。
    void rebuildExchanged(const Array& change,const std::map<int,Math::Geometry::Point2>* radial=nullptr);
    /// @return 按本格两向宽度变换到单位方格的截线法向，两个分量依次存储，只能在同一版本的混合格 0 < alpha < 1 读取。
    const Array& cutNormals() const {return normal_;}
    /// @return 接触混合黏度所选的气相壁迹。历史迹来自同一子段末，静态迹由本次一层相量重算。
    /// @pre wall 是持有格的真实无滑移面，a 已经 COPY。调用者已配置接触黏度并验证角点可解。
    double wettingFraction(const Array& a,const PlanarGrid::Face& wall) const;
    /// @return 指定格的真实截线长度除以参考格距。纯格为零。a 与已发布法向必须来自同次重建。
    double cutMeasure(const Array& a,int cell) const;
    /// @return 毛细势从低侧格心到共用 PLIC 面迹的增量减去从面迹到高侧格心的增量，无量纲。
    /// @pre lower、upper 是沿 axis 正向的相邻真实活动格，alpha 和两侧截线法向来自本步同一版本，含一层面邻。
    /// @details 同一有向内面的压力预测和合力约束使用同一份积分。仅读取，不改输运量或几何。
    double capillaryTraceSkew(int lower,int upper,int axis) const;
    /// @brief 单位跨距下的分段线性气液界面。cuts 为格内截线，seams 为内面两侧相迹的对称差 [m]。
    struct InterfaceLengths { double cuts=0.,seams=0.; };
    /// @return 规范格、规范内面各自的局部和。不含物理壁或开口，不在此处归约。
    /// @pre a 和截线法向为同一重建版本，含一层面邻。必须在下一次扫掠或气量转换前读取。
    InterfaceLengths interfaceLengths(const Array& a) const;
    Array intermediate,alpha; ///< 分向方法的首向分数含一层邻区，所有方法的最终分数均含三层。接受并完成采样后将其存储交给步首数组。
    Array massFlux; ///< 时间积分后除以参考面积 h₀² 的有向质量通量 [kg/m³]，与相输运共用一个面权威。
    /// @brief consistentMinmod 的有向条带一阶质量矩 [kg/m³]。分向使用给体质量中心，非分向按均质流出条带相对格心计算。坐标以轴向格宽归一化。
    /// @details 只由同一规范面上的动量重构读取，取样步另 COPY 给相邻规范格读取，未选用该动量格式时不分配。
    Array massMoment;
    /// @brief 贴壁切向速度沿距壁线性分布时，动量通量的速度和轴向斜率系数 [kg/m³]。
    /// @details 规范面与 massFlux 同时写入。非贴壁面沿用质量通量及其一阶矩。仅取样步需要 COPY。
    /// 仅线性壁面速度分布分配第一列，另选 consistentMinmod 时分配第二列。
    Array shearMass,shearMoment;
    Array distance;
    Array curvature; ///< 曲率 [1/m] 在本地活动格和规范面端点有效。变差权还需两层矩形邻区。
    Array heightWeight; ///< 可选的高度份额。按几何版本与曲率一同发布，缺少单值图形的格为零。
    /// @brief 提议步长时冻结两方向的投影面速环量 [m/s]，结果按低端格和完整四格回路生成并复制一层。
    void prepareCirculation(const Array& speed);
    /// @return 本格所有内面最大切向交换量之和乘 h₀/A [m/s]。几何可在子步变化，只读冻结环量。
    double exchangeRate(int c) const;
    /// @return 混合格沿物理切线的方向和无量纲尺度 h₀/L。气相外法向由截线法向和两向格宽恢复。
    std::array<double,2> exchangeDirection(int c) const;
    std::array<double,4> exchangeTotals{}; ///< 本区规范面请求、实际交换和反向共流面积 [m²] 及受限面次数。按物理区间累计。
    std::array<double,4> inletGas{}; ///< 各法拉第进气侧本步真实扫入面积 [m²]，仅由外面内侧格持有者记账。
    double outwardGas=0.; ///< 本进程所有边界流出的气体面积 [m²]，流入为负。
    double outwardMass=0.; ///< 本进程所有边界净流出质量 [kg/m]。
    /// @brief 本步所有定压开口的流出、回流及其中回流气体 [m²]，各非负，三项仅在面持有者累加。
    double openingOut=0.,openingBack=0.,openingBackGas=0.;
private:
    const PlanarGrid& grid_;
    struct ContactCell {int cell,axis,sign;double cosine,sine;};
    std::vector<ContactCell> contact_; ///< 静态角和外法向，按规范格连续存储。供截线约束或负气相梯度独立读取。
    /// @brief 读同一格的全部壁面方向，返回格号。i 从本格首项推进至下一格，cosine 传入四个零并按西东南北写回。
    int contactAngles(std::size_t& i,std::array<double,4>& cosine) const;
    /// 半格宽乘向外液相法导数。仅真实壁面持有，初始几何及每次相量子段末更新，投影只读。
    Array wallIncrement_;
    int wallSlot(int c,int axis,int sign) const {
        return axis*grid_.total+(sign>0?c:c-grid_.stride[axis]);
    }
    /// @brief 读取本段起点和已 COPY 的终点气相分数。一个格的各壁面先共用同一切向预测，再一起换版。
    void updateWetting(const Array& before,const Array& after);
    std::vector<signed char> tangentWall_; ///< 每轴给体的横向无滑移边号 ±1，0 表示无此边。
    Labels wallKeys_; ///< 规范格全域序号与扫掠轴。两个方向的采样使用各自给体版本。
    Array wallSamples_;
    static constexpr int splitColumns=21;
    Labels splitKeys_; ///< 中间态混合格全局号乘 2 加首向轴，按规范格顺序与样本一一对应。
    Array splitSamples_; ///< 第一向后记录原截线和中间方向，第二向后补齐气量。只保留当前取样步。
    bool sampleSplit_=false;
    bool sampleWalls_=false; ///< 仅本步在要求的取样间隔内有效。
    std::vector<signed char> inletSide_; ///< 选择纯相入口迹时记录每格的定速入口侧，含邻区。-1 为无入口。
    using Window=Math::Geometry::ChannelWindow;
    std::vector<Window> distanceWindows_; ///< 第一平面真实格的活动截面，经三层掩码逐格核对。
    /// @brief 相对查询格心的实体开象限顶点，单位 h。两符号从角点指向实体。
    struct MaskCorner {int sx,sy; double x,y;};
    /// @return 开口低端（side=-1）或高端（side=1）的物理角点。只对经核对的支管窗口调用。
    MaskCorner metricCorner(int cell,const Window&,int side) const;
    Array normal_,gas_,liquid_,normalFace_;
    /// 步首规范混合格的实际法向与从同代气率和距离重新拟合的法向。两者均用单位格坐标。
    /// 仅 relativeFit 在第一段扫掠前写入，端点校正读取。子段法向更新不改写快照。
    struct CutStart {int cell; std::array<double,2> actual,fit;};
    std::vector<CutStart> cutStart_;
    /// 初始圆的混合格索引、解析和离散曲率 [1/m]。仅本地规范格记录，不作为第二份物理曲率场发布。
    struct ReferenceBend {int cell; double exact,initial;};
    std::vector<ReferenceBend> circleBends_;
    bool bendInitialized_=false; ///< 只有所有分区核验过初始高度列后才可形成增量。
    Array distanceWork_; ///< 一列。输运的预测距离仅使用到截线重建。重置距离之后可写入曲率用的光滑距离。
    Array fractionSlope_; ///< 分向时为一列受限斜率。非分向两列各存一个方向的斜率或少数相最小端值，COPY 到一层邻区。
    Array fractionGradient_; ///< 两列无量纲负气相梯度，供体积分数散度或非分向压缩在规范面端点读取。
    struct SweepRows {Labels keys;Array samples;};
    /// 仅多次非分向积分使用。前一子区间的分数和当前区间累计量均属于工作区。
    struct IntegratedSweep {
        Array previous,gas,liquid,mass,moment;
        SweepRows rows;
        std::vector<int> liquidCount; ///< 规范格以液相为多数相的子区间数。半满按气相计。
    };
    std::optional<IntegratedSweep> integral_;
    /// 一张表对应一个子区间。仅在请求观测的步暂存，接受后按子区间、规范格号依次发布。
    std::vector<SweepRows> sweepRows_;
    /// @brief 非分向的面请求和规范行限制比。只有选择 unsplitFCT 时分配。
    struct Correction {
        Array swept,target,factor;
        Array freeLimits; ///< 仅逐面库存核准时分配。两列分别为气相损失和增益的极值许可。
        Array circulation,shares; ///< 仅切向气液交换。冻结格心环量、每段少数相极值区间及气液给体剩余比例。
        Array motion; ///< 移动截线专用，每子段截距增量，朝气相扩张为正。由规范格发布到规范面端点。
        Array accepted; ///< 给体少数相工作份额。递增法始终可行，递减法在末次库存约束前只有试算意义。
        std::vector<Math::LocalFluxBounds<4>::TrialBudget> budgets; ///< 递减法独占，按 owned 紧排。每段首轮全量改写。
        int columns() const {return (motion.empty()?3+4*8:6+4*7)+int(!accepted.empty())+2*int(!freeLimits.empty());}
    };
    std::optional<Correction> correction_;
    /// @brief 非分向 PLIC 独占。给体四面流出面积发布到规范面端点，面持有者据此切去横向条带。
    struct Departure {
        Array out;
    };
    std::optional<Departure> departure_;
    /// @brief 同步积分两套不重叠的出流矩形并取对称均值。输入为已发布子区间起始 a、截线及同版投影面速。
    /// @details 修改 alpha 及该子区间内各相、质量和选配的一阶矩工作区。无中间物理场。
    /// @param[in] volume,sub 已 COPY 的点扫量和当前子段编号。空指针表示无占位。
    void departureFlux(const Array& a,const Array& speed,double dt,int step,SweepRows* sample,
                       const PlanarGrid::Displacement* volume,int sub);
    /// @brief 按已选给体库存或双端局部极值约束，用子区间起始 a、上次投影面速 [m/s] 与子区间长度 [s] 修正通量。
    /// @details movingPLIC 另读同版原截线，用相对面速在截线中点求截距增量并 COPY 一层。
    /// 递减法的 swept 在同一步首段生成并 COPY，后续等长子段只读。两向目标每段更新后 COPY，
    /// 再按格分配，最终每个规范面仅发布一份气量、液量和质量。
    /// @param[in] volume,sub 已 COPY 的点扫量和当前子段编号。空指针表示无占位。
    void unsplitFlux(const Array& a,const Array& speed,double dt,int step,SweepRows* sample,
                       const PlanarGrid::Displacement* volume,int sub);
    /// @brief 在规范给体分配旧少数相库存，向规范面端点发布单侧系数，alpha 暂存保留面积。
    /// @param[in] valid 已计算的本地候选通量有效性，和本地预算一起集体核对。
    void limitDonors(const Array& a,bool valid);
    /// @brief 在已有守恒基础通量上增加等量反向气液交换。写规范面两相、净质量与选配的一阶矩。
    /// @param[in] a 同一子段开始的气量，含相邻格。dt 为子段时长 [s]。此处已完成基础给体或双端限制。
    void tangentialSweep(const Array& a,double dt);
    /// @brief 用子段有向扫量和目标面份额计算双端限制量。递减试算仅在库存约束后才能产生物理通量。
    /// @param[in] a 已含一层相邻格的子步首相分数。返回时 accepted 保存规范面校正结果。
    void limitLocalExtrema(const Array& a);
    /// @brief 每张规范开口面仅计一次。q、gas 沿坐标正向且除以 h₀²，统计量沿域外正向，以 m² 计。
    void accountOpening(const PlanarGrid::Face& face,double q,double gas);
    /// @brief 由当前重测距或同版气量计算规范面法向的有向分量。只改曲率工作区，不发布面。
    void distanceNormals();
    /// @return 静态角增量加入前，负气相梯度沿 d 的分量乘参考格距。物理壁暂取格心值。
    double fractionBase(const Array& a,int c,int d) const;
    /// @brief 从一层已就绪的气量构造 Gauss 法向。有界壁迹可用于负气量梯度和所选的 van Leer 斜率，不改变壁面无穿透。
    /// @param[in] donorSlopes 仅在非分向 van Leer 候选形成前为 true。两列本段起点剖面参数随梯度同批 COPY 到面端点。
    /// @param[in] trace 本次消费者选定的静态或历史壁迹，只改变此版面法向。
    void fractionNormals(const Array& fraction,FDM::ImmiscibleInput::FractionWall trace,bool donorSlopes=false);
    /// @return 在已验证收缩性的固壁格 c，按同一组真实壁面条件局部求解瞬时气相迹。
    /// @param[in] side 固壁方向编号，依次为 -x、+x、-y、+y。a 须含同代的一层相邻格。
    double contactFraction(const Array& a,int c,int side) const;
    /// @brief 拟合新截线，输出方向按给体的单位方格归一化。单格模板读取 3×3，成对横穿另需第二层轴向相量。
    /// @param[in] normalDepth 给第二向给体或距离窄带发布的法向层数，独立于已就绪的输入相量层数。
    void reconstruct(const Array&,const Array* predicted=nullptr,int normalDepth=3,const Array* change=nullptr);
    /// @brief 首向后按所选方向规则在中间混合格重建。读取步首截线和实际首向面位移，最后才覆盖本格法向。
    void reconstructIntermediate(const Array& initial,const Array& speed,double scale,int first);
    /// @brief 所有截线共用入口迹、壁角相容性与规范格 COPY。change 非空时只改写表示转换影响的截线。
    /// @param[in] radial 为真时核验解析圆法向与显式硬约束的相容性，不能旋转法向而保留圆距离。
    void constrainNormals(const Array& a,int normalDepth,const Array* change,bool radial=false);
    /// @return 本格已有气体时，邻格是否由选定的拓扑规则与本格相连。两端气量及必要的法向已就绪。
    bool gasConnected(const Array& a,GasConnectivity connection,int c,int t,int axis,int sign) const;
    /// @return 格内气相在指定面上的切向起端与气液长度份额。纯相不读取法向。
    Math::Geometry::FaceCoverage gasSection(const Array& fraction,int cell,int axis,int sign) const;
    /// @brief 遍历指定矩形内有限截线与内部公共面的裸露区间。两端下标均包含，线段相对于给出的本地格心。
    template<class Visit> void visitSegments(const Array&,int left,int right,int bottom,int top,
                                             bool phaseBoundary,Visit&&) const;
    void redistance(const Array&);
    /// @return 重测距与解析圆初值都须发布的格心距离层数。平均合向量额外读取邻面的一层切向梯度。
    int distanceDepth() const;
    /// @brief 按选定法向更新曲率及可选高度份额。完全润湿壁的相迹仅进入三列高度差和支撑判定。
    /// @details 输入 a 为已复制三层的候选相分数。更新曲率和高度权重，按下游面模板复制一层或两层。
    void computeCurvature(const Array&);
    /// @brief 在几何工作区内投影曲率，不改法向或气量。可选共享两相迹的 PLIC 端点弧长集总或小团等面积圆。
    /// @details sharedTrace 按两相共有迹的乘积衰减成对交换，任意一相覆盖趋零时连续断开。
    /// matchedTrace 对气、液分别取调和与算术均值之比，两端迹一致时完整交换，单侧消失时连续断开。
    /// circularPockets 读完整三层相量，从每个规范格直接计算整团面积，不交换局部估计。
    /// @param[in] a 带三层副本的格内气量。端点法只读一层相量并 COPY 一层原曲率，复用面法向槽保存交换量。调用者发布结果。
    void projectCutCurvature(const Array& a);
    /// @brief 从本方向版本的气量均值确定有界线性剖面。按选择写气率斜率或给体少数相最小端值，不改变 PLIC。
    /// @pre contactTrace 仅用于非分向 van Leer。相同静态梯度直接复用，其他情况下只在本端固壁格重算。
    /// @param[out] slope 指向调用者持有的一列，长度为含外层网格总格数。只写规范格，调用方负责 COPY。
    void calculateFractionSlopes(const Array& from,int axis,double* slope) const;
    void advect(const Array& initial,const Array& from,Array& to,const Array& speed,double dt,int axis,bool lastSweep,
                const PlanarGrid::Displacement* volume);
};
}
