#pragma once
/// @file SF_planarParticles.h
/// @brief 按宿主格唯一持有稀疏点相。步首插值、位置与速度候选、跨块转交和已接受轨迹采样。
#include "core/config/types/SF_particles.h"
#include "methods/math/discrete/SF_bilinear.h"
#include "methods/math/discrete/SF_quadraticSpline.h"
#include "SF_planarGrid.h"
#include "SF_dragRows.h"
#include "SF_liquidResponse.h"
#include "SF_particleCoalescence.h"
#include <utility>

namespace SF::SolverAlgorithm {
class GeometricTransport;

/// @brief 只持有本块的当前记录和一次物理区间的候选。坐标和速度限定在 xy 平面，第三分量恒为零。
/// @details current_ 是点相 STATE 的唯一可写存储。制备候选时保留 current_，便于所有显式项读取同一旧状态。
class PlanarParticles {
    using Array=std::vector<double>;
    using Pair=std::array<double,2>;
    using Input=FDM::ParticleInput;
    struct Stencil {
        int slot; ///< 宿主在四个格心中的编号。变宽格的面不必落在两个格心的等距线上。
        int host() const {return cells[slot];}
        int owner; ///< 包含该点的物理单元的规范块号。插值模板可横跨该块的边角。
        std::int64_t i,j; ///< 零起始全局宿主格坐标。
        std::array<int,4> cells;
        Math::Bilinear interpolation;
        Pair offset; ///< 点相对宿主格心的位置，按本宿主各向格宽归一。查询 PLIC 使用，与格心间插值坐标不同。
        unsigned knotAxes; ///< fluid 选项下与实际格心逐位相等的坐标轴，x 和 y 分别占低两位。
        std::array<double,4> corners(const Array&,int offset=0) const;
        /// @brief 对同一组正权重取样和装配转置。回调收到本地格号、全局 i,j 以及无量纲权重。
        template<class Visit> void eachWeight(bool spline,Visit visit) const {
            const int dx=slot%2,dy=slot/2;
            if(!spline) {
                const auto w=interpolation.weights();
                for(int t=0;t<4;++t)if(w[t]!=0.)visit(cells[t],i-dx+t%2,j-dy+t/2,w[t]);
                return;
            }
            const Math::QuadraticSpline a(0,interpolation.x),b(0,interpolation.y);
            const int centre=host(),stride=cells[2]-cells[0];
            for(int y=-1;y<=1;++y)for(int x=-1;x<=1;++x) {
                if(a.weights[x+1]==0. || b.weights[y+1]==0.)continue;
                visit(centre+x+y*stride,i+x,j+y,a.weights[x+1]*b.weights[y+1]);
            }
        }
        /// @return 同版场的指定分量在点处的数值，二次样条读取宿主周围一圈含角格。
        double sample(const Array&,bool spline,int offset=0) const;
        /// @return 已同步格心气率在本点的凸组合，按所选支撑的实际权和归一。不改变速度与反力的互为转置关系。
        double sampleFraction(const Array& alpha,bool spline) const;
    };
    struct Record {
        std::int64_t id;
        Pair x,v; ///< 示踪点的 v 不作为状态读写，速度总由流体插值。
        Stencil at;
        double fraction=0.; ///< 仅可变载荷点保存以生成时参考面积为单位的气量。等代表球数聚并只存 units。
        double referenceArea=1.; ///< 生成时参考面积/h₀²。格心捕获以当时的实际格面积为单位，迁移时保持该单位。
        int units=1; ///< 该实体中初级球的体积倍数。仅聚并启用时改变，零只作为父记录本次移交的标记。
        int groupOffset=0; ///< 捕获时全局有序点号减去所属气区的最小点号。初始点为零。
        std::int64_t captureRoot() const {return id-groupOffset;}
    };
    const PlanarGrid& grid_;
    const Input& input_;
    Array owner_; ///< 固定网格上活动格的块号加一，零表示非活动格。只在绑定时 COPY。
    std::vector<Record> current_,pending_;
    // 仅载液惯性模型需要。时间常数 [s] 和浸没重力系数均按液相密度与附加质量计算。
    std::optional<LiquidResponse> liquid_;
    std::vector<Pair> liquidDelta_; ///< 最近一次液体特征线上的速度增量 [m/s]，随候选排序和转交，仅供接受采样。
    struct Rate { Pair drag; double reduced,tau; }; ///< 阻力加速度 [m/s²]、浸没重力因子和松弛时间 [s]。
    Rate rate(const Record&,const Array& alpha,const Array& velocity) const;
    struct Contribution {
        int cell;
        std::int64_t id;
        Pair force; ///< 步首负阻力乘以选定取样权重，按单位跨距计。
        double loading; ///< 对应的阻力系数 w m / tau。
        double weightedMass=0.,tau=0.,reduced=0.; ///< 区间响应需要的 w m、松弛时间及浸没重力系数。
    };
    std::vector<Rate> rates_; ///< 有限 Re、需要显式反馈或冻结解析响应时，在选步阶段按旧宿主顺序缓存一次取样。
    struct Response {
        Pair driftVelocity,velocityChange; ///< 冻结响应的平均速度或隐式端点球速，以及本区间球速差 [m/s]。
    };
    std::vector<Response> responses_;
    /// @brief 明确要求双向阻力时才存在。单次时间提议产生，到物理提交后失效。
    struct Reaction {
        double lineMass; ///< 一条记录的质量 [kg/m]。
        std::vector<Contribution> contributions;
        std::vector<PlanarGrid::CellForce> forces;
    };
    std::optional<Reaction> reaction_;
    /// @brief 步首支撑上的双向阻力消元系统。只在 coupledImplicit 分配，位置、质量和插值在求解中固定。
    struct ImplicitDrag {
        struct Point {
            std::int64_t id;
            Stencil at;
            Pair slip; ///< 扣除步内浸没重力后的步首滑移 [m/s]。
            double factor; ///< 消元系数 m dt/(tau+dt) [kg/m]。
            double localTau{}; ///< 仅宿主读本点松弛时间 [s]，用于求解后的阻力耗散。
            Pair impulse{}; ///< 本次算子作用的临时量。终检后为球所受的阻力冲量 [N s/m]。
        };
        std::vector<Point> points; ///< 先放 current_ 对应的项，再放邻区发来的只读系数和模板。
        std::vector<DragLink> links;
        std::vector<DragRow<2>> rows;
        Array increment; ///< 仅用于按规范格发布两分量搜索方向或速度增量，非支撑格不可读。
    };
    std::optional<ImplicitDrag> implicit_;
    /// @return 步首规范格或已 COPY 的支撑格 c 的载体质量 [kg/m]，在位移估计和阻力矩阵中取同一值。
    double dragCellMass(const Array& alpha,int c) const;
    /// @brief 以步首形函数、质量、滑移和重力估计所有隐式端点的一范数速度，无需预解阻力。
    /// @param[in] distance,maximum 位移预算 [m] 和所有块共用的步长上限 [s]。
    /// @param[in] alpha,velocity 含角点副本的步首气量与格心速度 [m/s]，占位启用时还需同步的旧占位。
    /// @return 全局速度界 P [m/s]，外层须同时满足 dt P <= distance 和 dt <= maximum。
    double implicitDriftBound(double distance,double maximum,const Array& alpha,const Array& velocity) const;
    /// @return 排液投影的独立纵向模态限步 [s]，纯阻力交换本身不限制步长。
    /// @param[in] minimumTime 步首冻结松弛时间的全域下界 [s]，仅用于纵向占位模态。
    double implicitStepBound(double maximum,double minimumTime);
    /// @return 已启用反馈的点记录每米质量 [kg/m]，新接收的记录用各自气体份额求值。
    double lineMass(const Record& p) const;
    /// @return 本 ID 代表的面积除以 h₀²。聚并后按初级球数精确计量，避免重复立方、开方。
    double representedFraction(const Record& p) const;
    /// @return 一个物理球的直径 [m]，不含单位跨距内的代表数。
    double diameter(int units) const;
    using Merges=ParticleContacts<2>;
    std::optional<Merges> merges_;
    /// @brief 按旧宿主交换邻近记录。选步时只确定入射时间，候选阶段仅在实际接触时交付质心和速度。
    void contactPairs(double duration,bool proposing);
    void publishMerges(int step,double time) const;
    std::size_t population_=0; ///< 已接受的全域记录数，所有块相同。只由交接或聚并提交改变。局部无点不可跳过通信。
    std::int64_t lastAssigned_=-1; ///< 初始及历次已接受的最大 ID。点返回网格以后也不回收其身份。
    std::optional<PlanarGrid::Displacement> volume_; ///< 轨迹导出的分向排液量，无独立时间推进。
    enum class DepositStage {Initial,Motion,Captured,Released};
    /// @brief 初值及交接只需单个端点。轨迹两端仍在旧宿主时才能同时生成两个分向扫掠。
    /// @param[in] first 第一向 0 为 x，1 为 y。仅 Motion 读取。
    /// @param[in] stage 决定取样的点版本和写入槽。交接只改 next 和 rate，保留本次两向的扫掠供收支。
    void deposit(int first,DepositStage stage);
    /// @brief 按选定的一维形函数实例化同一套格心求和、面扫掠和端点发布。全程只有一份占位。
    template<class AxisPosition> void depositShape(int first,DepositStage stage);
    /// @brief 步首点速率和排液上界就绪后，按取样转置归并反力、载荷及其对时间的限制。
    /// @param[in] velocity 步首格心速度 [m/s]，只用于显式反力功。写 reaction_ 和 balance_。
    /// @return 计入点相自身松弛率的局部时间上界 [s]。冻结响应且无受力行时无有限上限。
    /// @param[in] maximum 由时钟和全域漂移速度给出的共同试算时长 [s]。估计受力行的可达体积。
    /// @details 可按冻结均匀占位的体积约束另限纵向响应。该标量模式没有计入离散几何与剪切。
    /// @param[in] minimumTime 全域统一的球速响应时间下界 [s]，与本行反力使用同一次步首取样。
    double prepareReaction(const Array& velocity,double maximum,double minimumTime);
    std::vector<int> destinations_;
    std::vector<std::int64_t> ids_;
    Array payload_;
    /// @brief 按全域半开格面确定唯一宿主，按相邻格心计算插值权重。位置 [m] 必须有完整活动模板。
    /// @details knotSupport=fluid 在精确格心折点按低角全域格号从大到小选完整的流体矩形。
    /// 同一矩形供速度、距离点值及载荷转置使用。fluid 的折点梯度另在完整有效邻元上取平均。
    /// @return 模板位于本块或可读邻区且有宿主标签时返回宿主与插值坐标，无效位置不延拓。
    std::optional<Stencil> locate(const Pair& x) const;
    /// @brief 打包真正离开本块的候选，在新持有者重算本地模板。采样只在接受后另行发送。
    void migrate();
    Pair fluid(const Stencil&,const Array& velocity) const;
    double responseTime(double gasFraction,int units=1) const;
public:
    /// @brief 将初值分配给规范宿主，核验每个 ID 恰有一个持有者和完整的四格或九格模板。
    PlanarParticles(const PlanarGrid& grid,const Input& input);
    /// @brief 各持有者的局部收支。力、功率、力矩均按单位跨距，取步首值、冻结区间均值或隐式子步末值。
    /// @details 点动量差只计运动，不计表示转换。隐式迭代数和残差已是全域量。
    struct Balance {
        Pair drag{},weight{},momentumChange{};
        Pair buoyancy{}; ///< 排液时点相的浮力 [N/m]。weight 为有效重量，二者之差才是球体自重。
        double pointWork=0.,fluidWork=0.,dissipation=0.,pointTorque=0.,fluidTorque=0.;
        int dragIterations=0; ///< 隐式阻力子步实际迭代数，在各块相同。
        double dragResidual=0.; ///< 质量内积下的全域真实相对残差，不再作 SUM。
        struct Drift {double bound=0.,speed=0.,distance=0.;}; ///< 全局预估和实测端点峰速 [m/s]，允许位移 [m]。
        std::optional<Drift> endDrift; ///< 仅按隐式端点球速漂移时，选步和形成候选各写入一次。
    };
    /// @brief 仅在准备过双向阻力时返回有效的载荷和本地收支。候选缓冲区的迁移不改变这份步首分解。
    const std::vector<PlanarGrid::CellForce>* forces() const {return reaction_?&reaction_->forces:nullptr;}
    const Balance* balance() const {return reaction_?&balance_:nullptr;}
    /// @return 由所有点的当前记录或未提交候选生成的排液量。指针只在本对象生命周期内有效。
    const PlanarGrid::Displacement* displacement() const {return volume_?&*volume_:nullptr;}
    /// @return 是否需要先准备配对结果，再进行分向排液。
    bool hasCoalescence() const {return bool(merges_);}
    /// @return 本次是否由冻结指数轨迹的首次相交限制外部选步。
    bool limitsByContact() const {return input_.binarySticking==Input::Detection::FrozenEntry;}
    /// @brief 已同步旧态阻力和全局稳定时长就绪后调用。只在本次提议期保存入射配对，不改任何物理记录。
    /// @return 从步首到首次入射的时长与 stable [s] 的较小值。
    double contactLimit(double stable);
    /// @brief 在最终时长 dt [s] 的候选上按入射事件或同步弦判定二体接触。把端点移至共同质心，保留各自旧宿主。
    /// @details 只修改 pending_ 与事件工作区。两格内交换只读副本，拒绝多重接触或过大子球。
    void coalesce(double dt);
    /// @brief 在漂移、旧态速度及可选聚并约束完成后生成两向排液和端点速度，随后按新宿主转交候选。
    /// @details 已接受的全域记录数为零时核对候选和旧占位，直接生成全零工作区。端点转换仍独立执行。
    /// @param[in] first 与 PLIC 一致的首个方向，0 表示 x，1 表示 y。
    void displace(int first);
    /// @brief 从已同步的步首 alpha 和 U [m/s] 估计可行步长。隐式反力待 snapshot 确定区间后求解。
    /// @return 本地位移、松弛、反力及可选纵向体积响应允许的最大步长 [s]。由外层与流体一起取全局最小值。
    double stepLimit(double cfl,double maximum,const Array& alpha,const Array& velocity);
    /// @brief 在步长确定后计算冻结旧场的解析漂移和球速增量。若有反馈，在规范格重组同区间平均反力。
    /// @param[in] velocity 选步时所用的同步步首速度，分量分开连续存储 [m/s]。
    /// @param[in] dt 最终选定的正区间 [s]，含事件截断。只写工作区，不更新物理状态。
    void freezeResponse(const Array& velocity,double dt);
    /// @brief 固定旧支撑，消去球速后联立求解载体速度增量。终检合格才给出规范格反力和对应的球速增量。
    /// @param[in] alpha,velocity 步首同步的气相体积分数和分量优先格心速度 [m/s]。
    /// @param[in] dt 选定物理步长 [s]。按相同质量和形函数处理两相冲量，不改变步首状态或投影约束。
    void coupledResponse(const Array& alpha,const Array& velocity,double dt);
    /// @brief 示踪点位置方程。读取已同步的步首分量优先 U [m/s]，形成并迁移位置候选。
    void trace(const Array& velocity,double dt);
    /// @brief 以步首、冻结平均或隐式端点球速漂移，候选暂留旧宿主。端点法逐点核验步长和实际位移，集体报告超界。
    void drift(double dt);
    /// @brief 小球速度方程。按步首取样的加速度或已解区间速度差更新。有限占位时延后到 displace 内迁移。
    void accelerate(const Array& alpha,const Array& velocity,double dt);
    /// @brief 按原宿主上的液体特征线求背景加速度和附加质量，更新已漂移候选的速度并跨块转交。
    /// @param[in] alpha,velocity 步首气量和格心速度 [m/s]，在原位置四点取样。
    /// @param[in] transported,projected 步末气量与已投影的格心速度。旧块须备好两层邻区和角点。
    /// @param[in] dt 同一物理区间的时长 [s]。三个模板均需在纯液内，且直径不超过一格。
    void accelerateInLiquid(const Array& alpha,const Array& velocity,const Array& transported,
                            const Array& projected,double dt);
    /// @return 旧宿主上的随动采样比常规宿主采样多准备一层。所有分区从同一模型取得值。
    int projectedDepth() const {return liquid_?2:1;}
    /// @brief 交给欧拉相的格内气量、动量与原点相动能，正为交还，负为创建。均按整格体积折算。
    /// @details 只在本次交接发生时有效。未发生时按定义输出零气量交换。收支在接受操作中读取。
    struct Transfer {
        struct Event {
            bool capture=false;
            std::size_t gapHits=0,denseCells=0,wallCells=0; ///< 扩展到整个支撑前分别计数间隙命中点、密集格和贴壁格。
            std::size_t guardCells=0,closureRounds=0; ///< 正占位格与解析气量相距至多两格的数目，以及交回支撑额外扩张轮数。
            /// 本次支撑标签和等面积圆直径 D/h，按最小格号升序。按来源交回时标签和排序改用原组最小点号。
            std::vector<std::pair<std::int64_t,double>> diameters;
            std::size_t diameterRejected=0,diameterHits=0; ///< 捕获因过大而拒绝的组数及交回达到下限的组数。
            bool selective() const {return gapHits || denseCells || wallCells || guardCells || diameterHits;}
            std::size_t before=0,after=0;
            std::size_t jointRejected=0,captureGroups=0; ///< 排液耦合额外否决的来源数，以及最终捕获的来源数。
            std::size_t gapRounds=0,gapRejected=0; ///< 非空候选的距离筛选轮数及累计拒绝的气区数。
            std::vector<std::int64_t> ids;
            Array records; ///< 每条涉及记录的 X,V,代表份额和可选直径、距离。
            std::vector<std::int64_t> cells;
            Array changes; ///< 本次事件涉及格的首尾状态，供验收时输出。
        };
        /// @brief 按规范格与原捕获组拆分的气份额和动量密度。仅选按来源交回时在本端点构造。
        struct Portion {int cell;std::int64_t root;double gas;Pair momentum;};
        std::vector<Portion> portions;
        std::vector<Event> events; ///< 同一端点按先交回后捕获的顺序，两个事件的格支撑互斥。
        Array gas,momentum,kinetic; ///< 本端点欧拉气量、载流动量、点动能的有向交接量。
        Array liquid; ///< 样条捕获和支撑圆盘交回的等体积液体置换净增量，和 gas 一样按整格体积归一。
        Array thermalMoments; ///< 有温度且发生非局部搬运时分配。气、液两列为 Σ有向体积分数×给体温度 [K]。
        bool active() const {return !events.empty();}
    };
    /// @brief 在 HOW 所选的预测或投影候选上完成气量交接和几何恢复。样条捕获同步迁移邻格液体和上游线动量。
    /// @param[in,out] geometry,velocity 交回后先恢复截线和距离，再筛选独立气区。同步新气量，改写规范格心速度。
    /// @param[in] begin,end 物理区间起止时间 [s]。单次指定时刻取首次跨过它的接受端点。
    /// @param[in] step 当前端点的物理步号，从 1 开始。步数周期只看该号，物理周期按已对齐的时间判断。
    /// @param[in] temperature 若热方程活动，借用同步一层含角点的交接前共同温度 [K]。交接仅交付温度矩，不写温度。
    /// @param[in,out] viscous 仅前置且独立取权或当步采样时，借用速度中本步显式黏性增速 [m/s]。
    /// 样条捕获同批 COPY 一层含角点的给体值。只改规范行，面装配时再统一发布。
    /// @return 是否实际转换。若为真，由后续面组装同步新预测，或由调用者同步投影候选并恢复本征面速。不改压力、已投影总通量和已接受点。
    bool transferGas(GeometricTransport& geometry,Array& velocity,double begin,double end,int step,
                     const Array* temperature,Array* viscous);
    /// @return 仅在配置了交接模型时有工作区。调用方只读，记录数在 accept 时提交。
    const Transfer* transfer() const {return transfer_?&*transfer_:nullptr;}
    /// @brief 仅在统一物理提交时交换当前与候选缓冲区。
    void accept();
    /// @brief 在同一已接受时刻取样。全体分区参与，按 ID 输出位置 [m]、速度 [m/s] 和有效窄带内的间隙 [m]。
    /// @param[in] alpha,velocity,geometry 已同步的气相体积分数、分量优先速度及同版本的截线和带符号距离。
    /// @details 附加的 PLIC 查询只在已接受的规范宿主执行，不更改运动取样、点速度、载荷或几何。
    void report(const Array& alpha,const Array& velocity,const GeometricTransport& geometry,int step,double time) const;
private:
    Balance balance_;
    std::optional<Transfer> transfer_;
    /// @brief 一条返回规范格的重映射结果。动量是向欧拉方程的净交付量 [kg/(m² s)]。
    struct DiskCell {
        int cell;                      ///< 本块规范格索引。
        double gas;                    ///< 圆盘截取的整格气相分数。
        Pair momentum,velocity;        ///< 包括反向排液的交付动量密度、混合后的速度 [m/s]。
        Pair offset;                   ///< 从圆心到格心的向量，以最小格宽 h₀ 为单位。
        double radius;                 ///< 等面积圆半径，以最小格宽 h₀ 为单位。
        Pair thermal{};                ///< 仅当热方程启用，交回格气液温度矩的净输入 [K]。
        Pair viscous{};                ///< 前置交接且单独读取时，混合速度中的黏性增速 [m/s]。
    };
    /// @brief 从交回支撑的体积和一阶矩确定圆盘，以两侧各自的给体速度置换气液。
    /// @details capturedComponent 从 portions 分组回收气量，液量按同一占位支撑的净差置换。拒绝原组断裂或同格两个目标圆。
    /// @param[in] geometry 提供四邻接连通图。已选点的占位、动量刚按格汇总到 transfer_。
    /// @param[in] velocity 本轮交接所读的载液速度 [m/s]，只在规范格读取。
    /// @param[in] temperature 读取规范行的可选交接前温度，随动量路由，复用实际体积配对。
    /// @param[in] viscous 可选的本步载液黏性增速 [m/s]，随速度按原组路由并接收同一份液体配额。
    /// @return 本块每个正交回格唯一一条结果。跨区只路由支撑格，发布仍由交接操作负责。
    std::vector<DiskCell> remapDisks(const GeometricTransport& geometry,const Array& velocity,
                                     const Array* temperature,const Array* viscous);
    /// @brief 以 PLIC 间隙、端点占位、近壁和分向支撑选择交回组。全域无命中时不构造标签。
    /// @param[in] geometry 已按规范格发布三层的端点气量和全套截线。分向隔离还会迭代发布两层交回标记。
    /// @param[out] event 命中点数和命中格数。按配置还可有 distance [m]，顺序对应迁移后的本地候选。
    /// @param[out] selected 有命中时逐条标明待交回的整组记录。所有选择只读候选，不改变物理场。
    void selectReturns(const GeometricTransport& geometry,Transfer::Event& event,
                       Array& distance,std::vector<unsigned char>& selected) const;
    void publishTransfer(const Transfer::Event& event,int step,double time) const;
};
}
