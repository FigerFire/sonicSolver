#pragma once

/// @file SF_faceProjection.h
/// @brief 在正交张量网格上，以标量势差校正有向面量，使每个活动格满足给定散度约束。

#include "core/config/types/SF_pressureConfigTypes.h"
#include "core/interfaces/SF_executionRuntime.h"
#include "solver/linearAlgebra/SF_globalDofSystem.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <memory>
#include <optional>
#include <vector>

namespace SF::Pressure {

/// @brief 固定网格的一份面投影工作区。拥有规范行、面表、矩阵和求解会话，借用网格与同步服务。
/// @details 平面构造使用首个物理 xy 层。含外区的工作长度 N=MX*MY，格槽 c=i+MX*j。
///          三维构造使用整块 N=TotalSize()，c=mesh.getIdx(i,j,k)。格表、面端点、输入和输出都遵循相同布局。
///          只压缩工作下标，不改变网格实体、规范行面持有者或全局参考序号。内面两侧须有相同的切向度量。
///          调用者负责建立活动域、边界、物理尺度和时间阶段。不同约束分别持有工作区，
///          活动域、度量、分区或配置的定值面集合改变时重新绑定。电极因绝缘材料断开只改行值。
class FaceProjection {
public:
    /// @brief 一个规范有向面，方向沿 axis 从低坐标端 lower 到高坐标端 upper。
    /// @details 两个端点都是含 halo 的本地下标。外面仅有一端在活动域内，域外端不得取物性。
    struct Face {
        std::size_t slot; ///< 三方向面密度数组的工作槽号 axis*N+lower。
        int lower, upper;
        int axis; ///< 0、1、2 对应 x、y、z。
        int exterior; ///< 低端外面 -1，高端外面 +1，内部及跨分区内面 0。
        /// @return 物理边界面唯一的内侧格号，仅在 exterior 非零时调用。
        int interior() const {return exterior>0?lower:upper;}
    };

    /// @brief 已就绪的单元散度源。只借用本次调用期间的规范行值，不要求源的外层副本。
    struct VolumeSource {
        const std::vector<double>& density; ///< N 个格槽，量纲为面密度除以长度，例如 Jz [A/m²]。
        double referenceLength; ///< 与行宽比共用的全域 h₀ [m]，包括等距方格。
    };
    /// @brief 动量方程的原入口。压力与初始压力冲量共用压力空间。
    /// @param[in] ownedCells 规范持有的平面格槽，按源网格顺序列出。各进程至少一行。
    /// @param[in] reference 纯 Neumann 系统的参考行序号与压力 [Pa]。存在定压面时由该面定标。
    FaceProjection(Field& mesh, int blockId, FDM::IExecutionRuntime& runtime,
                   const std::vector<int>& ownedCells, const FDM::LinearSolverConfig& linear,
                   const FDM::PressureReference& reference);

    /// @brief 将平面约束绑定到指定的数学自由度空间。各分区使用相同的空间、求解选择及标定。
    /// @param[in] mesh,blockId,runtime 固定网格、本地块号和执行服务。网格与服务须比本工作区长寿。
    /// @param[in] ownedCells 本块规范持有的活动平面格槽，每个进程至少一行。工作区持有该列表的副本。
    /// @param[in] linear 本约束独立的标量线性求解配置。
    /// @param[in] space Pressure 对应压力，ElectricPotential 对应电势，MagneticPotentialZ 对应轴向磁矢势。
    /// @param[in] referenceCell 纯 Neumann 时按全局活动实体升序从零编号的参考行。
    /// @param[in] referenceValue 参考压力 [Pa] 或电势 [V]。有定值边界时由边界定标，忽略两个参考参数。
    FaceProjection(Field& mesh, int blockId, FDM::IExecutionRuntime& runtime,
                   const std::vector<int>& ownedCells, const FDM::LinearSolverConfig& linear,
                   LinearAlgebra::GlobalDofSpace space, int referenceCell, double referenceValue);

    /// @brief 三维均匀正交格上的同一标量约束。非周期，每个活动格一行，六个面均参与装配。
    /// @param[in] ownedCells 本块规范持有的整块网格下标，含物理 k 层偏移。
    /// @param[in] relativeSpacing 全域共用的 (Δx/h₀, Δy/h₀, Δz/h₀)，h₀ 为三个方向最小格宽 [m]。
    /// @param[in] component 三维磁静力投影的独立代数行族，0–2 为方向均值，3 为同矩阵的三个半差右端。其他势取 0。
    /// @param[in] copy 三维单元势 COPY 协议。一般网格用 State。单源同向矩形切分可显式传 BoxState，
    ///                 由全域规范面的端点决定只传共享格或再传一层，同步补偿解时高低位同批。
    /// @param[in] active 可选的已同步格标记，含共享点。仅在绑定时借用，核对活动行与面端点。空指针要求完整盒。
    /// @details 其余参数与平面构造同义。几何由调用者按实际格心验证。磁投影和 Temperature 需要体源及至少一个正响应外面。
    FaceProjection(Field& mesh, int blockId, FDM::IExecutionRuntime& runtime,
                   const std::vector<int>& ownedCells, const FDM::LinearSolverConfig& linear,
                   LinearAlgebra::GlobalDofSpace space, int referenceCell, double referenceValue,
                   std::array<double,3> relativeSpacing,int component=0,State::ExchangeKind copy=State::ExchangeKind::State,
                   const std::vector<unsigned char>* active=nullptr);

    /// @return 绑定时生成的唯一规范面表。供上游构造预测量与响应，下游按同一持有者统计外流。
    const std::vector<Face>& faces() const {return faces_;}
    /// @return 本块持有的规范格，按工作槽号升序。两个只读列表在本工作区生存期内有效。
    const std::vector<int>& ownedCells() const {return cells_;}

    /// @brief 平面和三维电流在固定行图上的三类约束。整型值按持有者 COPY，禁止平均。
    /// 导体行保留电流散度。浮置基准行固定相对势为零。绝缘行另要求所有相邻面无电流、无响应。
    enum ElectricalRow : std::int64_t {Conducting, Datum, Insulating};

    /// @brief 由电流工作区持有。每个电势投影独立保留行类型、参考实体和最近一次建图统计。
    /// @details rows 为空表示未启用动态定标或尚未首次建图。支撑不变且需要跟踪的导纳未变时可复用。
    struct ElectricalRegions {
        std::vector<std::int64_t> rows; ///< 按格槽存放 ElectricalRow，已含相邻副本。
        bool tracksWeights=false; ///< 存在按未约束对角元定标的悬浮片。格心电导率改变时须重新比较。
        std::int64_t reference=-1; ///< 无定势电极时指定的网格实体。它落在绝缘材料时不约束其他导电片。
        std::int64_t inactive=0,floating=0,builds=0; ///< 全域绝缘格、浮置参考格及累计建图次数。
    };

    /// @brief 对正电导格按四或六面连通分片。无导电电极的每片各定一个零相对电势。
    /// @param[in] conductivity 本端点的 N 个格心电导率槽 [S/m]，非负，已 COPY 一层。
    /// @param[in] response 同一端点的 3*N 个面电势差响应 [S/m²]，已按规范面 COPY。
    /// @param[in,out] regions 本投影专用的行分类。首次或任一格在正电导与零之间切换时全体共同更新。
    /// @param[in] weighted 无电极且无有效指定参考时，按未定标对角元最大、实体号最小的顺序选点。
    /// @param[in] relativeWidths 与 solve 的行切向度量相同。等距方格及三维盒留空。
    /// @param[in] prescribed 有定电流电极时，传入已 COPY 的三列预测电流密度 [A/m²]。只核对外侧零响应面的已知通量。
    /// @details 只改变工作区。以实际外面正响应识别已定势的片，传播最小整数标签，分类向副本 COPY。
    ///          若 tracksWeights 为真，连续导电率改变也须更新。
    void anchorConductors(const std::vector<double>& conductivity,const std::vector<double>& response,
                          ElectricalRegions& regions,bool weighted,
                          const std::vector<std::array<double,2>>& relativeWidths = {},
                          const std::vector<double>* prescribed=nullptr) const;

    /// @brief 求一次面约束 F = predicted - response * (potential_R - potential_L)。
    ///        无外层迭代或时钟提交，所有分区按相同顺序调用。
    /// @param[in] predicted 正轴面速度 [m/s]、电流密度 [A/m²]、热流密度 [W/m²] 或 -∂d Aᵢ/μ [A/m] 的已知贡献。
    /// @param[in] response 压差响应 [m/(Pa s)]、电势差响应 σ_f/Δn [S/m²]、温差响应 [W/(m² K)] 或磁矢势差响应 1/(μΔn) [1/H]。
    ///                     接通的内面及定值面严格为正，给定通量面为零，绝缘面另需给定零电流。
    /// @param[in,out] potential 按含外层的工作长度 N 分配，只从规范活动格读取上次解作初猜。
    ///                          返回压力 [Pa]、电势 [V]、相对温度 [K] 或磁矢势的标量投影 [T m]，初始面速度约束时为压力冲量。
    ///                          保证所选维度的本地活动格、共享副本和本块规范面的活动端点有效。
    ///                          其他外层、非活动位置和空向副本不得作为本次解读取。
    /// @details 补偿解在规范面先以两部分作差并舍入至 double，随后按相同的双精度响应校正面量。
    ///          低位工作区在求解返回后失效，不作为下一次方程的状态或初猜。
    /// @param[out] corrected 同步后的有向面量，与 predicted 同单位，与输入不重叠。所有面数组长 3*N，
    ///             平面发布首个 xy 平面的 x、y 面，三维发布全部三向活动面及其通信副本。
    ///             输入已完成规范面 COPY，响应复制时不转号。
    /// @param[in] relativeWidths 固定几何，按本地规范格号升序给出 (Δx/h₀,Δy/h₀)，所有分区采用同一 h₀。
    ///             等距方格和三维格留空。只对代数行做面长或面积加权，传入及校正后的量均为面密度。
    /// @param[in] source 指定 div(F)=S。缺省为无散，带源时每个连通区须有正响应外面，不与输出数组重叠。
    /// @param[in] electricalRows 仅动态绝缘电流使用。每个平面或整块格槽一个 ElectricalRow，已含相邻副本。
    ///          调用者须为每个不接电极的正电导连通片选择且仅选择一个 Datum，其余导电格为 Conducting。
    ///          允许每次改变约束行，不改变矩阵图。首次传空后须始终为空，使用原有固定边界及单参考行。
    /// @param[in] knownPressure 可选的已知压力分量 P [Pa]。非空时仅用于压力，N 个格槽含与势相同的副本。
    ///          调用者以 p-P 组装 predicted 及边界迹。potential 传入、返回均为物理压力 p，
    ///          纯 Neumann 仍标定 p。初始冲量投影不传入 P。所有分区必须作同一选择。
    /// @return 含参考行的全局最大 |div(F)-S| 乘 h₀，量纲与传入的面量相同。
    double solve(const std::vector<double>& predicted, const std::vector<double>& response,
                 std::vector<double>& potential, std::vector<double>& corrected,
                 const std::vector<std::array<double,2>>& relativeWidths = {},
                 std::optional<VolumeSource> source = std::nullopt,
                 const std::vector<std::int64_t>& electricalRows = {},
                 const std::vector<double>& knownPressure = {});

    /// @return 最近一次成功投影的线性迭代次数。
    int iterations() const { return iterations_; }
    /// @return 最近一次成功投影的后端残差。直接法为原系统相对二范数（零右端取绝对量），
    ///         HYPRE 保留所解系统与 Krylov 方法自身的报告语义。不能替代校正面散度。
    double solverResidual() const { return solverResidual_; }
    /// @return 补偿模式舍去低位的对照残差，尺度与 solverResidual 一致。其他模式留空。
    std::optional<double> roundedResidual() const { return roundedResidual_; }
    /// @brief 追加三维盒状标量同步的实际外层数和同批列数，以及集中式分解累计收取的异地联合包统计。
    /// @param[in,out] out 由发布者持有。只追加适用的项目。无通信，不改变投影或线性会话。
    void writeEquationTransfers(std::ostream& out) const;

private:
    FaceProjection(Field& mesh, int blockId, FDM::IExecutionRuntime& runtime,
                   const std::vector<int>& ownedCells, const FDM::LinearSolverConfig& linear,
                   std::optional<std::array<double,3>> relativeSpacing,
                   LinearAlgebra::GlobalDofSpace space, int referenceCell, double referenceValue,int component,State::ExchangeKind copy,
                   const std::vector<unsigned char>* active);

    /// @return 同一通量响应乘行的切向度量，供参考格选择和实际矩阵装配共用。
    double faceCoefficient(double response,int side,const std::array<double,2>* widths) const;
    /// 正常列位置非负。给定通量、给定势值和参考列消去对应三种不同装配关系。
    struct Stencil {
        static constexpr std::int8_t fixedFlux = -1, fixedValue = -2, eliminated = -3;
        std::array<std::size_t,6> face{}; ///< 每轴先低后高，二维只读前四项。
        std::array<std::int8_t,6> column{};
        bool reference = false;
    };

    Field& mesh_;
    int blockId_;
    FDM::IExecutionRuntime& runtime_;
    std::vector<int> cells_;
    LinearAlgebra::GlobalDofSpace space_;
    int component_; ///< 物理自由度的分量号，在行和列上必须相同。
    int referenceCell_;
    double referenceValue_;
    const std::optional<std::array<double,3>> spacing_; ///< 仅三维有固定的全域相对格宽。
    const State::ExchangeKind copy_; ///< 标量势工作数组的同步语义。标定掩码、高位和低位使用同一份绑定。
    std::array<double,3> faceArea_{}; ///< 对应法向轴的真实面积除以 h₀²，仅三维使用。
    int sides() const {return spacing_?6:4;}
    int xyPlane() const {return spacing_?-1:0;} ///< 编号与整数 COPY 使用同一物理层，-1 表示整块。
    std::vector<std::int64_t> entity_; ///< 按工作槽号存放原始网格的实体号，-1 表示非活动。
    bool potentialSharedOnly_ = false; ///< 绑定时核对全部规范面端点。标定掩码和解的各部分须使用同一范围。
    std::vector<int> gaugeCells_; ///< 非零参考值的写回范围，含选定范围内的活动副本，角区不新增矩阵行。
    std::vector<Stencil> stencils_;
    std::vector<Face> faces_;
    std::unique_ptr<LinearAlgebra::StaticDistributedNumbering> numbering_;
    std::unique_ptr<LinearAlgebra::DistributedLinearSystem> solver_;
    LinearAlgebra::GlobalDofSystem matrix_;
    unsigned long long revision_ = 0;
    bool hasDirichlet_ = false;
    bool variableReferences_ = false; ///< 可变电势基准使用格心邻接全图，只更新数值，固定压力路径仍在绑定时消列。
    int iterations_ = 0;
    double solverResidual_ = 0.;
    std::optional<double> roundedResidual_;
    std::vector<double> potentialLow_; ///< 仅补偿求精分配，按本地网格存放当前代标量解的低位。

    void bindColumns(const std::vector<double>& response);
    void verifyReferences() const;
    State::DistributedFieldView potentialView(const char* name, std::vector<double>& values) const;
    [[noreturn]] void fail(const char* reason) const;
    void requireAll(bool valid, const char* reason) const;
};

} // namespace SF::Pressure
