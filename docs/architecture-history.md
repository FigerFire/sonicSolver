# 架构迁移与设计记录存档

这里按原顺序保存从架构正文移出的历次设计、实现说明和验收边界。不同阶段的结论可能相互取代。当前设计见[架构正文](../src/ARCHITECTURE.md)，开发规则见 [AGENTS.md](../AGENTS.md)，后续进展见[维护与验证记录](CHANGELOG.md)。

可按主题查阅[应用与 GUI](#gui-工作区与应用装配)、[四轴设计](#2-四轴唯一职责)、[存储和并行](#6-存储并行与边界)、[三维壁距](#三维静止壁距与分侧查询)和[三维 ILW](#2026-12-19-平均背压三维特征-ilw-与无滑移相容壁)。

## 边界与压力耦合

### 2026-12-20 实现进展与验收边界

**已接入的范围**　固定、常物性、无额外源项的无滑移黏性壁面现在有共同的内置 [ViscousWallRecipe](../src/core/config/types/SF_boundaryReconstruction.h)。[组合入口](../src/app/application/SF_compose.cpp)在选择 STATE 后展开逐面选择，早于 HOW 和逐调用编译。外壁的 [addPlaneWalls](../src/solver/system/SF_presets.cpp) 和 Ghost 的 [declareBoundary](../src/models/ibm/method/ghost/SF_wallContract.cpp) 均贡献 `BoundaryClosureContract`。[发布声明](../src/core/system/SF_equationIR.h)明确区分物理边界、浸入 Ghost 写回和浸入分侧样本。[IBM 初始化](../src/app/application/model/SF_runtimeConfig.cpp)直接接收编译后的相容配方，曲面类型和壁距种子仍为几何输入。[bindWallMomentum](../src/solver/system/SF_systemBuilder.cpp) 核对运行所选的黏性项、响应和状态。算法不创建第二个时间循环。

[resolveSpatialInputs](../src/solver/system/SF_numericalCompiler.cpp) 在同一个 [CompiledNumericalSystem](../src/solver/system/SF_numericalSystem.h) 内分开公共 `boundary` 和可选的 `conservative`。外边界、Ghost 重构、共享面策略和所需 halo 由实际空间消费者共享。只有参与守恒装配时才绑定其近壁通量和热物性投影。标量、U 和 p 取得边界选择不再依赖该守恒端口。运行装配与说明读取已冻结的选择。仅生成网格时沿用[相同层数规则](../src/core/config/SF_numericsPolicy.h)。

[executeEquations](../src/app/application/execution/SF_flowLoop.cpp) 将同一系统的 [Program](../src/solver/system/SF_runtimeRequirements.h) 引用视图交给 [SingleFluidStepper](../src/solver/algorithm/SF_singleFluidStepper.cpp) 和操作绑定。二者无需原始 SolverConfig。若守恒修正实际持有压力操作，组合期还会提取对应的压力参考、松弛参数和线性求解配置。[校正绑定](../src/solver/algorithm/SF_pressureProviderBinding.cpp)直接借用公共压力边界和这些已编译输入，移除了原先由调度层复制的边界与压力参数。独立 U,p 与守恒修正仍各自决定哪些物理量需要写回。

| 消费者 | 外层准备与实际读写 |
| --- | --- |
| 守恒空间求值 | [物理边界](../src/solver/boundary/SF_applicator.h)调用 [PlaneWall](../src/solver/boundary/SF_planeWall.cpp)，将当前 Q 的内部样本转成局部速度、绝对压力和温度，写完整壁面及外层 Q。热定律可用定温、零梯度、绝热或给定热通量。 |
| 守恒 Ghost IBM | [管线](../src/solver/boundary/SF_pipeline.cpp)先完成物理面和 halo，再由 [ViscousStencil](../src/models/ibm/method/ghost/SF_viscousStencil.cpp)发布当前读点侧的虚拟样本。曲面几何、供体和槽号仍由 IBM 持有。 |
| 恒密度 Cell 压力校正 | [预测器](../src/solver/algorithm/scalar/SF_cellBinding.cpp)在动量梯度和预测面通量前准备物理壁压。[压力操作](../src/solver/algorithm/pressure/SF_pressureOperators.cpp)首次取预测速度，后续内校正取已经发布的物理速度。更新和松弛后刷新壁压。定值速度面的通量响应与 δp 行由原压力算法维护。 |
| 恒密度 Ghost IBM | [轴向连接与切向支撑](../src/solver/boundary/SF_immersedLinks.cpp)按读点侧分别绑定 [U、p 样本](../src/models/ibm/method/ghost/SF_viscousStencil.cpp)。[动量模板](../src/solver/discretization/SF_cellEquation.h)读取虚拟速度与表压。截断网格面的体积通量与压力修正响应均为零，压力行跳过跨壁邻接。 |

四条路径共用 [WallEvaluation::apply](../src/solver/boundary/reconstruction/ILW/SF_wallAlgorithm.h) 的局部取样、投影和发布顺序。[相容数学](../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.cpp)区分偏应力散度和向量 Laplace 项，调用[多目标投影](../src/methods/math/discrete/SF_repeatedProjection.h)和约束 QR。规则壁面同一采样窗的各层只需一次相同系统的分解。[Cell 方程编译](../src/solver/system/SF_cell.cpp)保留 [ViscousForm](../src/core/config/types/SF_termRecipe.h)，相容方程、面应力装配和解释共用该数学标记。[网格层](../src/core/mesh/SF_meshBoundaryGeometry.h)提供物理点、周期映射和非流体分类查询，普通重构无需引入 IBM 模块。空间梯度、对流及黏性模板不反向调度边界或通信。

**能力边界**　外壁限串行、单 patch、二维或三维均匀笛卡尔整面。守恒端口要求五分量、perfectGas、hConst 和 Central6。独立 U、p 使用已经编译的整步或逐阶段压力响应。恒密度 Ghost 限串行固定几何、常系数向量 Laplace 项或常黏度偏应力，以及一格中心压力梯度。实际壁面几何用于分侧取样，通量与校正按网格连线封闭。切割体积、部分开口面积、多演化量的联合压力阶段投影、任意逐字段 ILW、移动几何、时变速度、变黏度和相交外壁仍须另行实现。特征端面、标量 ILW、forcing、DLM 与 KKT 保留自己的数学作用和适用条件。

### 2026-12-21 规则外点可由相容式直接求值

用户显式选择 `DiffusionParity` 时，[空间绑定](../src/solver/system/SF_numericalCompiler.cpp)读取已经展开的 HOW 调用与[标量方程](../src/solver/system/SF_scalarMethod.h)。只有无源、常系数的标量纯扩散才使用这条关系。定值面先写当前阶段的均匀仿射值 g(t)，外点取 2g(t)−u(−s)+g′ s²/D。恒定外法向导数 b 对应 u(−s)+2sb，零梯度端点仍参与推进。s 为外点到端点的距离。相同定律由各次调用给出实际半径，Central2 一层，Central6 三层。无需多项式阶数或额外 Taylor halo。[阶段准备](../src/solver/algorithm/scalar/SF_scalarBinding.cpp)绑定定律并发布轴向外点，[局部数学](../src/solver/boundary/reconstruction/ILW/SF_boundaryClosure.cpp)不拥有物理场。旧 `ILW` 选择保持其原有条件和执行路径。串行单 patch 已构建，未验收，参见[公式、输入和交线限制](diffusion-parity-20261221.md)。

### 2026-12-21 整面定值速度与压力相容

固定平面的 `ViscousCompatibility` 接受静止无滑移或整面恒定的 `U.fixedValue`。[编译](../src/solver/system/SF_systemBuilder.cpp)从实际速度预测调用得到自对流和黏性系数。[平面绑定](../src/solver/boundary/SF_planeWall.cpp)确定指向流体的法向，以相对速度求值。五分量守恒态限零法向速度，按给定切向速度恢复绝对动量和能量。恒密度 U,p 可有法向穿流，由动量投影确定物理压力。预测速度已满足定值，压力修正保持该面通量。无定压开口时，[压力装配](../src/solver/algorithm/pressure/SF_pressureOperators.cpp)先核对外面净体积流量再替换参考行。曲面 Ghost 的该配方仍取静止无滑移。详见[符号、约束与配置](viscous-wall-20261220.md#匀速平面上的法向输运)。已完成生产构建，未运行算例。

### 2026-12-21 动量源与压力边界

[动量加速度](../src/core/interfaces/SF_termKernel.h)由实际源项给出。内点、边界和系统说明均从同一已编译项取值。[压力阶段编译](../src/solver/system/SF_pressureCoupling.cpp)允许只读固定几何和当前速度的即时点源，构造本阶段显式候选时评价一次。无需在压力迭代中重复加源。[边界绑定](../src/solver/system/SF_systemBuilder.cpp)用该次预测的密度与项权重计算全域常力密度 F。定值速度面及静止 Ghost 在活动方向投影 p−F·(x−x₀)，二维非活动方向的力进入展向速度约束。定压开口使用 ∂ₙFₙ=0。相容边界暂不接受非均匀或依赖速度的力，守恒热力壁面仍限无源。见[体力推导、配置和证据](pressure-force-20261221.md)。已构建，未数值验收。

### 2026-12-21 定压开口与速度零梯度

恒密度连续性和常黏度动量在无源或均匀体力时允许另一种整面条件。`U.zeroGradient` 配 `p.fixedValue` 时，按[开口相容式](pressure-opening-20261221.md)沿一条法向线求速度端点和第一层域外压力。两次求值共用 [WallEvaluation::evaluate](../src/solver/boundary/reconstruction/ILW/SF_wallAlgorithm.h)。[Cell 绑定](../src/solver/algorithm/scalar/SF_cellBinding.cpp)保留集合身份和外层写入位置，普通零梯度及存储填充不得二次覆盖。定压行保持 δp=0，允许校正面通量。定值速度行则在显式自对流、CFL 和 Rhie–Chow 中共用[有向面速度点积](../src/methods/numerics/structured/SF_canonicalFace.h)，保留给定的体积通量。串行整面路径每个内部有向面只生成一次候选值。判断定压参考时只计入未截断且连接活动行的定压面，保留原有全局归约。相容边界全部封闭时，替换单一参考行前检查净流量。浸入面分成多个区域时要求各区有自己的定压开口。已编译，未数值验收。

### 2026-12-21 浸入面的偏应力

恒密度速度方程若已声明牛顿偏应力散度并在 WHICH 为该项绑定 `stress.central2.arithmetic-faces`，[壁面绑定](../src/solver/system/SF_systemBuilder.cpp)将同一应力形式和等效动力黏度交给相容投影。除轴向邻点外，虚拟端点的切向支撑也从本侧真实流体点登记。连通面只有一份有向牵引。壁面两侧是独立的边界，分别用本侧样本装配，不能借对侧的梯度或混合两侧牵引。两侧仍共用一个不可穿透标记。内置向量扩散不增加切向读点。此项仅完成生产构建，推导和输入见[浸入壁面偏应力](immersed-traction-20261221.md)。

### 2026-12-20 恒密度压力与显式时间配方

[压力耦合预制](../src/solver/system/SF_pressureCoupling.cpp)保留一次完整的预测、校正和可选松弛顺序。选用 `SSPRK3` 或 `classicalRK4` 且确有速度响应、Rhie–Chow 和压力约束时，`compileProjectionStages` 将这段 HOW 放进已有 `temporalRoot` 的 `StageLoop`。`CellPrepare` 只冻结一次物理步及旧值。各阶段内部的迭代次数由 SIMPLE、PISO、PIMPLE 或受支持的等价 HOW 决定。阶段末确认本轮速度与面通量已发布，循环后才执行唯一的 `TimeCommit`。

[时间系数](../src/solver/system/SF_compiledTimeRecipe.h)提供阶段求值位置、输出位置和当前 RHS 权重 β。[速度预测](../src/solver/algorithm/scalar/SF_cellBinding.cpp)每阶段只评价一次显式项并冻结 H，外迭代重复计算 U* = H − β Δt ∇p / ρ。[面通量](../src/solver/algorithm/SF_faceBinding.cpp)和[压力校正](../src/solver/algorithm/pressure/SF_pressureOperators.cpp)使用同一响应。RK4 的历史增量由已投影速度恢复，最后一次压力响应为 Δt/(6ρ)。同一物理存储中的 Current 和 Working 是约束体内的迭代版本，阶段转换时清除旧通量和收敛样本的可读性。ILW 仍依据消费者所需的当前速度与压力准备边界。

执行范围为串行单 patch、固定边界、单一 U,p 响应和正恒密度，无其它演化方程、变系数或需要额外状态的源项。既有 `forwardEuler` 与 `partitionedFixedEuler` 保留整步关系。选用多阶段配方时，显式 `frequency: Step` 的操作不能随约束体重复。守恒动量 PISO 和多相压力路径未新增阶段处理。完整推导、端口、限制与证据见[压力阶段投影](pressure-rk-20261220.md)。该节优先于后文关于 Cell 压力只支持整步响应的历史说明。

**验收状态**　[系统说明](../src/solver/system/SF_systemPrinter.cpp)与运行读取同一份闭合契约。CLI 已构建，未执行算例、单测、诊断、架构检查脚本或 explain。[算法、配置与后续验证](viscous-wall-20261220.md)列出本次新增路径。[既有三维验收](../test/ilw3d/README.md)仅覆盖变更前所列工况。后续需要分别核对平壁与分侧样本、压力校正后的法向速度、面通量、连续性和各阶段的守恒量。状态和几何 COPY、共享面唯一通量 COPY、残差与约束贡献 SUM 的规则不变。

**后续设计**　将尚未展开的边界需求继续移到组合和逐调用编译，绑定时确定几何索引和工作区。默认 HOW 按依赖组合，完整用户 HOW 保持原序，仅展开已选方法内部准备。缺少外部生产者、依赖成环或同一位置同一版本有多个写入者时明确报错，不能暗中改读上一轮、补入外循环或降阶。

## 2026-12-13 第五轮更新（STATE、默认 HOW 与标量边界）

以下说明优先于后文迁移历史。实现已构建，未经过算例验收。

- [StateRealization](../src/solver/system/SF_stateRealizer.h) 负责点读取 reader、同一网格无切片空间输入 spatialReader、输入版本记录 captureInputs 和失效核对 requireUnchanged。Cell、标量、SST 与 LocalAffine 共用这些入口。快照、实际写回、各自的发布时机仍由数值调用负责。OldTime 要求本步快照，Stage 要求当前可读阶段。每轮 Frozen 的采集与核对使用冻结视图自己的 revision，不因原始输入变化而主动重算。
- [Lowering](../src/solver/system/SF_lowering.cpp) 先移动默认贡献到目标作用域，再解析 STATE 和编译一次调用。[orderDefaultCalls](../src/solver/system/SF_executionContract.cpp) 保留主干，在同级贡献之间加入编译结果声明的状态发布、工作区与阶段资源依赖。排序后按树序同步扁平调用列表。完整 authored HOW 只校验，不重排。
- [标量边界](../src/solver/algorithm/scalar/SF_scalarBinding.cpp) 按步、阶段、时间、工作区修改代次与边界速度代次核对准备结果。ILW 接管被选面上的壁面节点和 ghost，普通反射跳过这些面。一维显式常系数节点相容、多维常系数标量 ILW 和直接延拓各有独立的方程与支撑要求。

### 默认贡献的优先级示例

下面是已注册 executionProgram 中的局部片段，假定 root 已声明两个独立的同频调用 heat、dye，且两者都允许位于 afterFlux 与 accept 之间。示例锚点是调用身份，需由具体预制提供。

```yaml
mode: contribution
placement:
  - occurrence: heat
    after: [afterFlux]
    before: [accept]
    priority: 20
  - occurrence: dye
    after: [afterFlux]
    before: [accept]
    priority: 10
```

两者都就绪时先 heat。若 heat 明确消费 dye 本轮发布的值，dye 先执行。若两者均为显式阶段 RHS，读的是该阶段已准备的状态，调用本身只产生残差，不会提前推进。priority 为有符号 16 位整数，默认 0，同权保持原有同级候选次序。它不改变方程系数。显式 authored 模式不接受 priority。

作用域、频率及相对主干的位置仍由 HOW 给出。不能通过权重打破环、拆开融合更新、跨循环或越过提交。工作区冲突、存储重叠、无法与主干区分先后时需明确版本和约束。未声明的依赖不会被猜测。Explain 显示 placement 与最终树中的非零优先级。

## 2026-12-13 第四轮更新（当前生产编译链）

1. Lowering 按 WHICH 解析每次 HOW 调用。NumericalCompiler::compileCall 对块调用使用 compileLinearBlock，普通调用使用 compileDirectEquation。方法返回执行方、STATE 契约、空间离散入口以及操作或片段。未匹配的方法报错，已匹配方法的契约错误原样向上传递。
2. 守恒压力九个方法、Level-set、Eulerian 方程及分相湍流、多相平衡均走逐调用编译。守恒压力继续使用 lowerFusedEquation。已有模型自行发布的字段由 modelPublishesFields 标识，防止组内多次发布。生产路径不再使用 IProvider、ProviderRegistry 和 legacyProvider。
3. compileTimeRecipe 按不可变配方生成数值系数。compileTemporalFragment 按 HOW 给定的有序求值列表生成显式阶段与屏障。阶段数读取所选配方。PartitionedFixedEuler 沿用固定区间流程，不能生成显式阶段。
4. TermProviderCatalog 对应离散项，ProviderCatalog 校验共享运行后端的操作能力，两者仍有独立用途。一次计划绑定只汇集一次边界能力，并按执行方复用程序级校验结果。各操作仍独立检查声明、能力和冲突。
5. 此次迁移不扩大多相、MPI 或 IBM 的可执行范围。未构建的旧 IBM 源码保留历史接口引用，不能直接加入当前生产目标。下文旧机制描述按时间顺序保留。

## 2026-12-13 第三轮更新

- 步前提议由实际系数生产者提供上界。SST 绑定按输出符号提供回调，Cell 应力和普通标量扩散只读取自身依赖的上界。当前物理场 → 步长提议 → 公共 dt → 原 HOW 闭合与发布 → 阶段限步复核。上界不写入 STATE，不改变阶段依赖或边界准备时机。
- 内置 SST 涡黏度采用 ρk/ω 上界。仅对与模型声明相符的混合扩散公式使用 max(μ + max(σ₁,σ₂)ρk/ω) / min(ρ)，极值取自步前内部单元。跨密度跳变时该上界可能偏保守。阶段值和实际边界仍须复核。
- 单流体一次步 RAS 和 Smagorinsky 由 compileDirectEquation 编译。modelPublishesFields 明确由模型发布数组，保留原物理资源、融合条件、压力约束和执行顺序。下文旧注册记录仅说明迁移历史。

## 2026-12-13 主线执行边界（第二轮，优先于下文迁移记录）

- WHAT 由重力模型向守恒动量和总能量分别贡献 `source(gravity)` 与 `source(gravityWork)`。按 ddt 的未知量和量纲识别目标。两项分别绑定，只写自己的残差分量。原始速度方程仍只接收加速度。
- FlowOperations 在状态视图就绪后绑定守恒源，ConservativeRHS 借用已绑定的调用列表。稳态线性块由 `compileLinearBlock` 直接生成装配、求解、发布操作。其余仍有实际调用的 Provider 逐项迁移。
- 显式守恒组和通用守恒 PISO 共用步前估计。黏性估计与装配共用输运模型。普通显式标量步前读取可用物理输入，阶段发布后按实际面数据复核。超过限制时报错，不在阶段中途修改公共 dt。固定时间迭代不参与此估计。
- 当前生产 IBM 仅装配 Ghost 边界闭合。历史 forcing、乘子约束与刚体耦合描述不代表现役能力。未增加新的壁面闭合或 ILW 阶数。

## GUI 工作区与应用装配

Geometry、Mesh、Solver 和 Setting 分别拥有页面控件、编辑事件和显示状态。每个 VTK
页面持有自己的画布和工具栏，Setting 持有网格模型、结果监听和播放。在组合应用
`sonicGui` 中，MainWindow 挂载四个页面，按标签激活对应工作区。独立应用挂载其中一个
页面，继续使用相同的 MainWindow、Controller、CaseProject 和生产 reader/compiler。
Geometry 与 Mesh 共享 structuredMesh 编辑控件和 VTK 基础设施，通过同一份已注册
generation 交接顶点、边及布种。Mesh 默认显示已注册网格，并可切换到布种预览。
Setting 打开算例时默认显示已注册网格，选择后处理时才读取物理量。预览使用由 CaseIO
读取的 mesh registry 和生产 SFM 区段读取器。各 VTK 画布在 Qt 视窗可渲染后更新。
组合应用打开有 generation 但尚无完整 SFM 的算例时先进入 Geometry。
Mesh 可直接显示布种预览，Setting 显示缺少网格的提示。
工作目录初始化只补齐缺失的 SonicFile 草稿，Setting 可以显式填充求解默认设置。
Mesh 顶栏的生成入口使用单独的 `createMesh` 命令，网格声明和载荷注册分别归
`mesh/generation.yaml` 与 `mesh/mesh.yaml`。旧 runtime 标志仍用于兼容既有 CLI case。
Solver 编辑器只依赖 Qt WebEngine 的公式显示，可视化应用不依赖 Solver 编辑器。

四个独立应用与组合应用各有自己的 CMake target、安装 component 和 macOS bundle
标识。四轴、case 目录和数值运行路径由共享的应用与核心实现维护。多个 GUI 进程编辑
同一算例时，CaseProject 串行提交配置写入并拒绝覆盖从旧版本读入的文档。

Geometry 的 Sketch 会话持有平面坐标和编辑中的直线/三点圆弧。VTK 使用该平面
的正交相机并消费派生点线数据。圆弧可按圆心、起点和终点方向绘制，也可按起点、
经过点和终点绘制，两种方式共用三点圆弧记录和实时预览。Body 选择闭合截面，
将有符号的直线/圆弧扫掠转换为
hex 和 arc 声明，经现有 CaseProject 保存到已注册的 mesh generation。完整圆截面
使用中心方块和外围四块，旋转按轴及角度分段并处理周期接缝。VTK 预览和网格生成
调用同一套三维三点圆弧几何，退化圆弧明确报错。
可分块的三边轮廓使用一个内点和三条到边界的垂线生成三个四边形，草图预览同一组
内边。锐角直边三角形用垂心，其余三边轮廓用端点三角形的内心。弧边在垂足处
拆为两段同圆圆弧。分块要求垂足位于边内、连线位于轮廓内，且四边形无退化或翻转。
Geometry 和 Mesh 只为显示细分曲面。圆弧以 32 段采样，预览面复用这些边界点，
通过四边插值构建多边形网格。

Geometry 树从已注册 generation 投影导入的 Body 与局部 0–3、4–7 两道截面。
新建拉伸、旋转和放样在算例根目录的追加日志中记录草图 ID、Body ID、轮廓和生成参数。
每次生成的分块组在树中作为一个 Body。重开时按已保存的分块坐标和弧线核对关联。
旧版逐条操作日志按原顺序重放，仅把与现存分块核对通过的生成操作关联到 Body。
新快照记录旧日志的迁移状态，后续编辑和删除通过快照恢复。
双草图放样按用户选择的起点偏移和绕序把两道
四边截面写为一个 hex；端面可带圆弧，截面间按顶点直线连接。草图端点入库
和鼠标预览共用当前平面的局部 X、Y，通过平面基变换到全局。鼠标绘图保留
点吸附与 5° 水平／垂直约束。草图模式可切换已有 Body 和其他草图的参考显示。
草图用派生平面图分析直线和圆弧的交点，再沿半边环识别每个有界面。T 形交点
和共边参与面识别，派生分段由当前草图计算。Body 列表按封闭面选择，每次扫掠使用
一个面。旧逐条日志中的轮廓索引沿用旧规则重放。
删除已关联的 Body 只保留源草图。删除导入 Body 时在 generation 内保留
两道截面的世界坐标和弧线经过点。两种删除都清理独占拓扑和对应 patch 面。
编辑源草图会重新计算关联的 Body。分块布局一致时沿用既有布种与 patch。
轮廓无效或拓扑无法安全更新时，树节点标红且 Geometry 隐藏该组，generation
保留上一次保存的几何，直到再次生成成功。
Geometry 主视窗上方有双行图标工具栏，第一行管理模型和视图，第二行绘制草图和建模。
左栏上方在 Body 模式显示模型树，在 Sketch 模式显示可编辑的草图平面，下方显示当前操作参数。
拉伸、旋转和放样共用
主 VTK 视窗预览，确认前只更新内存。拉伸输入区切换有符号法向长度或两点位移。
旋转按有方向的直边或两点轴并遵循右手法则。草图平面可由点和法向或三点
确定，拾取使用可视几何的实际顶点坐标。裁剪点中顶点时删除该点及其关联边。

Mesh 树以全局顶点身份识别共用面，仅开放单一归属面的 patch 编辑。
同一个命名 patch 可以引用多个外露面，类型为 `patch` 或 `wall`。
选中行按 block 和局部面编号定位。布种预览绘制块外壳和边上的绿色区间中点，
按现有轴向 grading 公式计算分布。选择 `nx`、`ny`、`nz` 时切到布种预览，
按选中块的局部轴高亮四条对应的边。
类型随 generation 和 blockMeshDict 往返，并写入新生成的 SFM；物理边界条件仍由
fields 声明。生产读取器拒绝把已共用的面重复声明为外部 patch。

Solver 按 Equation、Numerics、Algorithm、State 分页。公式、状态和 HOW 图读取 application
编译快照；编辑事务仍由 CaseProject 保存并经生产 reader/compiler 校验。Numerics 不编辑
WHAT。LaTeX 是有边界的 GUI 输入语法，转换为既有 typed WHAT；公式渲染由 AST 投影为
MathML，使用 Qt WebEngine 本地页面，无远程公式服务。不能解释的 LaTeX 明确报错。
内置公式 replace 尚未在生产 reader 接通，本轮只能修改已有 add 自定义公式，不宣称任意
LaTeX/NS 公式已经可以执行。HOW 连线调整仅适用于显式 execution 的同作用域、有 ID、
无显式 order 的兄弟节点，不跨越时间/迭代作用域，也不自动反推默认预制流程。

Setting 配置模型、初边值、基础 NS 方程与现有算法预制。预制模式锁定 Solver
编辑；用户显式切换自定义模式才允许编辑，重新选择预制将再次锁定。该锁是 GUI 编辑权，
不是核心数学准入条件；不修改 formulation、时间方法或并行选择。当前仍保留原生文档编辑，
按边布种交互待实现，implicitDensity 的后端能力仍以求解器为准。
发布目标和构建方式见 [GUI 说明](../src/app/gui/README.md)，四模式功能边界见 [实现记录](gui-four-workspaces.md)。

## Sod 原生输入（2026-11-23）

`test/Sod/sodCase` 在 `solvers/equations.yaml` 按方程 ID 声明 WHAT。`Continuity: default`、`Momentum: default`、`Energy: default` 由 [SF_whatConfig.cpp](../src/app/application/model/compatibility/SF_whatConfig.cpp) 直接加到方程选择。对象值与历史 `use/add` 输入共用公式解码函数，等模型符号就绪后解析。`state.yaml` 选择守恒未知量，`algorithm.yaml` 的 `algorithm: Explicit` 提供 HOW，`numerics.yaml` 选择时间 recipe、重构和数值通量。模型由 models registry 引入。独立的 equationRegistry 与 execution 文档仍可直接声明 WHAT 和 HOW。

fields registry 引用初值和边界文件。已内置的字段可直接在注册的初值或边界文件使用，自定义字段显式声明类型和量纲。已有网格的求解读取跳过生成参数正文。创建网格或编辑完整 case 时，CaseIO 保留生成文档正文供展示和保存，Application 构造 `CaseConfig` 时解码一次 `MeshParameters`。活动方程、模型、初值和边界在建模准备阶段加载。

## 算例配置解码（2026-11-24）

CaseIO 按 SonicFile 文件头和显式注册读取文档，形成 \`Model::Description\`。配置的物理语义由 application 处理。\`SF_binding.cpp\` 按注册角色将对象交给 \`SF_whatConfig\`、\`SF_howConfig\`、\`SF_stateConfig\`、\`SF_whichConfig\` 及各模型解码器。模型符号和参数就绪后解析用户 WHAT。时间方法在 WHICH 只解析一次为现有 recipe。

\`SF_decode.cpp\` 按 runtime/output → HOW 控制 → 模型 → WHICH/并行 → 字段 → 源项的顺序准备配置。通用数值、布尔、文本及向量读取由 \`SF_decodeTools\` 提供。模型参数与初边值分别处理，\`SF_fieldConfig\` 只在求解输入路径准备初边值。普通命名字段的实际存储仍由 binder 按字段声明绑定。

多相流、Level-set 及相变专用 native 解码和字段投影暂缓。相应文档仍可通过通用 IO 读写，活动选择会报告暂不支持。独立温度输运继续使用原有 thermal 参数槽位，IBM 按独立模型文件读取。压力迭代参数归 HOW，\`numerics.pressureCorrection\` 的旧入口已退役。上述调整属于配置接入迁移，物理模型重新接入时由 application 组织四轴贡献。

## 从哪里读源码

### 预制展开与编译的边界

[SF_systemQuery.cpp](../src/solver/system/SF_systemQuery.cpp) 集中维护方程选择、注册状态、约束和已编译运行需求的查询。方程选择查 WHAT 的 ID，操作查询查计划要求的 OpId。预制适用范围和操作资源校验由各自的规则或实现负责。

[SF_compose.cpp](../src/app/application/SF_compose.cpp) 在 Application 中展开明确选择的模型、方程预制与 SIMPLE/PISO/PIMPLE/Explicit 算法预制。它收集实际方程和 STATE、扩展模型或用户项、生成 HOW 和 WHICH，再调用 [SF_systemBuilder.cpp](../src/solver/system/SF_systemBuilder.cpp) 的统一编译入口。完整用户 HOW 提供最终执行顺序，WHICH 绑定实际调用。压力关系的生成由实际 HOW 调用和 WHICH 选中的校正方法触发，默认压力预制也沿用这一入口。具体实现对阶段、状态版本和资源的要求由编译器与 binder 检查。

已退役 `BuildRequest`、隐式流体方程包、`densityBase/pressureBase` 选择、`preset: compressible`、`how: replace` 及按算法标签判定冲突的预校验。已有 `algorithm: Explicit/PISO/SIMPLE/PIMPLE` 或显式 execution 仍提供 HOW。`Continuity: default` 等逐方程选择和显式 `conservativeExplicit` 套餐都可以在控制层展开。需要内置守恒 NS 的旧配置应声明 WHAT、STATE、HOW 和实际物性模型，历史物性默认值已随兼容入口移除。

CLI 在 [SF_cli.cpp](../src/app/cli/SF_cli.cpp) 解读命令并直接构造运行请求。[SF_explain.cpp](../src/app/cli/SF_explain.cpp) 持有帮助、静态模型说明和算例展示。`check` 与 `doctor` 仅检查算例入口文件，命令行的模型组合能力报告暂缓。`explain` 展示 application 编译结果，正式运行的执行契约检查由 application 和编译器负责。

以 `predictor: E_U -> U` 为例。`E_U` 保存动量方程，`viscU` 标识其中一项。启用 SST 动量反馈时，控制组合按该引用替换应力项，保留其他项及其权重。下面的入口也适用于默认预制生成的普通调用。

| 想做什么 | 从哪里读 | 用 `E_U` 追踪 |
| --- | --- | --- |
| 添加由既有算子组成的方程 | [SF_singleFluidPreset.cpp](../src/solver/system/SF_singleFluidPreset.cpp) 定义单流体方程，[SF_pressureWhat.cpp](../src/solver/system/SF_pressureWhat.cpp) 定义压力约束与通量关系。[SF_binding.cpp](../src/app/application/model/SF_binding.cpp) 解码用户声明，[SF_model.cpp](../src/app/application/model/SF_model.cpp) 展开模型，[SF_equationContribution.cpp](../src/solver/system/SF_equationContribution.cpp) 组合 WHAT | 配置型 MRF 采用已选 predictor 的方程引用。`momentumStress` 指定 `E_U/viscU`，`finalizeMathematics` 只替换这个黏性项，保留 MRF、`appliedForce` 及其余项 |
| 改求解顺序 | [SF_pressureCoupling.cpp](../src/solver/system/SF_pressureCoupling.cpp) 声明单流体压力预制，[SF_eulerianCoupling.cpp](../src/solver/system/SF_eulerianCoupling.cpp) 声明共享压力过程，[SF_declarations.cpp](../src/solver/system/SF_declarations.cpp) 解码显式 HOW。三者使用 [SF_how.h](../src/core/system/SF_how.h) 构造现有过程树 | 默认 PISO 在模型系数发布后运行 `predictor`，校正后发布 `phi`。显式 HOW 直接提供整棵树。[SF_lowering.cpp](../src/solver/system/SF_lowering.cpp) 检查引用和依赖，[PlanExecutor](../src/solver/run/SF_planExecutor.cpp) 执行冻结顺序 |
| 选输入版本 | [SF_stateRealization.cpp](../src/solver/system/SF_stateRealization.cpp) 按 HOW 步骤绑定读版本，使用方程 ID 时须唯一匹配。[SF_stateRealizer.cpp](../src/solver/system/SF_stateRealizer.cpp) 接真实物理、Working、OldTime 或 Stage 视图 | 预测调用读取已发布的 `SST.muEff: Current`。PISO 的预测目标是 Physical U，SIMPLE/PIMPLE 可通过 HOW 指定 Working U。目标由 HOW 设定 |
| 更换离散方法 | [SF_builtinNumerics.cpp](../src/solver/system/SF_builtinNumerics.cpp) 将 WHICH 规范化到真实算子位置，再按通配、方程、步骤叠加。[SF_numericalCompiler.cpp](../src/solver/system/SF_numericalCompiler.cpp) 编译所选方法 | 后续空间编译调用该 occurrence 保存的入口，输出具体 kernel、系数和 halo。`viscU` 的 `stress.central2.arithmetic-faces` 绑定算术面牵引，其他 occurrence 保留自己的离散选择 |
| 追踪计算结果 | [SF_singleFluidBinding.cpp](../src/solver/algorithm/SF_singleFluidBinding.cpp) 调用编译结果携带的 binder，先挂输出、再接读取、最后装操作。[SF_cellBinding.cpp](../src/solver/algorithm/scalar/SF_cellBinding.cpp) 绑定该次预测工作区 | [SF_cellEquation.h](../src/solver/discretization/SF_cellEquation.h) 装配面牵引。[SF_faceBinding.cpp](../src/solver/algorithm/SF_faceBinding.cpp) 按 `predictor` 的 occurrence 借用预测速度和 `dt/rho` 响应，压力校正后发布实际 `phi` 数组 |
| 追踪固定 Ghost 边界 | [SF_ibmConfig.cpp](../src/app/application/model/compatibility/SF_ibmConfig.cpp) 解析壁面与近壁策略，[SF_wallContract.cpp](../src/models/ibm/method/ghost/SF_wallContract.cpp) 声明读写 backing，[SF_numericalCompiler.cpp](../src/solver/system/SF_numericalCompiler.cpp) 绑定选定对流项的一阶通量 | [边界管线](../src/solver/boundary/SF_pipeline.cpp) 准备当前阶段的 Q，[面分类](../src/solver/discretization/convection/SF_facePlan.h) 在固定串行 patch 绑定时确定候选面操作、模板和额外流体支撑，[面对流](../src/solver/discretization/convection/SF_WENO.h) 用这些位置读取阶段状态。守恒方程共享一次 RHS，[StageGroup](../src/solver/algorithm/time/SF_stageGroup.cpp) 安排推进并复用原时钟提交 |

局部仿射、非局部 SST 闭合、普通标量输运和线性块的编译入口分别是 [SF_affine.cpp](../src/solver/system/SF_affine.cpp)、[SF_sstMethod.cpp](../src/solver/system/SF_sstMethod.cpp)、[SF_scalarMethod.cpp](../src/solver/system/SF_scalarMethod.cpp) 和 [SF_block.cpp](../src/solver/system/SF_block.cpp)。方法编译核对本次数学，冻结后的跨调用兼容性由 [SF_executionContract.cpp](../src/solver/system/SF_executionContract.cpp) 核对。迁移细节与验证范围见 [method.md](method.md)。

## 公式、物理模型、流程算法与数值方法（2026-11-17）

本节记录公式与流程预制的分工。算法调度范围与边界局部过程以文首的四轴设计约定为准。各模块消费自己需要的输入，提供明确结果。用户负责选定耦合策略、调用顺序、迭代次数及停止准则。开发优先补齐执行操作并删除固定身份准入；高级组合诊断后置。

| 对象 | 内置内容 | 进入四轴的职责 |
| --- | --- | --- |
| 公式 | NS、mu_t、MRF、输运与约束等数学关系，以及可绑定符号和追加项位置 | 提供 WHAT 表达式，声明实际依赖 |
| 物理模型 | 选择和组合 k/omega、mu_t 等可复用公式，提供常数、壁面关系及应力/热输运贡献 | 主要生成 WHAT，声明所需 STATE 与可调度的调用片段 |
| 流程算法 | SIMPLE/PISO/PIMPLE、显式推进等预制过程，引用基础公式与活动模型的调用 | 主要生成 HOW 和 STATE，提供可覆盖的 WHICH 默认选择 |
| 局部算法（设计目标） | ILW 等按所选边界方法展开的预制过程 | 引用 WHAT 的边界定律和方程，声明 STATE 读写、局部 HOW 顺序及 WHICH 绑定，复用外层作用域 |
| 数值方法 | WENO3/WENO5、中心差分、通量构造、矩阵装配和线性求解等具体实现 | 接收 WHICH 绑定的操作与数据，返回数值贡献或结果 |
| 控制层 | 用户选择、内置声明、显式覆盖和模型接入位置 | 展开并组合一份 WHAT/HOW/STATE/WHICH，交给统一编译入口 |

mu_t 闭合独立保存为可复用的内置公式及其实际计算实现。SST、k-epsilon 等模型选择各自的闭合关系，绑定输入、参数和输出符号，通过控制层加入 WHAT。公式可以继续放在物理模型目录下的独立函数或短文件中，复用现有公式机制。

HOW 通过 `E_mu -> mu_t` 明确安排计算位置，STATE 指定各输入版本并绑定共享输出，WHICH 选择表达式求值及其中空间算子的实现。梯度、壁距等前置量由声明的关系或实际数值输入提供。模型提供默认调用片段与接入位置，控制层完成组合；用户显式 HOW 决定最终顺序。

动量、能量、其他输运或闭合方程可读取同一次发布的 mu_t。热扩散等消费者通过自己的关系将 mu_t 转换成所需系数，例如结合 cp、Pr_t 形成湍流导热系数。更新时机由 HOW 决定，消费者按 STATE 读取选定版本。每个独立物理系统/相可绑定自己的输出符号，多次模型引用同一公式时由控制层按实际实例复用。

不同模型的湍流黏度公式具有独立数学身份，共享输出量的物理含义。数学关系与其执行实现保持一致，内部临时值和跨调用结果按真实生命周期分配存储。现役 SST 用独立的 `SSTCentral2` 调用发布 mu_t。其余非局部关系与普通系数关系读取同一次发布。公式参数可绑定实际符号，原物理模型的数组与边界仍由原 owner 提供。

算法预制可调用 NS 公式，安排源项与模型调用的执行位置。MRF 数学由 MRF 模块提供，控制层将其追加到所选方程；预制使用声明的接入位置及依赖完成组合。用户显式 HOW 按原顺序编译。时间 recipe 的阶段系数仍由唯一时间方法持有。

默认流程与显式声明都使用 `ExecutionProgram`。[SF_compose.cpp](../src/app/application/SF_compose.cpp) 在编译前组合预制位置与活动片段。完整显式 HOW 由用户提供顺序及 WHICH，编译时仍核对实际输入、版本和过程约束。PISO/SIMPLE/PIMPLE 共用同一压力修正段，各自声明外层作用域。守恒显式和 Eulerian 共享压力预制也直接声明根 Push。PISO 两个入口的规范化树及可引用的步骤、算子见 [how-flow.md](how-flow.md)。

数值方法按算子语义共用输入输出接口。WENO3/WENO5 可接受同类重构输入，各自声明实际 stencil/halo 宽度。字段名、模型名和预制名仅在声明选择时使用，普通数值操作消费绑定后的数据。需要的几何、边界、矩阵与并行资源由对应实现提供。

### 默认 HOW 中加入方程与更换边界重构（2026-12-13）

**设计约定。** 算法预制确定嵌套循环、必须保持的先后关系和提交点。控制层组合活动方程的调用。每个新增调用先确定执行频率和所在作用域，再声明读取哪次发布、写哪些存储、必须在哪些兄弟步骤之后和之前。一个模型可以贡献多个位置不同的调用。未启用的模型不产生调用或依赖。完整用户 HOW 保持原序，只校验实际版本、资源与能力，不由默认预制插入或排序。

**权重仅在同一作用域内、已经满足依赖且互相独立的候选调用之间决定先后。** 同时就绪仍可能是漏声明依赖。先排除同一存储切片的读写冲突、版本失效和共享工作区冲突。缺少生产者、依赖成环、作用域不明确时报告相关调用与缺失版本。权重不能移动预制主干、越过循环或阶段屏障，也不决定迭代次数。同权保持候选原序，具体配置见上文第五轮更新。

**现役实现。** [组合入口](../src/app/application/SF_compose.cpp#L104) 区分默认树和显式 HOW。[压力预制](../src/solver/system/SF_pressureCoupling.cpp#L276) 提供 coupling、predictor、transport、convergence 位置。[位置解析](../src/solver/system/SF_executionContract.cpp#L120) 保持原主干顺序并解析同级 before/after，满足独立性检查的同级贡献使用 priority。主干排序字段 order 保留原语义。

| 新增内容 | 进入默认流程的位置 | 依据和限制 |
| --- | --- | --- |
| 无 SST | 保留原动量项与压力过程 | 不申请 k、ω 或 μ_t，也不保留空的湍流循环 |
| fixedVolume SST 开启动量反馈 | 每轮预测前计算并发布 μ_eff，通量就绪后解 k、ω | [模型贡献](../src/models/turbulence/SF_turbulenceSystemContribution.cpp#L234) 定点替换动量应力。PISO 在压力校正循环结束后输运，SIMPLE/PIMPLE 在 outer 内恢复通量一致性后、收敛采样前输运。系数按轮冻结，当前输运结果供下一次闭合读取 |
| fixedVolume SST 关闭动量反馈 | 闭合与 k、ω 输运一起放在通量就绪后 | 不替换动量应力。无动量反馈仍有输运对速度和面通量的依赖 |
| 仅消费校正 φ 的被动标量（设计例） | 若每步仅推进一次，放在最终 φ 发布后、物理提交前。若要求每轮更新，须有固定时间迭代方法和入口快照 | 不随压力内校正重复推进完整 dt。若标量读取本轮 μ_t，还需明确该版本在此处仍可读。若反过来影响本轮预测，显式选择滞后一轮或外迭代 |

现有压力 outer 的判据是迭代变化和连续性。k、ω 各自的方程缺陷达标不保证最后一次动量预测已消费更新后的黏度。若要求强耦合，应声明相应的外层一致性判据与最后一次接受条件。守恒 Stage SST 仍按同阶段输入计算闭合及各 RHS，全部就绪后统一推进，不能直接搬用压力循环的位置。

**更换边界重构。** 保持同一物理边界定律时，按 patch 和字段选择重构方法。WHICH 绑定所用 PDE、系数、边界数据、模板与 halo 需求，HOW 在首个读取该边界的空间操作前准备正确的 STATE 版本。若 ILW 需要新的前置计算，须在对应作用域中显式满足依赖。普通写入和 ILW 不得先后覆盖同一目标。输入版本、阶段或边界数据改变后重新准备，RK4 两个半步不能只凭时刻相等复用。边界不拥有独立时间推进。

例如常系数热方程 T_t=αT_xx、固定温度 T(0,t)=g(t)，α>0。Linear 与 ILW 都满足壁温。ILW 还用 T_xx(0,t)=g′(t)/α 约束延拓，再用内点确定其余系数。若方程增加热源 S，关系变成 (g′−S)/α，不能沿用无源闭合。现役[标量绑定](../src/solver/algorithm/scalar/SF_scalarBinding.cpp)有维度、方程和输入限制。普通外边界在 [Physical](../src/solver/boundary/SF_pipeline.cpp#L68) 按需先准备 halo，IBM Ghost 另按声明在物理边界与 halo 后重构。静止无滑移绝热 Ghost 可显式选 ConstrainedPolynomial 或 ViscousCompatibility。EulerILW 对应滑移物理。缺少相应离散能力时直接拒绝。详见[边界能力表](boundary-laws.md)。

### 检查归属与删除方向

核心保持解析、符号解析、数学签名和实际数据绑定所需的局部契约。取消根据模型身份、惯用组合或收敛偏好拒绝用户过程的规则。数值方法只报告本次操作需要的输入和实际实现，避免跨层遍历整个模型组合。反复出现的同一检查应收敛到拥有该契约的一处。

固定点更新可以由一次调用、固定次数 Loop 或用户选定的 While 控制；松弛因子由用户选择。残差定义可独立注册，HOW 按需要引用。声明中存在其他模型常用的符号，不构成当前方程的冲突。

现役部分 provider 仍调用写死数学的整组内核。退役任务同时迁出其数学、调用顺序和数据读取，接通实际消费 WHAT/WHICH 的操作后删除原入口、整式匹配与专用流程。旧类和接口可以直接重写。工作项以实际缺少的计算描述，例如变系数向量应力、质量通量输运、阶段压力校正，避免为每个模型组合新增适配宿主。

### 现役绑定边界

单流体启动按 `CompiledEquationCall::bindRuntime` 连接独立调用。LocalAffine、普通标量、SST、线性块、Cell 和 Rhie–Chow 各在自己的编译入口交付 binder。中央组装按编译要求借用字段端口、响应及共享通量，再验证并封存操作表。固定区间按准备、步长提议、快照和接受动作接线。Eulerian 在每步为局部 dt 重建操作回调并逐次验证。共享物理宿主的能力边界与四条运行链见 [runtime-closure.md](runtime-closure.md)。

已删除 once-step RAS 对无关 omega/epsilon 注册的排斥，固定点方法强制离散残差 AND 循环的限制，固定点松弛因子的 (0,1] 限制，以及所有残差必须被 Loop 引用的要求。固定点算术、数据快照、发布和时间提交使用原实现。

恒密度 fixedVolume 由控制层将具体方程与黏性 occurrence 传给模型，模型提供 muEff 和显式偏应力数学。普通 CellExplicit 按 WHICH 装配算术系数面牵引，压力按实际 predictor occurrence 绑定响应。模型数组所有者按冻结调用的 STATE 发布效果和物理存储切片提供视图，逻辑输出名可变。fixedVolume Step 可以把现有黏度调用绑定到另一条已选关系。原保守 Stage 发布、Current 刷新和旧 once-step 扫描仍有不同的执行契约。代码路径和边界见 [bind.md](bind.md)，原应力算法见 [stress.md](stress.md)。能量反馈、变密度压力输运、压力 RK、MPI 应力面交换及其他未迁移 provider 仍待实现。

## 时间作用域、残差与共享结果（2026-11-10）

本节为最新设计契约。Push/While、独立残差及常密度冻结系数输运已接通生产源码；实际范围见 [push.md](push.md)。生产构建与数值验收分开，未运行测试。

HOW 使用 `Push(dt)` 表示一个物理时间步作用域，native 写作 `kind: Push`。入口按已选时间设置确定入口时刻、dt、目标时刻及必需快照，成功退出时接受结果并提交唯一 clock。普通 `Loop(n)` 重复 n 次，`While(res(p))` 由独立残差模块判定继续。Stage 频率标明逐阶段执行的数学调用，阶段数量、系数和求值时刻由 recipe 提供。固定时间迭代消费区间的同一 dt 与入口快照。变量 Commit 按声明的 `sources` / `targets` 接受实际视图，物理提交属于 Push。

`res(p)` 返回继续迭代布尔值，未收敛为 true，已收敛为 false。残差定义、容差、范数、归一化、绝对/相对策略和数值记录由残差模块管理，HOW 仅引用结果。每个残差绑定明确方程调用及数据版本；同一字段存在多个残差定义时通过配置明确选择。首次求值、检查时机、最大迭代及异常行为须具有明确配置和实现契约，缺失或非有限残差不能视为收敛。

跨调用消费的扩散系数、生产/耗散项和通量由 STATE 注册并绑定真实存储，生产调用写入并发布，消费调用读取同一版本。绑定阶段分配可复用数组；局部临时值按实际生命周期安排。相同数学含义的通量允许保持同一符号并由 WHICH 替换构造方法，体积/质量/动量通量保留各自量纲、形状和位置。预测/校正版本可在旧值无消费者时复用存储。

模型贡献源项、系数、通量/应力以及附加方程。通用方程的源接口追加实际表达式；未知量依赖及隐式装配由所选方法处理。规范化形式由用户或模型声明提供，普通显式方法继续消费受支持的单位时间质量形式。

编译器检查数学、过程和实现能力并冻结契约；绑定器连接输入输出存储；数值核消费数据及必要几何资源。普通 scalar/transport 方法以算子、数据形状、版本和资源为契约，模型身份与预制流程由控制层处理。

## Fast Sweeping 与 Gauss–Seidel（2026-12-03，规划）

稳态问题求离散方程 `F_h(q)=0`。Gauss–Seidel 描述一次访问中立即使用最新邻值的局部更新，Fast Sweeping 则规定用多个几何方向交替访问以传播信息。矩阵松弛、双曲守恒律的非线性定点扫掠、Eikonal 的局部迎风求根各有自己的数学契约。现役 HYPRE AMG 的 relaxType 已有后端入口；通用几何扫掠和稳态 WENO 扫掠尚未接入。

| 四轴 | 权威与可见性 |
| --- | --- |
| WHAT | 声明稳态空间残差，或瞬态方程及其时间项；同一 AST 和 WHICH 选中的空间离散用于评价最终残差。 |
| HOW | 调度方程调用、外层耦合和接受。一次完整数值求解可拥有内部迭代；若用户需要在周期之间插入其他方程，由 HOW 的 While(res) 控制周期，并指定发布点。一个收敛条件只设一个循环所有者。 |
| STATE | Physical 为已接受解。一次调用私有的迭代数组由 execution workspace 持有；跨 HOW 调用可见的结果通过已声明的 Working 视图发布。隐式步固定 OldTime、物理时刻和 dt。 |
| WHICH | 按调用选择空间离散、局部更新、扫描方向及松弛参数。准入检查针对离散行、布局、边界及并行能力。 |

首条路径复用已有稳态 Central2 标量块的装配、残差验收和发布。无 TimeCommit 的计划沿同一运行入口执行一次。后续 WENO 扫掠需要局部残差、最新邻值、边界有效性及一致的守恒通量审计；隐式内迭代还要消费时间离散后的残差。经典 RK4 继续使用每阶段共同输入和统一推进屏障。并行扩展另行定义扫描依赖、owner、halo、规范面 COPY 与残差 SUM。

[源码审计、接口草案与分期验收](../src/SWEEP.md)

## 字段布局与模型输入契约（2026-11-09）

本节记录最新设计决定。以下为目标契约；SST 当前接通范围及未验收状态见 `docs/sst.md`。

模型生成方程、闭合、源项表达式及依赖。k、omega、epsilon 分别具有独立方程身份和调用目标，模型组合选择所需方程及闭合。源项通过实际表达式追加到目标方程；仅在需要跨调用发布时物化源场。gravity/MRF 的贡献形式按具体目标数学确定，速度形式的 g 与守恒动量形式的 rho*g 分别进入 WHAT。

字段需求由 WHAT 的数学依赖、HOW 的求解目标、STATE 的注册及版本、WHICH 的资源要求共同确定。编译与绑定阶段按需求建立存储。常量、分量视图、Lazy 关系和局部临时量可以无需独立数组。第一阶段在 case 编译和绑定时确定布局；运行中动态增删字段属于后续能力。

STATE 保持数学符号、量纲、张量形状、位置和逻辑版本权威。Field/ScalarField/工作区承载实际数据，packed AoS/SoA、独立标量/向量和面存储均可作为实际布局。复用已有 StateRegistry、StateRealization、DistributedFieldView 与资源绑定，统一物理字段 owner。现有 Field 的几何与热力学缓存依赖需要逐消费者迁移。

普通数值核通过编译后的输入输出读取器和明确几何资源访问数据。速度三分量属于数学形状；RHO/RHOU/RHOE 偏移和五变量布局属于具体存储后端。选用特殊融合内核时允许声明实际布局能力。更换守恒量还需对应方程、闭合、通量、边界、初始化及持久化能力。

U、U*、U' 表示逻辑值及生命周期，U' 继续表示 OldTime。旧内容没有后续读取者时允许原位覆盖，同一数组可依次承载入口、预测和接受结果。空间 stencil、RK 入口快照或固定时间迭代仍需旧值时必须保存。RHS、阶段缓存和线性代数工作区归执行实例。别名复用必须同时维护版本、边界准备和发布代次。

时间区间保存入口时刻、dt、入口快照和目标时刻。Stage 按已选 recipe 给出阶段状态及求值时刻；Loop 在所属时间区间内重复；唯一内部 Commit 接受结果并提交 clock。dt 可由用户固定或已实现的稳定性策略计算。隐式时间项同样消费 dt 和入口快照。公开 Push 作用域遵循2026-11-10契约；子步分裂和多速率需另行明确语义。

本轮已在限定范围接通声明驱动存储与真实读取端口：SST使用显式rhoU/rho关系选择原packed/cache梯度，
或使用注册named速度/密度及其真实边界reader；纯Step闭合可读Current/Working，不积分、不继承Stage一次调用限制。
字段需求复用原FieldDataRequirement与binder，模型公式引用的已注册输入也进入native STATE；不新建字段registry。
源项按真实目标等式及显式Target/Form生成，删除全局U名称单位判断，精确方程引用不重复扩展family。
原模型数组owner和复杂Field/thermo布局仍保留；新增显式fixedVolume客户端消费冻结系数与校正phi；恒密度固定时间动量反馈已接线，专用湍流墙面、变密度压力容量与 MPI 应力仍有限。
详见[fields.md](fields.md)：生产构建完成，未运行测试、未数值验收。

更新：2026-11-07。本文定义当前架构边界与下一阶段目标；实现状态另行标明。历史迁移报告保留证据，不作为相互叠加的新规范。stage SST 的局部闭合组已接通普通方程调用及明确的空间系数发布；闭合独立化的构建与未测试边界见 [prepare.md](prepare.md)，此前系数发布见 [closure.md](closure.md)，首条关系的历史收口见 [ordinary.md](ordinary.md)。

## 设计契约与审查基准（2026-11-05）

**目标是控制层把预制方程、模型和算法展开成四轴，核心按实际数学与已选数值操作执行。不是让一个压力或其他物理专用执行器逐步接纳更多附加方程。** 本节是后续功能设计和任务规划的基准；本文的迁移记录说明实现状态，不将过渡限制升级为架构规则。

### 用户入口与默认展开

用户可选择 NS、PISO、SIMPLE、PIMPLE、湍流、源项和 IBM 等预制，也可明确提供四轴。控制层收集所选模块的方程、字段需求、闭合、算法过程及数值选择，生成唯一 typed WHAT/STATE/HOW/WHICH。预制是声明生成函数，不持有 CFD 时间循环或另一个执行器。

默认 HOW 只在声明组合阶段根据作用域、数据版本和前后约束构造；完整 authored HOW 不自动插入或移动数学操作。无法确定位置、存在依赖环或未实现版本时准确诊断，不私自滞后、加迭代或换方法。普通数值方法不认识 PISO 外循环、SST 等套餐身份。

模型可能同时提供方程、闭合和数值 kernel，但两种职责必须分开：控制层贡献数学；Numerics 通过明确输入输出实现对应数学。不允许只声明一套用于 Explain 的公式，运行时再依据模型名调用另一套固定公式。

### 核心执行单位与边界

编译器按 HOW occurrence 解析 WHAT、STATE、WHICH。每次调用具有自己的已编译贡献、输入视图、输出、数值资源需求和发布契约；同一 equation ID 被多次引用时不能共享可变调用状态。不得用全程序唯一动量/cell 方程槽限制受支持的多个方程。

数学项及其系数、符号、重复贡献必须被真实消费。普通方程不能因为不叫 momentum/k/omega 或不属于某个 provider 而拒绝。选择某种方法仍需检查真实算子、边界、布局、版本和实现能力。具体方法名是选择真实实现的合法键，物理模型名不是通用执行准入条件。

Runtime Binding 只将编译资源连到实际存储和数值实现。PlanExecutor 执行冻结过程，不再解释模型名来决定方程或循环。可以保留真实的线性求解器、约束块、通量构造或优化融合内核；它们不得拥有隐含的完整 CFD 求解过程。

### 状态、时间与通量

U/U* 是逻辑视图，不等于强制分配两份物理数组。WHAT 仍使用数学符号 U，STATE 指定读取哪份值；HOW 指定目标。旧值不再被读取时允许原位复用；空间 RHS 尚需旧邻点、RK 或固定时间关系需要快照时保留真实缓冲。先满足数学读取语义，再简化内存。

调用结束必须完成自己声明的输出发布；边界准备作用于实际选中的版本。编译器可生成已选数值方法需要的技术准备，不能隐式重求闭合或改变用户耦合顺序。

RHS/残差或矩阵评价、状态推进/固定时间迭代更新、结果接受、物理 clock 提交分别有明确职责。循环不自动代表时间推进；固定时间迭代不能反复累加完整 dt。唯一时间 recipe 和唯一 clock 保持权威。

守恒面对流的空间 recipe 区分 StateWENO 与 FDWENO5。StateWENO 重构左右状态后调用面通量。FDWENO5 在共享面法向及特征基下分裂节点通量，重构并合成相同的 canonical 面通量端口。两者分别由 WHICH 选择，StageGroup 仍提供同一当前阶段 Q 与准备屏障。 [FD-WENO 入口](fd-weno.md)

物理通量属于 WHAT 数学；SW/Roe 等通量构造及 WENO/TENO 等重构由 WHICH 选择，实际组合须兼容。共享 phi 的构造/修正由 HOW 调用、STATE 发布，消费者读取同一份结果。Rhie–Chow 不专属于 PISO，也不是任意 div 项的通用替代。仅在内部使用的临时通量无需强制公开注册。

### 当前源码与目标的差距

以下以现役源码调用链为据；生产构建与未运行数值验证的边界见本轮报告。数值支持范围不能由架构推导。

| 边界 | 当前状态 | 是否已达长期目标 |
| --- | --- | --- |
| 普通 Cell 方程实例 | SF_cell 编译与空间 lowering；CompiledEquationCall 内持有 CompiledCellEquation；SF_cellBinding 每 occurrence 绑定实例 | 独立实例主链已接通；仅覆盖所选方法的有限数学 |
| 普通向量与压力 | CellEquationExecution 不持有 PressureOperators；压力显式消费所引用调用的响应 | 宿主反向依赖已解除，不能再把旧压力宿主依赖列为现役事实 |
| scalar/vector | 共用字段端口唯一性、Current/Working shape读取与物理区间戳；cell 与 nodal/transport 保留不同边界和数值路径 | 应继续消除重复机制，不能为合并代码更改离散 |
| 时间接口 | 普通cell Stage接入ForwardEuler/SSPRK3/RK4，与普通scalar共享StageGroup；Step/压力响应保持Euler；普通scalar新增显式partitionedFixedEuler终点迭代及缺陷判据 | 核心时间接入仍有限，不等于所有算法可组合 |
| 面资源与压力 | FaceFluxExecution从实际调用绑定预测面资源，压力借同一数组；独立面不创建矩阵/压力宿主；仍有限 U/p/phi 布局 | 单个面布局接通；多系统、任意面布局尚未实现，未数值验收 |
| 模型 | Stage SST 已退出整体模型闭合/专用provider编译，使用独立黏度调用与可共享的其他非局部关系；once-step RAS、Eulerian、IBM等仍有固定内核及旧provider消费者 | 必须逐真实数学迁移；能力矩阵见 equation.md，cell轮没有新增这些组合能力 |
| 数值证据 | cell/equation/working/face报告以构建与源码证据为主 | 未运行不能宣称默认/显式、多实例和数值保持已验收 |

关键源位置：`solver/algorithm/scalar/SF_cellBinding.cpp`、`solver/system/SF_scalarMethod.cpp`、`solver/system/SF_numericalSystem.h`；实例轮历史见 [cell.md](cell.md)，面资源及剩余职责收口见 [cell-closure.md](cell-closure.md)。具体检查及数值范围以现役代码和实际运行证据为准。

### 重写、精简与验收原则

旧代码没有保留义务。保留数学算法、数值语义、并行不变量和历史证据；允许替换类、接口、目录及调用链。优先删除重复 authority、重复数学、过渡转发和固定身份分派，而不是在旧框架外新增 Adapter。新路径接通后删除被替代生产路径，不长期维护双体系。

不按总行数承诺砍掉算法。四轴、编译和绑定应精简；网格、边界、并行、IO及实际数值 kernel 有独立价值。每次重构报告删除了什么职责、仍有什么专用执行骨架，不能只统计改名或文件拆分。

功能验收基准：受支持的方程改名、增添已支持源项、实例化多个普通方程、选用合法输入视图，不需要增加中央模型分支；预制与等价显式声明进入同一链；真实不支持的算法准确说明缺失能力。结构接通、构建通过和数值验证分别报告。

### 后续任务提示词规则

每次生成或更新开发任务提示词前，必须重新阅读本架构文档，并核对最新相关迁移报告和源码；不能仅沿用聊天中的旧结论。提示词明确哪些属于设计契约、哪些是现役能力、哪些是本轮待修改内容。若用户改变设计，先同步本文，再据此规划任务。历史提示词/报告不是额外长期规范。

## 1. 目标与主干

SonicSolver 组合一个可解释、可执行的数值系统。用户明确指定数学关系、执行过程、状态版本和数值实现；编译器验证并翻译这些选择，不自动寻找求解方法，也不纠正用户的耦合策略。

```text
GUI / CLI
    ↓ 用户设置
IO：读取注册文件与 typed configuration
    ↓
控制层：内置方程、模型、算法声明的选择与组合
    ↓
WHAT + HOW + STATE + WHICH
    ↓
Lowering：数学检查 → 过程/数据检查 → 已选实现的能力检查
    ↓
CompiledSolvePlan + 资源需求
    ↓
Runtime Binding → PlanExecutor → Numerics / Boundary / Linear Algebra
    ↓
Runtime interfaces → Infrastructure backend
```

Math 提供纯数学符号、签名及代数运算；它不拥有场存储、IO、MPI 或物理模型。Numerics 使用 Math 实现离散与求解，不拥有全局时间循环。

主未知量形式、物理系统、耦合算法、时间推进、空间离散各自独立。不能从 density/pressure 推断 compressible/incompressible、EOS 或默认算法；不以 solver family 重新捆绑这些维度。

## 2. 四轴唯一职责

| 轴 | 唯一权威 | 不应承担 |
|---|---|---|
| WHAT | 方程、约束、显式声明的数学关系 | 选择执行顺序、储存第二份执行公式 |
| HOW | 方程调用、循环、作用域、提交顺序 | 猜测物理模型、自动重排耦合策略 |
| STATE | 符号签名、调用使用的状态版本与存储映射 | 重定义方程、另选求解目标 |
| WHICH | 方程/算子/方法及唯一时间 recipe 的选择 | 更改数学关系、补入未声明算法 |

Equation ID、HOW step ID、注册场符号是不同身份。HOW 的第一个引用必须解析为方程，目标必须解析为可写的注册量；两者不要求同名。STATE 和 WHICH 引用 typed ID，不凭字符串位置猜身份。

下例是设计说明，**不是可直接复制运行的配置语法**。Ca 的量纲应与 D/b 一致：

```text
WHAT:
    E_D: D = Ca*b
    E_a: ddt(a) = diffusion(D,a)
HOW:
    Stage:
        S1: E_D -> D
        S2: E_a -> a
    Commit(a)
STATE:
    S1: b(Stage)
    S2: D(Stage), a(Stage)
WHICH:
    E_D: LocalAffine
    E_a.diffusion: Central2Arithmetic
    Time: classicalRK4
```

示例中的 b(Stage) 必须由真实的阶段输入或发布者提供；仅声明一个名字不产生数据。

### WHAT 与 Math

方程是一般等式，`D=f(b)` 与 `D-f(b)=0` 可以表达同一关系。由 HOW 指定求解哪个目标，再由选定方法判断能否求解；不新增 Define 数学权威或强制区分赋值式方程类别。

Math 检查量纲和形状。符号具有七维量纲向量与张量签名；加减要求兼容，算子按自己的签名传播形状和量纲。合法签名不等于存在离散、导数、线性化或求解实现。

普通显式方法接受其明确支持的 `ddt(target)=RHS` 形式。用户负责规范化 `C*ddt(a)=R`，编译器不自动除以 C、不自动推导一般质量矩阵。若写为 `ddt(a)=R/C`，对应输入版本必须有效，除法必须有定义。C 是另一方程的未知量，不妨碍其已发布版本在当前调用中成为已知输入。

守恒映射如 `q=rho*a` 属于 WHAT 数学关系。STATE 可引用该关系提供派生视图，但不得独立再保存另一份 q/rho 公式。

### HOW

保持精简：单方程目标调用 `E -> a`、整体块调用 `[E1,E2] => [a,b]`、Sequence/Loop/While、根Push与Stage频率。变量Commit保留，物理Commit由Push内部生成。本文不要求新增公开 Update/Solve/Evaluate 指令。一次调用是代数求值、RHS 评价还是隐式求解，由方程、目标和 WHICH 的契约确定。

Loop只重复次数，While通过res(id)引用残差模块；绝对/相对残差及归一化由残差实现解释。嵌套保持树结构，编译器不得通过扁平化改变作用域、停止条件和状态生命周期。

严格保留用户顺序。先读后写不必然非法：读取显式 OldTime/预测版本可以合法；要求本轮尚未产生的新版本必须拒绝。标准 RK 的阶段快照、全部 RHS 就绪后推进等规则仍需检查。HOW 不能通过覆盖阶段输入暗中改变所选时间方法。

### STATE

对外简洁选择版本，对内保留真实生命周期与存储保障：

| 表达 | 含义 |
|---|---|
| a | 当前物理版本，按调用契约解析 |
| a* | 工作版本 |
| a' | 上一时间层/本步入口快照 OldTime |
| a(Stage) | 当前 RK 阶段版本，必须有真实绑定 |
| deltaP | 独立修正量符号，可借用内部 correction workspace |

`a'` 不表示修正量。HOW 已决定目标身份，STATE 只决定输入版本及目标允许的视图；不重复选择另一个输出变量。字段、版本、内存不是三套 physical authority。

纯 Lazy 关系可以按请求版本读取，不能暗中更新其他状态、推进时间或触发隐藏模型执行。Materialized 数学关系通过普通 HOW 方程调用执行，并发布对应版本。更新后依赖失效、阶段结束和物理提交都必须有明确语义。

### WHICH

默认按方程与算子 occurrence 绑定，必要时以 step 作显式覆盖；不能靠同名算子猜选中哪一项。时间方法只保留一份完整 recipe authority，不另设 stage 数或互相冲突的 explicit/implicit 开关。

普通 Cartesian 标量可逐扩散 occurrence 选择现有常系数 Central2 或算术面系数实现。形成工作区和字段端口需求后，编译器把真实算子结果和 halo 归到各调用。Rhie–Chow 的预测 Working 面通量与压力校正的 Physical 发布分开，输运从后者取得同一已发布面结果。参见 [selection.md](selection.md) 的三组源码对照和绑定交付。

选择某方法仅表示用户意图。方法必须实际支持所需算子、场形状、输入版本、边界、网格及并行资源。禁止为了接受组合而静默换方法。

## 3. 控制层和内置模型

内置 C++ typed 声明是主要可读维护入口。方程和模型提供基础数学，SIMPLE/PISO/PIMPLE 等提供 HOW 过程及所需关系；套餐组合这些声明，不能成为第二套运行器。

公式返回 `Equation{id, lhs, rhs}`，以实际符号和参数组装表达式。给 WHICH 或贡献目标需要单独引用的算子保留 occurrence。下面使用单流体数学入口，调用者提供已类型化的 `u`、`p`、`rho`、`nu` 和源表达式。

```cpp
const auto viscous = FormulaExpr::op(Math::Op::Diffusion, {nu, u}, "viscU");
contribution.addEquation(Preset::velocityMomentum("E_U", u, p, rho, viscous));
contribution.appendTerm("E_U", appliedForce);
```

`appendTerm` 只追加到给定方程的 RHS，native `extend` 使用同样的精确引用。`replaceTerm` 指定方程、原 occurrence、预期算子和替代数学，保留外层符号与其他项。SST 使用它替换 `viscU`，替代应力散度保留该 occurrence。型号选择、字段版本、离散和顺序由调用方各自提供。已使用的公式族与数值消费边界见 [what.md](what.md)。

用户选择 kEpsilon，应由模型提供未知量、方程和闭合依赖，算法声明将调用插入明确位置。不能只按一个数值优先级解决所有相互依赖；冲突、循环作用域和所读版本必须明确。用户自定义 HOW 与套餐 HOW 的替换也应显式声明。

内置声明恢复已完成，见 [builtin.md](builtin.md)。外部模板库及展开语言已退役；普通 native 四轴输入保留。不要重复建设模板引擎，也不要为了隐藏数学把全部声明塞进巨型控制类。

## 4. 编译与 provider 边界

三类检查分别给出诊断：

1. 数学合法性：引用、量纲、形状、算子签名。
2. 过程合法性：顺序、作用域、版本可用性、目标写入、stage/commit 契约。
3. 实现可用性：所选数值实现、离散操作、边界、halo、布局和并行能力。

统一 Lowering 索引 HOW 叶节点，解析跨调用的 STATE 引用并校验 WHICH 绑定地址。`NumericalCompiler::compileCall` 消费该叶、选中的方法和只读编译输入，返回 `CompiledEquationCall`。Lowering 合并视图和效果，展开 recipe，并用展开后的树建立父作用域索引。空间 lowering 随后以完整程序所确定的 recipe、算子目录和每次调用已选的入口绑定具体项，最后由 `SolvePlanner` 冻结计划。Runtime Binding 绑定声明的资源，PlanExecutor 执行冻结操作。交付和待验收范围见 [call.md](call.md)。

HOW 生命周期由过程编译统一解释。`IProvider::lowerLifecycle` 及全部生产实现已退役；局部方法不再扫描根 HOW、装饰其他调用或追加物理时间提交。`CompiledEquationCall` 只声明数值输入准备、迭代工作量、局部组前置动作和物理结果发布的操作身份，不携带新控制树。编译器在已有 Step/Loop/Sequence 作用域和显式 Commit 处实现这些要求，按操作身份去重并拒绝 owner 冲突；不创建数学循环或移动方程调用。固定时间 Working predictor 的入口旧值由普通方程区间准备保存一次；迭代入口值由引用它的压力外循环请求，不能在压力内修正循环覆盖旧时间。

三种发布分别处理：普通代数/块的局部输出仍在调用内发布；Working/Correction COPY 与压力修正保持原位置；物理 Commit 发布完整数值结果后，才执行唯一 `time.commit`。显式 recipe 仍生成快照、Ready、全部 RHS 就绪屏障、advance 和 Close。全部物理量发布后独立闭合 Current 刷新及最终普通关系重求，均先于 clock。非积分的 Stage 关系不获得 RK 增量或独立 clock。

时钟操作由编译器声明 `PhysicalTimeCommit` 能力，宿主只绑定原 StateBundle 的 dt/time/step 更新。Eulerian 的旧 `ee.time.commit` 身份已合并为 `time.commit`，其实际 callback 算术及 owner 不变。重复/Stage 作用域内推进与重复 clock 被拒绝；普通静态关系或显式变量 COPY 不因此推进时间。同步显式组保留其终端 Commit/相邻融合组限制；Eulerian 固定拓扑与完整湍流组校验为只读实现能力检查，不能将其放宽成通用求解支持。Explain 从实际计划区分结果发布与物理 clock；本轮未执行 Explain。迁移审阅与生产构建范围见 [how.md](how.md)。

Provider 是待退役的迁移期结构，不是最终架构。最终由四轴编译解释生成操作、资源绑定提供输入、所选数值方法执行数学，PlanExecutor 运行冻结计划；不再保留横跨准入、数学、选择、资源与生命周期的大接口。迁移期间普通方法必须消费完整 AST，不凭模型/字段身份准入；未替代的 fixed kernel 仍保留完整能力匹配。

**整式匹配不能直接删掉。** 当前固定 kernel 的匹配保护了“未实现项不能被悄悄忽略”。只有新路径实际消费了全部方程项、系数、符号和版本，才能退役对应匹配。让 validator 和模型共用公式生成器，本身不证明 runtime 能消费新增项。

`CellExplicit` 使用普通向量 target、严格 `ddt(target)` 左侧和完整加性 RHS。`CompiledCellEquation` 冻结实际 term 索引/权重、梯度 kernel、显式 capacity 常量和数值响应；重复空间/源项按 AST 顺序累加。PrimitiveUpwind1 自输运、Central2 常系数扩散、串行正交网格的算术面变系数应力、实际源 reader 和受支持的 `-grad(scalar)/positiveCapacity` 均进入同一 RHS。预制把常 transport 的 mu/rhoConst 声明为 nu 常量。资源与区间由每次普通 Cell 调用绑定，支持无压力向量、双实例及与普通标量共用 recipe 的 Stage。其他空间格式、一般质量矩阵和多个不同 recipe 仍超出实现范围。

压力过程只读验证消费已编译调用及真实 HOW 作用域，已删除 resolver 中 pressureOperatorRequirementsSatisfied 的第二份动量模板和 additionalContributions 整体拒绝。现有压力计划可以显式加入 Current 动态输入或常量输入、独立 TransientWorkspace 输出的 LocalAffine；其本地求值/发布由原 binder 实现，无额外 clock。普通非积分方法仅核验自己的操作，不能因外围压力操作或时间提交而整体拒绝。写 U/p/phi/压力工作量、Stage/OldTime 附加读取、其他时间组、块求解及未实现边界端口仍具体拒绝；非正交限制按实际未校正的压力求解循环检查，插入无关代数不改变该限制。固定 U/p/rho/phi 布局、压力修正关系和其他后端能力保护继续保留。动量逐项编译见 [momentum.md](momentum.md)，动态反馈与方法退役增量见 [loop.md](loop.md)；未运行测试、未数值验收。

资源布局限制、块结构限制、真实支持的边界限制仍可保留。诊断必须说明缺少的具体能力，而不是仅报告“模型不匹配”。

## 5. 普通算子、融合实现和数学更新

普通路径的目标是 AST → 已选算子实现 → 数值贡献组合。融合路径消费同一数学声明，在自身确实支持的结构内提供优化；两者不应各保存一份物理方程。

融合 kernel 的完整成员、相邻性与单次 RHS 条件只约束选中该实现的调用。普通独立方法不继承这些限制。禁止暗中重排、重复执行融合 RHS，或在不匹配时自动换成另一实现。

Central2/Central4 的可选性需要真实算子、边界闭合、halo 与面通量实现，不能仅添加枚举。暂不为抽象完整性重写全部 CFD kernel。

数学上的系数更新（如 D、mu_t）逐步进入 WHAT/HOW；分配、绑定、halo 准备仍是执行基础设施。壁距、梯度、滤波和限幅各有真实算法，不能冒充纯局部代数。退役 coefficientPrepare 的某部分之前，必须列清其数学输出及所有消费者。

stageConservative SST 的四条局部关系（sink.k、nu.k、nu.omega、sink.omega）由模型唯一 WHAT 声明，通过普通 LocalAffine 执行。HOW 明确 Stage 调用，位置在原剩余 prepare 之后、完整 flow RHS 之前。两个输运 RHS 仍消费原 rho*nu 扩散及 production-sink 数学，不拆共享通量或改质量加权。步末先发布全部物理未知量、刷新剩余闭合，再重求四条关系，最后唯一 TimeCommit；不复制最后一个 Stage 充当最终关系。

Stage SST 在同一 HOW 中先发布独立 mu_t，再用其实际 Stage 视图计算 F1、生产与交叉扩散的已选输出。
`CompiledSstClosure` 按 occurrence 保存已编译数学、参数与输入输出端口。模型的动黏度数组由原 owner 提供，其他工作量由调用持有。
Packed/cache 与独立速度 reader 继续选择各自原 Central2 实现。末阶段物理接受之后，黏度、其余闭合与 LocalAffine 依序以 Current 重求，最后由唯一 TimeCommit 提交。

普通 LocalAffine 可借用原标量 STATE 或物化 TransientWorkspace。workspace 默认只发布内部节点；只有声明 WorkspaceBoundary::NearestInterior 的输出，才在内部最终值计算后执行原最近内部节点延拓。当前仅两条迁出的扩散系数请求此准备，局部 sink 不增加边界处理。该准备是所选 workspace 的串行读取区域契约，不是用户新增 HOW 命令、物理 BC 或 MPI halo，也不是在 ghost 输入上重算数学。空间消费者核对实际 publisher 和准备契约；未准备区域或未发布版本不得读取。

普通 Stage 输入的合法性由实际 publisher、版本及 HOW 顺序确定，不以是否为演化未知量判断。已声明的闭合输出读取绑定到实际 prepare；迁出的三项不再被模型准备列表按名称认领。Explain 消费同一编译计划、系数输入与空间准备契约，不维护另一份数学。

普通输运 `CapacityTransportSharedFluxCentral2` 消费 rho 加权 AST、共享通量和独立边界端口。SST 独立闭合只接入串行单 patch，壁距、限制器和空间梯度按其显式实现获取。Once-step RAS 的整式匹配和原位扫描仍服务其真实消费者。新动量路径按面产生一次定向牵引，普通装配按相反符号使用。MPI 的 canonical face COPY 与残差 SUM 原协议继续适用，新应力尚缺分布式牵引实现。


## 6. 存储、并行与边界

- physical state、clock、equation binding 各有唯一 authority；残差、通量、RK 增量和线性系统属于 solver workspace。
- state/geometry/labels：owner → COPY → replicas。
- 一个共享面只有一个 canonical flux；COPY 后两侧按正负装配，不平均独立 flux。
- residual/source/load/constraint contributions：SUM 到 canonical owner。
- Raw MPI 只存在 infrastructure/backend；上层使用并行语义接口。
- Ghost/ILW 是边界闭合；forcing 按实际方法是源项或预测后修正；DLM/KKT 增加未知量/约束和块代数。它们均不拥有第二套 CFD 时间循环。
- 静止无滑移绝热 Ghost 与关闭 Ghost 的串行单 patch 纯守恒 RK4 由同一阶段计划执行。ConstrainedPolynomial 声明五分量格点读写和 Central2。ViscousCompatibility 声明读取当前布局、按侧发布样本和 Central6。守恒 RHS 接受准备好的邻域，真实 Q 写入通过发布代次触发重新准备。详细数据流和未验收范围见 [ghost-stage.md](ghost-stage.md)。
- 串行单 patch、均匀 Cartesian 两维五分量守恒流可将外侧静止 `slipWall + Linear` 绑定为半控制体。壁边 `ρ、ρU_t、ρE` 随同一时间 recipe 更新，法向动量的强残差由墙面约束平衡。第一内面共享同一个数值通量，沿壁切向面积和节点体积各取半。几何壁面槽保存压力和法向黏性牵引，质量、切向牵引和总能量通量为零。边界阶段准备奇偶延拓，EOS 恢复壁状态。支持 StateWENO5 及可选 Central2，历史几何滑移缺口、原开放路径回归和固定 Ghost 圆柱 0–7 s 证据见 [滑移闭合核验](ghost-slip-closure.md)。
- 固定网格、串行单 patch 的 Ghost 对流在 `FlowOperations::bindState` 用已完成的单元标记及已编译的 WENO/TENO 模板构造 `PatchWorkspace::facePlan`。面操作码按原方向遍历区分 owner 跳过、置零、高阶、Ghost 闭合模板、相邻态和流体侧线性支撑。边界管线完成本阶段 Q 后执行同一通量核。普通非浸入路径直接使用原高阶遍历，其他 IBM 布局继续按实际邻域判定。 [调用链与同方法验证](ghost-face-plan.md)
- 普通外边界从已注册的 `solvers/numerics.yaml` 读取 `boundaryReconstruction`，缺省 Linear。Ghost 在 `models/IBM.yaml` 的 `IBM` 块独立选择同名键，按壁面条件接受 ConstrainedPolynomial、ViscousCompatibility、SlipReflection 或 EulerILW。闭合高阶模板使用选定的对流通量，拒绝额外的近壁通量。算例 reader 和 writer 共用方法名规则，编译保存的是类型化选择和实际通量，阶段管线及 Explain 均消费冻结结果。各算法继续持有各自的几何支撑和数学约束。 [输入与源码入口](boundary-io.md)
- 普通外边界方法可按 patch 覆盖。逐场约束拟合显式命名 ConstrainedTaylor。PDE ILW 按完整 RHS 接入一维常系数节点对流/扩散及温度、纯黏性速度边界。无黏无源的平面 Euler 对称壁面与 IBM EulerILW 共用法向动量的压力导数公式。命名场在阶段准备中写实际节点与 ghost，packed 仍由既有边界管线发布。一般特征入流和完整黏性时间相容递推仍待实现。 [边界能力与数据流](boundary-laws.md)
- 不改变既有边界公式、近壁阶数或壁面物理来掩盖架构问题。IBM 壁面验收遵守现有 no-slip 要求。

## 7. IO、GUI 与 Explain

GUI 表达用户选择；IO 读取已注册设置，不据文件存在自动启用模块。solver 文件直接位于 solvers/，models、fields、mesh 使用自己的 object 目录；每个目录一份 registry，母键与子文件身份严格一致，禁止路径逃逸和第二份 authority。

EOS、thermo、transport 属于 models；能量输运方程和热物性关系不同。不能从 formulation 或套餐偷偷选择 PerfectGas。可选模型 block absent 为禁用，present 默认启用，enabled:false 不进入执行路径。

原生 `thermoDynamics` 的启用开关只进入热物性契约。独立温度输运读取自己的模型声明。固定绝热 Ghost 通过场上已绑定的 `FluidStateModel` 读取供体压力并重建守恒能量。Euler Ghost 的特征重构从同一个模型取得比热比，IBM 运行配置不再另存该参数。

Explain 从同一份 authoritative description 和实际 compiled plan 输出：全局流、活动方程、耦合/约束、时间方法、每项离散、边界/并行语义；同时显示调用引用、读取版本、默认/覆盖来源、真实实现限制。禁止一份展示 DSL 配另一份独立执行数学。

## 8. 当前实现与剩余距离

截至本次源码/报告审阅：

| 内容 | 状态与边界 |
|---|---|
| Math/WHAT AST、签名、方程目标引用 | 已有基础；不等于任意 PDE 可解 |
| HOW 树、统一 lowering、typed STATE/WHICH 引用 | 已有实现；方法仍有真实能力限制 |
| 普通代数调用与部分 Stage 系数链 | 已有基础；不能泛称所有 materialized producer 已支持 |
| Step/Stage 作用域及融合 owner 单次 RHS | 已实现迁移；最新修改未数值验收 |
| 内置 typed 声明 | 已恢复；声明来源变化不增加求解能力 |
| 普通 scalar/vector 表达式路径 | 已有；版本、源回调、布局、边界和并行范围有限 |
| 通用隐式/非线性/多步/任意块 | 未完成；已有线性块能力不代表全部支持 |
| 模型无关 provider | 普通 LocalAffine→物化系数→输运已接入一个真实 SST 切片；其余 RAS 整式、SST 非局部系数和边界端口仍专用 |

关键证据：SF_builtinProviders.cpp 的 TurbulenceTransport 用共享 transportMathematics 保护未迁移 once-step 内核；SF_scalarMethod.cpp 的容量加权输运已不含 SST helper/配对，非局部数学和签名校验属于独立 SSTCentral2。四条局部系数已退出 prepare 数学与专属输出集合，完整 AST 由 LocalAffine 执行；F1 等剩余输出保留原 prepare，空间准备见 closure.md，不能宣称整套湍流已通用化。

近期顺序：三条主要应用装配、HOW 生命周期与恒密度压力动量逐项编译已在限定范围接通；继续处理其余具体方法的固定数学准入与全部 AST 消费，迁出剩余 provider 编译/绑定职责，再删除 registry/resolver/catalog 和旧接口。数值验收由用户指定算例；mixture、IBM production KKT 和一般隐式分别后置。

## 普通方程残差与时间recipe（2026-11-06）

CellExplicit是普通cell空间方法，不再绑定Euler时间身份。显式frequency:Stage声明同一WHAT进入现有
ForwardEuler/SSPRK3/classicalRK4 participant；Step及原压力预测保持Euler关系；新增partitionedFixedEuler时压力仍按t_old采样，普通scalar按t_new迭代。CellEquation::evaluate
产生完整不含dt的RHS，梯度、源项及几何归一化均在其中；Step Euler和StageGroup使用同一空间入口。
scalar/cell共用小型recipe组合函数；StageGroup保持全snapshot、全prepare、全RHS屏障、全advance、最终发布及唯一clock。
LocalAffine Stage关系按HOW显式执行，不获得积分权。每occurrence拥有真实OldTime/Stage/RHS，Physical不被Stage覆盖。

Stage空间读取使用实际版本的prepareSpatial与stageTime；原cell/nodal边界差异保留。补齐cell的boundaries
资源声明，修复被公共需求整理清掉boundaryRequired的接线；该修复和RHS合并的浮点结合变化需数值验收。
RhieChow不得借RK participant的阶段系数伪造Euler响应，压力固定时间工作量、面资源及COPY/SUM仍独立。
旧方法名CellExplicitEuler明确报退役错误，输入需显式迁移，无fallback。

普通Step与Stage混用、普通vector固定终点迭代、多版本任意空间输入、分布式Stage与任意packed切片仍有限制。
这不是压力/IBM/湍流RK能力扩展。生产构建成功，未运行测试/数值验收；完整映射、浮点变化和候选见
[time.md](time.md)及test/time/；普通scalar固定时间接线见[iterate.md](iterate.md)，两轮均待用户指定数值验收。

## 普通固定时间迭代（2026-11-06）

用户明确选择完整recipe `partitionedFixedEuler`，不从Loop推断时间数学。普通标量的
`FixedPointCentral2`/`FixedPointVolumeFluxUpwind1`复用原ScalarOperations与RHS：
`candidate=a_old+dt*R(a_iter,t_new)`，`a_next=a_iter+omega*(candidate-a_iter)`，omega 为用户指定的有限松弛系数。
HOW显式Step调用与Loop决定顺序；每个物理区间共用一次dt准备、入口OldTime及最终接受，唯一TimeCommit。
普通ForwardEuler Step的重复推进禁令保持；原Stage FE/SSPRK3/RK4不改成固定点方法。

压力是该区间/快照机制的客户端：CellEquationExecution持有U_old和迭代U采样，PressureOperators
借用而不再注入base指针；保留p/phi采样、矩阵/reference、修正、松弛与压力收敛。
原压力在t_old准备/评价，普通标量在t_new评价并借该轮发布的校正phi；这是用户批准的分区关系，
不是完整耦合backwardEuler。RHS、cell/nodal边界、dt/rho响应、canonical COPY/SUM没有新增算法。

固定标量按 HOW 调用次数更新，支持固定次数或用户选择的残差控制。
DiscreteEquation 缺陷为 `a-a_old-dt*R(a,t_new)`，StateChange 采样迭代增量；HOW 选择具体判据及组合。
残差通过原OpRegistry采样，由独立ResidualEvaluation评价，支持既有绝对/相对/归一化设置；max退出默认失败，
显式failOnMaximum:false才接受未收敛退出。恒密度压力默认双判据与普通res共用残差模块，可用While及平面组合判据；保守压力/Eulerian旧信号仍保留。
默认HOW contribution可携带残差和明确scope placement；只在默认声明组合阶段安放，authored HOW不重排。

固定标量限单patch串行、独立named或明确借用的标量owner及既有Central2/Upwind1能力；显式算术面occurrence可读已发布变系数。
Current读取实际视图；OldTime限真实入口快照的局部读取，未实现终点OldTime stencil明确拒绝。
Working保持原已发布Current端口限制，不能把t_old空间准备冒充终点能力；未发布phi/过期区间运行时拒绝。
生产链、native示例、各owner、删除及未验证范围见[iterate.md](iterate.md)，候选test/iterate/均未运行。
本轮未扩展普通vector fixed-point、压力RK、RAS/IBM/Eulerian、一般质量矩阵或通用隐式求解。

## 首个模型完整普通执行迁移：独立热输运（2026-11-07）

模型contributeThermal只贡献原ddt(T)+div(U,T)=diffusion(D,T)、字段初边值与默认四轴；
普通ScalarMetricUpwindCentral2按实际AST/operator occurrence编译，复用ScalarOperations与共同FE StageGroup。
它保留原metric上风/扩散、集合BC/ILW、显式bounds及前后顺序，未把几何离散换成Cartesian。
热物理数组由普通字段binder唯一持有；不再创建MultiPhaseModel热宿主、ThermalOperations或专用服务端口。
旧ThermalEulerTransport明确退役，无兼容别名；D与对流仅来自WHAT，数值参数不存重复数学。

速度由STATE明确Current/所支持视图读取：原flow借真实thermodynamic U producer，named vector借自己的边界端口，
不要求固定五变量速度身份。没有对流的热扩散无需EOS、压力或phi；独立热不反馈EOS T/rhoE。
模型初边值ScalarFieldInput、编译集合边界选项及无分配ScalarArrayView围绕真实binder/kernel复用，
不新增registry、宿主、clock或Lowering/PlanExecutor模型分支。完整authored HOW不自动插入热调用。
原方法目前仅FE、serial单patch；不扩热RK/固定点/MPI/任意metric系数或cell边界能力。

全部保留功能的源码去向、native/typed界限、删除与构建记录见[model.md](model.md)，
全模型生产接入清单及待迁移顺序见[models.md](models.md)。模型注册与可求解分开判断，
JANAF/Sutherland选择身份、局部EOS类、KKT底层或Lagrangian接口不等于完整生产算法。
本轮源码与生产构建完成；test/model/只是待用户指定的输入，未运行测试、未数值验收。

### 公共快照与模型公式入口（2026-11-07）

StageGroup 继续在所有 snapshot 完成后发布 OldTime。公开旧值在本区间不得由 prepare/边界/bounds 改写。
metric FE 保留原准备后更新基值，但使用原 ScalarOperations 实例的独立 updateBase_；old_ 只在区间入口保存。
普通/capacity/cell/fixed-time 的原快照与全 RHS 屏障保持。这个修复可能改变原先误读准备后 OldTime 的消费者，
热自身更新仍用原 BC/ILW/bounds 后基值；未数值验收，不能声称逐位保持。

ScalarMethod 只保存有限 ScalarImplementation，替代 form 和连续 bool 配置；原十个用户方法名、实际算子、
版本/边界与时间限制保留。metric/固定点选项分别解析为现有 typed 值；完整数学仍只经一个普通编译入口。

控制层 ModelLoader::modelDeclarations 提供实际活动模型的 typed contributions，native 元数据与 inspection
组装共用此函数。native 先 decode 启用状态/参数，再收集 contribution.states 的真实签名并解析用户公式。
不按模型字段字符串补注册，不创建物理数组。原 extend 可在模型方程 RHS 添加局部源，最终 AST 仍由原编译链执行；
重复 equation/STATE、冲突签名和缺资源继续拒绝。完整 authored HOW 不自动加模型调用，replace/disable 修改仍未实现。
模型贡献尚未声明的 phase/插件符号、任意版本/MPI 不因签名入口收口而自动支持。
详见 [snapshot.md](snapshot.md)：生产构建完成，未运行配置、测试或 Explain；下一轮只评估而未实施完整 RAS 迁移。

## 9. 后续双数学入口

未来 Equation Input 与 Variational Input 汇入同一 WHAT。独立变分前端处理 Action、FreeEnergy、Dissipation、Constraint 及各自规则，生成方程/关系，不重新建立求解器。约束语义复用已有 WHAT/STATE。

KKT 是一类约束数值求解方法；离散约束投影不等同 Hamilton 时间作用量。变分前端不自动生成所有 VOF/Level-set/湍流算法。该方向待现有模块接入与四轴执行能力收口后推进，目前不是已实现能力。

## 10. 验收与历史

默认不运行测试、回归、诊断或架构检查脚本，由用户指定算例。构建与数值验收分开；构建成功不证明方程组合正确。授权的实验全部放 test/，逐例报告实际数学、配置、时间、边界、并行和输出。不得覆盖历史基线。

下一步工作见 [problem20261020.md](problem20261020.md) 和 [provider-plan.md](provider-plan.md)。历史实现与验证范围见 [lowering.md](lowering.md)、[scopes.md](scopes.md)、[stages.md](stages.md)、[builtin.md](builtin.md)；[templates.md](templates.md) 是已退役外部模板路线的历史记录。

独立闭合调用占据原 Ready 后、普通局部关系前的位置；最终刷新占据全部 physical publication 后的位置。它通过既有 stageLocal 计划语义执行，不寄生于任何输运参与者，不增加 snapshot/RK advance/TimeCommit。旧 SSTStageTransport/provider 与输运自动附加闭合已退役；详见 prepare.md。

## Provider 退役第一阶段：conservative 输入

FlowOperations/ConservativeRHS 不再保存或读取 SolverConfig。公共边界、Ghost 重构和界面通量策略已移至 CompiledNumericalSystem.boundary。conservative 只保存 IBM 近壁通量选择、分子兼容参数及来源，以及实际绑定的守恒压力修正参数。对流 gamma 来自绑定 FluidStateModel 的能力。T、mu、导热率继续来自模型、缓存和已选输运资源。单区与多区的 halo 宽度覆盖已编译的空间与边界需求。时间与步长仍由已编译配方和策略决定。

守恒边界由 Applicator/Pipeline 求值，恒密度 U,p 通过实际绑定的 cell 端口准备。PressureNumericalConfig 不复制边界值。原始迁移记录见 [authority.md](authority.md)，当前调度与校正输入见[压力阶段投影](pressure-rk-20261220.md)。

## Provider 退役第二阶段：资源装配与操作绑定

conservative 的应用入口不再查询 flow.conservative：由冻结 compiledProgram.stateViews 及 producer 依赖查询所需 conservative backing/分量，借用 Field 原 packed Q。withSingleFieldResources 构造或借用 EOS、模型、边界和字段端口，并在 owner 存活期交给公共 executeEquations；它不绑定操作或拥有时间驱动。独立普通字段也交给同一公共入口。单/多 patch 的重复 runConservative 入口已删除，拓扑特有资源准备保留。

bindSingleFluidOperations 仅在计划请求 FlowStepPrepare/PressurePrepare 时创建对应操作 workspace。FlowOperations 保留实际请求的非时间组操作，snapshot/prepare/RHS/advance/publication 由同一 StageGroup 绑定；不再按 provider 家族集合取得操作。数值实现身份仍随冻结 binding 校验，PlanExecutor 不重新选择算法。新增已有资源能力的普通方程只贡献数学与四轴选择，不修改应用家族判断。

冲突按实际操作与 scope 检查：同一 StageLoop 的不同 temporal owner 不可重叠写同一 storage slice，不可重复 RHS/advance 或发布同一 stage 资源；顺序数学更新仍由原别名/版本/失效契约判断，不一律禁止多写者。packed 路径的物理 clock commit 不可重复或位于重复/stage scope。完整操作覆盖、OpRegistry 重复绑定拒绝及计划 owner 核验保留。

恒密度压力的 U/p、rhoConst、预测/修正及持久面通量已由实际方法/资源需求接入同一应用装配边界，详见下节。Eulerian 的 phase/old-time/shared-pressure 资源也已按冻结契约装配，数值 workspace 仍为独立实现，见本节末尾。压力资源与 packed/phase 的布局、发布、通量和 clock 组合能力仍未实现时明确拒绝；不对 conservative＋普通方程/独立闭合施加家族互斥。multi-patch 普通字段/闭合资源端口仍未实现。

已有独立 SST 闭合、四条局部关系、NearestInterior 延拓和 Stage/Current 最终刷新顺序不变；本轮只完成源码装配并构建，不运行测试或数值验收。实际资源矩阵、剩余分派与增量见 [assembly.md](assembly.md)。后续继续迁移其他装配边界，再逐方法迁出 provider 编译/绑定，最终删除 IProvider/registry/resolver/catalog；不维持长期新旧双轨。

## Provider 退役第三阶段：恒密度单流体压力资源

requiredPressureInputs 查询实际 PressureCorrection、已编译 cell response 和 face prediction，返回已有冻结 PressureNumericalConfig 的引用；核验 U[3]/velocity、独立 p[1]/pressure、正 rhoConst、deltaP Correction 与 canonical pressureFaceFlux views，以及完整预测/修正/发布/clock 操作组。不因 U/p 同名字段、PressurePrepare 单个 OpId 或未消费的数值默认值而启用算法。该查询放在已有 built-in numerical selection 实现中，不新增 IR、selector 或资源中心。

executeSingle、withSingleFieldResources、Environment 和 inspection 不再按 flow.pressure-operators 选择压力存储或布局。网格先提供几何，单场装配一次建立三分量速度 backing 与独立 p；原先随后会被 resize 清除的五变量/PerfectGas 初始化不再执行。Field 的 resize 原本即清零全部分量；原速度初值、p 默认填充值和逐 set 初值覆盖仍在原位置进行。默认 p 填充值沿用已解析参考值，运行中的参考 cell/value 是另一职责，不合并为初值或数学约束的第二份来源。

预测 Working、candidate 与响应由显式引用的 CellEquationExecution 实例持有，PressureOperators 仅借用；Correction、矩阵/线性求解、p/phi迭代采样及压力判据仍归压力数值对象；U旧时间与迭代快照归普通方程实例；持久 corrected face flux 已由独立 FaceFluxExecution 持有并借给压力客户端；恒密度路径不再创建无消费者的 conservative Applicator/Pipeline，也不读取 conservative ILW 数值输入。Environment 的单 source zone/单 patch-per-rank 限制仍消费实际资源契约，empty-dimension 几何标签来自应用边界输入；实际数值边界只从已绑定字段端口消费。未新增多 patch/MPI 能力。

压力 binder 由完整 Program 的方法/资源契约构造 PressureOperators；conservative pressure corrector 保留独立 legacy 窄输入。OpId/provider 标签仍验证冻结实现身份，不再决定应用 family。压力与 conservative/phase 组合的拒绝检查实际布局/发布需求；Rhie-Chow 必须具有真实 canonical face view 和对应操作 owner，不能以 provider 已注册作为充分条件。唯一 TimeCommit 检查也覆盖本切片，原 alias-aware/Working/Correction/发布检查保留。

固定符号 U/p/rho/phi/deltaP、pressureOperatorRequirementsSatisfied 的完整数学保护、原边界、松弛、非正交能力与既有时序保持。未实现任意变量重命名、任意动量方程、任意普通字段耦合或 KKT/phase 组合。Explain 只读取实际契约，绑定成功仍需 runtime 核验；本轮未执行 Explain。源码/构建及增量见 [pressure.md](pressure.md)，未运行测试、未数值验收。

后续进入逐方法迁出 provider 编译/绑定 → 删除 registry/resolver/catalog 和旧接口；phase 资源与输入的后续收口见下节。Provider 尚未全部退役。

## Phase 资源与执行输入收口

requiredPhaseInputs 从实际 CompiledEulerianAssemblyContract 的 phase slot/name、reference closure 和关系组确定相布局，核验 STATE 主状态/primitive alias、共享压力、pressureCorrection、canonical volume/mass flux workspace 与操作绑定。配置存在或 provider 标签不启用资源。execution、inspection、multiPatch 和 validator 已删除 flow.eulerian-pressure 身份分派；与 conservative/恒密度布局的未实现组合继续按实际资源/发布/clock 契约拒绝。

withPhaseResources 持有 PhaseSystem、Turbulence::EquationSystem、PhaseSourceRegistry、PhaseBoundaryApplicator、runtime 和输出 callbacks。源对象只在装配阶段从 typed 参数创建，并与每相实际数学 source extension 对齐，不在数值 cell loop 再判断 enable。输出前核验真实 phase 顺序/reference 与模型分组，保留 initialPressure/referencePressure 的原相等检查及阈值：参考压力修正行设 deltaP=0，随后在当前共享压力上累加修正，不能在本轮擅自解除这项初始压力锚定。

独立 runPhasePlan 借用上述资源，创建数值 owner EulerianStepper、注册原数组/workspace view、绑定服务，再调用原公共 flowLoop；不要求 phase 使用 SingleFluidStepper。Stepper 持有 old-time/outer/flux/矩阵 workspace 与操作 registry，只借用模型和边界，不保存 SolverConfig。输出模型数组由应用保证存活，summary 由数值 owner 保证存活；原归约顺序保留。

新增的窄 PhaseNumericalConfig 只有实际消费的 momentum/pressure relaxation、reference、四类 linear 配置和 shared-pressure BC，由已有 selectNumerics 解析并冻结。方程装配只读该值；dt/CFL/phase transport 已有 compiled 值继续唯一，raw/compiled dt 相等断言删除。模型参数归实际模型对象，动态相状态不冻结成常数。没有将整个 SolverConfig/PressureCorrectionConfig 搬到新对象。

N-1 alpha、每相 mass/momentum/enthalpy 主状态、primitive caches、old-time、interphase/source/湍流准备频率、压力修正发布、paired canonical flux 与最终 commit 均沿用原实现。Workspace 目标可以不注册物理 STATE；packed backing 查询已按这项既有契约区分 numerical workspace，未知物理符号仍拒绝。完整数学匹配和 scope/alias 检查保留；phase 物理发布与统一 TimeCommit 分开，callback 仍更新同一个 StateBundle。没有开放任意 phase/普通字段/IBM 或 multi-local-patch 组合。

Explain 显示同一资源需求、窄输入与仍有限的实现能力，不宣称实际绑定已完成。本轮生产构建成功，未运行测试、算例、诊断或数值验收，见 [phase.md](phase.md)。三条主要应用身份分派已在限定范围收口，provider 方法编译、完整数学匹配、冻结操作标签与部分专用 binder 仍有真实消费者，尚未全部退役。


## 四轴动态反馈切片（2026-11-01）

结构完成，随后两组明确获授权的串行闭环及限定指标/trace 对照已完成，见 loop.md；不代表任意组合或 MPI 验收。实际链为 native typed WHAT/HOW/STATE/WHICH → Lowering → 已选数值函数 → 编译资源 → 原 binder/PlanExecutor → 原 RHS。`LocalAffine`、`ConservativeResidual` 及恒密度压力方法已退出 IProvider/ProviderRegistry；按 WHICH 的精确方法身份直接编译，不从模型名称选择实现。已迁移操作按方法/过程实际声明的 operation/owner 冻结，不依赖旧 ProviderCatalog 的模型准入。未迁移消费者才走旧 registry/catalog 验证；不是编译失败后回退。

HOW 的 recipe scope 依据所选实现返回的 temporalResidual 分类，不能仅因 WHAT 有 ddt 就把固定时间压力 predictor 包进 RK。共同阶段仍由原 recipe、一次融合 RHS、Ready/RhsReady/advance/Close 屏障生成，普通关系按明确 Stage/Step 位置求值；相邻融合成员限制不变。统一时间计划在编译后与实际 StageGroup 绑定时均校验。

`component(vector,index)` 与三标量 `vector(x,y,z)` 使用同一 Math 签名和 AST 求值。LocalAffine 可借用真实三分量输入，以独立标量 workspace 为输出。Current reader 借用原物理数组与 generation；materialized workspace 在本步显式发布后可读，Current 依赖写入即失效，不能隐式刷新。Stage/OldTime 继续读取真实阶段/q0，并受原 epoch 约束；没有用 Current 数组代替它们。halo、命名 snapshot、perIteration 与未经实现的 Frozen/Lagged 端口仍明确拒绝。

`source.field` 编译 RHS 的唯一 source(expr)，冻结输入版本和纯局部计算，并在启动时绑定 reader。密度动量使用力密度、能量使用功率密度，直接累加原 Residual.source；恒密度动量使用加速度，保留原 dt 权重，不补除 rho。HOW 负责显式计算其输入 workspace；源读取不触发模型 correct/prepare。新增同数值形式的关系改名不要求新增 provider 或 application 分支。局部源内部算子当前不可独立替换，显式选择未实现的内部实现会被拒绝。

密度路径仍固定五变量 rho/rhoU/rhoE 与原可用 EOS/边界/空间方法；恒密度压力仍固定 U/p/rho/phi/deltaP、PrimitiveUpwind1/Central2、rhoConst 和持久 Rhie-Chow 通量。压力动量按项消费；压力修正/速度/压力/通量/松弛等剩余固定 kernel 以结构及扩展规则检查保护，不将新公式只打印后忽略。源项可重复显式相加；重复对流/扩散在融合方法尚无累加实现时拒绝。

两条真实数据流、准备输入和未验证范围见 [loop.md](loop.md)。普通关系/反馈绑定当前限串行单 patch；密度 field source 需要实际 synchronous stage group，旧 unsplit fused executor 未提供其 reader 端口时拒绝；不宣称压力可耦合任意时间输运。once-step RAS、Eulerian、IBM、Level-set、mixture、普通显式输运/线性块等仍有旧 provider 消费者，后续按实际数值方法迁移。旧四条 SST 关系、独立非局部闭合、NearestInterior 延拓和最终重求顺序没有重做。生产构建与数值结果分别记录。获授权的 uniform RK4/source 与 PISO/damping 四配置已到1 s/10 s，解析/预算/过程及有限通量一致性指标通过；历史压力 MPI 阈值与 Level-set 参考问题仍保留。


授权验收补齐了 native reader 的一个真实缺口：STATE 已显式选择或读取的 builtin unknown，其签名现在可进入同一公式符号表，不要求为 rhoU 等 packed 分量伪造 fields 数组。只借用 BuiltinStateCatalog 的元数据，不创建存储或默认 EOS，不新增名字分支。压力 traceState 为环境开关控制的只读快照，宿主传入原 step/time；不更新数学、clock 或同步。数值证据与范围见 loop.md；四配置之外未运行回归。

## PressureMomentum 声明化与向量数值执行（2026-11-04）

`PressureMomentum` 仅作为内置声明来源；原专用 lowerPressureMomentum、CompiledPressureMomentum 和 assembleMomentum/solveMomentum 已退役。控制层内置压力模板选择 CellExplicit（旧轮名称CellExplicitEuler已退役），并保留显式目标/occurrence 引用；原 ConservativePressureMomentum 的未迁移固定守恒 kernel 继续保护。SIMPLE/PIMPLE 的固定基值/松弛/收敛仍为实际压力方法能力，不能用循环内多次完整 Euler 推进替代。共同 cell 区间准备合并实际 dt 需求；压力 correction/FixedTimeRelaxation 只声明专门准备与固定时间工作量。结果接受由各真实调用需求产生，过程编译器只生成一个 TimeCommit，没有局部主循环。

RhieChow::construct 接受明确速度、压力、梯度、响应和面几何，独立完成原 predict 公式的面遍历；cell-closure 轮把几何绑定、数组 lifetime、canonical COPY 和发布接到独立 FaceFluxExecution，压力只借同一面数组；predict/correct 算法未替换。完整变更、分层组合矩阵、残留核心绑定职责、构建与未数值验收说明见 [equation.md](equation.md)。本轮未运行测试、Explain 或架构脚本。

## 方程实例与压力客户端（2026-11-05）

普通 Cell 向量经编译字段端口和 `bindSingleFluidOperations → bindCell` 进入每次 occurrence 的 `CellEquationExecution`。`CompiledCellEquation` 存于对应的 `CompiledEquationCall`，空间 lowering 完成后冻结。候选值、Working 和响应工作区依 occurrence 建立，压力 WHICH 用 `response` 引用具体预测调用。独立向量只申请自身需要的资源。

Cell与原scalar共享普通字段资源、读版本与occurrence lookup、Step dt需求、Working变量接受及唯一clock；保留cell几何加权边界和nodal reflection的真实数值差异。梯度按实际项消费并在写目标前完整采样，不再强制作为压力私有potential更新。Standalone RhieChow面资源已在后续cell-closure轮接通；cell Step与recipe Stage任意混用仍拒绝；普通cell/scalar共同Stage及有限scalar固定时间迭代分别接通，后者不进入Stage。SST/IBM/Eulerian等其余固定内核能力不扩大。源码/构建与未数值验收边界、逐项owner和API变化见 [cell.md](cell.md)，候选在test/cell/。

## 面资源与普通机制收口（2026-11-05）

FaceFluxExecution消费实际CompiledEquationCall.faceFlux及WHICH显式引用的cell响应。独立预测与压力校正
共享同一面资源owner；预测只发布Working phi*，校正过程才可发布Physical phi。PressureOperators不再拥有
面数组/发布代次、面预测叶或重复重构，只保留压力矩阵/reference、校正、p/phi迭代采样及压力专用数学。原边界、响应、
RhieChow公式、canonical COPY及唯一clock的设计不变；mask的metadata COPY移至面资源绑定阶段。

普通scalar/cell/面调用共用EquationInterval，普通Current/Working布局检查通过equationField，Block也共用
occurrence端口唯一性/弱生命周期。空间贡献标记callOccurrence，避免同方程不同调用的选择信息混用；
不重写nodal/cell边界或RK/capacity更新内核。Native scalar/face derived元数据可声明实际数值面输出，
没有初值/边界、不选择算法；geometry-only装配不要求它预先拥有物理数组。压力默认和authored流程
仍进入同一编译/绑定链，完整任意native packed压力资源映射尚未实现。范围、增量、生产构建与未测试说明
见[cell-closure.md](cell-closure.md)。不代表provider全部退役或新的湍流/IBM/多相组合可运行。
- Ghost 的局部准备操作由壁面模块声明。执行管线和 Explain 读取同一有序步骤表。热物性由 models 独立选择，守恒场按统一的冷启动或重启规则绑定；固定绝热壁面使用所绑定流场提供的热力学能力。

### 2026-12-14 显式标量高阶扩散

单块串行、一维均匀 Cartesian、扩散系数为正常数的纯标量扩散方程可在 WHICH 选
`ScalarDiffusionCentral6`。两端显式配置 ILW7（网格 NG≥4）或 ILW9（NG≥5）。
SF_scalarMethod 从完整 RHS 核对边界相容方程，SF_scalarBinding 准备各 stage 的边界和时间步限制，
SF_formulaCentral6 只读半径 3 的 stage 值。共享执行后端沿用历史注册名
`equation.scalar-central2`，具体算子看 WHICH 与 `scalar.central6.diffusion`。
原 Central2 路径不变。已验收范围见[标量收敛对照](../test/validation1214/README.md)。

### 2026-12-15 对称平面上的变系数标量扩散

单块串行均匀 Cartesian 网格可在 WHICH 选 `ScalarDiffusionCentral6Even`，
WHAT 为 `ddt(q)=diffusion(D,q)`。D 可为正常数或已发布的正标量场，沿用声明的读取版本。
各活动轴至少四个节点，NG≥3，外边界选择 Linear，所有活动面为 symmetry。
方法显式要求 q 和 D 关于每个对称面均可光滑偶延拓。不能把一般零梯度数据当作这个条件。
SF_scalarBinding 在轴向读取时反射物理下标，不修改系数场；SF_formulaCentral6 对距离
1、2、3 的节点对分别以 270、−27、2 除以 180h² 加权，乘两端 D 的算术平均与 q 的差。
等价于 [L(Dq)+D L(q)−q L(D)]/2，其中 L 是六阶中心 Laplacian。
该恒等式在连续极限给出 div(D grad q)。对称端点用半权积分。
各 stage 在 RHS 前检查 D 的正值及最大值，同一时间步约束使用各轴 136 Dmax/(45h²) 之和。
[二维空间验收](../test/validation1215/README.md) 未覆盖 MPI、三维或非对称边界。

### 2026-12-15 多维常系数标量 ILW

`ScalarDiffusionCentral6` 现可在串行单块均匀 Cartesian 网格上绑定多个活动轴。
WHAT 仍为 ddt(q)=diffusion(D,q)，D 为正常数。沿用本节多项式路径时，每个活动面都需 ILW7 或 ILW9，
网格与样本要求沿用一维契约。各面可选空间均匀 fixedValue、zeroGradient 或 symmetry。
多维热通量、非均匀定值、变系数 ILW 不在本节多项式路径内。另选 [DiffusionParity](diffusion-parity-20261221.md) 可处理常热流。

SF_scalarBinding 的每次 stage 在轴向重构前先发布定值，并核对相交定值面的相容性。
对定值面，g'(t)=D(q_nn+Δ_t g)，均匀迹使 Δ_t g=0。零梯度面由热方程和
法向导数为零递推出高阶奇数法向导数为零，采用偶延拓，壁面值参与推进。
相交面含定值时定值约束优先，纯零梯度交点沿各轴分别延拓。Central6 只读轴向邻点，
无需对角 ghost。此契约不适用于含交叉导数的黏性应力。原一维路径保留。

### 2026-12-15 守恒 NS 六阶黏性面通量

在已有守恒动量和能量扩散项上选择 `diffusion.default: CENTRAL6`，或在
terms 模式选择 `terms.diffusion: central6Explicit`。两种写法互斥。时间配方与物性仍独立。
SF_fusedSpatial 绑定 diffusion.central6，SF_compressible 进入 laplacianDispatch，
SF_laplacian 读取当前阶段状态与输运系数，SF_viscousCentral6 只计算单位面积通量。
Newtonian::stress 负责本构，应力功取端点平均速度与牵引的点积，热通量用端点导热系数平均。
沿方向 n 跨距 s=1,2,3 的每一对以法向割线及两端的横向中心导数构造梯度。
每个面累加跨过该面的 s 对贡献，分别乘 (1.5,−0.6,0.1) 中对应的权重再除以 s。
相邻面作差消去重叠对，在光滑均匀网格内点消去二阶和四阶误差。
面面积投影、方向残差槽、边界发布、RK 时钟与物理状态归属沿用原链路。
显式扩散 CFL 的方向系数按跨距权重绝对值上界取 2(1.5+0.6/4+0.1/9)。

当前范围是串行单块、正向均匀 Cartesian 轴、至少三层已准备好的幽灵节点，
包括交叉导数读取的边棱。外边界重构精度另计。ConstrainedPolynomial 仍要求 Central2。
[无浸入高阶黏性验证及原圆柱回归](../test/ns1215/README.md) 的结论限于当时的壁面算法。

## 二维面模板与几何分侧

[绑定入口](../src/solver/algorithm/SF_flowOperations.cpp) 取已编译的对流和扩散方法。[对流偏移](../src/solver/discretization/convection/SF_facePlan.h) 和 [Central6 节点对](../src/solver/discretization/diffusion/SF_viscousCentral6.h) 各自提供读点。[面支撑](../src/solver/discretization/structured/SF_boundarySupport.h) 去重，按最外读取位置计算 halo 深度，建立 patch 共用的偏移索引。每个跨壁侧只存实际读点的槽号，替代固定 42 槽。几何只处理读点到目标点的可见性。物理 Q、面计划和残差仍归原对象，阶段时序、共享面 COPY 和 GlobalDof SUM 不变。

StateWENO3/5/7、TENO5 和 FDWENO5 已与 Central6 共用分侧支撑。FDWENO5 先取齐本侧状态，再计算本侧特征、波速和分裂通量。EulerILW 独有的滑移条件及出射特征尚无等价替代，保留原执行入口及三维拟合。

## 静止无滑移 Ghost 的 1～5 阶局部闭合

**WHAT 与 STATE**　`stationaryNoSlipAdiabatic` 保留绝热简写。独立选择 stationaryNoSlip 时必须指定温度条件。`ViscousCompatibility` 是显式选择的离散方法。边界不增加方程、源项或时钟。[声明](../src/models/ibm/method/ghost/SF_wallContract.cpp) 的 packed 输入宽度由现役 [STATE 绑定](../src/solver/system/SF_systemBuilder.cpp) 解析。流体 Q 保留在 Field，几何、供体和阶段样本归现有 IBM 对象。数学内核只接收切向、法向、展向速度及 p、T。[流体状态模型](../src/core/state/SF_fluidStateModel.h) 负责读齐和反算全部分量。独立内核覆盖重排与代数附加量，生产特征 WENO 仍要求原顺序的五分量。

**HOW**　[编译器](../src/solver/system/SF_numericalCompiler.cpp) 检查实际对流和扩散。固定单 patch 在 [FlowOperations](../src/solver/algorithm/SF_flowOperations.cpp) 绑定求解计划时建立 `PatchWorkspace::facePlan`。每次阶段仍先执行物理边界和 halo。接着 [ViscousStencil](../src/models/ibm/method/ghost/SF_viscousStencil.cpp) 只读本阶段真实流体 Q 并发布分侧样本，样本在下次准备时更新，无格点写回或第二次 Q 同步。首次有效准备固定投影权重，初始输出可早于模板绑定。RK 仍只消费装配好的残差。

**WHICH**　[WallSection](../src/models/ibm/method/ghost/SF_wallSection.cpp) 用同一挤出截面进行节点分类、首次求交和同侧可见性检查。[WallPolynomial](../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.cpp) 代入曲线并按切向次数生成速度、温度和动量约束。二维与三维共用多项式内核。指定温度或梯度时，通用 QR 先求非齐次特解，再拟合自由系数。三维仅验证局部投影，生产几何仍要求二维截面。[通用 QR](../src/methods/math/discrete/SF_constrainedProjection.h) 计算查询行。目标阶 r 使用总次数 r+1，拒绝缺秩、放大率超限及无效状态。`closed` 要求闭合截面，`sheet` 要求开链。几何精度取决于输入顶点及其光滑性。

**面和残差**　[模板绑定](../src/solver/discretization/structured/SF_boundarySupport.h) 从两个实际算子取得支撑，包含 [StateWENO5](../src/solver/discretization/convection/SF_WENO.h) 轴向和 [Central6](../src/solver/discretization/diffusion/SF_laplacian.h) 横向偏移。连通面只发布一个公共通量。两侧都是流体且线段穿过壁面时，公共槽清零，两侧通量按各自方向累加到 [Residual](../src/core/residual/SF_residual.h) 的节点槽，随面差一起乘逆体积。每次 RHS 清空。共享面 COPY 和 GlobalDof SUM 的实现未改变。分侧结果只验收了串行局部装配，尚无切割控制体守恒预算。

**限制与证据**　固定二维挤出 STL，串行单块，正向均匀 Cartesian 网格，一个 empty 方向，至少三层 halo，WENO7 要四层。单流体 perfectGas、hConst、const 分子输运，无源、无额外输运、无湍流。完整黏性时间相容递推、一般三维曲面、移动壁面、MPI、非均匀网格、长期稳定性和全域阶数未覆盖。见[推导](ILW-no-slip-lesson.md)、[输入约定](boundary-io.md) 和[局部与平壁验收](../test/ghost1216/README.md)。[扩展验证](../test/ghost1216/unified.md)覆盖分裂方法和热边界。圆柱与薄壁联合验收留待用户评估。

## 2026-12-17　高阶边界的几何基础

[STL 输入](../src/models/ibm/geoProcessing/SF_STLGeometry.h)负责文件和加载日志。[三角面查询](../src/methods/math/geometry/SF_triangleSurface.h)持有面片、BVH 和[共享边拓扑](../src/methods/math/geometry/SF_surfaceTopology.h)。[解析曲面](../src/methods/math/geometry/SF_analyticSurface.h)与[局部高度图](../src/methods/math/geometry/SF_surfaceGraph.h)返回同一标架和普通幂系数，复用数学层 QR、线段多项式求根与截断乘法。无滑移约束只依赖幂系数，不依赖 STL 读取或拟合器。

生产已使用迁移后的三角面索引。新解析与局部拟合入口限 C++ 数学层。面支撑可区分两个切向，ViscousStencil 仍要求二维截面；三维几何尚无一致的跨片分类与求交。未增加配置、方程、时钟或 MPI 操作。本轮仅构建，见[开发报告](geometry-20261217.md)。

## 2026-12-17　有限曲面和共享边

[区域拓扑](../src/methods/math/geometry/SF_boundaryRegions.h)保留定向环与棱边。几何预处理以[有限控制网](../src/methods/math/geometry/SF_boundaryRepresentation.h)为查询依据；[曲线和超限插值](../src/methods/math/geometry/SF_bezierPatch.h)可由调用方显式提供。[查询](../src/methods/math/geometry/SF_surfaceQueries.cpp)在相同控制网上求交、求最近点和分类。几何次数独立于流场阶数，样本不足或不满秩时报错。局部基元按指定形状单独拟合，未经用户选择不替换有限曲面。

新增只读入口 `sonicSolver geometry FILE.stl`，由应用层组合数学库，不创建求解状态。当前限几何预处理；控制网未接入三维 ViscousStencil，未改变现有算例的壁面算法。只构建，未数值验收。见[前七步报告](brep-20261217.md)。

[2026-12-17 几何验收](../test/brep1217/README.md)八组独立内核检查通过，未覆盖 STL 文件解析及三维 CFD 接线。

## 共锚点多壁面相容投影

[联合投影](../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.h)共用全局速度、压力与温度系数，逐面代入局部几何并处理相关约束。独立内核已通过[单壁、棱边、角点与冲突检查](../test/joint1217/README.md)。尚未接入三维阶段供体与样本发布。

## 三维 Ghost 阶段绑定

[ViscousStencil](../src/models/ibm/method/ghost/SF_viscousStencil.cpp) 在三维活动网格上使用有限控制网分类和求交，按首次命中的区域集合建立联合投影，读点和目标共同标识槽位。保留二维 WallSection。三维使用全局速度分量，阶段读写仍由既有状态模型处理。详见[接线说明](brep-20261217.md)。此前关于三维入口尚未接通的记录描述当时版本。

## 2026-12-17 共享拟合参数与旋转 Ghost

[输入约定](boundary-io.md)将共享投影系数交给 models/ILW 注册。CaseAdapter 一次解码并分发至普通边界、patch 选择与 IBM 的 typed 配置。普通 Taylor QR 与黏性单壁、多壁投影共用 [projectionScale](../src/methods/math/discrete/SF_projectionScale.h)。选择方法和阶数仍归各边界。该变更属于边界数值策略，无新增方程或源项。

[IB](../src/models/ibm/SF_IBM.cpp) 持有参考 STL、BVH 和当前角度。阶段边界准备时，若角度变化，WeightBuilder 用逆转后的坐标重新查询，更新几何与投影缓存。二次闭合只搜索流体样本。物理状态仍归 Field，阶段顺序、面通量归属、残差组装及 MPI 语义未改。固定节点分类是当前能力边界，跨节点直接报错。[叶轮](../test/IBM/impellerWall/README.md)仅覆盖串行三步，未验证高阶旋转、跨节点重映射与 MPI。

## 指定刚体运动与步末迁移（构建完成，待数值验收）

[运动学](../src/methods/math/frame/SF_rigidMotion.h)使用 Rodrigues 旋转，返回位姿、刚体速度及向心加速度。[输入](boundary-io.md)由 IBM 消费。属于边界处理和时间步限制，无额外方程、源项、MRF 惯性力或独立时间循环。FlowOperations 在原全局最小值归约前，用块内最大平移速率加旋转线速度上界和最大逆网格尺度限制 dt。未改变 MPI COPY/SUM，移动功能限单块串行。

IB 持有几何时刻和参考 BVH。对固定网格位置，比较相邻两次逆变换坐标的距离与新最近距离，若后者严格大于前者及容差，沿连接线不可能触面，可复用内外符号并省去三射线测试。仍全域求最近点，未实现分块裁剪。相同位姿时间复用权重，阶段状态始终重新闭合。

默认 stage 在阶段准备中更新，保留跨界错误。显式 step 在共同 RK4 的 validatePublish 后、最终边界发布前由 IImmersedBoundary::commitGeometry 迁移。阶段内使用步初位姿及速度，避免把缺失的历史斜率当零。仅步末比较分类，不检测中间穿越再返回。运动几何一阶。Field 仍持有唯一 Q，WeightBuilder 收集新旧流体交集内的可见供体，先建立所有计划，再对相对刚体速度和零法向梯度的密度、压力复用二次壁面投影，恢复绝对速度并由 EOS 重算能量。缺秩即失败。迁移日志记录新增减覆盖的五分量节点和，不含体积、壁面功和外边界通量，不能解释为全局守恒误差。分类变化后由原求解器工作区重建整个面计划，再闭合 Ghost。未实现局部面失效、连续扫掠检测、守恒重映射、高阶运动 ILW、非零时刻重启或动态刚体。

[叶轮短步复验](../test/IBM/motionCheck/README.md)已覆盖 stage 原姿态三步和 step 四个节点首次暴露。Rodrigues 先合并对角系数，避免轴向坐标舍入扰动。尚未验证覆盖事件和全周稳定性。

## 运动几何的最近面复用

[TriangleSurface](../src/methods/math/geometry/SF_triangleSurface.h) 在最近距离查询中可选输出 NearestCache，保存面号与有效半径。被剪枝子树用包围盒距离下界，已访问的非胜出面用其距离。次近距离下界与最近距离的差为 g，由距离的 1-Lipschitz 性，累计位移严格小于 g/2 时最近面保持唯一。WeightBuilder 按节点持有缓存，初始化重建，每次扣除参考系位移与舍入裕度。有效时在同面重新求足点，否则重新遍历 BVH。仍全域更新距离、法向和原分类流程，不裁剪网格块。仅数学查询及 IBM 工作区变化，不增加方程或源项。状态归属、时间顺序、面通量、依赖方向、MPI COPY/SUM 均不变。[四组叶轮证据](../test/IBM/localMotion/README.md)只证明短步输出一致和查询量降低。

## 三维静止壁距与分侧查询

[Fast Sweeping](../src/methods/math/geometry/SF_fastSweeping.h) 是独立几何数学内核。ViscousStencil 初始化按 [wallDistance 选择](boundary-io.md) 构造临时距离数组，收敛后发布到原 Field 壁距存储。仅改变边界几何求值，未增加流场方程、源项、状态副本或时间循环。控制网盒在公共边统一后生成，供种子粗筛及求交剪枝。分类与模板可见性保持精确几何查询，扫掠距离不能作为排除交点的下界。阶段顺序、面通量归属、残差、MPI COPY/SUM 均不变。仅验收串行静止单块，[报告](../test/spatial/README.md)记录适用范围。

### 2026-12-17 共享壁距（取代早期 IBM 内部扫描说明）

本次改变边界几何辅助量的求解方式。单位速度 Eikonal 用于生成派生距离场，不向流动系统添加主未知量或源项。原先 Ghost 内部传播、各相独立计算壁距，现由 solver registry 的 wallDistance 选择方法和来源，应用层在网格与 IBM 几何就绪后调用 [publishWallDistance](../src/solver/boundary/SF_wallDistance.h)。移动几何完成更新时通过 onGeometryChange 再发布。Field 持有唯一对外壁距，requireWallDistance 区分真实零距离与未初始化值。各相和 SST 读取共享值，不再以 1e20 代替缺失距离。

[扫描内核](../src/methods/math/geometry/SF_fastSweeping.h)只接收坐标、距离、收敛参数和可选历史。运动回调持有历史工作区。IBM 提供几何种子，不调度全局扫描。流动时间配方、通量、残差装配及 MPI COPY/SUM 规则不变。壁距变化可经 SST 改变黏度和残差。普通壁面 MPI 以全域复制计算为限，未实现分布式扫描。[配置迁移、算法与适用范围](boundary-io.md#求解器共享壁距)。仅构建，未做数值验收。

### 2026-12-18 单块共形平移周期

本轮修改网格连接和空间离散，不增加方程、物理项或时钟。旧的有限叶列作为独立对照保留。mesh/mesh.yaml 可选 periodic 对象指定整面节点配对。文件与内存入口共用 validateMeshRegistry，CaseAdapter 将选择冻结到 exteriorBoundary，用于 explain 和执行。周期面不再参与物理边界条件，重复声明会报错。

- [网格绑定](../src/infrastructure/mesh/interface/SF_periodicInterface.h)核验同向、等距的网格线和完整端面，构造 Field 持有的 [PeriodicAxis](../src/core/mesh/SF_periodicAxis.h)。首端节点属于半开物理区间，末端是副本。Q 的唯一存储和 PatchWorkspace 的所有权不变。
- [边界流水线](../src/solver/boundary/SF_pipeline.cpp)按物理边界、halo 与本地周期 COPY、静止 Ghost、再次 COPY 的顺序发布阶段数据。原 RK 阶段时刻不变。只推进独立节点。无旋转的全局笛卡尔分量原样复制。
- 正向周期缝的通量归最后一个独立节点右侧半面。WENO 和黏性离散跳过副本面。[守恒装配](../src/solver/algorithm/SF_conservativeRHS.cpp)在通量发布和扩散完成后复制对应面槽。相邻节点取同一份通量的有向差。串行本地映射不改变 MPI 的通信与 GlobalDof 归并。
- 闭合母体 STL 扩展至覆盖最近周期像。Ghost 层、流体样本、SST 和壁距使用相同的周期对应关系。Fast Sweeping 跳过重复端点，直接连接首尾独立节点。SST 保持原有逐步原位更新次序。其扩散并未改造为新的共享面求解器。
- 当前限串行、单块、单个平移方向、显式守恒通量，IBM 限静止 ConstrainedPolynomial。独立标量、分布式周期、旋转、非共形、移动壁面、周期 ViscousCompatibility 均未接入。当前验收覆盖二维 Y 向周期 WENO5 与 Central2。

详见[逐例验收与限制](../test/periodic/README.md)。

### 2026-12-19 特征边界与变输运

- 改变边界求解方式和已有扩散项的系数闭合。WHAT、主变量、物理时钟、RK recipe、PatchWorkspace 和 Q 的唯一所有者均不变。原逐字段条件继续服务普通面。新增的耦合条件由 [fieldConfig](../src/app/application/model/compatibility/SF_fieldConfig.cpp) 从 p 的单个入口解析到 BoundaryConfig。编译和 explain 读取同一份描述。
- [Characteristic](../src/solver/boundary/SF_characteristic.h) 在绑定时确定物理点、法向和内点，逐阶段从当前 Field 读取状态，解法向特征方程，再委托状态模型转换为守恒量。Applicator 持有几何索引，不存第二份流场。仍按物理边界、halo/周期 COPY、IBM、再次 COPY、空间算子执行。边界状态会改变相邻通量和残差，面通量归属、MPI COPY/SUM 与 GlobalDof 规则未改。特征条件未接入 MPI。
- [SutherlandLaw](../src/core/config/types/SF_sutherland.h) 表达 μ(T)。[单流体状态模型](../src/models/physics/fluidStateModel/SF_singleFluidStateModel.cpp) 发布同一温度下的 μ、κ。300 K 投影值仅供常数接口和说明使用。黏性与热传导、显式限步读取热力状态，按步 SST 的混合函数、输运及 Ghost 近壁 ω 使用局部黏度。无需额外的状态推进或时间步循环。
- 新入口限法向亚音速和一阶边界延拓。非反射出口固定入射不变量，不保证平均背压。未引入回流切换、完整多维 NSCBC、变热容或高阶特征外推。[配置](boundary-io.md#亚音速特征入口与出口)和[验收](../test/characteristic/README.md)列出支持范围。

### 2026-12-19 平均背压、三维特征 ILW 与无滑移相容壁

本节更新上节的首版特征能力。[配置](boundary-io.md#亚音速特征入口与出口)、[数学推导](ilw-3d-20261219.md)、[逐例证据](../test/ilw3d/README.md)和[球体通道输入](../test/ilw3d/finalWalls/sphereDuct)对应同一条生产调用链。

1. **数学作用与所有权**。流场 WHAT、主变量和物理源项不变。端面与 Ghost 改变边界求解方式。每个启用平均压力的出口增加一个入射声学信息的标量演化约束。`CharacteristicPatch::meanPressure` 由已注册的 p 边界解码，`exteriorBoundary` 保存唯一编译选择，编译器、explain、启动摘要与执行读取该选择。没有新 solver 类型。
2. **阶段顺序**。`Field` 持有 Q，`StateBundle` 持有时钟。网格、IBM 分类和输运就绪后由 [Applicator](../src/solver/boundary/SF_applicator.h) 绑定端面几何、投影表和反馈值。`IBoundaryPipeline::explicitModes()` 可借出已绑定的稳定地址。步初由 [FlowOperations](../src/solver/algorithm/SF_flowOperations.cpp) 保存反馈初值，并在全局最小时间步归约前应用弛豫上限。物理边界准备可重复求斜率，只有显式阶段完成时才用原 recipe 更新一次标量。阶段时间和数量不变。
3. **端面**。[Characteristic](../src/solver/boundary/SF_characteristic.cpp) 使用内点或 [OneSidedTaylor](../src/methods/math/discrete/SF_oneSidedTaylor.h) 形成内侧信息。应用层绑定时将 [IB::visible](../src/models/ibm/SF_IBM.cpp) 作为只读线段查询传入。核对法向全部内点的流体标记后，检查到最远样本的线段和 ILW 的相邻切向网格边。分侧模板复用重构曲线或曲面，格点式 Ghost 查询参考几何。外边界不持有 IBM、控制网或第二套空间索引，也不为可见性检查分配槽位。[OpenFace](../src/solver/boundary/reconstruction/ILW/SF_openBoundary.cpp) 对整个端面按值、相容导数、外延的顺序处理，包含活动切向、应力和热传导。只在扩散有效时读取输运。特征面接管与对称侧面的兼容棱边，普通逐字段写入跳过这些点。先应用物理边界再做 halo 和周期 COPY，静止 IBM 分侧发布后再次 COPY，空间算子读取。
4. **几何与投影**。[BoundaryRepresentation](../src/methods/math/geometry/SF_boundaryRepresentation.h) 在局部坐标中保存每面控制网，用拟合图的法向投影协调边参数，统一求交、最近点与 Taylor 展开。`patches()` 按需返回全局坐标副本。[ViscousStencil](../src/models/ibm/method/ghost/SF_viscousStencil.cpp) 保留按读点与目标点绑定的样本，法向转角达到 30° 处隔开拟合邻域。按目标阶 r 选择 m=r+1 次几何及至多 max(3,m) 环。[RepeatedProjection](../src/methods/math/discrete/SF_repeatedProjection.h) 压缩三维 r≥3 时的重复采样块，硬约束后仍要求自由空间满秩。数学模块不依赖 CFD 状态。
5. **缓存与数值变化**。[densityAt](../src/solver/boundary/SF_thermodynamicClosure.h) 从现役守恒量密度前缀读取已发布密度，普通 p 条件按法向线统一闭合能量。缓存失效和共享棱边处理修复了方向相关的外层误差。两套旧固定入口在第二个 empty 平面曾使用旧密度，其输出发生可定位的改变。原冻结输入与历史输出保留。
6. **能力边界**。面通量归属、残差和 GlobalDof 的 COPY/SUM 语义未变。数值边界会改变相邻残差。本次只验收串行单块。未实现反馈重启、跨 rank 端面积分、移动相容壁、回流或一般斜面外边界。三维浸入无滑移限无源常物性显式五守恒量。三维局部收敛与 WENO5/Central6 三步均已有证据，不能由此推出长时全场收敛阶。
