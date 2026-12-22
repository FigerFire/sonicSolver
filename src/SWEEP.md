# 稳态扫掠实施计划

2026-12-03。以下签名和选项为设计草案。此次交付为源码审计和架构文档，尚无新增可运行方法。

## 源码审计范围

扫描 src 六个生产子树的 773 份 C/C++ 类源码及头文件，按路径与显式 include 排查相关职责；对以下求解链进行了函数级追踪。计数不含 CMake、资源、归档、算例。该审计面向扫掠接入，不构成全库逐行正确性验证。

| 子树（文件数） | 发现和改动边界 |
| --- | --- |
| app（121） | case/composition 聚合四轴，GUI 与 CLI 只选择已注册的方法。execution/SF_flowLoop.cpp 已检查 TimeCommit 并执行一次纯代数计划；稳态首版可复用。 |
| core（68） | SF_how.h 已有 whileResidual；SF_solveProgram.h、SF_stateViews.h 表达调用及版本，core/residual 提供指标语义。新数值工作数组属于调用。 |
| solver（230） | system/SF_block.cpp 的 LinearBlockCentral2Hypre 把固定 Central2 和 HYPRE 绑在同一方法名；其 compileBlock 已从实际 AST 构造行。algorithm/scalar/SF_blockBinding.cpp 的 assemble、solve、publish 已分开。run/SF_planExecutor.cpp 和 SF_residual.cpp 已有循环和样本新鲜性检查。 |
| methods（57） | 已有面状态、特征重构和通量工具。共享算术可复用；高阶 WENO 的局部更新需与全场 RHS 对照。不能仅将点循环倒序就宣称实现 GS。 |
| models（221） | 模型提供源、系数、边界和闭合；固定 Ghost 有几何预计算，壁面值随工作状态变化。模型不拥有扫掠循环。 |
| infrastructure（76） | 提供 reader、网格、编号与通信；编译后的方向遍历使用几何活动轴和 owner，不按内存地址或 MPI rank 推断几何次序。 |

现有 solver/linearAlgebra 的 SparseSystem 有行、右端和初猜，SolverSession 持有 HypreSolverSession。HYPRE_BoomerAMGSetRelaxType 选择 AMG 内的松弛器，不提供用户方程的全域方向周期。SF_iteration.h 的 relaxSolution 是加权更新算术，本身没有访问依赖。interface 的 HamiltonJacobi 是现役演化 RHS，Eikonal 扫掠需要独立方程与局部求根。未发现已注册的 Fast Sweeping 生产执行方法。

## 第一阶段：用已有稳态行打通 GS

用固定值边界的常系数标量 Poisson/扩散离散验证首条生产链。保留现役 block 调用入口，以单方程单未知量的方块开始；若现有 reader 对单元素块有限制，在原方程方法编译入口复用相同行编译，不伪造第二个未知量。复用现有符号与行号关系。第一版限定串行单 patch、活动轴定义明确、可解的非奇异边值问题。

1. **选择与编译。** 将 SF_block.cpp 的稳态行构造从具体后端选择中提取。现有 HYPRE 路径和新增的 GS 选择共用 AST 消费、边界行及 RHS。选择在编译时落入 CompiledLinearBlock 的类型化求解选项。若沿用整体方法注册，两个名字调用同一个行编译函数。用户输入、writer、校验、Explain 应一致显示空间 Central2 和迭代 GS；先核对现役 decoder 再确定 YAML 拼写。
2. **绑定。** bindBlock 沿既有 BoundEquation 安装 assemble、solve、publish。由 cells_、local_、编号映射和几何活动轴产生行访问顺序；每方向只遍历真实待求自由度，fixedValue 单位行保留。首版只支持已核验的布局；empty 平面须按既有独立 DOF 语义处理，不能重复累加。复用已经提交的 GlobalDofRow 或编号后的 SparseSystem；优先沿同一编号转换取得数值行，避免两个装配入口。GS 不实例化 HYPRE 会话。
3. **数值。** 提议在 solver/linearAlgebra/SF_sweep.* 提供以下窄接口。order 由绑定端生成，行核只认数值编号。下例采用串行局部编号，实际 global→local 映射须在绑定时完成。

~~~cpp
// 拟议接口。一次调用完成一个方向；x 包含本次求解的最新迭代值。
void sweepRows(const SparseSystem& system, const std::vector<int>& order,
               double omega, std::vector<double>& x);
~~~

对行 i 汇总对角 a_ii，用 x 的当前值计算 r_i=b_i−Σ_j a_ij x_j，再令 x_i←x_i+ω r_i/a_ii。先支持 ω=1。先应用固定边界值；检查行索引、非零且有限的对角、零空间处理、系数和最终残差。纯 Neumann 需要相容性及参考约束，不用微小对角补丁。第一版只承诺已验证的扩散矩阵；非零对角本身不保证收敛。

4. **方向与残差。** 一维正反各一次，二维取 (++),(−+),(−−),(+−)，三维枚举八种符号组合；一个 cycle 包含全部方向，每个方向遍历每个活动 DOF 一次。在同一完整 x 上重新计算 b−Ax 及范数，沿用现有绝对/相对容差和最大次数，区分 cycle 数与点访问数。初猜满足精度即可返回。超限或非有限时保留上次已接受解并给出失败原因。
5. **运行。** 首版让一次 solve 完成内部周期，复用现役 pending_ 与残差验收后 publish；纯稳态的 step 和 clock 均不前进。Explain 展示 occurrence、行离散、几何方向、残差定义与最终发布。不同 equation call 各自持有 workspace，不能依赖固定字段名。
6. **验收。** 相同装配输入逐项比较 HYPRE/GS 的 A、b、边界行。比较解、最终真实残差和 clock；构造一个已知两行系统手算第一次 sweep 以识别误用旧邻值。方向反转可以改变中间解，在同一唯一解问题上收敛解应一致。

## 第二阶段：接入稳态 WENO Fast Sweeping

这是对第一阶段“方向遍历”的复用，局部更新另有数学。先做串行一维标量正向入流稳态输运，再做二维。定义半离散 RHS L(q)=−div_h F(q)+S_h(q)，稳态目标 L(q)=0。控制层提供方程、边界和 While(res) 或封装的单次 solve，WHICH 分别选重构、通量和点更新。中央 executor 不识别物理模型。

- 从既有空间实现提取按面求通量和按点求局部 RHS 的最小入口。拟议调用为 localRhs(cell, iterate, boundOperators, boundaryReads)；其输入来自实际 equation occurrence，包含源项和度量。每点用最新邻点计算 q_i←q_i+Δτ_i L_i，首版用已选标量 LF 的局部波速和活动轴网格尺度定义伪步长，例如 Δτ=Cτ/(Σ_d α_d/h_d)。给出特定方程与格式验证过的 Cτ。零传播、刚性源或扩散不能套用此公式，分别由所选方法定义。点松弛是非线性定点迭代，与矩阵 GS 的对角求解严格区分。
- 读取最新 iterate 时，需要的域外状态必须与已声明的边界更新策略一致。首版使用固定入流和已核对的出流，之后再接依赖供体的 Ghost。若冻结上一方向的边界数据，公开该滞后和残差评估刷新点。维持单一已接受物理状态。
- 局部试算的面值带有混合迭代版本，不发布给相邻方程作为共享通量。周期结束用同一候选场重新准备边界、唯一面通量及完整 L，核对它和既有整场装配逐项一致，以该残差判收敛。只在接受点发布物理状态与相应共享通量。此方法不保证每次中间迭代是守恒物理时间步。
- 若 HOW 需要在方向周期间插入系数方程，令一次 equation call 只消费一个 cycle，STATE 声明 Working 版本；在周期末将真实方程残差注册给现有 res，完成后由 HOW 声明的接受操作发布 Physical。此模式关闭方法内部收敛循环。不得将场变化小充作方程已闭合。
- 从标量推广到 Euler 须绑定完整分量组、EOS、分裂与重构能力，检查块更新和状态可实现性；从纯对流推广到 NS 须加入黏性谱约束或局部隐式更新。验证前均列为规划。论文依据见 [稳态 Fast Sweeping WENO 与 ILW](https://www.camc.shu.edu.cn/EN/10.1007/s42967-021-00179-6)。

## 第三阶段：隐式物理步与并行

后向 Euler 首例采用 G(q)=(q−qⁿ)/Δt−L(q)，若原方程有质量或体积系数，应消费真实时间离散项。HOW 打开一个物理区间，冻结 qⁿ、tⁿ、Δt，工作状态取初猜。在固定终点 tⁿ⁺¹ 计算边界和 G；局部隐式更新须包括时间项的对角/块响应。达到 G 的容差后只提交一次，否则不发布、不推进时钟。通过时间步加密核验瞬态相位、振幅和时间阶。不能将 steady L 或显式 RK4 中间态直接用于这一终止条件。

并行单独实施：确定是全局方向依赖的 wavefront，还是子域内 GS、子域间滞后的块迭代，分别命名和说明。halo 的版本、owner COPY、统一场上的 canonical face COPY 与 residual SUM 明确后再接多 patch/MPI。停止范数只计唯一自由度并作相应全局归约。比较同一收敛解、预算和残差；不能默认一个本地排序就等价于全局串行 GS。

## 数据流与工作量验收

输入 → application 展开四轴 → SF_block 或相应 WENO 方法编译当前 occurrence → lowering 生成操作 → bindBlock 或专属小型 binder 借用状态并安装回调 → PlanExecutor 调用 → 迭代工作区 → 统一残差 → 发布 Working/Physical → Explain 引用相同契约。固定系数可复用行结构；依赖输入变化时分别失效系数、边界、RHS 或编号。

建议每阶段单独提交。阶段一验收矩阵与状态发布，阶段二验收定点方程、冻结场守恒与真实残差，阶段三验收物理时间与 MPI。性能比较使用相同精度、停止准则和解误差，记录组装、周期、空间残差评价及总墙钟。当前 RK4 圆柱加速独立用短程热点剖析评价，稳态扫掠加速比不能移作瞬态算例结论。具体算例执行按用户指定。
