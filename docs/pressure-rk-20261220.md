# 恒密度速度与压力的逐阶段 RK 投影

## 先想一想，做两次压力校正，时间走了多久

取步长 0.01 s，选择经典四阶龙格库塔法，简称 RK4。第一阶段构造半步状态。假设只有恒定的 2 m/s² 加速度，暂时只算显式部分，那么候选速度增加 0.01 m/s。即使压力算法迭代三次，这个贡献还是 0.01 m/s。每轮都重新加一次就成了 0.03 m/s，结果会随迭代次数改变。

因此要分开三个动作。时间算法给出本阶段的权重，动量方程据此保存一次候选速度，压力算法反复修正速度与面流量。校正可能改变实际速度，所以壁面也要按新值准备。四个阶段全部完成后，物理时钟才增加 0.01 s。

读下文时只需追踪候选速度 \(H\)、压力修正量 \(\delta p\) 和面体积流量 \(\phi\)。[流程图](DATA_FLOW.md#路线二一次压力校正如何改变壁压)说明谁先做，[代码读本](CODE_GUIDE.md#第四课哪些量在压力外迭代中保持不变)演示哪行代码保存候选、哪行写回速度。[证据范围](CHANGELOG.md)将理论预期和实际测量分开。

2026-12-20。生产程序已编译和链接，尚未运行求解器或做数值验收。本文描述本项目采用的离散与调度。时间系数直接取自已有的 [SSPRK3 与 classicalRK4 配方](../src/solver/system/SF_methodObjects.cpp)，压力校正和边界求值保留独立的数学职责。

## 1. 为什么每个阶段都需要压力响应

考虑静止通道内的黏性流动，给出常密度 \(\rho>0\)、步首速度 \(U^n\)、初始压力估计 \(p\) 和外边界条件。通道内可以有固定障碍物。流体自由点上解动量方程，面上要求离散体积通量满足连续性。压力充当乘子。一个时间步要求的是新速度、与之对应的压力估计和满足约束的面通量。

原有速度预测的压力响应是 \(\Delta t/\rho\)。例如 RK4 第一次求值只推进半步，最后一次求值在最终组合中占 \(1/6\)。沿用整步系数会让速度预测、面压力差项和压力矩阵代表不同的更新关系。另一个问题是 PIMPLE 的外迭代。如果每轮都在上一次预测结果上再加阶段步长乘以对流项，时间推进就会随外迭代次数改变。

现在每个阶段冻结一个不含**本次**压力梯度的速度候选值，压力算法在这个候选值上求相容解。每次新预测可以更新压力、相容壁压及面通量，本阶段的显式动量贡献只评价一次。下一个阶段读取上一阶段已经校正的速度。整步只有一次物理时间提交。

## 2. 从动量方程到离散更新

### 时间与动量

对已声明的恒密度平衡，记空间离散得到的非压力项为 \(F_h\)，中心梯度为 \(G_h\)。以无体力和常系数向量扩散为例，

\[
\dot U=F_h(U)-\frac{1}{\rho}G_h p,\qquad
F_h(U)=-D_h(U\otimes U)+\nu\Delta_h U,\qquad
\sum_{f\in\partial i}\sigma_{if}\phi_f=0.
\]

\(U\) 以 m/s 计，\(p\) 是以 Pa 计的物理压力，可取表压。\(\rho\) 为 kg/m³，\(\nu=\mu/\rho\) 为 m²/s，\(\mu\) 为 Pa·s，\(F_h\) 为 m/s²。空间项以 WHAT 的实际声明为准。若已绑定常系数偏应力散度，则使用对应的面牵引装配。浸入面使用[分侧牵引](immersed-traction-20261221.md)或分量 Laplace 项，取决于实际的动量算子。\(D_h\) 是按有向面、节点体积装配的散度，\(\sigma_{if}=1\) 表示有向面指向当前体积外，反之为 \(-1\)。体积通量 \(\phi_f\) 的单位是 m³/s。动量自对流沿用原有速度候选面通量与迎风离散，压力连续性使用 Rhie–Chow 面通量，两者的构造不同。

若速度预测包含即时加速度，将各带权加速度加到 \(F_h\)。在构造阶段候选时读取一次阶段输入速度，压力外迭代重用这一结果。[均匀体力与压力边界](pressure-force-20261221.md)给出重力的模型配置、边界约束和限制。

以下用 \(s=1,\ldots,m\) 编号。\(V_1=U^n\)，\(V_s\) 为第 \(s\) 次显式求值的速度，\(F_s=F_h(V_s)\)，步长 \(\Delta t\) 单位为秒，阶段求值时间为 \(t_n+c_s\Delta t\)。令 \(H_s\) 为不含当前梯度的候选速度，\(\beta_s\) 为当前 RHS 权重。在每次预测中用同一关系

\[
d_s=\beta_s\Delta t,\qquad r_{AU,s}=\frac{d_s}{\rho},\qquad
U^*=H_s-r_{AU,s}G_h p^{(k)}.
\]

\(k\) 表示约束迭代，\(r_{AU,s}\) 单位为 m³·s/kg。它是当前动量更新对负压强梯度的响应。\(d_s\) 并非相邻求值时刻之差。RK4 的两个中点相同，SSPRK3 的求值时刻也不单调。

| 配方与阶段 | \(c_s\) | \(H_s\) | \(\beta_s\) | 校正后的输出时间相对位置 |
| --- | ---: | --- | ---: | ---: |
| SSPRK3 1 | 0 | \(U^n+\Delta t F_1\) | 1 | 1 |
| SSPRK3 2 | 1 | \(\tfrac34 U^n+\tfrac14(V_2+\Delta t F_2)\) | 1/4 | 1/2 |
| SSPRK3 3 | 1/2 | \(\tfrac13 U^n+\tfrac23(V_3+\Delta t F_3)\) | 2/3 | 1 |
| classicalRK4 1 | 0 | \(U^n+\tfrac12\Delta t F_1\) | 1/2 | 1/2 |
| classicalRK4 2 | 1/2 | \(U^n+\tfrac12\Delta t F_2\) | 1/2 | 1/2 |
| classicalRK4 3 | 1/2 | \(U^n+\Delta t F_3\) | 1 | 1 |
| classicalRK4 4 | 1 | \(U^n+\tfrac{\Delta t}{6}(K_1+2K_2+2K_3+F_4)\) | 1/6 | 1 |

RK4 前三阶段的输出可写作 \(V_{s+1}=U^n+d_s K_s\)。因此从实际校正和松弛后的速度恢复 \(K_s=(V_{s+1}-U^n)/d_s\)。这个定义把历史阶段的压力效应保留在最终加权组合里。SSPRK3 直接组合上一阶段速度和步首速度。最后一次投影给出 \(U^{n+1}\)。\(p\) 在每阶段作为约束乘子更新，末阶段保留最后求得的压力，未将它当成带 `ddt(p)` 的主时间积分量。

### 面通量、压力修正与边界

以从低端 \(l\) 到高端 \(h\) 的正向网格面为例。面积向量 \(S_f\) 单位为 m²，中心间距 \(\ell_f>0\) 单位为 m。横线表示相邻两端的算术平均。内面的预测与修正由 [RhieChow::predict 和 correct](../src/solver/discretization/pressure/SF_rhieChow.h) 给出。

\[
\begin{aligned}
\phi_f^*&=\overline{U^*}\cdot S_f-
r_f\left((p_h-p_l)\frac{|S_f|}{\ell_f}
             -\overline{G_h p}\cdot S_f\right),\\
a_f&=r_f\frac{|S_f|}{\ell_f},\qquad
\phi_f=\phi_f^*-a_f(\delta p_h-\delta p_l).
\end{aligned}
\]

内面 \(r_f\) 为两侧速度响应的平均，定压开口用求解侧的响应。\(a_f\) 单位为 m³/(s·Pa)。代入离散连续性得到压力修正方程和速度更新

\[
\sum_{j\sim i}a_{ij}(\delta p_i-\delta p_j)
=-\sum_{f\in\partial i}\sigma_{if}\phi_f^*,
\qquad
U^{\mathrm{corr}}=U^*-r_{AU,s}G_h\delta p,\qquad
p^{\mathrm{corr}}=p^{(k)}+\delta p .
\]

同一预测的后续内校正读取上一次校正后的速度及通量，沿用本次响应。定压开口有 \(\delta p=0\)。固定速度边界直接给出 \(\phi=U_b\cdot S_f\)，\(a_f=0\)。静止无滑移时该通量为零。相容闭合负责物理 \(p_w\)，修正量的零法向差由压力算法确定。浸入面截断的网格连线同时令通量与响应为零，速度扩散与物理压力梯度读取本侧的虚拟样本。详见[黏性壁面的相容方程与可见性](viscous-wall-20261220.md)。

SIMPLE 每个外迭代进行一次完整校正。PISO 每阶段一次预测，可做多次内校正。PIMPLE 每阶段可多次预测，每次预测可以有多次内校正。带松弛的外迭代按 \(x^{k+1}=x^k+\alpha_x(x^{\rm corr}-x^k)\) 更新 \(x=U,p\)，其中 \(0<\alpha_x\le1\)。松弛改变解时重新构造当前阶段的面通量。外迭代的收敛对比仅使用同一阶段的样本，压力参考行、HYPRE 求解和终止判据保留原配置。参考压力不能补偿不相容的外部总流量。

## 3. 四轴与执行顺序

[恒密度预制](../src/solver/system/SF_presets.cpp)声明动量和连续性，STATE 使用 \(U,p,\rho,\phi,\delta p\) 相应的物理、常量、面及修正端口。[压力耦合预制](../src/solver/system/SF_pressureCoupling.cpp)组织一次完整预测及校正的 HOW。WHICH 绑定 Cell 动量、Rhie–Chow、压力线性代数和时间配方。已选择多阶段时间配方和实际压力响应时，[编译入口](../src/solver/system/SF_lowering.cpp)调用 `compileProjectionStages`，把完整耦合体展开到已有的 `temporalRoot`。同一个 [PlanExecutor](../src/solver/run/SF_planExecutor.cpp) 执行以下顺序。

~~~text
CellPrepare                  选择公共 dt，冻结 Uⁿ
PressurePrepare              准备物理 p 和当前区间的面工作区
StageLoop                    次数来自唯一时间配方
  ProjectionStageBegin       取 c、β，准备 U,p 和壁面，清除旧面量的可读性
  [PressureStepBegin]        有外迭代时建立本阶段初始响应与比较通量
  [外迭代]
    动量候选与预测             本阶段首次计算 F 和 H，后续只更新压力项
    RhieChow                 发布预测面及响应
    [内校正]
      准备边界，组装并求解 δp，更新 U、p 和面通量
    [松弛、恢复通量、检查收敛]
  ProjectionStageEnd         核对校正速度和通量，保留所需增量，准备输出边界
CellAccept / PressureStepCommit
TimeCommit                   一次性将时钟更新为 tⁿ⁺¹
~~~

方括号表示由所选 HOW 决定的部分。外层时间配方负责阶段位置，压力算法组织约束，边界算法更新相容数据，离散算子只读已就绪的模板。阶段内使用原有物理存储作为当前速度和压力迭代值，预测可借用 Working。没有额外用户方程在这些中间版本上自由读写。两个同在半步的 RK4 阶段仍然有独立的面量和速度代次。

| 位置 | 生产接口、数据归属及变化 |
| --- | --- |
| 控制层和时间数学 | [CompiledTimeRecipe](../src/solver/system/SF_compiledTimeRecipe.h) 的 `responseWeight` 和 `outputAbscissa` 从已有系数得到响应与输出时刻。[CompiledNumericalSystem](../src/solver/system/SF_numericalSystem.h) 按实际压力、面预测和时间配方声明需要阶段投影。改变求解方式，不增加 PDE、物理项或时钟。 |
| 绑定和 RHS | [公共区间入口](../src/solver/algorithm/SF_singleFluidBinding.cpp)一次选择步长。[CellEquationExecution](../src/solver/algorithm/scalar/SF_cellBinding.cpp)的 `freezeBase` 持有 `old_`，`assembleProjection` 从 `evaluate` 取得显式项，经已有 [explicitValue](../src/solver/algorithm/SF_equationBinding.h) 生成 `candidate_`。`advance` 加上本轮压力项，`response_` 保存实际响应，`endProjectionStage` 写 `increments_`。 |
| 校正与发布 | [FaceFluxExecution](../src/solver/algorithm/SF_faceBinding.cpp)保留面量，进入新阶段使预测与校正版本失效。[PressureOperators](../src/solver/algorithm/pressure/SF_pressureOperators.cpp)使用同一响应组装压力行并完成校正。[操作绑定](../src/solver/algorithm/SF_flowOperations.cpp)将阶段开闭、收敛可读性和原有校正入口接入现有操作表。 |
| 运行与解释 | [系统说明](../src/solver/system/SF_systemPrinter.cpp)读取同一份阶段系数和计划。收敛日志带阶段编号。若使用已有的压力追踪，阶段通量前后的节点表另列 `stage`（从 1 起）、`outputTime` 和 `responseInterval`，`dt` 列仍为整步值。未选阶段投影时保留原追踪表结构。 |
| 并行与所有权 | 新组合限串行单 patch。状态及几何 COPY、共享面唯一通量 COPY、贡献 SUM 规则不变。仍由原预测器持有数值数组，原场存储是唯一物理解。原[物理提交入口](../src/solver/algorithm/SF_singleFluidStepper.cpp)只在末尾执行。 |

### 调度入口与压力参数的归属

原先 `executeEquations` 将 `SolverConfig` 和已解析系统一并交给宿主。守恒修正沿 `SingleFluidStepper → FlowOperations → LegacyPressureInputs` 另取边界、比热比与压力参数。现在[执行入口](../src/app/application/execution/SF_flowLoop.cpp)只接收系统及运行资源。[宿主](../src/solver/algorithm/SF_singleFluidStepper.h)和[绑定函数](../src/solver/algorithm/SF_singleFluidBinding.cpp)借用已有的 `System::Program`。该视图引用原方程、数值选择、求解计划和运行需求，不分配新的场、计划或时钟。

[参数提取](../src/solver/system/SF_numericalSystem.h)为两种校正取出速度和压力松弛系数、压力参考及压力线性求解参数。独立速度预测保留 `pressureOperator`。[空间编译](../src/solver/system/SF_numericalCompiler.cpp)只在守恒装配实际绑定压力准备操作时校验并保存 `conservative.pressureCorrection`。[压力操作绑定](../src/solver/algorithm/SF_pressureProviderBinding.cpp)为[守恒校正](../src/solver/algorithm/pressureBased/SF_corrector.cpp)借用 `boundary.exteriorBoundary.pressure`、上述参数和已绑定的比热比。移除转交配置的额外边界对象。应用须保证冻结系统比数值工作区长寿。此处改变接口和参数校验时间，守恒修正的求解与写回公式、通信顺序保持原设计。

阶段输出还要核验最后一次压力求解已经用于速度和压力写回，且本阶段的校正面通量可读。每次新压力求解都会清除上一次的写回标记。即使在同一次预测内重复内校正，前一轮的写回也不能替代最后一轮。若实际响应区间除以密度后为非正值或非有限值，求解立即报错。

## 4. 配置与能力边界

对已有的原生单区恒密度速度压力算例，在已注册的 `solvers/numerics.yaml` 选择完整配方。以下示例假定 WHAT 使用 `Momentum`、`Continuity`，STATE 选择 `U,p` 及只读正密度 `rhoConst`，模型提供正常数黏度。算例仍需现有网格、初值、边界、运行控制、注册表、参考压力与 HYPRE 线性求解配置。片段不构成独立算例。

~~~yaml
SonicFile: {object: solver, type: numerics}
time: {default: classicalRK4}
terms:
  convection: primitiveUpwind1
  diffusion: central2Explicit
~~~

第三阶时间配方改用 `time: {default: SSPRK3}`。不单独设置阶段数。原生方程要求显式声明时间配方。没有设置新的默认值。已注册的 `solvers/execution.yaml` 采用原压力预制，例如

~~~yaml
SonicFile: {object: solver, type: execution}
PISO:
  outerCorrectors: 1
  correctors: 2
  nonOrthogonalCorrectors: 0
~~~

若另有 `solvers/algorithm.yaml` 中的算法选择，须与 execution 一致。内置控制数未给出时，外校正和压力校正各取 1，非正交校正取 0。SIMPLE 只有一次内校正，PISO 只有一次外预测。PIMPLE 可配置内外次数。外循环按声明的迭代变化和连续性判据停止。固定外壁和固定 Ghost 的字段与几何配置分别见[边界输入](boundary-io.md)和[配套示例](viscous-wall-20261220.md#5-最小配置改动)。`forwardEuler` 与 `partitionedFixedEuler` 继续走原有整步响应，保留其固有的外迭代语义。

[组合检查](../src/solver/system/SF_systemBuilder.cpp)和[压力程序检查](../src/solver/system/SF_pressureCoupling.cpp)以实际方程、布局、响应和消费者为依据。

- 当前支持单一 `CellExplicit` 速度预测、常正密度、唯一的 `-grad(p)/rho`、Rhie–Chow 和完整的压力修正及通量发布。空间网格、边界与离散仍受各自限制。压力线性代数需要已配置的 HYPRE。固定外壁和 Ghost 的额外条件不会因选择 RK 而放宽。[整面定值速度](viscous-wall-20261220.md#整面匀速定值示例)可含法向分量。各阶段沿用同一给定速度，用当前版本更新物理压力，面通量校正保留该面的给定流量。[定压开口和零梯度速度](pressure-opening-20261221.md)保留压力校正的通量响应，每阶段同时更新速度迹和物理压力外层。没有定压开口时，平面或 Ghost 相容路径在替换参考行前检查流量平衡。
- 目前没有给时变边界、另需字段或历史状态的源项、变系数、额外演化量、其它约束和跨阶段工作区读者定义投影次序。显式标注 `frequency: Step` 的操作不能放入阶段循环。多套压力响应、混合独立 Stage 组、嵌套物理提交、重复非正交校正及分布式阶段投影未接通。不自动退回整步 Euler。
- 阶段投影尚未扩展到守恒动量 PISO 和多相共压。压力和速度在这里是特定数学关系的输入，框架没有把时间配方绑定到某一种主变量名称。

## 5. 精度、稳定性与证据

SSPRK3 的三阶和 classicalRK4 的四阶是显式配方对适用的光滑常微分系统的理论阶。这里用了离散面连续性约束和近似投影。节点梯度与面压力差不完全互逆，有限内外校正次数、线性容差、松弛、压力边界和空间误差都会影响最终结果。末阶段压力为约束迭代值，未证明它与速度具有相同时间阶。极小步长下，从两个接近的速度恢复历史斜率还可能放大舍入误差。采用 Ghost 时，真实曲面投影与截断网格面通量的空间误差应单独分析。

步首以原对流与扩散对角估计和运行上限确定一次公共 `dt`。显式项按当前阶段速度复核同一 CFL 限制，超限报错，不能在阶段中途静默修改 `dt`。该估计尚未计入相容外延矩阵的谱半径。非正响应、非有限候选值或斜率、失效的面通量和未完成的阶段均阻止提交。

**构建**　仓库根目录执行 `caffeinate -i cmake --build build --target sonicSolver -j 6`，生产 CLI 编译和链接成功。当前环境未启用 OpenMP。构建过程中有 JSON 库弃用警告。

**数值证据**　按仓库第 35 条未运行算例、单测、诊断、架构检查脚本或 `explain`。本轮没有实测阶数、稳定性、连续性误差或回归一致性数据。后续经用户指定后，可先核对两种配方各阶段的求值时刻、输出时刻、\(H_s\)、\(r_{AU,s}\)、压力行、修正前后 \(\phi\)、散度、参考压力和唯一时钟提交，再分别检查重复迭代不重复推进显式项、同一 RK4 中点的两个版本、静止外壁与浸入面的通量。时间收敛需要保持空间网格和求解误差可控，单步守恒与局部相容误差不能代替完整时域收敛。
