# 恒密度压力校正与浸入壁面偏应力

## 一块薄板为什么需要两份壁面数据

假设一块薄板左侧有流动，右侧静止。网格线穿过板，两端恰好都是流体点。若直接用两端速度相减，右侧的黏性力就会随左侧速度变化，等于让模板穿过了固体。

正确的读法是站在左侧，用左侧流体和无滑移条件求左侧所需的虚拟值。再站到右侧做一次。两边都不能透流，但壁面对两侧流体施加的力可以不同。文中“牵引”指应力作用在给定方向面上的力密度，乘面面积后得到力。

下文先看一条普通连通的面，再比较一条被薄板截断的面。若只关心架构，读[样本归属](CODE_GUIDE.md#第五课物理壁压和虚拟样本存在哪里)和[证据范围](CHANGELOG.md)即可。

2026-12-21。面向已选择 `CellExplicit`、静止无滑移 Ghost 和常系数牛顿偏应力的二维或三维速度压力方程。生产程序已编译和链接，尚未运行数值算例。下文的网格面处理是本项目的离散选择。原有[无滑移相容方程](viscous-wall-20261220.md)与[逐阶段压力投影](pressure-rk-20261220.md)仍分别说明边界条件和时间算法。

## 1. 为什么还要取切向样本

设一张薄板穿过相邻流体点 \(R\) 与 \(G\) 之间。\(R\) 一侧流体在流动，另一侧可以静止。即使板面速度为零，流动一侧仍可对壁面施加剪切。只封闭体积通量无法算出剪切。把 \(G\) 另一侧的真实速度代入 \(R\) 的梯度则会使两侧直接交换动量。

原有速度分量的 Laplace 项只需读轴向邻点。若方程给出牛顿偏应力散度，一张面还要用两端的切向速度差。现在相同的 ILW 局部过程会根据实际动量项绑定这些额外取样位置。预测器提供本次求值的速度、物理压力、已绑定的常系数与网格，几何模块负责确定可见性与壁面位置。要计算的是每一侧的离散牵引及其对该侧动量的贡献。

## 2. 从动量方程到有向面

在有[均匀体力](pressure-force-20261221.md)的恒密度方程中，壁面相容关系取 ∇p=∇·τ+F。该力影响 U、p 的虚拟样本和内点动量源。面牵引仍按下面的本构关系求值，避免重复计入体力。

以无体力、常密度 \(\rho>0\) 和常动力黏度 \(\mu>0\) 为例，速度 \(U\) 以 m/s 计，压力 \(p\) 是以 Pa 计的表压或绝对压力，\(\rho,\mu\) 的单位分别为 kg/m³ 和 Pa·s。取 \(A_{cd}=\partial_d U_c\)，三个速度分量均保留。使用 Stokes 假设，

\[
\tau=\mu\left(A+A^\mathsf{T}-\tfrac23\operatorname{tr}(A)I\right),\qquad
\partial_t U=-\nabla\cdot(U\otimes U)+\rho^{-1}(\nabla\cdot\tau-\nabla p).
\]

静止壁面 \(U=0\)，壁面速度时间导数和对流项均为零。对常系数应力按分量求散度，有

\[
\partial_j\tau_{ij}
 = \mu\left(\partial_{jj}U_i +\partial_i\partial_jU_j
              -\tfrac23\partial_i\partial_jU_j\right)
 = \mu\left(\Delta U_i+\tfrac13\partial_i\nabla\cdot U\right).
\]

重复指标在活动方向求和。故壁面相容式为 \(\nabla p=\mu[\Delta U+\frac13\nabla(\nabla\cdot U)]\)。若 WHAT 明确写的是分量扩散 \(\nu\Delta U\)，相容式仍为 \(\nabla p=\rho\nu\Delta U\)。压力迭代中间的节点速度未必严格满足离散散度为零，不能据此交换两个算子。两种定律由[壁面投影](../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.cpp)的 `momentum` 分支选择，速度和压力用同一侧可见内点求值。此处无温度或能量方程。

### 连通面

令 \(d\) 为沿有向面法向的坐标轴，正方向从低索引 \(L\) 到高索引 \(H\)。网格沿活动轴正向等距，步长 \(h_d\) 以 m 计，各方向可以不同。法向导数取 \((U_H-U_L)/h_d\)。切向 \(t\ne d\) 在两端分别中心差分再取均值。任一端的切向连线若被截断，使用该端本侧的虚拟速度。面系数为两端系数的算术平均，常系数即为 \(\mu\)。按有向面积向量 \(S_f\) 求牵引 \(T_f=\tau_f S_f\)。单位为 N，二维按网格对应的展向厚度解释。每个连通面只计算一次，同一牵引由两行反号消费。

### 被截断的连接

取真实流体读点 \(R\)，从它到对侧目标位置的步长符号为 \(s=\pm1\)，记 \(G=R+s e_d\)。\(e_d\) 表示网格索引偏移一格。用 \(V_R(X)\) 表示从 \(R\) 看向 \(X\) 时取得的速度。几何可见且允许直接使用的目标读取已准备值。若射线与壁面相交，则读以 \(R\) 所在侧为准的投影样本。即使 \(G\) 是另一个真实流体点，它也不能作为当前侧的虚拟速度供体。

\[
\begin{aligned}
A_{:d}^{(R)}&=s\,\frac{V_R(G)-U_R}{h_d},\\
A_{:t}^{(R)}&=
\frac{V_R(R+e_t)-V_R(R-e_t)+V_R(G+e_t)-V_R(G-e_t)}{4h_t},\\
T_f^{(R)}&=\tau(A^{(R)})S_f,\qquad
F_{h,R}^{\rm stress}=\frac{1}{\rho\,\Omega_R}
 \sum_{f\in\partial R}s_{Rf}T_f^{(R)} .
\end{aligned}
\]

其中 \(\Omega_R\) 是原网格体积，\(s_{Rf}\) 为本行对有向面的外向符号。最后一式对连通面取共享的 \(T_f\)。式中的 \(s\) 用于把导数统一为网格正向，散度中的 \(s_{Rf}\) 用于形成净流出牵引。代码用逆体积 `field.Jac` 和项权重 \(1/\rho\) 得到 m/s²。若 WHAT 使用有量纲的常系数和不同的外层倍率，离散先用该常系数算牵引，再按实际倍率装配。投影用的等效动力黏度为压力梯度除数乘项权重再乘该常系数。

\(G\pm e_t\) 的射线也必须从 \(R\) 发出。二维每个截断方向最多多出两个位置，三维最多四个。未活动方向的导数为零。投影槽可以复用，但不同壁侧的牵引不能复用。薄板两侧各有自己的边界作用，作用于不同的流体行。穿过薄板的体积通量与压力修正响应都为零，\(\delta p\) 仍取本侧零法向差。压力矩阵不产生穿过薄板的邻接项。

## 3. 执行、状态与接口

[薄壁两侧的应力为什么不能合并](CODE_GUIDE.md#薄壁两侧的应力为什么不能合并)用三行生产代码解释刚才的法向差、切向差和面力存储。下面的表供定位源文件时查阅。

| 层次 | 位置与职责 |
| --- | --- |
| WHAT / WHICH | [方程编译](../src/solver/system/SF_cell.cpp)识别 `div(mu * devSymmGrad(U))/rho`，要求对应的 `stress.central2.arithmetic-faces`。所选数学形式、常系数和项权重由实际方程提供。[组合检查](../src/solver/system/SF_systemBuilder.cpp)把相同形式与等效黏度绑定到相容壁，拒绝无支撑的额外源、变系数或多个黏性项。 |
| STATE / HOW | [CellEquationExecution](../src/solver/algorithm/scalar/SF_cellBinding.cpp)绑定本次速度响应和压力端口。动量读取前更新物理边界及 halo，随后由 [ViscousStencil](../src/models/ibm/method/ghost/SF_viscousStencil.cpp)调用共同的 [WallEvaluation](../src/solver/boundary/reconstruction/ILW/SF_wallAlgorithm.h)发布当前版本样本。压力修正和松弛沿用同一对状态端口。 |
| 读点与几何 | 原[连接表](../src/solver/boundary/SF_immersedLinks.cpp)只登记轴向支撑。现在构造时接受实际黏性形式，偏应力多登记上述切向位置，全部完成后才 `finishBinding`。槽、供体和投影行仍属于 IBM。[wallSide](../src/solver/boundary/SF_immersedLinks.h)给每个有向截断侧唯一编号，`tangentSample` 只读已绑定结果。 |
| 离散及最小计算单元 | [stressFace](../src/solver/discretization/SF_cellEquation.h)增加行方向参数。连通面沿用中心梯度和两点法向差。截断侧调用 `wallFaceGradient`。两者复用[牛顿应力及张量收缩](../src/methods/math/SF_newtonian.h)。`tractionIndex` 给连通面一个位置，给每个截断侧一个独立位置。 |
| 写回与下游 | `evaluate` 的牵引工作区按面保存三分量向量。`stressArithmeticCentral2` 以行方向读取，结果累加到当前动量 RHS。压力[逐阶段预测](pressure-rk-20261220.md)在冻结 \(H\) 时使用这一项。没有给物理场增加牵引数组，没有增加时钟、循环、体源或新的求解方程。 |
| 解释与并行 | [系统说明](../src/solver/system/SF_systemPrinter.cpp)列出壁面相容关系及分侧牵引。当前浸入组合限串行，状态和几何 COPY、共享面唯一值 COPY、贡献 SUM 规则不变。跨 rank 的面牵引发布未接入。 |

## 4. 配置示例

在[已有恒密度 Ghost 配置](viscous-wall-20261220.md#5-最小配置改动)上使用 `stationaryNoSlip`，不写 `temperature`，保留已有 `U,p` 状态、`rhoConst`、参考压力、边界及线性求解配置。以下分别是已注册的四个 solver 对象片段。以 `E_U` 取代内置 `Momentum` 的选择。`Continuity` 仍采用内置声明。需在同一 `solvers/` 母 registry 中注册 `which: {type: providerBindings, file: solvers/which.yaml}`，各文件头与注册键一致。

~~~yaml
# solvers/equationRegistry.yaml
SonicFile: {object: solver, type: equationRegistry}
use: [Continuity, E_U]
add:
  E_U:
    lhs: {op: ddt, args: [{symbol: U}]}
    rhs:
      op: subtract
      args:
        - op: subtract
          args:
            - op: divide
              args:
                - op: div
                  occurrence: viscU
                  args:
                    - op: multiply
                      args:
                        - {constant: 0.001, dimensions: [1, -1, -1, 0, 0, 0, 0]}
                        - {op: devSymmGrad, args: [{symbol: U}]}
                - {symbol: rho}
            - {op: div, occurrence: advU, args: [{op: outer, args: [{symbol: U}, {symbol: U}]}]}
        - {op: divide, args: [{op: grad, occurrence: pressureU, args: [{symbol: p}]}, {symbol: rho}]}
~~~

~~~yaml
# solvers/execution.yaml
SonicFile: {object: solver, type: execution}
PISO: {predictorEquation: E_U, correctors: 2, nonOrthogonalCorrectors: 0}
~~~

~~~yaml
# solvers/which.yaml
SonicFile: {object: solver, type: which}
bindings:
  - equation: E_U
    step: predictor
    method: CellExplicit
    operators:
      - {occurrence: viscU, provider: stress.central2.arithmetic-faces}
~~~

~~~yaml
# solvers/numerics.yaml
SonicFile: {object: solver, type: numerics}
time: {default: SSPRK3}
terms: {convection: primitiveUpwind1}
~~~

这里 \(0.001\) 是方程中显式给出的动力黏度，单位 Pa·s。编译后这一个系数同时用于牵引和壁面相容。示例用 `div` 声明应力，故 `terms` 中没有需要再选的 `diffusion`。直接使用原内置 `Momentum` 和 `central2Explicit` 仍表示分量扩散，不自动改成偏应力。若要在外壁同时使用黏性相容，保留原 `numerics.yaml` 中相应的 `boundaryReconstruction.patches`。时间和耦合还可按原能力选择其它配方与 SIMPLE 或 PIMPLE。没有新的求解器类型或隐含默认项。以上只说明输入关系，未运行该配置。

## 5. 精度、失效条件与证据

- 光滑等距支撑上的两点面导数和切向中心差分分别以二阶为目标。虚拟值误差经过面差分和散度会被放大。局部 ILW 目标阶 \(r=1,\ldots,5\) 由用户给出，不能据此推断整体阶数。当前封闭的是网格连接，未裁切体积和面面积，网格面上的牵引也不能直接当作真实物体的总载荷。
- 仅实现静止、无滑移、单区串行、正向均匀笛卡尔、常正黏度、没有额外壁面源或湍流应力的路径。几何不允许截断外部边界支撑，缺少同侧供体、相容投影不满秩或切向槽未绑定时失败。没有降阶、补零或跨壁读取。
- 时间步仍使用现有对流估计和偏应力的 \(4\mu/(3\rho)\) 扩散尺度。该尺度未计入相容外延矩阵的放大，尚无稳定性上界或收敛性证明。
- 生产构建在仓库根执行 `caffeinate -i cmake --build build --target sonicSolver -j 6`，已完成编译和链接。当前构建未启用 OpenMP，有既有 JSON 接口弃用警告。按仓库第 35 条未运行算例、单测、诊断、架构检查脚本或 `explain`。
- 待用户指定算例后，先对照同一光滑速度场上的连通面牵引和混合导数，再核对薄板两侧独立牵引及截断面零体积通量、零压力响应。完整 CFD 对照应同时记录各阶段时间、步长、压力参考、通量、散度、动量及壁面预算。守恒能量、分布式交换和本次常密度机械闭合须分开验收。
