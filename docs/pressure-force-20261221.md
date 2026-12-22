# 恒密度压力投影、黏性相容边界与体力

## 重力只配置一次，为什么有两处计算会读它

想象底部封闭的静止水箱。内点动量方程里重力向下，压力的作用向上。若底壁求压力时忘了重力，最靠近壁面的差分就可能算出非零加速度。于是看起来水自己动了。

同一份重力在内点负责加速度，在壁面负责告诉算法压力应该如何变化。把这两个用途分开，就能理解为什么要在边界公式中出现重力，同时又不能在压力迭代里反复给速度加重力。

下文先算水柱的压差，再说明如何把它从待拟合部分中扣除。[压力迭代流程](DATA_FLOW.md#路线二一次压力校正如何改变壁压)和[候选速度的代码](CODE_GUIDE.md#第四课哪些量在压力外迭代中保持不变)可以对照阅读。静水例是手算预期，[验证记录](CHANGELOG.md)另列实测范围。

2026-12-21。范围为独立 `U,p` 的恒密度 Cell 动量预测。已构建，未运行数值算例。下文的水柱是解析示例。

## 1. 壁压为什么要读动量源

设水平固壁位于 \(y=0\)，流体在上方，向上为正。静止水柱内 \(\rho=1000\ \mathrm{kg/m^3}\)，\(g_y=-9.81\ \mathrm{m/s^2}\)。无滑移给定 \(U_b=0\)，内点 \(y_1=0.01\ \mathrm m\) 的压力为 \(p_1\)。静止动量平衡给出

\[
 p_b-p_1=\rho g_y(0-y_1)=98.1\ \mathrm{Pa}.
\]

只知道壁速并不能确定壁压。此前相容投影只接受无源动量，压力多阶段编译也拒绝点源。若仅放开检查，内点将承受重力，壁面仍按无体力的条件求压力。现在，实际速度方程里的同一份加速度同时用于内点和适用的边界。物理压力仍以 Pa 存储，允许表压。静压差只参与局部求值。

## 2. 从控制方程到离散数据

### 动量源与阶段

取速度 \(U\) 的单位为 m/s，时间单位为 s。对右端的第 \(j\) 个加速度 \(g_j\) 和编译后带符号的无量纲系数 \(w_j\)，记

\[
 b=\sum_j w_jg_j,\qquad F=\rho b,\qquad
 \partial_t U+a(U\cdot\nabla)U
 =-\frac{\nabla p}{\rho}+\frac{\mu}{\rho}\mathcal L U + b,\qquad
 \nabla\cdot U=0.
\]

\(b\) 的单位是 m/s²，\(F\) 是 N/m³，即 Pa/m。\(a\) 为移到方程左端的自对流权重。常动力黏度 \(\mu>0\) 的单位为 Pa·s。向量扩散对应 \(\mathcal L U=\Delta U\)，常黏度牛顿偏应力对应 \(\mathcal L U=\Delta U+\tfrac13\nabla(\nabla\cdot U)\)。投影和离散均保留所选形式。离散速度未必逐点无散。

[逐阶段投影](pressure-rk-20261220.md)将 \(b(V_s)\) 加到第 \(s\) 阶段非压力 RHS，\(V_s\) 为本阶段输入速度。点源已按单位时间、单位质量给出，装配时不再乘体积或除以密度。用配方的权重 \(\beta_s\) 与物理步长 \(\Delta t\) 形成候选速度 \(H_s\)。当前阶段的预测满足

\[
 U^*=H_s-\frac{\beta_s\Delta t}{\rho}G_h p^{(k)} .
\]

\(G_h\) 为中心梯度，\(k\) 为压力迭代索引。构造 \(H_s\) 时每个读点只评价一次本阶段显式项。PIMPLE 外迭代重用 \(H_s\)，更新压力和相容样本。SIMPLE、PISO 同样遵循各自已声明的校正顺序。整步的 `forwardEuler` 与 `partitionedFixedEuler` 保留原有预测顺序。

### 恒速壁面和静止 Ghost

令 \(n\) 指向流体内，\(U_b\) 为平面上不随时空变化的速度，\(m_n=\rho a(U_b\cdot n)\)。沿壁切向导数及时间导数为零，边界动量给出

\[
 \nabla p = \mu\mathcal L U-m_n\partial_n U+F .
\]

静止无滑移的曲面取 \(U_b=0,\ m_n=0\)。对空间均匀的 \(F\)，在活动坐标中允许使用压力的一个线性特解。用有序供体首点 \(x_0\)、压力 \(p_0\) 做参考。\(L>0\) 是局部支撑的长度尺度，\(\xi\) 为以 \(L\) 归一化的局部坐标，\(Z=\mu/L\) 的单位为 Pa·s/m。取

\[
 \delta_i=F\cdot L(\xi_i-\xi_0),\qquad
 q_i=\frac{(p_i-p_0)-\delta_i}{Z},\qquad
 p_*=p_0+Zq_*+\delta_* .
\]

\(\nabla(p-\delta)=\nabla p-F\)，故相对速度 \(U-U_b\) 和 \(q\) 可以共用[原有齐次投影](viscous-wall-20261220.md#3-定值速度的投影精度与失效条件)。压力差先减去已知静压差，再转为速度量纲，减少了小黏度下放大的相消误差。目标 \(*\) 是规则边界节点或某个读点所需的虚拟位置。三维曲面联合投影在全局坐标下做点积。二维曲线投影把 \(F\) 旋转到局部切向和指向流体的法向。平面按取样坐标置换分量，并按所在端面调整法向符号。\(F=0\) 时不创建静压差序列。

### 二维求解仍有三个速度分量

非活动方向记为 \(z\)，该符号可代表任意被折叠的坐标轴。局部求解没有 \(\partial_z p\) 项。记 \(w=U_z-U_{b,z}\)，\(Y\) 为沿内法向缩放的坐标，\(\Delta_\xi\) 只取活动方向。展向方程必须单独满足

\[
 \Delta_\xi w - \frac{m_nL}{\mu}\,\partial_Y w
 =-\frac{L^2}{\mu}F_z .
\]

右端为常量，单位 m/s。在壁面切向展开中，只有动量约束的零次系数非零。局部约束投影返回线性权重和常数偏置，求值时将 `spanOffset` 加到展向重构。三维全部分量都参与压力和速度的联合投影。

### 定压开口

对于平面 `U.zeroGradient` 配 `p.fixedValue`，由连续性得到 \(\partial_{nn} U_n=0\)。对法向动量再求一次法向导数，沿用[定压开口推导](pressure-opening-20261221.md)，得到

\[
 \partial_{nn}p=\mu\partial_{nnn}U_n+\partial_n F_n .
\]

均匀体力有 \(\partial_n F_n=0\)，因此原开口投影仍适用。固定物理压力保持原值，第一层域外压力由相容式和内点求得。这里和固定速度面的压力修正条件均未改变。重力平衡时一个任意倾斜的等压面未必与静水分布相容。

## 3. 声明、绑定和执行

若想对照公式读 C++，从[壁面怎样接收重力](CODE_GUIDE.md#壁面怎样接收重力)开始。下面的表供定位源文件时查阅。

| 层次 | 数据、时机与源码 |
| --- | --- |
| WHAT | [重力配置](../src/app/application/model/compatibility/SF_gravityConfig.cpp)读取模型。[组合](../src/app/application/SF_compose.cpp)与[源项贡献](../src/models/physics/SF_sourceContribution.cpp)向实际速度预测方程追加加速度。已有守恒动量和能量源仍分别使用自己的核。 |
| STATE | [CompiledAcceleration](../src/core/interfaces/SF_termKernel.h)在全域常向量与逐点函数之间只保留一种表示。[重力提供者](../src/models/physics/gravity/SF_accelerationProvider.cpp)合并全域项。按区域或依赖速度的项保留逐点语义。没有新增主状态或时钟。 |
| HOW | [compileProjectionStages](../src/solver/system/SF_pressureCoupling.cpp)允许只依赖当前速度与固定几何的即时加速度。[CellEquationExecution](../src/solver/algorithm/scalar/SF_cellBinding.cpp)绑定点源，[evaluate](../src/solver/discretization/SF_cellEquation.h)按项权重加入速度 RHS，逐阶段候选仍由预测器工作区保存。 |
| WHICH 与相容关系 | [bindWallMomentum](../src/solver/system/SF_systemBuilder.cpp)遍历该预测调用真实引用的项，用 `capacityValue` 和 `coefficient` 计算 [ViscousWallLaw::forceDensity](../src/core/system/SF_equationIR.h)，登记读取关系。[系统说明](../src/solver/system/SF_systemPrinter.cpp)读取同一编译值。边界不读取模型文件，也不按模型名猜测力。 |
| 局部投影 | [PlaneWall](../src/solver/boundary/SF_planeWall.cpp)与 [ImmersedLinks](../src/solver/boundary/SF_immersedLinks.cpp) → [ViscousStencil](../src/models/ibm/method/ghost/SF_viscousStencil.cpp)传入各自的坐标、供体和力。[project 与 evaluateMomentum](../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.cpp)复用[受约束多目标投影](../src/methods/math/discrete/SF_repeatedProjection.h)，预存静压差或展向偏置。 |
| 发布 | 平面写当前版本的物理压力端点。浸入面在物理边界和 halo 后发布分侧 U、p 样本。动量梯度、扩散或[牵引](immersed-traction-20261221.md)读取这些样本。压力修正后，下一次读边界前按新状态更新。 |

数学作用包括给已有动量方程加项，以及让已有边界求解方式能处理这一项。源的提供接口由单纯的逐点函数改为已编译的加速度值，原有逐点函数在绑定后仍按点调用。[IStencilBoundary::finishBinding](../src/core/interfaces/SF_stencilBoundary.h)从只取黏度扩展为同时取三分量力密度，缺省为零。自定义派生类型需要同步更新虚函数签名并重新编译。物理状态和几何的所有者不变，静压差属于局部投影，未增加全局压力势场、压力方程或额外时间循环。共享面唯一通量、状态及几何 COPY、残差和约束贡献 SUM 的规则不变。没有新增 MPI 操作。

## 4. 配置

以下片段用于已有的[恒密度压力预测](pressure-rk-20261220.md#4-配置与能力边界)，可配合[定值速度面及静止 Ghost](viscous-wall-20261220.md#5-最小配置改动)或[定压开口](pressure-opening-20261221.md)。合并到已有的模型注册表，保留其余注册项。单独的重力文件和注册项不会创建压力方程。

```yaml
# models/models.yaml
SonicFile: {object: models, type: registry}
gravity: {type: gravity, file: models/gravity.yaml}
```

```yaml
# models/gravity.yaml
SonicFile: {object: models, type: gravity}
enabled: true
value: [0, -9.81, 0]
```

未注册时不加载。已注册且省略 `enabled` 时启用，`enabled: false` 时停用。`value` 为全局笛卡尔加速度，也可用 `g`，两者不能并列。启用时没有隐含的地球重力值。无需在 `fields` 或 `solvers` 再输入一份力。需要相容投影时选 `ViscousCompatibility`，保留原有阶数、黏性离散、几何和支撑要求。机械 Ghost 用 `stationaryNoSlip` 并省略温度。开启重力本身不会改变普通 `p.zeroGradient` 的含义。

## 5. 限制和证据

- 压力逐阶段响应仍限串行、单 patch、固定几何、正恒密度和一个已编译的速度及压力响应。即时点源可随阶段速度变化，但需要额外场、历史版本或隐式系数的源必须先有相应的阶段声明。
- 本次相容边界只接受已证明全域均匀的加速度。分区重力、转动参考系等逐点源没有该边界定律，编译时报告具体调用和项。五分量热力壁面仍要求无源。密度随位置变化时，一般不能用单一 \(\rho g\) 做线性静压修正。
- 静压差的线性特解不改变原投影次数。原有可见性、秩、缩放、近壁离散和开口法向支撑仍限制精度。显式体力可能加快流速增长，依赖速度的点源还可能有独立的稳定性限制。现有对流、扩散步长和 `maxDeltaT` 仍然生效，没有增加针对任意点源的稳定性估计。
- `caffeinate -i cmake --build build --target sonicSolver -j 6` 已完成编译和链接。本次只构建生产目标，未执行算例、单测、诊断、架构检查或 `explain`。静水例给出局部公式应满足的符号和大小。尚未证明全场离散静水平衡，未验收强体力下的稳定性、阶段精度、平面及曲面收敛、连续性或并行等价性。
