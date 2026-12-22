# 纯扩散外边界的直接延拓

## 阅读这篇只需记住两个位置

真实端点在墙上，ghost 是为了计算差分而临时补出的域外点。定值条件下先知道墙上的值，再借助热方程求外点。零梯度条件下先知道两侧等距点应该相等，墙上的值仍要随时间推进。

想先弄明白原因，可读[三点差分手算](MATHEMATICS.md#先用一根导热棒推一遍)。想知道实际求解时谁写数组，可读[阶段流程](DATA_FLOW.md#路线一纯扩散如何拿到外点)和[逐行代码](CODE_GUIDE.md#第三课从一个给定温度读到外点)。[历史证据](CHANGELOG.md)对应此前的多项式方法。

2026-12-21。`DiffusionParity` 用常系数热方程的相容条件直接求规则外点。它是一个显式选择的边界方法。已完成生产构建，未执行算例。

## 1. 一个外点究竟还缺什么

在一条均匀线上，壁面值是 300 K，距壁一格的内点是 302 K。若给定恒温、方程为光滑无源的常系数热扩散，距壁一格的域外点可直接取 298 K。这样内点与外点的和等于两倍壁温，壁面二阶中心差分为零。若指定绝热，等距外点为 302 K，壁面温度仍由时间积分求出。两种情况下都无需拟合一条多项式。

能写出这个公式，依赖的是方程、边界数据和规则位置的组合。单独给出 `fixedValue` 只规定端点。单独给出 `zeroGradient` 只规定一阶法向导数。具有压力梯度、体力和黏性应力的速度方程需要[动量相容条件](viscous-wall-20261220.md)，定压开口的速度零梯度还要和[连续性及法向动量](pressure-opening-20261221.md)联立。曲面 Ghost 的供体和目标也未必成对。

## 2. 从热方程得到直接公式

设 \(s\) 是以壁面为原点、沿**外法向**为正的距离，单位 m。\(u(-s)\) 为已知的内点，\(u(+s)\) 是待求外点，\(s>0\)。\(t\) 以 s 计，\(D>0\) 是从方程取得的常数，单位 m²/s。\(u\) 可以是任意标量，温度以 K 计。平直边界内的方程为

\[
 u_t=D(\partial_{ss}u+\Delta_{\parallel}u),
\]

其中 \(\Delta_\parallel\) 只含沿壁方向的二阶导数。假设解在壁面附近有空间算子所要求的光滑性。以下反射定义的是求差分所需的平滑延拓，并未给计算域外增加一条演化方程。

### 均匀定值可以随时间线性变化

令 \(u(0,t)=g(t)=g_0+rt\)，\(r\) 是常数，单位为场量/s。面内无空间变化，所以 \(u_{ss}(0,t)=r/D\)。取特解

\[
 P(s,t)=g(t)+\frac{r}{2D}s^2,\qquad P_t=D\Delta P=r.
\]

余量 \(v=u-P\) 满足同一扩散方程且 \(v(0,t)=0\)。沿边界的时间和切向导数为零。由 \(\partial_{ss}v=D^{-1}v_t-\Delta_\parallel v\)，反复使用该式，所有存在的偶数阶法向导数在壁面为零。作奇延拓 \(v(+s)=-v(-s)\)，得到

\[
 \boxed{u(+s)=2g(t)-u(-s)+\frac{r\,s^2}{D}} .
\]

常值边界取 \(r=0\)。若 \(r\ne0\)，省略二次项会让壁面二阶差分丢掉 \(r/D\)。实际计算采用 \(g+(g-u(-s))\) 再加偏置，在恒定场上直接保留端点值。

### 恒定法向导数

令 \(\partial_s u(0,t)=b\)，\(b\) 为面内、时间均不变的常数，单位为场量/m。扣除调和特解 \(bs\) 后，余量的一阶法向导数为零。对其法向导数用同样的热方程递推可得高阶奇数导数为零。余量取偶延拓，故

\[
 \boxed{u(+s)=u(-s)+2sb} .
\]

`zeroGradient`、标量 `symmetry` 和温度 `adiabatic` 取 \(b=0\)。`heatFlux` 使用项目的向域内为正约定。傅里叶定律给出 \(q=k\partial_s T\)，故 \(b=q/k\)，\(q\) 为 W/m²，\(k\) 为 W/(m·K)。此处的外法向与[黏性壁面报告](viscous-wall-20261220.md)使用的内法向方向相反。

### 位置、半径和精度

各轴独立取 \(s=jh\)，\(h>0\) 是该轴步距。令 \(P_j=u_{i+j}+u_{i-j}-2u_i\)。对一个方向，

\[
 D_{2,h}u_i=P_1/h^2,\qquad
 D_{6,h}u_i=(270P_1-27P_2+2P_3)/(180h^2).
\]

RHS 为 \(D\) 乘所有活动轴二阶差分之和。Central2 读一层，需要至少三个物理节点。Central6 读三层，需要至少四个物理节点。最短的 Central6 线上第三个对称采样点可为另一端点，必须先发布两个端点再读。每个轴只读物理线，未声明对角 ghost。模板半径由每次已编译调用的 `requiredHaloWidth` 给出，整个网格的最小 halo 再取所有调用的最大值。

解足够光滑且初边值相容时，这种延拓允许保留轴向算子的二阶或六阶局部截断精度。显式稳定性还受 \(D\)、网格步距、时间配方与 CFL 影响。例如均匀网格上的常系数纯扩散，标准 Fourier 模态的 Forward Euler 限制分别为 \(2D\Delta t\sum_a h_a^{-2}\le1\) 和 \((136/45)D\Delta t\sum_a h_a^{-2}\le1\)。这对应现有 `diffusionRate()` 的对角方向步长估计。没有增加步长放宽或收敛保证。含源、对流、变系数或弯曲坐标时，以上特解或导数递推可能失效。

## 3. 四轴与实际读写

| 阶段 | 代码与职责 |
| --- | --- |
| WHAT | [标量方程编译](../src/solver/system/SF_scalarMethod.cpp)检查完整 RHS，记录目标自身的常扩散率。[supportsDiffusionParity](../src/solver/system/SF_scalarMethod.h)只允许独立标量的纯扩散阶段。 |
| STATE | [字段端口](../src/app/application/adapters/SF_scalarResources.cpp)给出完整物理面、`value + timeDerivative · t`、热流和场量单位所需的输入。定值端点由条件写入，Neumann 端点和仅由 Neumann 面形成的交线仍是演化未知量。 |
| WHICH | [输入选择](../src/infrastructure/io/case/SF_boundaryInput.h)将 `DiffusionParity` 写入 [ExteriorReconstruction](../src/core/config/types/SF_boundaryReconstruction.h)。[组合](../src/app/application/SF_compose.cpp)把已编译执行程序交给 [resolveSpatialInputs](../src/solver/system/SF_numericalCompiler.cpp)，按实际调用核对能力。没有空间消费者时显式拒绝。 |
| HOW | [ScalarOperations](../src/solver/algorithm/scalar/SF_scalarBinding.cpp)绑定网格和每面的 `DiffusionParity`。`begin` 准备步首状态。`prepareStage` 以配方时刻调用 `boundary`，随后 `nodalBoundary` 先发布全体定值节点，再沿轴取样、求值和写外层。阶段状态或时间变化会使原结果失效。 |
| 局部数学 | [DiffusionParity](../src/solver/boundary/reconstruction/ILW/SF_boundaryClosure.h)按本次半径存储 \(r(jh)^2/D\) 或 \(2jhb\)。[evaluate](../src/solver/boundary/reconstruction/ILW/SF_boundaryClosure.cpp)对一条线返回全部活动层，使用定长数组，无矩阵分解或每点拟合。 |
| 下游与写回 | [Central2](../src/solver/discretization/diffusion/SF_formulaCentral2.h) 和 [Central6](../src/solver/discretization/diffusion/SF_formulaCentral6.h) 从已发布的阶段视图读相邻值。`evaluateRHS` 跳过给定端点，`advanceStage` 按原配方推进，`validatePublish` 在步末时刻重新准备边界，`publish` 才提交物理场。[系统说明](../src/solver/system/SF_systemPrinter.cpp)与[逐字段说明](../src/app/application/SF_inspection.cpp)读取相同的选择、扩散率和实际半径。 |

这次改变的是边界求解方式。没有增加体源、方程、主未知量、时钟或外层循环。原有 `ILW` 仍按原来的选面和阶数执行，旧的多维齐次 Neumann 仍保留原偶延拓。新方法在一维也推进 Neumann 端点，故切换配置可改变端点离散及结果。原有状态视图、阶段工作区和误差检查继续使用。新增的每面偏置由标量调用持有，内层差分核无权触发边界或通信。公开输入增加一个枚举，空间绑定多接收一份对现有编译程序的只读引用。只接入串行单 patch，没有改变共享面唯一通量、状态及几何 COPY、残差或约束贡献 SUM。

## 4. 配置和可用范围

输入参考 [mixed32 的原始注册表](../test/ilw1215/mixed32/solvers/solvers.yaml)、[WHAT](../test/ilw1215/mixed32/solvers/equationRegistry.yaml)、[HOW](../test/ilw1215/mixed32/solvers/how.yaml)、[WHICH](../test/ilw1215/mixed32/solvers/which.yaml) 和[字段边界](../test/ilw1215/mixed32/fields/boundaries.yaml)。该输入有 `dye` 与 `salt` 两条扩散方程，\(D\) 分别为 0.03 和 0.08，左右面取 1，上下面取零梯度，前后为 `empty`。原文件使用 `ILW` 7，未改动、未运行。若以它为起点，在独立配置中将已注册的 `solvers/numerics.yaml` 改成

```yaml
SonicFile: {object: solver, type: numerics}
time: {default: forwardEuler}
boundaryReconstruction: {method: DiffusionParity}
```

原来的 `ScalarDiffusionCentral6` 绑定可保留。使用二阶差分时在已注册的 `solvers/which.yaml` 中为相应调用选 `ScalarDiffusionCentral2`。两种半径可在不同的纯扩散调用中共用同一外边界方法。定值随时间变化的单面示例如下，对面的条件可以独立给定，横向使用零梯度。

```yaml
# fields/boundaries.yaml 中的一个字段
dye:
  Left:   {type: fixedValue, value: 1, timeDerivative: 0.02}
  Right:  {type: fixedValue, value: 1}
  Bottom: {type: zeroGradient}
  Top:    {type: zeroGradient}
  Front:  {type: empty}
  Back:   {type: empty}
```

- 省略 `timeDerivative` 时取零。外边界缺省仍为 `Linear`。直接延拓需要显式选择，应用于所有活动面，不接受 `order` 或 `patches`。非均匀边界数据、截断物理线、周期接缝、IBM、MPI、非正扩散率、变系数和额外体源不在本实现中。`ScalarDiffusionCentral6Even` 有独立的对称模板，不能与本方法叠加。
- 同一交线上的两个均匀定值面必须具有相同的值，且随时间不变。此处各轴二阶导数都是某个定值面的切向导数，因而 \(\Delta u=0\)。同理，非零法向热流不能与横向均匀定值面平滑相交。缺少支撑或冲突会报错，不切换到其它算法。
- `fixedTemperature`、`adiabatic` 和 `heatFlux` 要求温度量纲。`fixedTemperature` 可给时间斜率，`adiabatic` 直接用零法向导数。`heatFlux` 通过 `q` 给定热流，当前导热系数由已绑定的 `perfectGas` 和 `const` 物性提供，取 \(k=\mu c_p/\mathrm{Pr}>0\)。温度端点和使用的域外温度必须为正。一般标量 `fixedValue` 和 `zeroGradient` 不需要气体 EOS。

## 5. 证据和未验收内容

`caffeinate -i cmake --build build --target sonicSolver -j 6` 已完成编译和链接。按仓库测试授权要求，本轮没有运行求解器、单测、诊断、架构检查或 `explain`。上文数值为解析示意。已有 ILW 算例的历史结果不作为直接延拓的验收。后续需要分别核对常值保持、非零时间斜率、热流方向、Neumann 端点及交线、各阶段输入和提交状态、局部阶数及全场误差。
