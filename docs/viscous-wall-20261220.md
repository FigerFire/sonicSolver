# 黏性定值速度边界与无滑移壁的共享 ILW 相容算法

## 先从壁面旁的一个速度点看起

平底壁上已知速度为零，离壁一格的速度是 1 m/s。若只知道这两个值，能否断定壁内一格的速度一定是 −1 m/s？线性剪切流可以。若压力梯度使速度沿法向弯曲，直接反号会把二阶导数强制为零，改变黏性项。

相容算法先问动量方程允许怎样的曲率。再看求解需要什么数据。独立速度与压力的平壁可能只缺壁压。存储密度、动量、总能量的高阶差分还需要壁外几层完整状态。圆柱旁则要辨认哪个内点与读点在壁的同一侧。

下文的 ILW 指用控制方程和边界条件共同确定缺失数据的逆 Lax–Wendroff 思路。IBM 指浸入边界方法。这里两类边界共用动量平衡，几何和写入位置各自处理。可先读[数学例子](MATHEMATICS.md)，再按需看[分侧样本如何存储](CODE_GUIDE.md#第五课物理壁压和虚拟样本存在哪里)与[已有证据](CHANGELOG.md)。

2026-12-20 编写，2026-12-21 补充匀速平面、定压开口、浸入面偏应力及均匀体力。已构建，尚无本轮数值验收。本文说明 `ViscousCompatibility`。原有 `ILW`、`ConstrainedTaylor` 和 `EulerILW` 的名称、适用方程和阶数见[边界定律表](boundary-laws.md)。

**谁调度**　控制层将 PIMPLE、PISO 或 SIMPLE 和局部壁面算法合到同一个数值系统。外层算法决定在哪个状态版本上求值。内置壁面配方决定如何取样、投影和发布。各空间算子只读已经准备好的数据。只有原时间配方推进时钟。

| 实际消费者 | 物理边界定律 | 需要的结果 | 本轮状态 |
| --- | --- | --- | --- |
| 五分量守恒量的空间求值 | 静止或切向匀速无滑移，独立热条件，常系数偏应力 | 整个外壁节点和法向各层的 \(Q\)，包括与对称面相交处的混合模板 | 串行二维、三维笛卡尔平壁，要求 Central6 黏性项 |
| 恒密度 Cell 动量预测、Rhie–Chow 和压力校正 | 整面给定恒定速度，按实际黏性项及法向对流求压力 | 普通速度端口给定 \(U_b\)，相容求值只发布物理 \(p_b\) | 同一平面可由整步压力校正或[逐阶段投影](pressure-rk-20261220.md)消费 |
| 恒密度定压开口 | `U.zeroGradient` 配 `p.fixedValue` | 速度端点及第一层域外压力。定压面的通量允许修正 | 按[法向相容式](pressure-opening-20261221.md)单独生成投影行 |
| 恒密度 Cell 的 Ghost IBM | 静止无滑移，常系数向量扩散或[偏应力散度](immersed-traction-20261221.md)，无热方程 | 分侧速度、表压样本及截断连接，保证两侧体积通量和校正响应为零 | 新接入二维截面和三维曲面。采用网格面近似，尚无数值验收 |
| 守恒 Ghost IBM | 静止无滑移，热条件随当前流体侧解释 | 按读点和目标分侧的完整虚拟状态 | 沿用原支撑，迁入共用数学和局部求值代码。历史证据见[三维记录](../test/ilw3d/README.md) |

上述路径共享局部算法和适用的相容方程。供体集合、压力尺度、曲率、实际黏性项或查询位置不同，不能要求输出逐位相同。这里的 ILW 使用由壁面定律和动量方程得到的空间相容条件，尚未对完整 Navier–Stokes 系统逐阶作时间微分。

## 1. 为什么已知壁面值后还要计算

令平壁为 \(y=0\)，流体在 \(y>0\)，\(n\) 指向流体。考虑静止壁附近的局部展开

\[
u=a xy,\qquad v=-a y^2/2,\qquad p=p_0-\mu a y .
\]

\(x,y\) 以 m 计，\(a\) 的单位为 \(\mathrm{m^{-1}s^{-1}}\)，\(\mu\) 为动力黏度，单位 Pa·s。这里 \(\nabla\cdot U=0\)，壁面 \(U=0\)，\(\partial_y p=-\mu a\)。这组局部数据满足壁面动量相容关系，只用来说明壁面附近的导数，未声称是整个流场的稳态解。

在壁面节点上直接写零速度是正确的。距壁面 \(h\) 的第一个域外点却有 \(u(x,-h)=-a xh\)、\(v(x,-h)=-ah^2/2\)。两个分量连奇偶性都不同。若当前空间算子只读取端点，就无需构造这些高阶域外值。恒密度定值速度面属于这种情形，仍需确定物理边界压力。定压开口还需要一层域外压力。对标量常系数热扩散，齐次 Neumann 条件和热方程可以导出偶延拓。能否直接复制或镜像取决于对应的方程与模板。

## 2. 从动量平衡到局部约束

独立 `U,p` 允许[均匀体力](pressure-force-20261221.md)。有力时以下压力梯度关系的右端增加 F=ρb。活动坐标先从供体压差中扣除 F·(x−x₀)，在目标点恢复。二维展向力单独加入速度约束。五分量热力壁面仍只接受无源动量和能量。

对静止、固定形状、无滑移壁，\(U_w=0\) 对时间的导数为零，壁面处对流加速度也为零。无体力及额外应力时，

\[
\rho(\partial_t U+U\cdot\nabla U)=-\nabla p+\nabla\cdot\tau
\quad\Longrightarrow\quad
\nabla p|_w=(\nabla\cdot\tau)|_w .
\]

[逐调用绑定](../src/solver/system/SF_systemBuilder.cpp)中的 `bindWallMomentum` 区分两种黏性项。[Cell 方程编译器](../src/solver/system/SF_cell.cpp)在解析项时将 [ViscousForm](../src/core/config/types/SF_termRecipe.h) 写入 [CompiledSpatialBinding::viscousForm](../src/solver/system/SF_numericalSystem.h)。局部相容、共享应力面装配和 `explain` 读取该数学形式。更换离散核的实现地址不会改变应力定律。

* 常黏度牛顿偏应力 \(\tau=\mu[\nabla U+(\nabla U)^T-\frac23(\nabla\cdot U)I]\) 给出 \(\nabla p=\mu[\Delta U+\frac13\nabla(\nabla\cdot U)]\)。沿用原 [IBM 壁面推导](ilw-3d-20261219.md#4-无滑移壁的目标是把二阶导数也算准)。
* 对独立速度方程 \(\partial_tU=\cdots-\nabla p/\rho+\nu\Delta U\)，按实际向量扩散项取 \(\nabla p=\rho\nu\Delta U\)。编译结果保留压力梯度除数和项系数。若是常系数应力散度，则取除数乘已编译项权重与常量系数之积。两条路径的 \(\mu\) 均须有限且为正。内置速度动量预制从常物性取得 \(\nu=\mu/\rho\)。显式声明的预测方程若已给出黏性常量，则用该项的数值及其权重，壁面投影本身不读取能量或导热系数。使用原生 `terms.diffusion` 时，已有物性读取规则仍要求选择 `transport`，`const` 的配置仍包含 `mu` 和 `Pr`。不会根据 PIMPLE 或主变量名字补上 \(\nabla\nabla\cdot U\)。

对有能量方程的守恒路径，热定律为 \(T_w=T_b>0\)、绝热、零温度梯度或给定热通量。以进入流体为正，\(q_\mathrm{in}=-k\,\partial_nT\)，其中 \(q_\mathrm{in}\) 以 \(\mathrm{W/m^2}\) 计，\(k>0\) 以 \(\mathrm{W/(m\,K)}\) 计。平壁热通量按 \(-q_\mathrm{in}/k\) 转成内法向梯度。IBM 的 `fixedGradient` 直接用 K/m 指定。零梯度和绝热在当前常导热系数下使用同一零导数约束。高阶温度信息来自内点，尚未用压缩功和黏性耗散构造能量方程的完整高阶相容递推。

### 匀速平面上的法向输运

以矩形通道左端为例，已知整面 \(U_b=(1,0,0)\,\mathrm{m/s}\)。流体在右侧，内法向速度 \(U_{bn}=+1\,\mathrm{m/s}\)。相同向量放在右端时 \(U_{bn}=-1\,\mathrm{m/s}\)。两面的边界值都已确定，但法向导数仍取决于内点。若仍把静止壁的动量相容式用于这两个面，就会漏掉对流携带的动量。

对恒密度的速度方程，令 \(a\) 为移到方程左边的自对流权重，\(\mathcal L\) 为实际向量 Laplace 或 \(\Delta+\nabla\nabla\cdot/3\) 算子。取 \(n\) 指向流体且 \(U_{bn}=U_b\cdot n\)。恒定的边界迹满足 \(\partial_t U_b=0\)、所有切向导数为零。利用连续性约束 \(\nabla\cdot U=0\) 展开守恒型对流项，有

\[
\begin{aligned}
\rho\,\partial_t U+\rho a\,\nabla\cdot(U\otimes U)&=-\nabla p+\mu\mathcal L U,\\
\left.\nabla\cdot(U\otimes U)\right|_b
&=\left.(U\cdot\nabla)U+U\,\nabla\cdot U\right|_b=U_{bn}\partial_n U,\\
\left.\nabla p\right|_b&=\mu\mathcal L U-m_n\partial_n U,\qquad m_n=(\rho a)U_{bn}.
\end{aligned}
\]

\(m_n\) 带符号，单位 \(\mathrm{kg/(m^2\,s)}\)。公式使用连续约束。中间预测场允许有散度，投影不会在每个供体上强制散度为零。[bindWallMomentum](../src/solver/system/SF_systemBuilder.cpp)从实际预测调用累加 `advectionDensity`，等于 \(-\rho\) 乘右端自对流权重之和。标准权重为 \(-1\)，没有自对流时 \(m_n=0\)。这一步不改变内点的迎风通量。

[PlaneWall](../src/solver/boundary/SF_planeWall.cpp)将 \(V=U-U_b\) 旋入局部标架，施加 \(V_b=0\)，并把 `normalTransport` 即 \(m_n\) 传给 [planeProjection](../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.h)。用下节的尺度和坐标，`project` 的动量约束行成为

\[
\nabla'\pi-\frac{\mu}{LZ_p}\mathcal L' V+\frac{m_n}{Z_p}\partial_Y V=0 .
\]

撇号表示对归一化坐标求导。二维的展向分量 \(V_z\) 没有展向压梯度，单独采用 \(\Delta' V_z-\mathrm{Pe}_n\partial_Y V_z=0\)，其中 \(\mathrm{Pe}_n=m_n L/\mu\)。两处的符号分别对应压力梯度行和速度方程行。法向一阶导数保留与黏性二阶导数相同的切向幂范围。较大的 \(|\mathrm{Pe}_n|\) 或畸长的采样窗可能放大条件数。秩和有限值检查不能保证给定网格上已解析边界层，也不能证明外流稳定。

守恒态只允许 \(U_{bn}=0\)。固定几何上的匀速切向壁仍满足 \(D_t U|_b=0\)，因此原动量约束适用。壁面精确写 \(U_b\)，外层将投影的相对速度还原为绝对速度再用 EOS 写动量和总能量。非零法向流动还需明确热力学入流或出流关系。曲面 Ghost 的该配方仍取静止无滑移，未借用平面法向输运项。

## 3. 定值速度的投影、精度与失效条件

设目标二阶导数的形式精度为 \(r\in[1,5]\) 的整数，取总次数 \(m=r+1\)。以锚点为原点建立正交坐标 \(X,Y,Z\)，\(Y\) 指向当前流体侧，坐标除以公共长度 \(L\)。二维有一个切向，展向速度仍作为独立分量保留。曲面用 \(Y=B(X,Z)\)，平面取 \(B=0\)。在固定空间标架先对基函数求导，再限制到壁面。在边界上施加以下线性约束。静止无滑移时取 `U_b=0` 和 `m_n=0`。

| 约束 | 保留的切向幂次数 |
| --- | --- |
| \(V=U-U_b=0\) | \(0\) 到 \(m\) |
| \(\nabla p-\mu\mathcal L V+m_n\partial_n V=0\) | \(0\) 到 \(m-2\) |
| \(T=T_b\) 或 \(\partial_n T=g\) | 定温至 \(m\)，法向梯度至 \(m-1\) |

令 \(\pi=(p-p_\mathrm{ref})/Z_p\)，\(p_\mathrm{ref}\) 是本次首个供体的压力，\(Z_p\) 的单位为 Pa·s/m。无量纲坐标中的动量约束含系数 \(\mu/(LZ_p)\)。守恒平壁用初始第一内层的平均 \(\rho c\)，排除横向物理边界和重复周期点。守恒 IBM 按每个槽的同侧供体在首次边界就绪时冻结平均 \(\rho c\)。独立压力用 \(Z_p=\mu/L\)。同一模板的压力整体加常数时，压差不变，结果也随之平移。表压允许负值，热力学闭合仍要求绝对压力和温度为正。

令 \(A\) 为有序供体的单项式矩阵，\(b\) 为各供体的局部变量，\(C c=d\) 为上述硬约束，\(c\) 为待求的多项式系数。权重作用于矩阵行和数据两边。

\[
\min_{Cc=d}\ \sum_j s_j^2\|(Ac-b)_j\|^2,\qquad
s_j=\frac{1}{1+\alpha\|\xi_j\|^2}.
\]

对 \(C^T\) 做 QR 得到特解 \(c_0\) 和零空间基 \(N\)。令 \(c=c_0+Nz\)，在加权矩阵 \(SAN\) 上作列主元 QR。目标行 \(B_\ell\) 的结果为 \(W_\ell b+(B_\ell-W_\ell A)c_0\)。其中 \(W_\ell\) 已包含数据侧的行缩放。非齐次热梯度保留仿射偏移。定温时拟合 \(T-T_b\)。压力和速度联合拟合，温度单独求值。没有温度需求时跳过整个热约束和投影。

[壁面投影](../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.cpp)组合[行缩放](../src/methods/math/discrete/SF_projectionScale.h)、[重复分量与多目标投影](../src/methods/math/discrete/SF_repeatedProjection.h)和[约束 QR](../src/methods/math/discrete/SF_constrainedProjection.h)。`projectMany` 让同一采样矩阵、同一组约束的各层查询共享分解。输出按目标再按分量排列。每组约束独立分解，单目标 IBM 使用同一入口。

若支撑形状随加密相似、投影有界、数据光滑且壁面约束匹配，\(m\) 次多项式再现对应局部值误差 \(O(h^{m+1})\)，二阶差分会放大 \(h^{-2}\)，由此得到 \(O(h^r)\) 的设计目标。联合拟合中还要检查压差缩放、不同物理量的误差传递及曲面近似。该估计不直接给出全场压力、温度或黏性残差的观测阶。Cell 原有梯度、扩散、对流和时间配方仍限制整机精度。

缺秩、约束误差大于 \(10^{-11}\)、再现误差大于 \(10^{-8}\)、缩放后的单行绝对权重和大于 \(10^6\) 或非有限值都会报告失败。这些是现有投影核的数值检查，不能代替稳定性分析。外延距离、非对称支撑和高阶权重会影响边界谱半径。当前仍沿用原有对流及扩散步长约束，没有新增时间稳定性保证。

## 4. 四轴如何接到生产代码

[组合入口](../src/app/application/SF_compose.cpp)解析 WHAT 和 STATE 后，调用 [addPlaneWalls](../src/solver/system/SF_presets.cpp) 展开逐面选择。浸入面由 [declareBoundary](../src/models/ibm/method/ghost/SF_wallContract.cpp) 声明。两者向已有的 [BoundaryClosureContract](../src/core/system/SF_equationIR.h) 提交 `ViscousWallLaw`，保留各自的发布端口。没有新增演化方程。

`BoundaryClosureContract::Publication` 区分物理边界、浸入 Ghost 写回和浸入分侧样本。只有后两者请求浸入重构端口。[运行配置](../src/app/application/model/SF_runtimeConfig.cpp)从编译后的分侧闭合取得 `ViscousWallRecipe`，[IBM 装配](../src/models/ibm/common/SF_methodSetup.cpp)将同一配方连同曲面类型和壁距种子层数传给模板。方程装配、解释和 IBM 初始化共用一次选择。

[resolveSpatialInputs](../src/solver/system/SF_numericalCompiler.cpp) 将外边界、浸入重构与共享面策略冻结到 [CompiledNumericalSystem::boundary](../src/solver/system/SF_numericalSystem.h)。原先从 `ConservativeExecutionInputs` 取边界方案的标量、速度压力响应、IBM 和输出现在共用这个入口。只有需要守恒装配时才绑定守恒近壁通量、气体常量与输运参数。已解析的外边界和 Ghost 各给出 Taylor 需要的外层数，公共 `requiredHaloWidth` 取两者与空间算子半径的最大值。[网格与 IBM 初始化](../src/app/application/model/SF_runtimeConfig.cpp)以及边界管线都读取该结果。仅生成网格时尚无求解计划，使用同一个[层数公式](../src/core/config/SF_numericsPolicy.h)和配置中的对流模板。黏性相容的目标阶用于决定局部多项式及供体数量，不强制增加 Taylor 层。

| 层次 | 生产入口与职责 |
| --- | --- |
| WHAT | 壁面速度、热定律和动量平衡。`bindWallMomentum` 在逐调用编译后核对实际预测响应、应力形式、源项和物性。缺少能力直接报告。 |
| STATE | 守恒路径借用当前 \(Q\) 的原始量视图。Cell 路径读取同一几何上的物理或预测 \(U\) 及当前物理 \(p\)。IBM 的读点、目标和可见性来自已分类几何。 |
| HOW | [压力预制](../src/solver/system/SF_pressureCoupling.cpp)或显式阶段调用决定什么时候准备边界。[ViscousWallRecipe](../src/core/config/types/SF_boundaryReconstruction.h) 的固定局部顺序由 [WallEvaluation::apply](../src/solver/boundary/reconstruction/ILW/SF_wallAlgorithm.h) 执行。每条线或槽先收集供体，再求所有目标，最后写入所属端口。 |
| WHICH | [PlaneWall](../src/solver/boundary/SF_planeWall.cpp) 和 [ViscousStencil](../src/models/ibm/method/ghost/SF_viscousStencil.cpp) 确定几何、局部坐标和目标位置。共用 [WallProjection](../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.h) 和 QR、单项式、点积内核。 |
| 解释 | [系统输出](../src/solver/system/SF_systemPrinter.cpp)读取已经绑定的边界声明、局部操作、黏度和响应调用。`explain` 不加载投影行，几何、供体和秩在运行绑定时继续检查。 |

### 外壁如何选支撑

[PlaneWall 构造函数](../src/solver/boundary/SF_planeWall.cpp)检查完整单面、活动法向、正向均匀笛卡尔间距和流体标记。取 \(d=m+1=r+2\) 个严格法向内点。每个活动切向取不小于 \(d\) 的最小奇数 \(w\)。非周期方向避开两端物理节点，靠近端部时整体平移采样窗。周期切向从 \(N-1\) 个独立位置选取供体，索引按周期回绕。一个供体集含 \(d\,w^{D-1}\) 个点，\(D=2\) 或 3。

法向物理节点数至少为 \(d+2\)。每个非周期切向至少 \(w+2\) 个物理节点，周期切向至少 \(w+1\) 个。实际算子及对称反射还可能要求更宽的支撑。取 \(L=d\max_j h_j\)，其中 \(h_j\) 是各活动方向间距。局部采样偏移相同的节点共用投影权重。守恒端口目标为 \((0,-\ell h_n/L,0)\)，\(\ell=0,\ldots,NG\)。定值速度的 Cell 端口只用 \(\ell=0\)。法线始终指向流体，最大索引一侧必须对法向速度和坐标同时变号。

* [守恒应用器](../src/solver/boundary/SF_applicator.h)让逐场写入跳过已声明的平壁。`PlaneWall::apply(Field&)` 在端点精确写给定速度和指定的定温值，外层采用还原后的投影速度。通过[已绑定状态模型](../src/models/physics/fluidStateModel/SF_singleFluidStateModel.cpp)的 `conservativeFromVelocityPT` 从 \(U,p,T\) 重建 \(\rho,\rho U,\rho E\)。横向交棱要求线性对称或周期。整面完成后，[对称延拓](../src/solver/boundary/SF_boundary.cpp)发布混合导数需要的双轴外层。
* [守恒管线](../src/solver/boundary/SF_pipeline.cpp)继续执行物理边界、halo COPY 和已声明的 Ghost 重构。与静止 Ghost 共存时核对外壁到供体的线段可见性。曲面或双面薄板仍由 IBM 选择各自供体和局部标架，`ViscousStencil::publish` 写本阶段的分侧样本，不覆盖物理 \(Q\)。
* [Cell 绑定](../src/solver/algorithm/scalar/SF_cellBinding.cpp)中，`bindPressure` 核对整面定值速度并扩充压力边界掩码。外壁内部节点由投影写 \(p\)，交线沿用横向的普通压力条件。覆盖检查包含投影面，普通零梯度选取供体时则排除该面法向，沿横向读取已经发布的壁压。定值速度面由通用 Cell 代码补齐存储区域的近邻外层，这些外层没有高阶相容精度。另选[定压开口](pressure-opening-20261221.md)时，`bindOpening` 将该面的速度交给法向投影，第一层域外压力也由该投影独占写回。相交的两块相容壁面暂缺联合外壁定律。

### 在 PIMPLE 中读哪个版本

以下顺序对应内置恒密度预制。若选 `SSPRK3` 或 `classicalRK4`，步骤 2 到 4 的预测和校正部分由[同一计划的阶段循环](pressure-rk-20261220.md)执行。每阶段冻结显式候选量，按本阶段的有效时间系数更新响应，时钟仍在步末提交。SIMPLE 每轮一次校正，PISO 单次预测，PIMPLE 可在外迭代中重复预测和内校正。[压力数值操作](../src/solver/algorithm/pressure/SF_pressureOperators.cpp)没有自己的外迭代。

1. 需要初始输出时，[单场装配](../src/app/application/execution/SF_singleFluid.cpp)等到[公共执行入口](../src/app/application/execution/SF_flowLoop.cpp)绑定好空间端口，依次请求物理 \(U,p\) 的 `prepareSpatial`。只输出初值时在首个计划步骤前返回。
2. `CellEquationExecution::evaluate` 在梯度读取前准备 \(U^k,p^k\)。`advance` 生成预测速度，准备该版本的端点后记录预测响应代次。PISO 可将预测写到物理目标，SIMPLE 和 PIMPLE 可用 Working。预测面通量由 [FaceFluxExecution::predict](../src/solver/algorithm/SF_faceBinding.cpp) 读取已发布的输入。
3. `preparePressureBoundary` 根据预测代次选择速度。第一次使用本轮预测，`correctVelocity` 写回物理 \(U\) 后用该速度重新发布壁压，再使 Working 失效。同一次预测的下一次内校正读取已修正的物理 \(U\)。`preparePressureUpdate` 在压力内点更新和参考压力恢复后刷新壁压。
4. 松弛改变 \(U,p\) 时，`applyRelaxation` 更新边界，`restoreFluxConsistency` 按原压力算法恢复通量。`commitStep` 准备最终端点。边界缓存同时核对本步准备记录、时间、压力代次、速度视图身份和代次。`prepareResponseBoundary` 用 `Read` 标记对就绪版本的读取。就地更新尚未发布新代次时，`VelocityChanged` 或 `PotentialChanged` 触发对应的重算。两场一起松弛时，`PairChanged` 先更新速度边界，再用本轮两场更新壁压和分侧样本。未选相容壁面的独立边界保留既有同步点。

考虑 \(U=U^*-r_{AU}\nabla\delta p\)。固定法向速度给出 \(r_{AU}\partial_n\delta p=n\cdot(U^*-U_b)\)。本实现先满足 \(U^*_b=U_b\)，[Rhie–Chow](../src/solver/discretization/pressure/SF_rhieChow.h) 在该面取 \(\phi=U_b\cdot S\)。该通量可以非零，面修正系数始终为零。压力矩阵右端保留预测通量，左端跳过该面，修正量沿用内侧值。相容压力未登记为压力定值开口，不能消除压力零空间。纯速度边界仍由原参考压力机制定标。此处 \(\partial_n\delta p=0\) **不推出** \(\partial_n p=0\)。

在定值速度面，[显式自对流](../src/solver/discretization/SF_cellEquation.h)的候选通量、CFL 和 Rhie–Chow 共用 [volumeFlux](../src/methods/numerics/structured/SF_canonicalFace.h)。此前显式对流取内点与端点的速度平均，在静止壁上可能留下虚假的法向通量。现在取给定速度与有向面面积的点积。内部面和定压开口的显式对流保留中心速度插值。

若所有压力修正边界均为 Neumann，未定标的校正矩阵满足 \(\mathbf 1^T A=0\)。将所有连续性行求和时，内部面一正一负抵消，右端相容条件就是净流出量为零。对已绑定平面投影或分侧 Ghost 的串行压力路径，[assemblePressure](../src/solver/algorithm/pressure/SF_pressureOperators.cpp) 在替换参考行前调用 [requireBalancedBoundaryFlux](../src/solver/algorithm/SF_faceBinding.cpp)。它读取当前校正工作区的有向体积通量，沿轴低端取负、高端取正，排除内部面和封闭的浸入面。用补偿求和检查

\[
\left|\sum_{f\in\partial\Omega}\phi_f^\mathrm{out}\right|
\le 128\,\epsilon_\mathrm{double}\sum_{f\in\partial\Omega}|\phi_f^\mathrm{out}| .
\]

容差仅用于浮点累加误差。违反条件会报告净流量和绝对通量之和，不修改任何给定速度。是否有定压开口由实际连接一个活动压力行且未封闭的面决定。孤立角点或外层标记没有矩阵响应。存在真实定压开口时，该面能响应压力校正，预测通量不受上述零和限制。若浸入面分隔了多个连通区，当前单一参考行不能独立定标这些区域，要求每个区域均能连到实际定压面。

### 恒密度压力校正如何读取浸入面

例如一张固定薄板穿过相邻的流体点 \(i,j\) 之间，两点都要解 \(U,p\)，两侧压差可以非零。把 \(j\) 的存储改成从 \(i\) 一侧外推的值会破坏另一侧解。把 \(j\) 的真实压力直接放进 \(i\) 的中心差分又会穿过薄板。这里分别决定两件事。

1. **模板可以读哪个值**　[ImmersedLinks](../src/solver/boundary/SF_immersedLinks.cpp)在固定网格上逐个登记求解节点向各个活动轴两侧的一格邻居。绑定使用 [ViscousStencil::bindSample](../src/models/ibm/method/ghost/SF_viscousStencil.cpp) 的二维截面或三维曲面首次截交。若连接两端都参与求解，正反查询必须对是否截断给出相同答案。槽号可以不同。一个实心物体内部的节点本身不进流体方程。
2. **哪个面允许通量通过**　用轴和低端节点标识有向网格面 \(f\)。定义 \(\chi_f=1\) 表示两节点之间的连线被壁面截断，否则为零。两侧只能共享一个 \(\chi_f\)。固定无滑移时，截断面不传递体积通量，压力矩阵也不能把两侧未知量连起来。

以向量扩散为例，投影用的定律为 \(U_w=0,\ \nabla p=\mu\Delta U\)。若改为常黏度偏应力，还要保留速度散度的梯度，并为虚拟端点的切向差分增加同侧读点，见[分侧面牵引](immersed-traction-20261221.md)。沿用曲面标架、局部长度和同侧可见性检查，排除规则外边界节点。二维 \(L=(r+3)\max h_j\)，三维采用同样的半径和多面公共锚点。每个槽使用 \(Z_p=\mu/L\)。无需声速，绑定时就能分解投影矩阵。每次 [publishVelocityPressure](../src/models/ibm/method/ghost/SF_viscousStencil.cpp) 仅读相应版本的自由内点，发布全局速度分量和表压。二维将局部切向、法向速度旋回全局坐标，三维使用全局笛卡尔分量。没有求温度、写入物理固体点或将另一侧流体解替换为 Ghost。

设 \(s\) 为轴向正负号，\(j=i+s e_d\)，\(d\) 为坐标轴，\(e_d\) 为索引方向的单位步长，\(h_d\) 是网格间距。用 \(\widetilde w_{i,s,d}\) 表示从 \(i\) 向 \(j\) 读取的 \(w=U,p\)。连接可通时取物理 \(w_j\)，被截断时取本侧虚拟样本。在当前均匀正交网格上，[Cell 空间离散](../src/solver/discretization/SF_cellEquation.h)的导数等价于

\[
(\partial_d p)_i \simeq \frac{\widetilde p_{i,+,d}-\widetilde p_{i,-,d}}{2 h_d},
\qquad
(\Delta U)_i \simeq \sum_d \frac{\widetilde U_{i,+,d}-2U_i+\widetilde U_{i,-,d}}{h_d^2}.
\]

代码依旧用原来的坐标度量及面面积与体积。黏性模板使用虚拟速度以保留剪切。对流使用的体积通量在截断处为零。`candidateFlux` 和 CFL 的对流部分使用相同标记。在绑定浸入面的串行路径中，速度候选通量和预测面共用 [ImmersedLinks::assemblesFace](../src/solver/boundary/SF_immersedLinks.h) 的归属规则。低端有流体方程行时由低端计算，否则由高端计算。每个连通面的通量只生成一次，两个相邻的流体行分别以相反符号读取。被薄板隔开的两侧各有自己的壁面牵引。连续性所用的 [Rhie–Chow 面](../src/solver/algorithm/SF_faceBinding.cpp)在可通的面上仍使用原预测公式，其中两端的物理压力梯度也从本侧读。对无滑移截断面，令预测通量 \(\phi_f^*=0\)，响应 \(a_f=0\)。\(\phi\) 的单位为 \(\mathrm{m^3/s}\)，\(a_f\) 的单位为 \(\mathrm{m^3/(s\,Pa)}\)。从低端 \(l\) 指向高端 \(h\) 的[通量修正](../src/solver/discretization/pressure/SF_rhieChow.h)和流体点的压力行满足

\[
\phi_f=\phi_f^*-a_f(\delta p_h-\delta p_l),\qquad
\sum_{f\in\partial i}a_f(\delta p_i-\delta p_j)
=-\sum_{f\in\partial i}\sigma_{if}\phi_f^* .
\]

\(\sigma_{if}=1\) 表示有向面从当前点向外，反之为 \(-1\)。定压开口的 \(\delta p_j=0\)。[PressureOperators::assemblePressure](../src/solver/algorithm/pressure/SF_pressureOperators.cpp)核对截断面通量与响应均为零并跳过该面，即使两端都是流体。速度校正求 \(\nabla\delta p\) 时，遇到截断连接就取当前读点的 \(\delta p_i\) 作为该方向的虚拟修正量。这使网格面上的法向差为零。该值不参与物理压力梯度和壁面动量相容投影。

**几何含义与限制**　这是在未切割的网格体积上关闭截断连接。动量模板用实际曲面求交，通量与压力修正按网格面封闭。没有计算切割体积、部分开口面积或曲面上真实法向的压力修正积分。斜壁和曲壁的阶梯形通量边界可能成为主误差，不能把局部投影的目标阶当成整机阶数或壁面载荷精度。显式黏性步长仍基于原离散对角估计，未包含投影行谱半径。当前只接通静止串行二维或三维、恒密度、均匀笛卡尔、一格中心梯度和常系数向量扩散或常黏度偏应力，以及已有的一阶迎风自对流。没有接入变黏度、湍流应力、其它跨壁输运、运动几何或 MPI。外边界的切向连线也必须畅通，以免开口处的梯度穿过薄板。与规则平壁共存时，逐个检查平壁至供体的可见性。

[压力编号](../src/solver/algorithm/pressure/SF_pressureOperators.cpp)只给实际求解的流体内点分配行。`checkPressureComponents` 沿未截断的连接检查连通性。每个分区都能到达定压开口时无需参考行。全局纯 Neumann 系统目前只能处理一个连通区域和一个参考行。孤立点、多块缺少独立参考的流体、外边界被物体截断、可见支撑不足和没有任何截断的活动 Ghost 配置都显式拒绝。外边界本身仍须由用户提供相容的整体流量条件。几何约束失败时不会改用穿壁邻点、任意压力钉扎或低阶反射。

## 5. 最小配置改动

以下是已有可执行单流体 case 的替换片段。假定网格中 `bottom` 为完整物理面，字段、模型、网格和求解器子文件均已在各自母 registry 注册。原有其它面、初值、运行控制、线性求解器与耦合计数仍须提供。以下内容未用作本轮算例。

**守恒量示例**　使用五分量守恒量、质量动量能量方程、`perfectGas`、`hConst` 和 `const`。需要正的 \(\mu\) 和 \(k\)。在 `solvers/numerics.yaml` 中选择下列配方。

~~~yaml
SonicFile: {object: solver, type: numerics}
time: {default: classicalRK4}
terms:
  convection: weno5LaxFriedrichs
  diffusion: central6Explicit
boundaryReconstruction:
  method: Linear
  patches:
    bottom: {method: ViscousCompatibility, order: 3}
~~~

在 `fields/boundaries.yaml` 中给这个面指定速度和一种热定律。此处各字段下只列出改动面。

~~~yaml
SonicFile: {object: fields, type: boundaries}
U:
  bottom: {type: noSlip}
T:
  bottom: {type: fixedValue, value: 300.0}
~~~

静止壁的 `U` 还可写 `{type: noSlipWall}` 或 `{type: fixedValue, value: [0, 0, 0]}`。温度可以改成 `{type: adiabatic}`、`{type: zeroGradient}`、`{type: fixedTemperature, value: 300.0}` 或 `{type: heatFlux, q: 100.0}`。最后一个示例代表 \(100\,\mathrm{W/m^2}\) 向流体传热。`wallHeatFlux` 是另一类能量源。不要在同一面再提供 `p`、`rho`、`rhoU` 或 `rhoE`，包括从 `default` 展开的条件。

**恒密度压力示例**　选择 `U,p`、`Momentum,Continuity`、`rhoConst`、`const`，使用已有的 SIMPLE、PISO 或 PIMPLE 预制和压力线性求解配置。以下选用内置的常系数向量扩散。

~~~yaml
SonicFile: {object: solver, type: numerics}
time: {default: partitionedFixedEuler}
terms:
  convection: primitiveUpwind1
  diffusion: central2Explicit
boundaryReconstruction:
  method: Linear
  patches:
    bottom: {method: ViscousCompatibility, order: 3}
~~~

也可将本例的 `time.default` 选为 `SSPRK3` 或 `classicalRK4`，需满足[压力阶段约束](pressure-rk-20261220.md#4-配置与能力边界)。

下面给出二维矩形通道的字段边界片段。假定左右为压力开口，上壁保留普通条件，前后为非活动面。`bottom` 的压力由动量相容求值，不在 `p` 下另写 `bottom` 或覆盖它的 `default`。该面没有 `T` 等热条件。

~~~yaml
SonicFile: {object: fields, type: boundaries}
U:
  bottom: {type: noSlip}
  top: {type: fixedValue, value: [0, 0, 0]}
  left: {type: zeroGradient}
  right: {type: zeroGradient}
  front: {type: empty}
  back: {type: empty}
p:
  top: {type: zeroGradient}
  left: {type: fixedValue, value: 1.0}
  right: {type: fixedValue, value: 0.0}
  front: {type: empty}
  back: {type: empty}
~~~

**恒密度压力加 Ghost**　在上述压力示例基础上，向 `models/` 的母 registry 注册 `IBM: {type: IBM, file: models/IBM.yaml}`，示意几何文件必须换成实际位于网格内部的闭合几何。外壁的选择与浸入面独立。仅使用浸入面时，外面可以保留各自的普通条件。

~~~yaml
SonicFile: {object: models, type: IBM}
IBM:
  enabled: true
  type: ghost
  wallClosure: stationaryNoSlip
  boundaryReconstruction: {method: ViscousCompatibility, order: 3, surface: closed}
  geometryFiles: [mesh/geometry/obstacle.stl]
~~~

这里刻意省略 `temperature`，由[输入解码](../src/app/application/model/compatibility/SF_ibmConfig.cpp)声明无热方程的机械闭合。若是无厚度的双面开曲线或曲面，用 `surface: sheet`。启用时须有至少一个实际截断位置。求解完整能量的守恒态必须给 `temperature` 或采用原有的 `stationaryNoSlipAdiabatic` 简写。显式绝热代表热定律，不能拿它替代恒密度纯机械闭合。两条路径均不配置 `normalSearch`、`nearWallFlux` 或 `nearWallFluxMethod`。当前局部目标阶 1～5，与压力路径的一阶对流、二阶差分和压力投影误差相互独立。

### 整面匀速定值示例

在上述恒密度压力配置中，把 `patches` 下的 `bottom` 改为 `left: {method: ViscousCompatibility, order: 3}`。左端给定 \(1\,\mathrm{m/s}\) 的入流，右端给定零表压，横向面提供普通零梯度。以下片段替换前例的字段边界，面名必须与实际二维网格一致。

~~~yaml
SonicFile: {object: fields, type: boundaries}
U:
  left:   {type: fixedValue, value: [1, 0, 0]}
  right:  {type: zeroGradient}
  bottom: {type: zeroGradient}
  top:    {type: zeroGradient}
  front:  {type: empty}
  back:   {type: empty}
p:
  right:  {type: fixedValue, value: 0.0}
  bottom: {type: zeroGradient}
  top:    {type: zeroGradient}
  front:  {type: empty}
  back:   {type: empty}
~~~

左端不给第二份 `p`。`U` 端点的定值在横向零梯度之后写回，交线上的压力由横向条件提供。若相交条件对同一速度节点给出不同定值，绑定会报错。

守恒态可在前述 `bottom` 平面采用如下片段。假定法向为 \(y\)，\(x\) 已作周期配对，\(z\) 为非活动方向，几何不动。

~~~yaml
U:
  bottom: {type: fixedValue, value: [1, 0, 0]}
T:
  bottom: {type: zeroGradient}
~~~

如果 \(x\) 端面改成对称面，交线同时要求 \(U_x=0\) 和 \(U_x=1\)，该组合会在几何绑定时报错。以上片段说明输入及兼容条件，未作为算例运行。

右端同时选用 `ViscousCompatibility` 时，`U.zeroGradient` 配 `p.fixedValue` 可使用[法向投影的示例](pressure-opening-20261221.md#4-配置和实际调用顺序)。它需要 `order+3` 个法向内点。以下定值速度面的支撑要求只针对给定速度的分支。

### 选择和拒绝条件

* [读取与回写](../src/infrastructure/io/case/SF_boundaryInput.h)要求在 `patches` 中逐面选择，`order` 必须显式给出整数 1～5。外边界省略整个重构块时仍用 Linear。`order: 3` 在这里使用四次多项式、五个法向内点和每个切向五个点。它与普通 `ILW` 的 3、5、7、9 阶选择含义不同。
* 距离权重系数默认 \(\alpha=12\)。已注册且启用的 [models/ILW 投影系数](boundary-io.md#共享投影系数与旋转壁面2026-12-17) 可显式设置非负有限值。零表示等权。该系数不启用任何面。IBM 使用自己的 `IBM.boundaryReconstruction` 和 `wallClosure`，见[配置示例](boundary-io.md)。
* [逐场解码](../src/app/application/model/compatibility/SF_fieldConfig.cpp)禁止多写入者、时变数据和用非零速度冒充 `noSlip`。`fixedValue` 要求全局坐标下的三个有限分量。守恒能量壁面需要热定律，纯机械壁面没有热端口。当前平壁限串行、单 patch、固定几何、常物性、无额外壁面源或湍流应力。守恒路径支持线性对称或周期切向，周期回绕与 Ghost 共用的可见性检查尚未实现。独立压力路径没有周期支撑。支撑不足时不会换成镜像、降阶或其它压力算法。
* 上述 Cell 路径要求真实的 `grad(p)/rho` 响应和一个常系数黏性项。[分阶段 RK 处理](pressure-rk-20261220.md)限独立的恒密度速度压力系统。本次新增的浸入闭合只覆盖固定的 Ghost 分侧样本，未提供 forcing、DLM 或 KKT。任意逐场 `fixedValue` 或 `zeroGradient` 也不能自动转换成耦合的 Navier–Stokes 边界。

## 6. 变更范围与证据

| 审阅项 | 本次变化 |
| --- | --- |
| 层次与数学作用 | 控制层、边界算法、离散数学和运行绑定。改变边界求解方式，不增加体方程、体源或新的时间参与者。 |
| 状态归属 | 物理量仍由 `StateBundle` 的原有存储持有。预测器保留 Working 和响应。几何、投影权重及临时缓冲由各次绑定和边界求值拥有。 |
| 执行顺序 | 原规则面逐场闭合。选中的平壁在首个消费者前联合准备。初值输出可等待绑定。多次校正显式追踪已写回的预测代次。原有 Ghost 仍在物理边界和 halo 之后发布。新增的 U,p 分侧样本在同一预测或校正版本的物理边界和 halo 就绪后发布，截断标记在绑定时冻结。 |
| 接口与依赖 | 外边界增加逐面 `ViscousCompatibility`。原 IBM 私有 `SF_wallPolynomial` 迁入 `solver/boundary/reconstruction/ILW`。外壁与 IBM 共同使用 `SF::Boundary::ILW`，[网格几何](../src/core/mesh/SF_meshBoundaryGeometry.h)向普通 ILW 和通量模板提供节点分类查询，边界模块不依赖 STL 实现。原单目标投影调用仍可用。`ViscousStencil` 构造函数改收数学配方和几何参数，相应更新独立验收源码的调用、头文件和命名空间，未更改基准数据。Cell 绑定借用闭合契约，压力准备接收真实速度视图。[分侧端口](../src/core/interfaces/SF_stencilBoundary.h)增加可见性查询与独立 U,p 发布，梯度核可读已绑定的连接表。 |
| 并行与数学 | 不改变 canonical face、GlobalDof、状态和几何 COPY、贡献 SUM。新增组合只开放串行。平壁增加了新的数值定律，守恒 IBM 保留原约束、几何和支撑。压力 IBM 排除固体自由度，按截断连接改变压力矩阵邻接、速度扩散和面通量。多目标分解与单目标路径的数值一致性尚未实测。 |
| 12 月 21 日扩展 | 原来整面只接受零速度。现在 `ViscousWallLaw` 还保留全局定值及自对流权重，`planeProjection` 末尾可传带符号的法向输运系数，默认零。原取样顺序和时钟不变。压力矩阵替换参考行前增加通量相容检查。原静止壁和静止 Ghost 的局部动量约束仍按零输运取值。相容定值速度面的显式体积通量改用给定速度。`prescribed` 区分给定速度和给定表压。Cell 数据端口拒绝未实现的 `timeDerivative`。 |
| 构建 | 在仓库根目录执行 `caffeinate -i cmake --build build --target sonicSolver -j 6`，CLI 编译和链接成功。移除间接包含后曾暴露模板查询缺少显式声明，已改为直接引用网格几何并重建。此环境使用可用的 macOS SDK，未启用 OpenMP。构建过程中有 JSON 库的弃用警告。没有执行求解器。 |
| 回归和未覆盖范围 | 按仓库第 35 条未运行算例、单测、诊断、架构检查脚本或 `explain`。既有[三维 IBM 记录](../test/ilw3d/README.md)仅覆盖变更前所列工况。没有本轮的阶数、稳定时间步、全场收敛、压力校正误差或性能测量。 |

后续可在用户指定算例后，先核对解析壁压和表压平移，再分别比较压力预测、每次内校正及松弛后的 \(U_w,p_w,\phi_w\) 与连续性。对压力 IBM 另查双向截交、薄板两侧独立读值、截断面零通量和零矩阵响应、各区参考压力与离散质量余额。对守恒量逐阶段比较边界就绪 \(Q\)、候选和唯一面通量、方向残差、总残差及质量动量能量。几何、数据、尺度和查询点一致时才比较两种支撑上的投影行。含有物理定律变化的结果与纯重构回归分开记录。
