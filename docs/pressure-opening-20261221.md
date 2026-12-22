# 恒密度压力开口的零梯度速度与定值压力

## 先分清出口处的三个位置

沿通道向右走，依次经过最后一个内点、出口端点、第一层域外点。给定出口压力，只确定中间那一点。给定速度零梯度，只说明速度在这里沿法向的一阶变化为零。两者合起来，仍需要求出端点速度和外侧压力。

可以把下面的推导分两遍读。第一遍只看连续性怎样限制端点速度的曲率。第二遍再看动量方程如何把速度的三阶导数换成压力的二阶导数。这就解释了为什么开口要比定值速度面多取一个法向内点。

[手算例子](MATHEMATICS.md)给出错误复制外压时的梯度偏差。[开口代码讲解](CODE_GUIDE.md#第五课物理壁压和虚拟样本存在哪里)指出哪个结果写入第一层外点。[验证记录](CHANGELOG.md)列出还需测量的量。

2026-12-21。`ViscousCompatibility` 的规则外边界分支。本文只讨论已声明恒密度连续性约束和黏性动量方程的 `U,p` 系统。与[定值速度平面和静止 Ghost](viscous-wall-20261220.md)共用局部算法顺序。

## 1. 为什么还需要域外压力

考虑二维矩形通道右端，外部给定表压 \(p_b=0\) Pa，速度各分量满足 \(\partial_n U=0\)。令 \(n\) 始终指向流体，右端 \(n=-e_x\)。\(s\) 为沿 \(n\) 的距离，\(s=0\) 在物理端点，内点 \(s=h,2h,\ldots\)，第一层域外点 \(s=-h\)。\(h>0\) 的单位为 m。

若附近 \(p=p_b+bs\)，其中 \(b\) 的单位为 Pa/m，在外层重复写 \(p_b\) 会使中心差分 \([p(h)-p(-h)]/(2h)\) 只返回 \(b/2\)。实际的 [Rhie–Chow 面预测](../src/solver/discretization/pressure/SF_rhieChow.h)在定压开口读取内点和端点的物理压梯度。[中心梯度核](../src/methods/numerics/structured/SF_vectorCalculus.h)在端点需要第一层域外压力。当前动量模板只需要开口的速度端点。给定 \(p_b\) 和零速度梯度后，仍要确定 \(U(0)\) 和 \(p(-h)\)。

## 2. 从连续性和动量得到法向约束

令 \(V=U\cdot n\)，\(U_\parallel=U-Vn\)，\(\nabla_\parallel\) 为平面切向梯度。恒定密度 \(\rho>0\) 的单位为 kg/m³，速度单位 m/s，常动力黏度 \(\mu>0\) 的单位为 Pa·s。用 \(a\) 表示移到左端的无量纲自对流权重。无体源时

\[
\begin{aligned}
0&=\nabla\cdot U=\partial_s V+\nabla_\parallel\cdot U_\parallel,\\
\rho [\partial_t U+a(U\cdot\nabla)U]&=-\nabla p+\mu\Delta U .
\end{aligned}
\]

用到 \(\nabla\cdot U=0\) 后，守恒型自对流与上式相同。常黏度牛顿偏应力散度中的 \(\mu\nabla(\nabla\cdot U)/3\) 及其法向导数在连续约束下为零。内点仍按实际选中的向量扩散或偏应力项离散。

取光滑、固定平面，沿整面给出 \(\partial_sU=0\)。对连续性取一次法向导数，得到

\[
\partial_s^2 V=-\nabla_\parallel\cdot(\partial_s U_\parallel)=0 .
\]

再对法向动量取一次法向导数。边界数据对时间恒为零，故 \(\partial_t\partial_s V=0\)。自对流项满足

\[
\partial_s[(U\cdot\nabla)V]
=(\partial_s U)\cdot\nabla V + U_\parallel\cdot\nabla_\parallel\partial_s V
+V\partial_s^2 V=0 .
\]

黏性项中的 \(\Delta_\parallel\partial_s V\) 也为零。于是所需的线性相容条件为

\[
\boxed{\partial_sU=0,\qquad \partial_s^2 V=0,\qquad
       p(0)=p_b,\qquad \partial_s^2 p=\mu\,\partial_s^3 V .}
\]

最后两个导数乘以相应系数后量纲均为 Pa/m²。右端用 \(V=-U_x\)，左端用 \(V=+U_x\)。符号只在局部变换时处理。以上是从连续约束与边界的时间不变性推得的法向条件。预测场无需逐点满足离散零散度。本实现没有对全部切向动量作高阶时间递推，也没有把 \(\partial_s p\) 置零。

## 3. 法向投影怎样算

选 \(r=\text{order}\) 为 1～5 的整数。取 \(d=r+3\) 个严格内点，\(L=dh\)，无量纲坐标 \(Y=s/L\)，\(Y_j=j/d\)，\(j=1,\ldots,d\)。速度用 \(r+2\) 次普通幂级数，压力差 \(\pi=p-p_b\) 用 \(r+1\) 次。法向只用一条直线，两个和三个空间维度采用同一公式。

以 \(v_k\) 表示 \(V(Y)\) 的 \(Y^k\) 系数，\(c_k\) 表示 \(\pi(Y)\) 的系数。速度各分量的一次项为零，法向速度还要求 \(v_2=0\)。压力满足

\[
c_0=0,\qquad \frac{2c_2}{L^2}=\mu\frac{6v_3}{L^3},
\qquad c_2=\frac{3\mu}{L}v_3 .
\]

速度比压力多保留一阶，使三阶速度导数和二阶压力导数的形式截断误差都为 \(O(h^r)\)。这是光滑、网格相似、投影有界和使用准确内点时的局部目标。实际速度端点、第一层外压的相应目标为 \(O(h^{r+3})\) 和 \(O(h^{r+2})\)。中心压梯度本身仍为二阶，迎风对流仍为原有阶数。

[PressureOpening 构造函数](../src/solver/boundary/reconstruction/ILW/SF_pressureOpening.cpp)用[公共行权重](../src/methods/math/discrete/SF_projectionScale.h) \(w_j=1/(1+\alpha Y_j^2)\) 同时缩放采样矩阵和数据。[约束 QR](../src/methods/math/discrete/SF_constrainedProjection.h)求解三组线性最小二乘，目标为最小化 \(\sum_j w_j^2 e_j^2\)。切向和展向共用一次项为零的速度行。法向投影同时提取端点和 \(v_3\)。压力投影先给二次项单位约束，通过仿射偏移 \(b_2\) 得到该系数的响应。设得到的行分别为 \(W_t,W_n,W_3,W_p\)，运行时使用

\[
\begin{aligned}
U_\parallel(0)&=U_{\parallel,1}+\sum_j W_{t,j}(U_{\parallel,j}-U_{\parallel,1}),\\
V(0)&=V_1+\sum_j W_{n,j}(V_j-V_1),\\
p(-h)&=p_b+\sum_j W_{p,j}(p_j-p_b)
+\frac{3\mu b_2}{L}\sum_j W_{3,j}(V_j-V_1).
\end{aligned}
\]

常速度和统一表压平移因而不依赖多项式行和的舍入误差。\(b_2\) 包含给定二次项后对自由系数重新拟合的影响。`velocityToPressure_` 已经合并 \(3\mu b_2 W_3/L\)。每个平面只在绑定时构造权重。支撑不全、跨越浸入面、约束或可见供体缺秩、非有限值以及按 \(\mu/L\) 缩放后行绝对值之和超过 \(10^6\) 都报告错误。放大率门槛不保证稳定。回流、陡梯度和欠分辨黏性层需要独立的物理与数值判断。

## 4. 配置和实际调用顺序

沿用[压力输入与耦合预制](pressure-rk-20261220.md#4-配置与能力边界)。下列片段假定已注册 `solvers/numerics.yaml` 和 `fields/boundaries.yaml`，WHAT 为恒密度动量和连续性，STATE 为 `U,p`，常物性提供 `rhoConst` 和正黏度。示例为二维，左端和右端使用不同定律，横向保留普通速度和压力零梯度。

~~~yaml
SonicFile: {object: solver, type: numerics}
time: {default: SSPRK3}
terms:
  convection: primitiveUpwind1
  diffusion: central2Explicit
boundaryReconstruction:
  method: Linear
  patches:
    left:  {method: ViscousCompatibility, order: 3}
    right: {method: ViscousCompatibility, order: 3}
~~~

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

左端与上下边界相交时不可给出不同速度定值，因此上例在横向使用零梯度。右端相容条件只接管开口内部的速度迹，交线速度由横向条件提供，压力定值也适用于交线。两个相交的相容面尚无联合定律。

右端 `order: 3` 需要六个严格法向内点，左端同阶的定值速度面需要五个法向、五个切向内点。`order` 无隐式默认值。默认投影系数 \(\alpha=12\)，可由[共享投影设置](boundary-io.md#共享投影系数与旋转壁面2026-12-17)覆盖。省略逐面选择时，普通 `Linear` 不启动上述相容关系。

1. [字段解码](../src/app/application/model/compatibility/SF_fieldConfig.cpp)核对 `U.zeroGradient` 和有限标量 `p.fixedValue` 成对出现。`U` 不写 `value`，开口不另写 `T`、`rho` 或守恒量。`timeDerivative` 尚无 Cell 数据端口。
2. [addPlaneWalls](../src/solver/system/SF_presets.cpp)将固定速度或定压开口写入 [ViscousWallLaw::prescribed](../src/core/system/SF_equationIR.h)。[bindWallMomentum](../src/solver/system/SF_systemBuilder.cpp)按实际响应引用黏性项，检查恒密度、压力梯度、常黏度及源项。允许[全域均匀体力](pressure-force-20261221.md)，其法向分量的法向导数为零，上述开口相容式保持不变。[系统说明](../src/solver/system/SF_systemPrinter.cpp)读取同一份已编译关系。
3. [字段资源](../src/app/application/adapters/SF_scalarResources.cpp)保留集合身份。[PlaneWall::bindOpening](../src/solver/boundary/SF_planeWall.cpp)核对几何、交线条件和外层所有权。`CellEquationExecution` 在绑定时过滤该集合的普通速度复制，标记第一层外压，避免随后被常规外层填充覆盖。
4. [prepareField](../src/solver/algorithm/scalar/SF_cellBinding.cpp)先由 `applyVelocity` 对当前速度内点求端点，再按本轮速度和压力内点求第一层域外压力。两次都用 [WallEvaluation](../src/solver/boundary/reconstruction/ILW/SF_wallAlgorithm.h) 的取样、投影和发布顺序。速度端点不依赖压力。普通压力定值仍精确写 \(p_b\)。分侧 Ghost 在物理边界及 halo 准备完成后发布。
5. [压力操作](../src/solver/algorithm/pressure/SF_pressureOperators.cpp)保留定压开口的 \(\delta p=0\) 和非零通量响应，随实际预测、每次校正和松弛后的版本刷新。该开口可以吸收预测净流量，不能按不穿透面关闭。[面绑定](../src/solver/algorithm/SF_faceBinding.cpp)只以直接连接一个活动压力行、且未被截断的定压面判断是否已定标。孤立的角点或外层定压标记不再消除参考行。SIMPLE、PISO、PIMPLE 可在整步或[逐阶段投影](pressure-rk-20261220.md)中使用同一局部操作。

## 5. 范围、证据与局限

| 审阅项 | 改动与边界 |
| --- | --- |
| 层次与数学作用 | 控制层、边界算法、离散数学及压力端口。增加已有方程的边界求解方式，不增加体源、方程或时间循环。 |
| 状态、工作区与依赖 | 物理 `U,p` 和预测速度仍由既有端口持有。新投影只持有给定压力和可复用的行。局部求值借用供体。离散核读取已发布结果，不请求边界重算。 |
| 顺序和接口 | 原普通零梯度复制内邻值，外层用端点填充。显式选择本定律后，速度先投影再交给显式动量和面预测，压力外层在压梯度前准备。配置复用逐面重构方法。[CellBoundaryData](../src/core/interfaces/SF_scalarEquationData.h)新增集合名，局部投影允许不同的输入和输出类型。 |
| 通量与并行 | 定压开口保留原中心插值和压力响应。另一类定值速度面改用同一 [\(U_b\cdot S\)](../src/methods/numerics/structured/SF_canonicalFace.h) 计算显式对流、CFL 和压力预测通量。新串行整面路径对每个内部有向面只生成一次候选值。原有判断定压条件的全局最大值归约改用实际相邻面作为输入。无新 MPI 操作，原 COPY、SUM 和 GlobalDof 语义不变。 |
| 实现范围 | 单 patch、串行、二维或三维均匀笛卡尔整面，独立恒密度压力约束和单个常系数黏性项。五分量守恒量的定压特征边界使用自己的定律。此处未实现一般可压缩出口、变黏度、时变数据、非正交网格或回流稳定化。 |
| 构建和验收 | 在仓库根目录执行 `caffeinate -i cmake --build build --target sonicSolver -j 6`，生产 CLI 已编译和链接，使用可用的 macOS SDK，未启用 OpenMP。按仓库第 35 条未运行求解器、算例、单测、诊断、架构检查脚本或 `explain`。上文为解析推导和输入说明。尚无本轮法向精度、时间收敛、整体稳定性或收支实测。 |

数值验收需分别比较正负法向的速度端点、第一层外压、定压面压力梯度、预测与修正通量、各阶段连续性及网格加密误差。定值速度面的通量变化应与原普通边界的回归分开记录。
