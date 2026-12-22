# 边界定律、PDE 相容重构与 IBM Ghost

本轮修改边界闭合与离散方法选择。Application 读取物理条件和方法，编译保存方程与实际算子，边界准备在已有阶段发布节点值或本侧虚拟样本。外边界逐场约束拟合使用 ConstrainedTaylor。ILW 表示当前实现使用 PDE 相容关系。

## 能力清单

“接通”表示生产代码入口已实现。[二维无滑移验收](../test/ghost1216/README.md)和[三维进出口与无滑移验收](../test/ilw3d/README.md)单列各项证据。ILW 请求阶 3/5/7/9 对应外延保留至 2/4/6/8 次，ViscousCompatibility 请求阶 1～5 对应总次数 2～6，整体精度还取决于空间方法、时间方法和边界稳定性。

| 公开条件 | 数据与方程 | 位置 | 边界给定与 PDE 贡献 | 内点提供与发布 | 阶数和实现状态 |
| --- | --- | --- | --- | --- | --- |
| fixedValue、zeroGradient、symmetry、fixedTemperature、adiabatic、heatFlux | 常系数标量纯扩散，规则整面 | 普通 | 定值扣除已知二次项后奇延拓，Neumann 扣除已知线性项后偶延拓 | 各阶段发布定值，Neumann 端点参与推进。轴向读取一层或三层 | [DiffusionParity](diffusion-parity-20261221.md)，Central2 或 Central6，已构建，未数值验收 |
| fixedValue | 一维正交均匀节点，标量对流、标量/向量扩散、标量常系数对流扩散 | 普通 | 仿射值 g(t) 与 g'。PDE 给出 g' = −aₙuₙ + D uₙₙ。纯对流的固定值须在入流 | 严格流体内点补齐多项式，写边界节点及同侧 ghost | ILW 3/5/7/9，已接通 |
| fixedValue | packed 密度、速度和压力 | 普通 | 逐字段指定数值。亚音速特征条件另见下两行 | 更新密度后写动量，EOS 重算能量 | Linear / ConstrainedTaylor |
| totalInlet | 五守恒量、perfectGas、hConst | 普通 | 总温、总压和方向。用出域声学信息解速度大小 | 两切向与黏性项进入一阶法向相容式，端面及外层写完整守恒量 | Linear 或 ILW 3/5/7/9 |
| staticPressureOutlet、nonReflectingOutlet | 同上 | 普通 | 固定静压或给定入射信息。后者可选平均背压与弛豫时间 | 熵、切向速度与出域声学信息来自内部，反馈自由度跟随公共显式阶段 | Linear 或 ILW 3/5/7/9，[公式](ilw-3d-20261219.md) |
| zeroGradient | 一维普通扩散或常系数对流扩散 | 普通 | uₙ=0。纯热方程由时间微分得到可用奇阶导数为零。混合 RHS 使用 D uₙₙₙ = aₙ uₙₙ | 严格内点补齐自由系数，节点和同侧 ghost 写同一 Stage | 纯扩散 3/5/7/9，混合 5/7/9。纯对流出流可显式选 Linear |
| zeroGradient | packed 密度、速度、压力、温度 | 普通 | 所选量的一阶法向梯度零 | 原约束只固定一阶项，高阶从内点拟合 | Linear / ConstrainedTaylor，泛用的 packed ILW 待办 |
| symmetry | 一维标量或向量纯扩散 | 普通 | 标量与切向分量偶，法向向量分量奇。常扩散保持反射关系 | 内点拟合自由系数，写阶段节点和外层 | ILW 3/5/7/9，已接通 |
| symmetry、symmetryPlane、slip、slipWall | 无黏无源 PerfectGas Euler，Cartesian 平壁上对称的 rho、U、p | 普通 | 壁面不可穿透，标量与切向速度偶。Euler 法向动量的平面极限为 pₙ=0 | 已有 Taylor donor 给出壁面和剩余导数，速度作为 primitive 写回动量，压力经 EOS 写总能量 | ILW 3/5/7/9。包含不同物理写入者的棱边或角点提前报错 |
| eulerSlip | 现役 Euler Ghost 壁面及其编译契约 | IBM | 壁面法向速度、几何曲率。法向动量确定 pₙ，出射特征补齐其他一阶导数 | IBM 几何提供锚点、坐标基和 donor 权重，写固体内 Ghost Q | EulerILW 沿用现役阶数及支撑限制。另有 SlipReflection |
| noSlip、noSlipWall | 命名向量的一维纯黏性扩散 | 普通 | 静止 U=0。纯扩散平壁 D ∂ₙₙU=0。导数 ∂ₙU 仍由 donor 确定 | 逐分量写节点和 ghost，可保留非零墙面剪切 | ILW 3/5/7/9，已接通 |
| noSlip、noSlipWall | packed 黏性守恒方程 | 普通 | 静止 U=0，热条件独立 | 速度逐分量处理，EOS 写能量 | Linear / ConstrainedTaylor |
| noSlip、noSlipWall 或匀速 fixedValue | 五分量守恒态，常物性、无源、Central6 | 规则整面 | U=U_b，U_b·n=0，∇p=∇·τ，温度可用 fixedValue、zeroGradient、adiabatic 或 heatFlux | 内点联合投影，写端点及外层 Q | [ViscousCompatibility 1～5](viscous-wall-20261220.md)，已构建，未作数值验收 |
| noSlip、noSlipWall 或匀速 fixedValue | 恒密度 Cell 的 U、p 和已编译压力响应 | 规则整面 | U=U_b，按实际黏性、[均匀体力](pressure-force-20261221.md)和[法向对流](viscous-wall-20261220.md#匀速平面上的法向输运)决定 ∇p。物理压力与 δp 分开 | 读当前或预测速度和物理压力，写 p 端点。交线归横向条件 | [ViscousCompatibility 1～5](viscous-wall-20261220.md)，已构建，未作数值验收 |
| U.zeroGradient 和 p.fixedValue | 恒密度 Cell，定压开口，常系数黏性动量 | 规则整面 | ∂ₙU=0，∂ₙₙUₙ=0，p=p_b，∂ₙₙp=μ∂ₙₙₙUₙ | 速度端点、第一层域外物理压力。δp=0，保留面通量响应 | [ViscousCompatibility 1～5](pressure-opening-20261221.md)，已构建，未作数值验收 |
| stationaryNoSlip，省略 temperature | 恒密度 Cell 速度、压力与常系数黏性项 | IBM | U=0，向量扩散取 ∇p=μΔU+F，[偏应力](immersed-traction-20261221.md)取 ∇p=∇·τ+F，F 为[均匀力密度](pressure-force-20261221.md)，允许表压 | 按读点侧发布速度和压力，截断面零通量及零校正响应，未切割体积 | [ViscousCompatibility 1～5](viscous-wall-20261220.md)，已构建，未作数值验收 |
| stationaryNoSlipAdiabatic | 固定壁面 | IBM | 锚点无滑移及绝热。另施加 pₙ=0、ρₙ=0 | 满秩二次流体 donor 拟合，EOS 写 Ghost Q | ConstrainedPolynomial 配合 Central2 |
| stationaryNoSlipAdiabatic | 二维固定光滑壁面，常物性、无源 | IBM | 曲线无滑移、零热通量和壁面动量相容。法向压力梯度可非零 | 同侧可见流体数据补足自由系数，状态模型反算完整 Q，按读点分侧发布 | ViscousCompatibility 1～5，StateWENO3/5/7、TENO5 或 FDWENO5 配 Central6。未实现完整时间相容递推 |
| stationaryNoSlipAdiabatic | 三维固定 STL，常物性、无源 | IBM | 沿两条切向施加壁面速度、绝热和动量约束 | 与曲面求交并选取同侧可见供体，按读点与目标点发布 | ViscousCompatibility 1～5，[局部收敛与 WENO5/Central6 三步](../test/ilw3d/README.md) |
| stationaryNoSlip | 同上 | IBM | 显式指定绝热、定温或朝向读点流体的温度法向梯度 | 非齐次约束保留特解偏移 | [配置](boundary-io.md) |
| fixedTemperature | 一维常扩散温度方程 | 普通 | T=g(t)>0，PDE 给出 Tₙₙ=g'/D | 内点确定未约束导数，发布正的温度节点和外层 | ILW 3/5/7/9，已接通 |
| adiabatic、热 zeroGradient | 一维常扩散温度方程 | 普通 | 绝热指定 q=0，热 zeroGradient 指定 Tₙ=0。正的各向同性常导热系数下可用同一导数闭合 | 内点补齐自由系数，发布阶段温度 | ILW 3/5/7/9。packed reader 还有 insulated 别名 |
| heatFlux | 一维常扩散温度方程，正的常数导热系数 | 普通 | q 向域内为正，k Tₙ=q。由 q 不随时间变化和 PDE 求更高奇阶导数 | 实际物性 k 换算梯度，写温度节点和 ghost | ILW 3/5/7/9，已接通 |
| fixedTemperature、热 zeroGradient、adiabatic、heatFlux 及 packed reader 别名 | packed 守恒能量 | 普通 | 给定温度、温度梯度或热流。完整能量相容尚需压缩功、黏性功和导热项 | 原 EOS 根据 T 和已发布的 ρ、U 重建总能量。活动 wallHeat 贡献与同一边界热流重叠时诊断 | Linear / ConstrainedTaylor。上列黏性无滑移壁可联合处理热条件，完整能量相容递推待办 |
| empty，含热 empty | 非活动方向 | 普通 | 给定拓扑和集合，该方向省去 PDE 导数与物理面通量 | packed 沿用平面到其外层的存储复制。命名方程排除该轴的微分 | 现役拓扑语义 |

wallHeatFlux 源项声明仍走能量贡献，heatFlux 边界声明走温度梯度。线性块、cell-volume 压力速度、metric 标量、原湍流边界及多相相通量各有自己的边界槽位，覆盖各自已有的边界类型。普通命名方程的 ILW 以一维正交均匀节点为主。另有 [ScalarDiffusionCentral6](../src/solver/algorithm/scalar/SF_scalarBinding.cpp) 多维标量分支，使用多项式闭合时各活动面均须选 ILW 7 或 9，支持标量 fixedValue、zeroGradient 和 symmetry，有独立的支撑和交线要求。特征端面支持两个活动切向，完整约束见[输入说明](boundary-io.md#亚音速特征入口与出口)。MPI halo 及周期映射仍是拓扑操作。

## 从输入到数值消费者

### 固定值在对流和纯扩散下的区别

已注册的字段、数值文件可分别声明如下片段。patch 名来自已注册的网格集合。

~~~yaml
# fields/boundaries.yaml
a:
  inlet: {type: fixedValue, value: 1.0, timeDerivative: 0.1}
  outlet: {type: zeroGradient}
~~~

~~~yaml
# solvers/numerics.yaml
boundaryReconstruction:
  method: Linear
  patches:
    inlet: {method: ILW, order: 3}
time: {default: classicalRK4}
~~~

对流 WHAT 使用 ddt(a) = −div(V,a)，调用选择 ScalarAdvectionCentral2，STATE 绑定同一均匀节点网格上的空间恒定 V: Current。入流使用 g' = −aₙuₙ，出口使用上述 Linear。扩散 WHAT 使用 ddt(a) = diffusion(D,a)，调用选择 ScalarDiffusionCentral2，D 是实际 WHAT 中的正系数。固定值的相容条件变为 uₙₙ=g'/D，一阶导数来自内点，出口也可显式选 ILW 执行齐次 Neumann。

常系数混合 WHAT 可将上述两项放入同一个 RHS，使用 ScalarAdvectionCentral2。相容多项式同时消费两项。Shu 综述第六节区分强扩散与强对流下的稳定处理。本轮实现了方程约束，适用的 Péclet 范围仍待数值验收。

[字段端口](../src/app/application/adapters/SF_scalarResources.cpp) 绑定 g、g'。[方程编译](../src/solver/system/SF_scalarMethod.cpp) 核对完整 RHS。[原阶段准备](../src/solver/algorithm/scalar/SF_scalarBinding.cpp) 按实际 stage 时间和 scratch 发布代次重构，在同一个 [法向多项式函数](../src/solver/boundary/reconstruction/ILW/SF_boundaryClosure.cpp) 内施加相容式。边界节点与 Ghost 进入同一 Stage 数组，供 Upwind1 或 Central2 消费。RK4 的两个中点有各自的 scratch 代次，速度版本同时参与新鲜性检查。

### 同一 Euler 滑移压力公式的普通面和 IBM 入口

普通平壁要求在同一 patch 上指定 rho: symmetry、U: slipWall 和 p: symmetry。WHICH 选 ILW，方程使用无黏无源 PerfectGas 守恒 Euler。该 patch 需要实际 Cartesian 外法向与正交 donor 线，以及唯一的物理节点写入来源。切向需有该请求阶的支撑。

IBM 的现行 Euler 入口如下。其他网格及几何参数沿用注册声明。历史 slip 验收与现在的无滑移验收分开。

~~~yaml
# models/IBM.yaml
IBM:
  type: ghost
  wallClosure: eulerSlip
  boundaryReconstruction: {method: EulerILW, order: 3}
  geometryFiles: [mesh/geometry/cylinder.STL]
~~~

两种路径调用同一个 [Euler 法向动量函数](../src/methods/numerics/state/SF_eulerState.h)，其中 pₙ = −ρ K(Uₜ−Uwall,ₜ, Uₜ−Uwall,ₜ)。普通面以零曲率及轴对齐偶奇关系构造边界值，[压力写回](../src/solver/boundary/SF_thermodynamicClosure.cpp) 使用 EOS。IBM 用自身局部曲率张量与出射特征，并将结果写入几何标记的固体内 Ghost。两个入口分别拥有各自的 donor、坐标和写回位置。

### 无滑移和热边界的组合

纯扩散的两个命名调用可分别给速度 noSlipWall、温度 adiabatic 或 heatFlux，共用既有 StageGroup。heatFlux 接受 {type: heatFlux, q: 5.0}。速度在真实边界给 U=0，高阶导数来自速度的扩散 PDE 和内部供体。温度从实际 k Tₙ=q 闭合，两者各自只写自己的命名 STATE。

packed 黏性方程可用 U: noSlipWall 与 T: adiabatic 或 T: heatFlux 配合 ConstrainedTaylor。密度、速度和压力工作值先就绪，然后热闭合按 ((\rho,U,T)) 重算总能量。真实曲壁处若要求严格的指定总热预算，需要壁面导热通量和离散面装配契约。现役固定 IBM 无滑移参见 [圆柱真实配置](../test/IBM/cylinderFlowViscousGhost/models/IBM.yaml)。它选择 stationaryNoSlipAdiabatic、ConstrainedPolynomial 及显式近壁通量，仍由现有 packed 边界管线发布。

高阶选项使用相同物理条件，配置见[输入说明](boundary-io.md)。对静止绝热壁面，在局部固定基中约束 U=0、∇T·n=0 和 ∇p=μ(ΔU+∇div U/3)。几何和速度导数共同决定压力梯度。查询针对当前读点所在侧，两个流体点之间即使没有固体节点也要检查首次截交。支持范围、符号和算例见[二维推导](ILW-no-slip-lesson.md)与[三维推导](ilw-3d-20261219.md)。

## 执行所有权与验收

- 边界准备与数值评价的顺序由既有 HOW 与 StageGroup 管理。新的 scalar ILW 在各 stage 的空间读取前准备，格点式 Ghost 沿用 Physical → Halo → Reconstruct → Publish → ReplicaHalo。分侧 Ghost 在 Reconstruct 内准备好只读样本。时间和残差工作区仍归原执行计划。
- 外边界方法可按 patch 覆盖，写出和 Explain 保存方法及请求阶。现役启用旧外边界拟合的 IBM 配置显式迁到 ConstrainedTaylor，保留其原来的拟合算法和阶数。源项、IBM 近壁通量、共享面唯一 owner/COPY 和全局 SUM 仍使用现有数学及端口。
- 命名一维两端独立写入，拟合取严格内点。特征 ILW 在兼容对称棱边统一写入并按奇偶性发布交叉 halo。周期缝按唯一节点复制。其他重叠写入报错。通用交角消元、非正交或曲线外边界仍待实现。
- 待验收量包括 (g'/a) 或 (g'/D) 的符号和各层误差、混合方程的相容残差和 Péclet 范围、向量奇偶延拓、无滑移壁面剪切、绝热或指定热流的积分预算、相邻两个 RK 中点不同 Q 的发布以及 MPI halo/canonical COPY。
- 亚音速特征端面和三维浸入无滑移壁已有[联合短步](../test/ilw3d/README.md)。普通笛卡尔平壁已接入[整面定值速度的动量相容和热条件](viscous-wall-20261220.md)，尚未进行数值验收。完整的热通量预算仍需按实际离散面核对。回流、变热容和分布式端面尚未实现。

生产构建成功，命令为 `DEVELOPER_DIR=/Library/Developer/CommandLineTools cmake --build build --target sonicSolver -j 8`。源码和已有配置的 diff 空白检查通过。原边界定律接入时只做了构建。2026-12-16 的无滑移独立内核、模板和平壁短步证据见[报告](../test/ghost1216/README.md)。
