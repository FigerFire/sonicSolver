# 边界重构的输入与运行绑定

第一次选择边界时，先确认物理条件给定了什么。若想知道恒温、绝热和定压面各自还缺哪些值，先看[三个手算例子](MATHEMATICS.md)。若已确定方法，可直接看[纯扩散外点](#常系数标量扩散直接给外点)、[黏性平壁](#规则外壁的黏性相容条件)或[浸入壁面](#恒密度压力的-ghost)。各项数值证据见[验证记录](CHANGELOG.md)。

本轮改变 IO、配置类型与边界接线，属于“如何离散”的选择。外边界条件来自 `fields/boundaries.yaml`，Ghost 壁面条件来自 `IBM.wallClosure`。两者用 `boundaryReconstruction` 选择各自构造边界数据的算法。`convection.reconstruction` 继续选择面对流重构变量，允许独立近壁通量的重构使用 `IBM.nearWallFlux`。采用完整模板的重构直接使用所选的对流通量。

## 迁移键与规范名

| 旧输入情形 | 当前输入 |
| --- | --- |
| 外边界独立 `solvers/ILW.yaml` 关闭或历史有效阶为零 | 注销该文件，将 `boundaryReconstruction: {method: Linear}` 写入已注册的 `solvers/numerics.yaml`，或者省略并使用缺省 Linear |
| 独立外边界 ILW 开启，精度为正 | 同一 numerics 文件中写 `boundaryReconstruction: {method: ConstrainedTaylor, order: N}`，保留有效精度 |
| `IBM.eulerILW: {order: N}` | `IBM.boundaryReconstruction: {method: EulerILW, order: N}`，保留 `wallClosure: eulerSlip` |
| `stationaryNoSlipAdiabatic` 与 `LowOrder` | 增加 `IBM.boundaryReconstruction: {method: ConstrainedPolynomial}` |
| `eulerSlip` 与 `LowOrder` | 增加 `IBM.boundaryReconstruction: {method: SlipReflection}` |

读取时统一处理方法名的大小写、空白和常见连字符。外边界 `Linear` 接受 `linear`、`linearReconstruction` 和 `default`，`ILW` 接受 `ilw` 和 `Inverse Lax–Wendroff`。`ConstrainedTaylor` 是单独的约束拟合方法。特征端面只接收 `Linear` 或 `ILW`。IBM 可用 `ilw` 简写 `EulerILW`，无滑移高阶闭合须选 `ViscousCompatibility`。没有 `reconstruction` 同义键。未实现的 `NavierStokesILW` 和 `NS ILW` 会报告不支持。

外边界缺省来源记为 `default exterior boundary: Linear`。显式块记录已注册 numerics 文件的实际来源。`Linear`、`DiffusionParity`、`ConstrainedPolynomial` 和 `SlipReflection` 均拒绝 `order`。外边界 `ConstrainedTaylor`、`ILW` 和 IBM `EulerILW` 要求显式整数精度 3、5、7、9。特征端面用 r 次拟合，外延时保留至 r−1 次。`ViscousCompatibility` 的 1～5 阶指近壁二阶导数的目标阶。支撑不足时各方法均报错。

| 活动 Ghost 壁面条件 | 重构规范名 | 近壁面对流 |
| --- | --- | --- |
| `stationaryNoSlipAdiabatic` | `ConstrainedPolynomial` | 显式 LowOrder 或 FluidLinear，配合 Central2 |
| `stationaryNoSlipAdiabatic` | `ViscousCompatibility` | 同侧虚拟样本闭合 StateWENO3/5/7、TENO5 或 FDWENO5 与 Central6。拒绝额外近壁通量和 normalSearch |
| `stationaryNoSlip`，不写 `temperature` | `ViscousCompatibility` | 恒密度速度压力响应，向量扩散、偏应力或压力梯度按各自的支撑读分侧样本，截断网格面不传递体积通量 |
| `eulerSlip` | `SlipReflection` | 显式 `nearWallFlux: LowOrder`，Ghost 更新使用原一阶法向速度镜像 |
| `eulerSlip` | `EulerILW` | 由预计算的 Ghost Taylor 计划闭合完整高阶 stencil，与显式 `LowOrder` 冲突 |

关闭的 IBM 与 forcing 可以省略 Ghost 选择。活动 Ghost 必须写出重构方法，组合不匹配时报错。旧 solver ILW 注册、numerics 中的旧 ILW 键以及 `IBM.eulerILW` 都给出迁移位置。如果使用外层 `IBM:` 包装，则重构和近壁通量只能在包装内设置。CaseIO 仍只读 registry 引用的文件，未注册的历史文件不会覆盖选择。

## 常系数标量扩散直接给外点

在已有 `ddt(q)=diffusion(D,q)` 的显式阶段调用上选择 `ScalarDiffusionCentral2` 或 `ScalarDiffusionCentral6`，D 为正常数。已注册的 `solvers/numerics.yaml` 可写

~~~yaml
boundaryReconstruction: {method: DiffusionParity}
~~~

所有活动面共同使用这个方法，不能同时写 `order` 或 `patches`。整面 `fixedValue` 可有恒定 `timeDerivative`，缺省为零。`zeroGradient` 或标量 `symmetry` 做偶延拓。温度场还可指定 `fixedTemperature`、`adiabatic` 或有正导热系数支撑的常 `heatFlux`。单 patch 串行均匀笛卡尔，每个活动轴 Central2 至少三个物理节点和一层 halo，Central6 至少四个物理节点和三层 halo。无对流、源项、周期接缝和 IBM。交线要满足两面的相容关系。[推导与配置示例](diffusion-parity-20261221.md)说明直接法与旧 ILW 的端点差别。已构建，未运行算例。

## 规则外壁的黏性相容条件

在已注册的 `solvers/numerics.yaml` 中按面选择 `ViscousCompatibility`。需显式写 `order`，1～5 表示二阶导数的目标阶。默认 `Linear` 不影响未列出的面。普通 `ILW` 仍使用已有的 3、5、7、9 阶契约。

~~~yaml
boundaryReconstruction:
  method: Linear
  patches:
    bottom: {method: ViscousCompatibility, order: 3}
~~~

在 `fields/boundaries.yaml` 中按字段和面名嵌套。下面的片段用于求解能量的五分量守恒量。恒密度 `U,p` 示例只保留 `U`，其它面的边界条件仍需声明。

~~~yaml
U:
  bottom: {type: noSlip}
T:
  bottom: {type: zeroGradient}
~~~

静止壁也可用 `noSlipWall` 或显式零向量 `fixedValue`。匀速平面用 `{type: fixedValue, value: [1, 0, 0]}` 等全局速度向量，单位 m/s，要求整面恒定、三个分量有限。给定速度时，须移除同一面的独立 `p`、`rho`、`rhoU`、`rhoE` 条件，包括覆盖该面的 `default`。热条件按实际方程提供。

| 已编译的动量与状态 | 该面还需提供 | 发布与相邻面 |
| --- | --- | --- |
| 五分量守恒量，perfectGas、hConst、const、Central6 黏性项 | `T` 下的 `bottom` 取 `{type: zeroGradient}`、`{type: adiabatic}`、`{type: fixedValue, value: 300}`、`{type: fixedTemperature, value: 300}` 或 `{type: heatFlux, q: 100}`。温度单位 K，热通量单位 W/m²，进入流体为正 | 只允许零法向速度。发布壁面及域外层完整 Q。横向相交处必须是线性对称或周期。与对称面相交时还要满足其法向速度为零。周期回绕与 Ghost 曲面同时存在时尚缺跨缝可见性检查 |
| 恒密度 Cell 的 U、p，已绑定的常黏度向量扩散或常系数偏应力和速度压力响应 | 不写 T。在横向面提供普通压力条件，交线由横向条件负责 | 允许法向速度。用实际预测或校正版本及自对流权重生成边界 p。面通量为 U·S，δp 引起的通量增量为零 |

### 定压开口配速度零梯度

只用于恒密度 Cell 的 `U,p`。在 `patches` 中为 `right` 显式选择 `{method: ViscousCompatibility, order: 3}`，在字段中配对声明

~~~yaml
U:
  right: {type: zeroGradient}
p:
  right: {type: fixedValue, value: 0.0}
~~~

给定压力单位 Pa，可为零或负表压。此面没有独立温度或密度条件，`U` 不写 `value`。从 `order+3` 个严格法向内点确定速度端点及中心梯度需要的第一层域外压力。定压面的 δp 为零，保留面通量校正。横向速度条件负责交线。详见[整面入口和定压开口的组合示例](pressure-opening-20261221.md#4-配置和实际调用顺序)。

[匀速入口和切向壁示例](viscous-wall-20261220.md#整面匀速定值示例)使用同一局部算法。没有定压开口时，压力修正前须满足外面净体积流量为零。Cell 端口尚未实现 `timeDerivative`，显式配置会报错。

独立 `U,p` 的相容整面和静止 Ghost 可读取[全域均匀加速度](pressure-force-20261221.md#4-配置)。重力只在模型注册表和子文件声明。定值速度面和 Ghost 同时考虑黏性与体力，定压开口沿用均匀体力法向导数为零的条件。分区及依赖速度的源暂不支持相容投影，守恒热力壁面仍限无源。

当前仅接入串行单 patch 的二维、三维固定均匀笛卡尔整面，要求无额外壁面源项和湍流应力。同一物理位置不能有多个写入者。`order: 3` 的定值速度面需要至少五个法向内点和每个活动切向五个独立内点，定压开口需要六个严格法向内点。`projectionCoefficient` 默认 12，和 IBM 黏性相容重构共用下文的显式设置。[完整配置片段、支撑与公式](viscous-wall-20261220.md)给出选择和缺口。本轮只构建，未做数值验收。

## 1～5 阶静止无滑移 Ghost

### 恒密度压力的 Ghost

已有 SIMPLE、PISO 或 PIMPLE 的恒密度速度预测、Rhie–Chow 和压力校正可以独立选择分侧 Ghost。单一恒密度响应可选 `SSPRK3` 或 `classicalRK4`，每个阶段均准备本次壁压和分侧样本，按实际权重校正面通量。范围见[阶段投影](pressure-rk-20261220.md)。以下为注册后的 `models/IBM.yaml` 片段，假定几何位于网格内部。

~~~yaml
SonicFile: {object: models, type: IBM}
IBM:
  type: ghost
  wallClosure: stationaryNoSlip
  boundaryReconstruction: {method: ViscousCompatibility, order: 3, surface: closed}
  geometryFiles: [mesh/geometry/obstacle.stl]
~~~

无厚度双面几何可用 `surface: sheet`。本路径不解温度，不能给出 `temperature` 或绝热简写。要求串行、固定几何、均匀笛卡尔网格、一格中心压力梯度和单个常系数黏性项。定压面必须实际连接活动压力行，角点上的定压标记不能提供参考。单一连通区没有定压开口时也要检查给定流量是否平衡。内置速度动量使用向量扩散。显式声明的牛顿偏应力可选 `stress.central2.arithmetic-faces`，见[实际方程与 WHICH 示例](immersed-traction-20261221.md#4-配置示例)。当前不支持非定常壁面、周期缝、变黏度、湍流应力和跨壁标量输运。壁面两侧读不同的虚拟样本，体积通量和压力修正按网格连线封闭，没有切割体积。每个连通区须能独立定标。组合及限制见[算法报告](viscous-wall-20261220.md)。构建通过，尚无数值验收。

### 守恒能量的 Ghost

在 IBM 块内可用以下两行替换 stationaryNoSlipAdiabatic。保留 ViscousCompatibility。旧简写只表示绝热，不与 temperature 混用。

~~~yaml
  wallClosure: stationaryNoSlip
  temperature: {type: fixedGradient, value: 0.01}
~~~

梯度单位 K/m，法向从壁面指向当前读点所在流体。薄板两侧的正法向相反。定温可写 `temperature: {type: fixedValue, value: 288.2}`，单位 K。绝热用 `{type: adiabatic}` 或 `{type: zeroGradient}`，省略 value。见[验证记录](../test/ghost1216/unified.md)。

在已注册的 `models/IBM.yaml` 中选择重构。以下片段来自[平壁生成器](../test/ghost1216/cases.py)。

~~~yaml
SonicFile:
  object: models
  type: IBM
IBM:
  enabled: true
  type: ghost
  wallClosure: stationaryNoSlipAdiabatic
  boundaryReconstruction: {method: ViscousCompatibility, order: 5, surface: closed}
  geometryFiles: [mesh/geometry/plane.stl]
~~~

对应的 `solvers/numerics.yaml` 保留外边界的独立选择。

~~~yaml
SonicFile:
  object: solver
  type: numerics
time:
  default: classicalRK4
convection:
  method: StateWENO
  default: WENO5
  formulation: conservativeFluxDifference
  reconstruction: characteristic
  flux: LaxFriedrichs
  interfaceFlux: shared
diffusion:
  default: CENTRAL6
boundaryReconstruction: {method: Linear}
~~~

- `order` 必填，整数 1～5。它设定二阶空间导数附近的目标阶。多项式总次数比目标阶高一，Central6 要三层 halo，WENO7 要四层。EulerILW 关闭。
- `surface` 省略时为 `closed`，截面由闭合轮廓组成。零厚度双面开链显式选 `sheet`。有限厚度薄板即使内部没有格点，也选 `closed`。STL 侧面沿 empty 轴挤出，每个矩形由共享对角线的两个三角形组成，连接顶点坐标需一致。端盖不参与二维截面。尖角、分叉和相切处可能没有唯一分侧标架。
- 选该方法时移除 `nearWallFlux`、`nearWallFluxMethod` 和 `normalSearch`。壁面支撑来自模板与截面求交结果。供体不足、矩阵缺秩或状态无效时直接报错。原二次闭合保留自己独立的显式选择。
- 整机入口限串行单块、正向均匀 Cartesian 网格、两个或三个活动方向、静止几何、无源无附加输运的单流体五分量守恒方程、perfectGas、hConst、正的常分子黏度和导热系数。见[推导](ILW-no-slip-lesson.md)、[二维验收](../test/ghost1216/README.md)和[三维验收](../test/ilw3d/README.md)。
- 三维直接读取闭合 STL 或开片。光滑区以两条切向拟合曲面，法向转角达到 30° 的边隔开拟合邻域。五阶闭合需要六次几何，非平面邻域至少 28 个独立顶点。同一光滑区的共面顶点可直接构造平面。薄片两侧需分别有足够的流体支撑。欠采样、可见样本缺秩或交点不唯一时应检查几何与网格，或显式调整阶数。

## 外边界重构与无滑移 Ghost 共存

已验收的三维联合输入见[球体通道](../test/ilw3d/finalWalls/sphereDuct)。该算例在进出口选择 ILW5，在球面选择 ViscousCompatibility 5，配合 WENO5 和 Central6。

下面是早期从 `test/IBM/cylinderFlowGhost` 注册出发的组合示例，显式改选外边界 ConstrainedTaylor 3。注册的 thermoDynamics、fields、mesh、时间与方程文件继续由案例提供。IBM 需要原五分量守恒存储、正分子黏性及固定单 patch。

```yaml
# solvers/numerics.yaml
SonicFile: {object: solver, type: numerics}
time: {default: classicalRK4}
convection:
  default: WENO5
  formulation: conservativeFluxDifference
  reconstruction: characteristic
  flux: LaxFriedrichs
  interfaceFlux: shared
diffusion: {default: CENTRAL2}
boundaryReconstruction: {method: ConstrainedTaylor, order: 3}
```

```yaml
# models/IBM.yaml
SonicFile: {object: models, type: IBM}
IBM:
  enabled: true
  type: ghost
  wallClosure: stationaryNoSlipAdiabatic
  boundaryReconstruction: {method: ConstrainedPolynomial}
  nearWallFlux: LowOrder
  normalSearch: {angle: 32, minLayers: 8, maxLayers: 32, targetCandidates: 512, keepSamples: 256}
  geometryFiles: [mesh/geometry/cylinder.STL]
```

母 registry 继续用 `numerics: {type: numerics, file: solvers/numerics.yaml}` 和 `IBM: {type: IBM, file: models/IBM.yaml}`，删除旧的 solver 独立 `ILW` 母键。外边界条件继续在原字段文件中声明。两种边界读取本阶段各自合法的样本，具体网格须满足 ConstrainedTaylor 与 Ghost 的模板要求。本轮没有运行此圆柱组合。

## Reader、writer 和生产执行

| 环节 | 现役入口与所有权 |
| --- | --- |
| 注册与读取 | [SF_ruler.cpp](../src/infrastructure/io/case/SF_ruler.cpp) 保留文档身份检查，并在旧 solver ILW 条目给出迁移错误。[SF_binding.cpp](../src/app/application/model/SF_binding.cpp) 将正文和来源交给 [SF_whichConfig.cpp](../src/app/application/model/compatibility/SF_whichConfig.cpp) 的 numerics reader 和 [SF_ibmConfig.cpp](../src/app/application/model/compatibility/SF_ibmConfig.cpp) 的模型 reader。名称与整数精度由共同输入函数解析一次。 [SF_boundaryInput.h](../src/infrastructure/io/case/SF_boundaryInput.h) |
| 冻结与写出 | 外边界选择存于 `BoundaryConfig`，Ghost 选择存于 `IBMConfig`，近壁通量保持独立。 [SF_numericalCompiler.cpp](../src/solver/system/SF_numericalCompiler.cpp) 通过 `resolveSpatialInputs` 将外边界条件、Ghost 重构和共享面选择保存在 `CompiledNumericalSystem::boundary`，守恒近壁通量单独绑定。[SF_write.cpp](../src/infrastructure/io/case/SF_write.cpp) 通过同一输入规则写出规范名及高阶精度，并对缺省写出 Linear。CLI 初始化模板、GUI 的 numerics 草稿、IBM 草稿和默认设置保存均已同步。GUI 填写默认项时保留显式重构选择。 |
| 普通结构边界 | 单 patch 与多 patch 守恒入口用冻结的 `exteriorBoundary` 建立 [Applicator](../src/solver/boundary/SF_applicator.h)，按原顺序处理密度、速度、压力及热边界。标量／向量由 [SF_boundary.h](../src/solver/boundary/SF_boundary.h) 转为边界定律，再由 [Reconstruction](../src/solver/boundary/reconstruction/SF_reconstruction.cpp) 调用原 Algebraic 或 ILW 函数。压力和热边界直接消费同一 typed 选择，仍通过绑定的 EOS 写能量。 |
| 辅助标量 | [SF_scalarTransport.h](../src/methods/numerics/scalar/SF_scalarTransport.h) 接收同一个外边界类型。现役独立热输运沿用现有 WHICH 方法参数传递和覆盖规则，`metricOptions` 编译后只保存 typed 选择。既有多相标量转发迁移到同类型。未接入此选择的专用边界算法继续使用自己的契约。 |
| IBM 几何与写入 | [SF_runtimeConfig.cpp](../src/app/application/model/SF_runtimeConfig.cpp) 将编译时汇总的空间及边界 halo 层数传给网格和 IBM。只生成网格时使用相同的 Taylor 层数公式。IBM owner 持有 STL、分类、搜索和计划。格点式 Ghost 用 [WeightBuilder](../src/models/ibm/method/ghost/SF_weightBuilder.h) 准备支撑，[GhostCellIBM::apply](../src/models/ibm/method/ghost/SF_ghostCell.h) 将现有二次拟合、Euler ILW 或镜像算出的守恒量写入 \(Q_{ghost}\)。 |
| IBM 分侧模板 | [ViscousStencil](../src/models/ibm/method/ghost/SF_viscousStencil.cpp) 保管分侧投影，按阶段更新。对流与黏性共享 [同一支撑](../src/solver/discretization/structured/SF_boundarySupport.h)，不写入节点 Q。 |
| 实际消费者 | [SF_WENO.h](../src/solver/discretization/convection/SF_WENO.h) 消费已编译的一阶或完整模板策略。 [SF_systemPrinter.cpp](../src/solver/system/SF_systemPrinter.cpp) 分别打印外边界条件、重构请求及来源、IBM 壁面与重构、实际通量。Explain 也列出黏性相容壁面的局部顺序、物性、动量关系、发布端口和压力预测响应。 |

退役了独立 solver ILW 的角色、默认路径、sections 槽、`SF_ilwConfig.cpp` 和 CMake 源项。移除了边界执行中的 `fromILWSetting` 及重复的 bool/order 组合、无消费者的外边界重构枚举值和手写包装。模型、管线、方程与 workspace 的 owner 未改变。外边界、halo、Ghost 写入、发布、RHS、RK 推进和唯一 clock 的执行顺序沿用原计划。Taylor、约束二次拟合、镜像、曲率压力项、近壁通量核及 MPI COPY/SUM 算术保持原实现。

## 早期 IO 迁移和构建记录

在 `test/IBM/` 迁移 27 个现役 solver registry，删除对应的 27 个旧 ILW 输入。23 个算例保留外边界 ILW 3，4 个保留 Linear。4 个现役活动 Ghost 均保持无滑移二次拟合和 LowOrder。当前样例中没有活动 Euler ILW 或滑移 LowOrder 要迁移，其入口由模型 reader、typed 校验与原执行链保留。已有 `mixtureCase` 工作树删除、其他用户改动和历史冻结证据保留。`tools/check_viscous_immersed_wall.py` 的负例生成已适配新语法，未运行。

相对本轮工作树起点，边界 IO 相关生产、构建及 GUI 接线共 54 个文件变化，增加 422 行、删除 372 行。该统计排除同期 GUI 几何编辑、输入迁移、文档和诊断脚本。

生产构建使用 `caffeinate -i env DEVELOPER_DIR=/Library/Developer/CommandLineTools cmake --build build --target sonicSolver -j 6`。编译过程中修复了 C++17 对字符串前缀 API 的兼容性及 IBM reader 局部变量重名，最终编译链接成功。中间构建仍出现原有枚举覆盖和 JSON pointer 弃用警告。 [首次日志](../test/boundary-io/evidence/sonicSolver.log) · [第二次日志](../test/boundary-io/evidence/sonicSolver-attempt-2.log) · [最终日志](../test/boundary-io/evidence/sonicSolver-final.log)

原 IO 迁移阶段只核对源码与生产构建。后续 ViscousCompatibility 的数值证据见[二维独立验收](../test/ghost1216/README.md)和[三维局部收敛与联合通道](../test/ilw3d/README.md)。后者包括进出口 ILW 与浸入无滑移壁的组合，未覆盖别名写回、Euler ILW 和 MPI 入口。壁面守恒预算和 Euler 曲率符号问题仍需独立验收。

逐 patch 方法、PDE ILW 支持范围和运行数据流见 [边界能力表](boundary-laws.md)。

## 共享投影系数与旋转壁面（2026-12-17）

在 models/models.yaml 注册 `ILW: {type: ILW, file: models/ILW.yaml}`。该文件内容如下。

```yaml
SonicFile: {object: models, type: ILW}
enabled: true
projectionCoefficient: 12
```

启用时系数 α 必填，必须有限且非负。对局部无量纲半径 r，矩阵行与数据同乘 s=1/(1+αr²)，最小化 Σs²e²。α=0 等权。普通边界多维 Taylor 用各方向缩放坐标，外壁和 IBM 的 ViscousCompatibility 都用局部壁面坐标。只有超定拟合通常会改变解，满秩方阵在精确算术下不变。未注册或关闭时分别保留普通边界等权和兼容投影 α=12。单一设置不会开启算法或改变阶数、WENO 非线性权、Linear 或二次 ConstrainedPolynomial。旧 solver ILW 注册仍拒绝。

### 指定刚体运动

在 models/IBM.yaml 的 IBM 块中配置，旧 rotationRPMY 已移除。

```yaml
  wallClosure: noSlipAdiabatic
  boundaryReconstruction: {method: ConstrainedPolynomial}
  kinematics:
    rigidBodyMotion: prescribed
    deformation: none
    geometryUpdate: stage
    motionCFL: 0.5
    prescribed:
      origin: [0, 0, 0]
      translation: {type: constantVelocity, velocity: [0, 0, 0]}
      rotation: {type: constantRPM, axis: [0, 1, 0], rpm: 60}
```

STL 对应 t=0，必须从零启动。平移 m/s，原点 m，固定世界轴方向归一化后按右手旋转，旋转中心随平移移动。平移、旋转可省略其一。仅支持闭合三维、串行单块、二次无滑移绝热 Ghost。geometryUpdate 缺省 stage 每阶段更新并拒绝分类变化。显式 step 冻结整步位姿，步末迁移，运动几何时间精度一阶，迁移不严格守恒。motionCFL 缺省 0.5，范围 (0,1]。见[实现边界](../src/ARCHITECTURE.md)。


### 求解器共享壁距

在 solvers/solvers.yaml 顶层增加注册项。原 models/IBM.yaml 中的 boundaryReconstruction.wallDistance 必须移除，保留原来的壁面闭合、阶数和 surface 设置。

```yaml
wallDistance: {type: wallDistance, file: solvers/wallDistance.yaml}
```

以下 solvers/wallDistance.yaml 示例同时考虑上下壁和浸入物体。

```yaml
SonicFile: {object: solver, type: wallDistance}
method: fastSweeping
sources: [physicalWalls, immersedWalls]
patches: [bottom, top]
fastSweeping: {exactBand: 3, tolerance: 1e-10, maxIterations: 64}
```

- 只有普通壁面时使用 [physicalWalls]。patches 填网格壁面集合名，省略时读取湍流配置的 walls。
- 只有浸入壁面时使用 [immersedWalls] 并删除 patches。启用 IBM 且请求共享壁距时必须包含 immersedWalls，当前要求无滑移 Ghost 的 ConstrainedPolynomial 或 ViscousCompatibility。
- 直接距离使用 method: exact 并删除 fastSweeping 子块。未注册时，已启用的 kOmegaSST 模型按 walls 和启用的 IBM 请求直接距离。其余情况下不额外启动共享计算。仅通过方程选择 SST 时应显式注册壁距。缺失距离会报错。
- 参数 exactBand 为正整数，乘全域最大有效轴间距得到窄带宽度。tolerance 与网格长度同单位，maxIterations 计完整方向循环。强拉伸网格的窄带可能覆盖大部分计算域。

#### 距离如何计算

普通壁面按有限矩形计算。将节点各坐标投影到对应闭区间，再取节点与投影点的欧氏距离，因此矩形边外的节点会量到边或角。物体距离由 Ghost 几何提供。两类距离逐点取小。例如节点离下壁 2 mm、离叶片 0.3 mm，共享壁距就是 0.3 mm。exact 指相对当前计算几何的直接查询，无法补回 STL 导出时丢失的信息。

fastSweeping 固定窄带内直接距离，带外初始为正无穷。对每条有效轴 a，取左右邻点值 v 和相应间距 h，解下式得到节点候选值 u，缺失邻点不参与。

```text
sum_a max(0, (u-v_left)/h_left, (u-v_right)/h_right)^2 = 1
```

左右等距时按迎风邻值解分段二次方程，非等距时二分求根。每轮二维扫四个方向组合，三维扫八个。无种子、无效间距或不收敛时报错。远场为一阶无符号距离，不用于区分内外、薄壁分侧或替代 ILW 高阶几何导数。

三维曲面在共享边协调后按 Bernstein 控制网包围盒建 BVH。曲面位于控制点凸包内，因此可用包围盒排除不可能命中的片，再做有限曲面求交或最近点计算。运动时按 geometryUpdate 指定的 stage 或 step 更新几何后再发布距离。失去种子或距离增大的位置向旧距离不减的相邻节点传播失效标记。保留值只作可下降的上界，仍执行全域扫描。运动二次 Ghost 仍需直接计算几何距离，尚未实现完全局部更新。

#### 使用限制及验证状态

要求完整的二维或三维轴对齐张量网格，允许非均匀间距。普通壁面集合需能分解为完整外边矩形。浸入壁距限串行单块。普通壁距的 MPI 路径要求同一源区、每 rank 单块，每个 rank 使用已有全区几何重复计算，复制一致距离，不做平均。尚无分区间迭代传播，内存和计算量随全域大小增长。曲线坐标网格需要另行推导含度量的更新方程。

共享壁距迁移时只构建了 sonicSolver。后续[单通道叶栅](../test/periodic/README.md)与[静止无滑移三维短步](../test/ilw3d/README.md)都已实际调用共享壁距，尚未单独复验迁移后的全域误差、网格收敛、MPI 一致性或加速比。[旧版五组验收](../test/spatial/README.md)仍作为历史记录。

### 单向平移周期

在 mesh/mesh.yaml 的 registry 顶层增加一项。下面的例子使用亚音速叶栅的节距，单位 m。

```yaml
periodic: {axis: y, lower: Bottom, upper: Top, length: 0.0588}
```

两组面名来自网格。所有字段的 boundaries.yaml 中省略这两个面，其他面逐一写明。default 若展开到周期面也会被拒绝。沿所选轴必须正向等距，两个面完整覆盖且切向索引一一对应。长度、坐标或面集合不符时报错。允许一个 x、y 或 z 向面组。[三维通道](../test/ilw3d/README.md)通过轮换坐标轴覆盖三个方向，叶栅使用 y 向。

周期方向若有 N 个单元，输出保留 N+1 个节点，统计积分应排除 upper 副本。给定任意守恒状态 q，首端外第一层读 q[N−1]，末端读 q[0]，末端外第一层读 q[1]。动量分量保持全局方向。普通边界先处理，周期 COPY 包含交角处已写入的物理 halo。IBM 重构后再次 COPY。

IBM 使用一个完整闭合母体 STL，允许跨周期面，不要预先复制叶列或按面裁断。用户需确保相邻物体不相交。当前支持串行单块的静止 ConstrainedPolynomial 无滑移壁和按步更新的 SST。可选共享壁距，物理壁面需贯穿完整周期方向。尚无旋转、非共形或跨 rank 周期配对。详见[单通道配置与验收](../test/periodic/README.md)。

## 亚音速特征入口与出口

下例见[跨音速叶栅](../test/characteristic/transonicCascade/fields/boundaries.yaml)。特征条件在 fields/boundaries.yaml 的 p 下声明一次，联立写回 ρ、ρU、ρE。同一面不要再给 U、ρ、T 或守恒量声明第二份条件。k 和 ω 仍独立指定。方向取全局分量，读入后归一化。压力用绝对 Pa，温度用 K。

```yaml
p:
  Left: {type: totalInlet, totalPressure: 115000, totalTemperature: 296.17, direction: [0.574648212, 0.8184, 0]}
  Right: {type: staticPressureOutlet, pressure: 100000}
  frontBack: empty
```

若希望正入射小扰动离开计算域，可将 Right 换成以下一行。referenceNormalVelocity 为沿外法向的速度，单位 m/s，referenceTemperature 为参考静温。二者只决定入射声学特征，平均压力随解变化。需要逐点指定背压时用 staticPressureOutlet。

```yaml
  Right: {type: nonReflectingOutlet, referenceTemperature: 288.15, referenceNormalVelocity: 90}
```

若需要平均背压反馈，给同一个 nonReflectingOutlet 同时指定 meanPressure（Pa）与 relaxationTime（s）。两者都必须为有限正数。省略二者时保持原来的入射特征。以下示例为亚音速叶栅出口。

```yaml
  Right: {type: nonReflectingOutlet, referenceTemperature: 288.15, referenceNormalVelocity: 90, meanPressure: 100000, relaxationTime: 0.0014}
```

每个受控端面有一个入射声学特征增量。积分采用端面面积权重，周期缝只计一次，普通边缘取半权。控制量初值为零，跟随所选显式时间配方，每个阶段只更新一次，时间步同时受 relaxationTime 限制。增大该时间尺度会减慢背压调整。有限时间内仍有压力偏差，且反馈会改变回波。当前不保存或恢复控制量的重启状态。

在 solvers/numerics.yaml 选择法向重构。Linear 使用第一内点和常值外延。ILW 支持 r=3、5、7、9，下例对两个端面选用五阶，其他面保持 Linear。

```yaml
boundaryReconstruction:
  method: Linear
  patches:
    Left: {method: ILW, order: 5}
    Right: {method: ILW, order: 5}
```

- 特征边界限串行单块、显式单流体五守恒量、perfectGas 与 hConst。法向网格线沿递增笛卡尔轴，首个内点必须为流体点。入口方向朝内，出口流速朝外，端面法向须亚音速。反向流动、堵塞或无实物理解时报错。叶栅内部可出现跨音速流动。特征条件不使用 ConstrainedTaylor。
- 平均压力与 ILW 均须覆盖完整端面。ILW 的轴对齐均匀支撑需要法向 2r 个严格内部流体节点和至少 (r+1)/2 层 halo。每个活动切向至少 r+2 个独立节点，周期末端副本不计。各轴步长可不同。非活动切向使用 empty，活动侧面用平移周期或 Linear 对称条件。共棱上若使用对称条件，需在 ρ、U、p 同时设 symmetry，入口方向在该侧面法向分量为零。
- ILW 要求存在对流项。启用扩散时使用实际黏度和导热系数，支持按步 kOmegaSST。暂不接收未绑定到相容式的源项、阶段湍流输运或移动 IBM。入口、出口和浸入壁面各自选阶。特征 ILW 不会改变 IBM 的近壁离散。
- 有 Ghost 时，端面节点至最远法向样本之间不能穿过浸入壁面。ILW 还检查端面两个活动切向的相邻网格边。薄片即使不含任何固体节点，也能使该组合不成立。报错中的两个节点号是当前 patch 的平铺编号。可以调整端面位置与网格，或显式选择能在现有空间内获得完整支撑的重构方法。

见[公式和实现](ilw-3d-20261219.md)与[逐例证据](../test/ilw3d/README.md)。

## Sutherland 输运

在已注册的 models/thermoDynamics.yaml 中选用下列配置。As 单位为 Pa·s/√K，Ts 单位为 K，Pr 无量纲。保留原有 equationOfState 参数，移除常数 mu。

```yaml
thermoDynamics: {equationOfState: perfectGas, thermo: hConst, transport: sutherland}
properties:
  equationOfState: {gamma: 1.4016427921223478, R: 287.697668448209}
  transport: {As: 1.512e-6, Ts: 120, Pr: 0.75}
```

分子黏度 μ=As√T/(1+Ts/T)，热导率 κ=μCp/Pr，输出 MolecularViscosity 和 ThermalConductivity。若启用湍流，当前支持按步 kOmegaSST。见[算法和验收](../test/characteristic/README.md)。
