# SonicSolver 四轴使用指南

更新于 2026-11-18，按当前 native 解析器编写。

SonicSolver 通过四轴描述求解过程。

| 轴 | 用途 |
|---|---|
| WHAT | 声明方程、关系及附加数学项 |
| HOW | 指定求解目标、顺序、循环与接受位置 |
| STATE | 选择字段及每次调用读取的版本 |
| WHICH | 选择数值实现、算子实现与时间 recipe |

本文示例是配置片段，需配合已注册字段、初值、边界、网格和运行设置。示例未在本次文档修改中运行。解析器接受某项声明后，编译器还会检查所选方法的数学、布局和版本能力。

## 1. 文件注册

四轴文件放在 `solvers/`，使用 `object: solver`。在该目录唯一的 registry 入口中注册文件，未注册的文件不会自动加载。

注册项示意如下，合并到现有 solver registry 中。

```yaml
state: {type: stateRegistry, file: solvers/state.yaml}
equationRegistry: {type: equationRegistry, file: solvers/equationRegistry.yaml}
how: {type: algorithmRegistry, file: solvers/how.yaml}
which: {type: providerBindings, file: solvers/which.yaml}
```

子文件 `SonicFile.type` 与注册键相同。项目中 HOW 也可使用保留的 `execution` 键，对应子文件身份须一起调整。保持单一角色入口，避免同时注册两份 HOW。

## 2. WHAT — 方程与表达式

方程 ID 与场符号分别命名。例如 `E_D` 是方程，`D` 是输出字段。

| 键 | 用途 |
|---|---|
| `use` | 选择已有或新增的方程声明 |
| `add` | 增加方程，提供 `lhs` 与 `rhs` |
| `extend` | 向指定已有方程追加数学贡献 |

公式使用结构化表达式。字段用 `symbol`，常量用 `constant`，算子用 `op` 和 `args`。带单位常量使用七维量纲向量，顺序为质量、长度、时间、温度、物质的量、电流、发光强度。

下面定义 `D = Ca*b`。假设 b 无量纲，D 为扩散系数。

```yaml
SonicFile: {object: solver, type: equationRegistry}
use: [E_D]
add:
  E_D:
    lhs: {symbol: D}
    rhs:
      op: multiply
      args:
        - {constant: 0.1, dimensions: [0, 2, -1, 0, 0, 0, 0]}
        - {symbol: b}
```

常用表达结构包括加减乘除，以及 `ddt`、`div`、`diffusion`、`source`。`vector` 构造向量，`component` 选择分量。每个数值方法支持其中的有限组合；专用模型算子需使用实际已注册声明。

例如给已有方程 E_a 增加衰减项，假设 a 无量纲。

```yaml
extend:
  E_a:
    rhs:
      op: source
      args:
        - op: multiply
          args:
            - {constant: -0.2, dimensions: [0, 0, -1, 0, 0, 0, 0]}
            - {symbol: a}
```

普通显式方法通常要求已规范化的 `ddt(target)=RHS`。方程可表达的范围与数值方法已实现的范围分别检查。native 方程覆盖/删除应以实际解析器能力为准，目前普通扩展入口采用 `add/extend`。

## 3. HOW — 调用与过程

当前公开格式使用 `formatVersion: 2`，根节点为非空 `Sequence`。

| 写法或节点 | 含义 |
|---|---|
| `E_D -> D` | 引用方程 E_D，求解注册字段 D |
| `EquationCall` | 上述调用的结构化形式，可指定调用 ID |
| `[E1,E2] => [a,b]` | 整体块求解，需要实现该块数学的方法 |
| `Sequence` | 按 children 顺序执行 |
| `Push` | 一次物理步与成功后的时间提交 |
| `Loop` | 固定次数循环 |
| `While` | 消费已注册残差判据的有界循环 |
| `Commit` | 接受结果，具体发布由编译契约确定 |
| `frequency: Step` | 按物理步过程调用 |
| `frequency: Stage` | 参与所选 recipe 的阶段过程 |

格式2通过 frequency 和时间 recipe 表达阶段，公开 `StageLoop` 在格式2中已经退役。

### 调用示例

```yaml
SonicFile: {object: solver, type: how}
formatVersion: 2
root:
  kind: Push
  id: HOW
  children:
    - id: updateD
      equation: E_D
      target: D
      frequency: Step
    - id: advanceA
      equation: E_a
      target: a
      frequency: Step
```

E_D 和 E_a 需要真实 WHAT 声明及兼容的 WHICH。调用 ID `updateD/advanceA` 供 STATE 和 WHICH 引用。

### 固定次数循环

```yaml
kind: Loop
id: coupling
repetitions: 3
children:
  - {id: updateD, equation: E_D, target: D, frequency: Step}
  - {id: solveA, equation: E_a, target: a, frequency: Step}
```

循环内若更新同一时间终点，选择支持固定时间迭代的方法。重复普通完整 Euler 推进会改变数学时间含义。

### 当前残差循环格式

根 Push 内可以使用以下 While。残差定义放在独立注册的 `residualDefinitions` 文件，`convergenceA` 引用 `solveA` 的实际采样。配置示例见 [push.md](docs/push.md)。

```yaml
kind: While
id: iterate
condition: res(convergenceA)
repetitions: 50
minimumIterations: 1
failOnMaximum: true
children:
  - {id: solveA, equation: E_a, target: a, frequency: Step}
```

### 工作结果接受

```yaml
kind: Commit
id: acceptVelocity
sources: [U*]
targets: [U]
```

来源必须已有真实发布，目标与布局须可写且兼容。

## 4. STATE — 输入版本

STATE 引用 HOW 调用 ID，为该次计算选择输入版本。HOW 的 target 已决定求解目标。

```yaml
SonicFile: {object: solver, type: state}
use: [a, b]
calls:
  - call: updateD
    reads:
      - {symbol: b, version: Current}
  - call: advanceA
    reads:
      - {symbol: D, version: Current}
```

`use` 选择该系统的状态声明；用户字段仍需通过 fields registry 提供相应注册、初值和边界。内置模型负责声明自身字段需求。

| 版本概念 | 含义 |
|---|---|
| Current | 当前可读结果 |
| Stage | recipe 当前阶段结果 |
| OldTime | 本物理步入口快照，数学简记 a' |
| Frozen / Lagged | 冻结或滞后版本，只有提供实际绑定的方法可以消费 |
| Working | 预测或工作结果，目标可写成 U* |

Working 属于视图类别，与 Current/Stage 等时间版本分别表达；实际读取配置以所选方法支持的 STATE schema 为准。OldTime 必须有真实快照，Stage 必须有真实生产者。

读取预测速度的实际配置片段如下。

```yaml
calls:
  - call: closure
    reads:
      - {symbol: 'U*', version: Current}
```

读取入口旧值可以使用 `{symbol: a, version: OldTime}`。格式2也支持 `{symbol: "a'", version: OldTime}`。`halo`、`snapshot`、`perIteration` 可由解析器接收，各方法会检查其是否具有真实实现。

U/U* 可在生命周期允许时共用数组。空间邻点旧值、RK 快照和固定时间入口仍需保留。

## 5. WHICH — 数值选择

```yaml
SonicFile: {object: solver, type: which}
bindings:
  - equation: E_D
    method: LocalAffine
```

`LocalAffine` 支持对指定目标线性的局部关系。非线性根选择需要对应求解方法。

| 字段 | 用途 |
|---|---|
| equation | 按方程 ID 选择 |
| step | 按 HOW 调用 ID 选择 |
| method | 已注册的实际数值方法 |
| time | 完整时间 recipe |
| parameters | 方法支持的数值参数 |
| inputs | 方法特定输入契约，含义由方法定义 |
| operators | 按算子 occurrence 选择实现 |
| response | 引用其他调用产生的响应，供支持的方法使用 |

按调用选择的示例：

```yaml
bindings:
  - step: updateD
    method: LocalAffine
```

算子选择的结构示意如下，两个占位符需替换为真实 occurrence 与实现 ID，且主方法须支持该覆盖。

```yaml
operators:
  - equation: E_a
    occurrence: <公式中的算子ID>
    provider: <已注册算子实现ID>
```

当前 WHICH 解析的时间 recipe 包括 `forwardEuler`、`SSPRK3`、`classicalRK4`、`partitionedFixedEuler`。使用源码中的精确大小写；系统只允许一致的时间选择。选中 recipe 后仍需满足对应调用及资源能力。

## 6. 物理步范围

以下是当前 native 结构的简写，实际映射见 [push.md](docs/push.md)。

```text
Push(dt)
    While(res(p))
        E_predict -> U*
        E_pressure -> p
        E_correct -> U
```

- Push 建立一个物理时间步作用域，成功结束时提交一次时间。
- Loop(n) 重复 n 次。
- res(p) 由独立残差模块返回是否继续迭代，容差及归一化在模块配置中管理。

实施任务见 [push-plan.md](docs/push-plan.md)。

## 7. 阅读顺序与能力边界

先确认字段和量纲，再写 WHAT，安排 HOW，为调用选择 STATE，最后配置 WHICH。缺失边界、版本、算子或后端能力会在相应阶段报告。

当前完整压力SST、任意容量输运、通用非线性块、任意MPI组合及普通named字段重启仍有实现边界。请结合实际方法契约和最新迁移报告选择配置。

### 特征空间 FD-WENO5

使用 `convection.method: FDWENO`、`default: WENO5` 与 `reconstruction: characteristic`。Lax–Friedrichs 节点分裂用 `fluxSplit: LaxFriedrichs` 并显式选择 `waveSpeed: stencilMax` 或 `characteristicStencilMax`。Steger–Warming 节点分裂用 `fluxSplit: StegerWarming`。原两状态面方法使用 `method: StateWENO` 和 `flux`。当前 FD 方法限五分量 PerfectGas、无 IBM、串行单 patch 的均匀轴对齐笛卡尔网格。 [配置及数据流](docs/fd-weno.md)

### 固定无滑移 IBM Ghost

在已注册的 `solvers/numerics.yaml` 中用 `boundaryReconstruction: {method: Linear}` 选择外边界重构。省略时也是 Linear。高阶外边界用 `boundaryReconstruction: {method: ILW, order: 5}`，支持精度 3、5、7、9。边界条件继续在 `fields/boundaries.yaml` 声明。

固定无滑移 Ghost 在 `models/IBM.yaml` 的 `IBM` 下选择 `type: ghost`、`wallClosure: stationaryNoSlipAdiabatic`、`boundaryReconstruction: {method: ConstrainedPolynomial}`、`nearWallFlux: LowOrder` 和 `geometryFiles`。Euler 滑移可选 `SlipReflection` 配 LowOrder，或 `boundaryReconstruction: {method: EulerILW, order: 5}` 使用完整高阶模板。两种边界各自选择。 [配置与迁移说明](docs/boundary-io.md)

层流圆柱对照可显式设置 `nearWallFlux: FluidLinear` 和 `nearWallFluxMethod: Roe`。当 WENO 模板触壁时，该策略在两侧均为流体的面上使用受限线性重构（沿该方向至少三个连续流体点）；流体–Ghost 面仍读取相邻两个状态。[近壁流体面试验](docs/ghost-fluid-linear.md)


- [架构](src/ARCHITECTURE.md)
- [当前问题与路线](docs/problem20261020.md)
- [字段与模型读取现状](docs/fields.md)
- [声明解析实现](src/solver/system/SF_declarations.cpp)

## SST 独立黏度与动量反馈

恒密度 SST 可在已注册的湍流模型对象中选择以下参数。

```yaml
transportMethod: fixedVolume
sharedVolumeFlux: phi
coupleMomentum: true
coupleEnergy: false
```

该组合使用 `rhoConst`、`partitionedFixedEuler`、显式 `maxDeltaT`、校正体积通量及现有 k/omega 初边值。内置流程在预测前发布黏度与系数，预测消费偏应力面牵引，标量在校正通量发布后更新。该路径使用串行正交单 patch 和现有边界端口。

显式 WHAT 可用 `op: sst.eddyViscosity` 定义独立关系，按顺序传入 rho、U、k、omega、层流动力黏度、betaStar、a1。在 Step 或 Stage 中用箭头调用，WHICH 选择 `SSTCentral2`。旧 `SSTNonlocalClosure` 选择迁移为独立黏度调用与按需分组的其他非局部关系。普通向量应力的 AST 形状和绑定示例见 [stress.md](docs/stress.md)。


要引用用户定义的动量方程，使用 `PISO: {predictorEquation: E_U}`，并在启用动量反馈的湍流配置填写 `momentumStress: {equation: E_U, occurrence: viscU}`。在 WHAT 中选择 `[Continuity, E_U]` 并定义 `E_U`，保留有名字的目标扩散项。模型对该 occurrence 提供应力，用户追加的源仍进入动量 RHS。默认预制保留 `momentum.diffusion` 作为应力替换后的 ID，原来显式写 `momentum.stress` 的 WHICH 引用应随之调整。

fixedVolume Step 也可用 `viscosityOutput` 绑定逻辑输出名，用 `viscosityEquation` 引用一条用户方程，并显式选定其 WHICH 方法。黏度输出继续借用原模型数组。完整 WHAT、HOW、WHICH 示例见 [bind.md](docs/bind.md)。
