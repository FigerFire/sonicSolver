# SonicSolver

SonicSolver 是一套用于计算流体力学（CFD）的数值模拟软件。它让用户在同一个算例中分别选择物理方程、求解变量、耦合流程和离散方法，方便研究流动问题，也方便在相同物理条件下比较数值方法。

## 软件功能

- **图形界面 `sonicGui`**　创建和编辑算例、生成网格、预览一步计算、启动串行或 MPI 任务、查看进度和结果。
- **命令行 `sonicSolver`**　从模板创建算例、分析 STL 几何、生成网格、查看实际方程与求解计划、运行计算和打开结果。适合脚本和批量计算。

两个入口共用同一套 YAML 算例文件。

## 支持的求解与数值方法

| 类别 | 主要能力 |
| --- | --- |
| 物理问题 | 可压缩 Euler 与 Navier–Stokes 流动、恒密度流动、标量输运、欧拉多相流和气液界面输运 |
| 模型与边界 | 层流、SST 湍流模型、浸入边界（IBM）Ghost 方法、逆 Lax–Wendroff（ILW）边界重构 |
| 求解与耦合 | 守恒变量显式推进、压力投影、SIMPLE、PISO、PIMPLE |
| 时间推进 | 前向 Euler、SSPRK3、经典 RK4、固定时间区间的分区 Euler |
| 空间离散 | 有限差分与有限体积、WENO/TENO 重构、Roe 和 Rusanov 数值通量 |
| 并行与线性求解 | 串行、MPI 域分解、可选 HYPRE 线性求解后端 |

各方法对网格、变量、边界和并行方式有不同要求。用 `explain` 查看算例选中的方法，部分条件需在加载网格后才能确认。

## 快速开始

将已构建的 `sonicSolver` 加入 `PATH` 后，在仓库根目录执行以下命令。示例用可压缩单流体模板创建新算例并生成网格。

```sh
sonicSolver init test/myCase --recipe compressibleSingleFluid
sonicSolver explain test/myCase
sonicSolver run test/myCase
sonicSolver postProcessing test/myCase
```

使用图形界面时，在 `sonicGui` 中打开算例根目录，编辑配置后可先预览一步，再启动完整计算。

## 算例文件怎么改

从根目录的 `case.yaml` 查看算例名称和格式版本。再打开对应目录的注册表，按其中的 `file` 找到实际使用的文件。下表列出常用文件名，路径均相对于算例根目录。

| 要修改的内容 | 文件与职责 |
| --- | --- |
| 网格 | `mesh/mesh.yaml` 指定读取的网格文件，`mesh/generation.yaml` 定义生成参数。修改参数后需重新生成对应的 `.sfm` 网格。 |
| 初值与边界 | `fields/fields.yaml` 登记字段和输入文件，`internalField.yaml` 设置域内初值，`boundaries.yaml` 按场名和网格边界名设置条件。 |
| 物性与模型 | `models/models.yaml` 注册状态方程、热物性、输运、湍流、IBM 和物理源等配置。可选模型未配置时关闭，配置后默认启用，用 `enabled: false` 停用。 |
| 计算控制 | `solvers/solvers.yaml` 注册求解配置。其下的 `runtime.yaml` 设置起止时间、步长限制和输出间隔。 |
| 方程与变量 | 在 `solvers/` 中，`equations.yaml` 选择方程系统预设，`equationRegistry.yaml` 选择或定义方程（WHAT），`state.yaml` 指定字段和读取版本（STATE）。 |
| 算法与离散 | 在 `solvers/` 中，`algorithm.yaml` 配置求解算法和线性求解器，`execution.yaml` 安排调用与耦合顺序（HOW），`numerics.yaml` 选择时间推进和空间离散（WHICH）。 |
| 查看结果 | `result/` 存放计算输出，打开 `.pvd` 可按物理时间浏览各帧。 |

### 注册规则

每个输入目录只有一份 `SonicFile.type: registry` 注册表。只有显式注册的子文件才会加载。`file` 从算例根目录写起，必须直接指向同一目录下的文件，不能跨目录、重复引用或指向缺失文件。

以边界条件为例，在 `fields/fields.yaml` 中注册以下条目。

```yaml
boundaries:
  type: boundary
  file: fields/boundaries.yaml
```

对应的 `fields/boundaries.yaml` 文件头为

```yaml
SonicFile:
  object: fields
  type: boundaries
```

- **文件身份**由注册键决定。子文件头的 `type` 必须与键 `boundaries` 逐字一致。注册项里的 `boundary` 表示读取角色。
- **所属对象**与注册表保持一致。`mesh/`、`fields/`、`models/` 使用同名对象，只有 `solvers/` 使用单数 `object: solver`。所有求解配置直接放在 `solvers/` 下。

进一步阅读可参阅[四轴配置示例](docs/four-axis-guide.md)和[求解器架构](src/ARCHITECTURE.md)。
