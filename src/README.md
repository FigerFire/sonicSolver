# src 源码导航

[源码接口与数据流导航](../docs/api.md)提供全生产树索引、四轴入口和 Ghost 圆柱逐阶段的代码阅读顺序。

当前开发顺序见 [四轴优先工作计划](../docs/four-axis-first-work-plan.md)：耦合契约 → 解释 → 内置控制 → 外部公式。架构首页的 2026-10-20 章节定义当前分层；较早报告保留为历史证据。

`src/` 以 WHAT（EquationRegistry）、STATE（base variables / lazy compiled views）、HOW（ordered EquationCall / generic scopes）、WHICH（Numerics/providers）组织。当前实现和 legacy 边界见 [ARCHITECTURE.md](ARCHITECTURE.md) 与 [四模块迁移报告](../docs/four-module-state-migration.md)。

| 目录 | 主要职责 |
|---|---|
| `core/` | Field、StateBundle、强类型配置、运行接口及中立 `core/system` 值类型 |
| `models/` | 物理源项、湍流、IBM、相模型；向系统提供 contribution，不拥有全局 timestep |
| `solver/system/` | 四契约的 composition、transformation、state/term compilation、SolvePlanner、ProviderResolver 和验证；尚未通用化任意方程 |
| `solver/algorithm/` | 现有数值 provider、solver workspace、显式 stage 运算和 Eulerian 相执行；部分专用 numerical helper 仍在迁移 |
| `solver/equation/`、`discretization/`、`boundary/`、`linearAlgebra/` | 方程装配、空间离散、边界闭合与线性后端 |
| `infrastructure/` | IO、网格和 MPI/backend 实现 |
| `methods/` | 可复用数学/几何方法及仍在迁移的数值工具 |
| `app/` | case 解析、application composition、CLI/GUI、输出 |

当前重点入口：

- `core/system/SF_equationIR.h`：Raw/Executable equation system 与 executable operation 的中立描述。
- `core/system/SF_systemContribution.h`：模型和用户可共享的方程贡献值；native 自定义方程还不能完整降低。
- `core/config/types/SF_timeRecipe.h`、`SF_termRecipe.h`：当前时间与空间 recipe；RK2/隐式及逐 term 自由选择尚未实现。
- `core/system/SF_solveProgram.h`：纯 source HOW 与独立 CompiledTarget/plan；旧 LegacyPlanFragment/policy lowering 已退役，planner 直接冻结原生 method/temporal 控制流。
- `solver/system/SF_systemBuilder.cpp`：collect modules 与 composition 入口；`SF_numericalCompiler.cpp::compileSystem` 负责 target、numerics 与 lowering。
- `solver/system/SF_numericalSelection.h`：source WHICH；`SF_builtinProviders.cpp`：domain capabilities、storage 与 numerical lifecycle；`SF_providerResolver.cpp`：builtin runtime provider matching。
- `solver/system/SF_solvePlan.cpp`：通用 plan lowering；压力与 Eulerian 的顺序来自 contribution/fragment。
- `solver/run/SF_planExecutor.cpp`：执行结构化计划，不选择物理方程。
- `solver/algorithm/SF_singleFluidStepper.cpp`、`eulerian/SF_eulerianStepper.cpp`：绑定已分配的 operation 并调用现有数值 kernel。

模型贡献依赖 `core/system`，不能为了取得中立 IR 反向依赖 `solver/system`。预设在组合阶段展开，运行时不能按预设名选择另一个方程执行入口。single-fluid 调用现有 numerical kernels；Eulerian、湍流和 IBM 专用 backend 保留明确的 migration boundary。并行状态和几何使用 owner→COPY，共享面只有一个 canonical flux，残差/源项/载荷使用 SUM；详见架构文档。


2026-10-14：CLI/GUI 共用 native case/template/inspection；typed mesh generation 替代旧 dictionary reader。
Level-set 的 RHS、advection/reinitialization、pseudo workspace 与 publication 调度位于
`solver/algorithm/interface/`；模型仍持有原 physical phi/geometry。
独立温度由 `SF_thermalMethod` 与 `scalar/SF_thermalOperations` 执行，仅实现 Forward Euler/serial
受限契约。mixture flow/thermo、advanced KKT 与全局兼容 DSL 的真实剩余消费者没有伪开放。
详见 [本轮报告](../docs/native-architecture-closure.md)。
