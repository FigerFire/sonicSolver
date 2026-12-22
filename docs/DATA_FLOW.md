# 从输入文件到一次时间步

先看[通道流的分工](../src/ARCHITECTURE.md)，再沿下面的图走一次。选取命令行运行、单流体、单网格块、正常时间循环这一条路径。图中实线表示调用或回调进入，虚线表示上一项完成后计划调度下一项。箭头不表示类继承。每个框的第二行是可在源码中搜索的名字。

## 开始计算之前

```mermaid
flowchart TD
 A["程序入口 main"] --> B["解析命令 CLI::run"]
 B --> C["启动算例 startCase"]
 C --> D["组织应用 Application::run"]
 D --> E["读取算例 ModelLoader::read"]
 E --> F["读取注册文件 CaseIO::read"]
 D --> G["生成求解说明 inspectCase"]
 G --> H["合并四轴 composeSystem"]
 H --> I["编译计划 System::build"]
 H --> J["核对空间与边界 resolveSpatialInputs"]
 D --> K["建立网格和环境 Environment::build"]
 D --> L["进入执行 Execution::execute"]
 L --> M["单块分支 executeSingle"]
 M --> N["准备物理场 withSingleFieldResources"]
 N --> O["执行方程 executeEquations"]
 O --> P["控制步数与输出 flowLoop"]
 P --> Q["绑定一次 SingleFluidStepper::prepare"]
 P --> R["每步执行 SingleFluidStepper::advance"]
 R --> S["遍历计划 PlanExecutor::execute"]
 S --> T["进入节点 executeNode"]
 T --> U["按操作名调用 OpRegistry::invoke"]
```

1. [程序入口](../src/app/cli/main.cpp)把命令行交给[命令解析函数](../src/app/cli/SF_cli.cpp)。[应用入口](../src/app/application/SF_application.cpp)拿到算例路径，先调用[模型读取函数](../src/app/application/model/SF_model.cpp)。读取器从 `case.yaml` 追踪注册文件，返回包含时间设置、物性、字段和算法选择的配置对象。此时没有进行差分。
2. [算例检查函数](../src/app/application/SF_inspection.cpp)调用[系统组合函数](../src/app/application/SF_compose.cpp)，把方程、变量、先后顺序和离散选择合起来。[系统编译函数](../src/solver/system/SF_systemBuilder.cpp)产生操作计划，[空间绑定函数](../src/solver/system/SF_numericalCompiler.cpp)再核对实际调用需要的边界和层数。命令 `explain` 到这里就能说明已知关系。是否真有足够的流体点，还得等网格就绪。
3. [执行入口](../src/app/application/execution/SF_execution.cpp)让[单块资源函数](../src/app/application/execution/SF_singleFluid.cpp)建立物理场和可借用的读写入口，再通过回调进入[时间循环](../src/app/application/execution/SF_flowLoop.cpp)。回调就是调用者预先交给另一个函数、等条件齐备再执行的一段操作。
4. [单流体步进对象](../src/solver/algorithm/SF_singleFluidStepper.cpp)由时间循环入口创建。它在准备阶段把计划里的名字连接到[实际计算函数](../src/solver/algorithm/SF_singleFluidBinding.cpp)。此后每步由[计划执行器](../src/solver/run/SF_planExecutor.cpp)遍历节点，遇到叶子再调用对应函数。下面三条路线是不同的消费者，不会自动全部运行。

<a id="路线一纯扩散如何拿到外点"></a>

## 路线一　纯扩散如何拿到外点

```mermaid
flowchart TD
 A["准备阶段 ScalarOperations::prepareStage"] --> B["核对版本 boundary"]
 B --> C["写定值端点并取样 nodalBoundary"]
 C --> D["算等距外点 DiffusionParity::evaluate"]
 D --> E["返回同一函数写外层 nodalBoundary"]
 E -.-> F["评价方程右端 evaluateRHS"]
 F --> G["沿轴差分 central6StageKernel 返回的计算函数"]
 F -.-> H["更新阶段数组 advanceStage"]
 H -.-> I["末阶段后核对步末边界 validatePublish"]
 I -.-> J["写物理场 publish"]
```

[标量算法对象](../src/solver/algorithm/scalar/SF_scalarBinding.cpp)保存步首值、阶段值和右端数组。输入的时间斜率在每个阶段按真实时刻使用。直接延拓只返回数值，由调用者写入阶段数组。选用[六阶差分](../src/solver/discretization/diffusion/SF_formulaCentral6.h)时读三层，选用[二阶差分](../src/solver/discretization/diffusion/SF_formulaCentral2.h)时读一层。每次阶段推进后再按配方进入下一阶段。固定值节点由条件确定，零梯度节点继续参与推进。

<a id="路线二一次压力校正如何改变壁压"></a>

## 路线二　一次压力校正如何改变壁压

```mermaid
flowchart TD
 A["进入阶段 beginProjectionStage"] -.-> B["首次组装显式项 assembleProjection"]
 B --> B1["评价阶段显式项 evaluate"]
 B1 --> C["准备场与边界 prepareField"]
 C --> D["规则面求物理压力 PlaneWall::apply"]
 C --> E["可选的分侧样本 ImmersedLinks::publish"]
 E --> F["重算虚拟速度压力 ViscousStencil::publishVelocityPressure"]
 B -.-> G["产生预测速度 CellEquationExecution::advance"]
 G --> H["按预测版本准备壁压 prepareResponseBoundary"]
 G -.-> I0["读取本轮预测 FaceFluxExecution::predict"]
 I0 --> I["预测面流量 FaceFluxExecution::reconstruct"]
 I -.-> J["选择本轮速度 preparePressureBoundary"]
 J -.-> K["组装压力行 assemblePressure"]
 K -.-> L["求压力增量 solvePressure"]
 L -.-> M["更新压力 preparePressureUpdate"]
 M -.-> N["修正速度 correctVelocity"]
 N -.-> O["修正面流量 correctFlux"]
 O -.-> P["本阶段结束 endProjectionStage"]
```

图示一次基本校正，省略可选松弛与重复。第一步的显式计算先经过 [evaluate](../src/solver/algorithm/scalar/SF_cellBinding.cpp) 取当前速度，冻结候选值。下一轮外迭代复用候选值。只有选了[规则相容面](../src/solver/boundary/SF_planeWall.cpp)才走 D，选了[浸入面](../src/solver/boundary/SF_immersedLinks.cpp)才走 E 和 F。两者同时存在时，先处理规则面、完成邻区数据准备，再发布分侧样本。

[面通量对象](../src/solver/algorithm/SF_faceBinding.cpp)保存有方向的流量和它对压力变化的响应。[压力操作对象](../src/solver/algorithm/pressure/SF_pressureOperators.cpp)保存矩阵与增量。第一次校正读预测速度，再次内校正读已修正速度。更新压力、速度或松弛两个场后，均要按新版本刷新相关边界。物理壁压来自动量关系，压力增量的边界来自校正约束。两者不能共用一个数值。

<a id="路线三守恒量如何进入曲面和对流计算"></a>

## 路线三　守恒量如何进入曲面和对流计算

```mermaid
flowchart TD
 A["准备守恒态 FlowOperations::prepareBoundaryState"] --> B["顺序准备 Pipeline::prepare"]
 B --> C["物理面求值 Applicator::apply"]
 B --> D["同步邻区数据 Pipeline::synchronize"]
 B --> E["浸入面入口 immersed->apply"]
 E --> F["有热方程时发布虚拟守恒量 ViscousStencil::publish"]
 B -.-> G["装配各块右端 assembleAllPatches"]
 G --> H["方程的对流入口 equations.convection"]
 H --> I["选用五阶状态重构时 WENO5::div"]
 I --> J["组织面模板 DivDetail::wenoDiv"]
 J --> K["五点标量重构 weno5_core"]
 G -.-> L["按配方更新 executeExplicitStage"]
```

[边界管线](../src/solver/boundary/SF_pipeline.cpp)按配置顺序执行。依赖邻区信息的外边界还会先同步一次。壁面温度与压力经状态模型转换为密度、动量、总能量，存入[曲面样本表](../src/models/ibm/method/ghost/SF_viscousStencil.cpp)。[右端装配](../src/solver/algorithm/SF_conservativeRHS.cpp)随后读取已准备的数据。图中对流入口到五阶重构之间省略了方法选择和面循环。[阶段操作](../src/solver/algorithm/SF_flowOperations.cpp)使用残差更新守恒量。最后，整步计划里的时间提交操作才增加物理时间与步号。

## 把三种关系分开

| 问题 | 例子 |
|---|---|
| 谁调用谁 | 计划执行器通过操作表调用压力装配函数。 |
| 谁读取谁 | 装配函数读取面通量对象算好的压力响应。它不会因为缺一个面值就自行启动一次预测。 |
| 谁保存结果 | 压力操作对象保存矩阵。真实压力属于状态，虚拟压力属于边界样本表。 |

这三项都不表示类继承。继承描述某种对象可以用作哪种接口。例如时间循环通过通用步进接口调用当前步进对象。想看具体语句，可从[代码读本](CODE_GUIDE.md)继续。
