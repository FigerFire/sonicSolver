# 生产源码与接口清单

按当前源码声明和定义生成。完整函数签名可查[离线接口](../build/api/html/files.html)，物理调用过程见[阅读指南](api.md)。

共 29 个模块、775 个文件，其中 457 个头文件、318 个实现文件。接口位置列展示代表性名称和可定位的声明或定义。实现与声明的对应来自 Doxygen 源位置记录；未配对的记录不能作为死代码证据。

## app/application

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_application.cpp](../src/app/application/SF_application.cpp) | 调度算例验证、网格创建和求解运行的应用入口。 | 声明见 [SF_application.h](../src/app/application/SF_application.h) |
| [SF_application.h](../src/app/application/SF_application.h) | case 加载、模块装配、运行与输出的应用入口。 | `createMesh`、`RunRequest`、`run`。定义见 [SF_application.cpp](../src/app/application/SF_application.cpp) |
| [SF_compose.cpp](../src/app/application/SF_compose.cpp) | Expand selected presets and models into the four axes before compilation. | 声明见 [SF_compose.h](../src/app/application/SF_compose.h) |
| [SF_compose.h](../src/app/application/SF_compose.h) | 把 case 配置与物理模板组合成供编译和解释使用的 ResolvedSimulationSystem。 | `composeSystem`。定义见 [SF_compose.cpp](../src/app/application/SF_compose.cpp) |
| [SF_environment.cpp](../src/app/application/SF_environment.cpp) | execution environment 的构建与 runtime validation。 | 声明见 [SF_environment.h](../src/app/application/SF_environment.h) |
| [SF_environment.h](../src/app/application/SF_environment.h) | execution environment 的构建与 Phase-2 runtime validation。 | `ExecutionEnvironment`、`build`、`validate`。定义见 [SF_environment.cpp](../src/app/application/SF_environment.cpp) |
| [SF_hostCapabilities.cpp](../src/app/application/SF_hostCapabilities.cpp) | host backend 能力检测。 | 声明见 [SF_hostCapabilities.h](../src/app/application/SF_hostCapabilities.h) |
| [SF_hostCapabilities.h](../src/app/application/SF_hostCapabilities.h) | composition root 对 host backend 能力的唯一查询入口。 | `detectBuildCapabilities`。定义见 [SF_hostCapabilities.cpp](../src/app/application/SF_hostCapabilities.cpp) |
| [SF_inspection.cpp](../src/app/application/SF_inspection.cpp) | 构造稳定的 case inspection snapshot。 | 声明见 [SF_inspection.h](../src/app/application/SF_inspection.h) |
| [SF_inspection.h](../src/app/application/SF_inspection.h) | application 层统一解析 case 的检查接口。 | `CaseInspection`、`inspectCase`、`describeCase`。定义见 [SF_inspection.cpp](../src/app/application/SF_inspection.cpp) |
| [adapters/SF_ibmAdapters.cpp](../src/app/application/adapters/SF_ibmAdapters.cpp) | 转发 solver immersed ports 到现有 IB/CompositeIB 数值实现。 | 声明见 [SF_ibmAdapters.h](../src/app/application/adapters/SF_ibmAdapters.h) |
| [adapters/SF_ibmAdapters.h](../src/app/application/adapters/SF_ibmAdapters.h) | 将 concrete IBM implementation 暴露为 solver immersed interfaces。 | `IBBoundaryAdapter`、`IBConstraintAdapter`、`MultiPatchIBAdapter`。定义见 [SF_ibmAdapters.cpp](../src/app/application/adapters/SF_ibmAdapters.cpp) |
| [adapters/SF_scalarResources.cpp](../src/app/application/adapters/SF_scalarResources.cpp) | 将已编译的命名标量需求绑定到唯一物理数组；时间循环仍由 executeEquations 执行。 | 声明见 [SF_scalarResources.h](../src/app/application/adapters/SF_scalarResources.h) |
| [adapters/SF_scalarResources.h](../src/app/application/adapters/SF_scalarResources.h) | 持有命名标量的唯一物理数组及边界端口；不持有 clock、stage workspace 或执行循环。 | `ScalarResources`、`bindScalarResources`。定义见 [SF_scalarResources.cpp](../src/app/application/adapters/SF_scalarResources.cpp) |
| [execution/SF_eulerian.cpp](../src/app/application/execution/SF_eulerian.cpp) | 应用持有相/模型/边界/输出；独立绑定函数借用资源执行原冻结计划。 | 声明见 [SF_execution.h](../src/app/application/execution/SF_execution.h) |
| [execution/SF_execution.cpp](../src/app/application/execution/SF_execution.cpp) | 按已请求 STATE backing 和操作资源装配；数值顺序仅来自冻结计划。 相与单流体的真实存储/发布需求分别装配，不作为缺失资源的 fallback。 | 声明见 [SF_execution.h](../src/app/application/execution/SF_execution.h) |
| [execution/SF_execution.h](../src/app/application/execution/SF_execution.h) | 暴露 compiled program 到 concrete execution composition 的入口。 | `executeMulti`、`executeSingle`、`execute`。定义见 [SF_eulerian.cpp](../src/app/application/execution/SF_eulerian.cpp)、[SF_execution.cpp](../src/app/application/execution/SF_execution.cpp)、[SF_multiPatch.cpp](../src/app/application/execution/SF_multiPatch.cpp)、[SF_singleFluid.cpp](../src/app/application/execution/SF_singleFluid.cpp) |
| [execution/SF_flowLoop.cpp](../src/app/application/execution/SF_flowLoop.cpp) | 统一的单场时间循环驱动器。 | 声明见 [SF_flowLoop.h](../src/app/application/execution/SF_flowLoop.h) |
| [execution/SF_flowLoop.h](../src/app/application/execution/SF_flowLoop.h) | 统一的单场时间循环驱动器（Generic FlowRunner 的串行/单场入口）。 | `executeEquations`、`flowLoop`。定义见 [SF_flowLoop.cpp](../src/app/application/execution/SF_flowLoop.cpp) |
| [execution/SF_multiPatch.cpp](../src/app/application/execution/SF_multiPatch.cpp) | 组装 multi-patch state、equation coupling 与 distributed providers。 | 声明见 [SF_execution.h](../src/app/application/execution/SF_execution.h) |
| [execution/SF_singleFluid.cpp](../src/app/application/execution/SF_singleFluid.cpp) | 构造单场 backing、借用模型/边界资源，在 owner 存活期提供执行服务。 | 声明见 [SF_execution.h](../src/app/application/execution/SF_execution.h) |
| [model/SF_binding.cpp](../src/app/application/model/SF_binding.cpp) | 由 application 按已读对象的角色组织四轴和模型配置。 | 声明见 [SF_compatibility.h](../src/app/application/model/compatibility/SF_compatibility.h) |
| [model/SF_bindingParts.h](../src/app/application/model/SF_bindingParts.h) | 一次 application 绑定所需的四轴输入。模型完成解码后才解析 WHAT。 | `Input`、`registerState`、`registerWhat`。定义见 [SF_caseConfig.cpp](../src/app/application/model/compatibility/SF_caseConfig.cpp)、[SF_howConfig.cpp](../src/app/application/model/compatibility/SF_howConfig.cpp)、[SF_stateConfig.cpp](../src/app/application/model/compatibility/SF_stateConfig.cpp)、[SF_thermalConfig.cpp](../src/app/application/model/compatibility/SF_thermalConfig.cpp)、[SF_whatConfig.cpp](../src/app/application/model/compatibility/SF_whatConfig.cpp)、[SF_whichConfig.cpp](../src/app/application/model/compatibility/SF_whichConfig.cpp) |
| [model/SF_caseTemplate.cpp](../src/app/application/model/SF_caseTemplate.cpp) | 构造原生算例模板并通过 case writer 写出其注册文件。 | 声明见 [SF_caseTemplate.h](../src/app/application/model/SF_caseTemplate.h) |
| [model/SF_caseTemplate.h](../src/app/application/model/SF_caseTemplate.h) | 构造原生算例模板并通过 case writer 写出其注册文件。 | `nativeCaseTemplate`、`createNativeCase`。定义见 [SF_caseTemplate.cpp](../src/app/application/model/SF_caseTemplate.cpp) |
| [model/SF_configParser.h](../src/app/application/model/SF_configParser.h) | Compatibility include for semantically owned typed parsers. | 见本头文件的类型、别名或包含项 |
| [model/SF_model.cpp](../src/app/application/model/SF_model.cpp) | 将模型描述及预制选择展开为求解配置和模块的四轴声明。 | 声明见 [SF_model.h](../src/app/application/model/SF_model.h) |
| [model/SF_model.h](../src/app/application/model/SF_model.h) | 将模型描述及预制选择展开为求解配置和模块的四轴声明。 | `modelDeclarations`、`objectRegistry`、`build`。定义见 [SF_model.cpp](../src/app/application/model/SF_model.cpp) |
| [model/SF_output.cpp](../src/app/application/model/SF_output.cpp) | 把模型提供的场读取器接到应用输出管线。 | 声明见 [SF_output.h](../src/app/application/model/SF_output.h) |
| [model/SF_output.h](../src/app/application/model/SF_output.h) | 把模型提供的场读取器接到应用输出管线。 | `configureOutput`。定义见 [SF_output.cpp](../src/app/application/model/SF_output.cpp) |
| [model/SF_runtimeConfig.cpp](../src/app/application/model/SF_runtimeConfig.cpp) | 构造 mesh 与 IBM 所需的不可变 runtime configuration。 | 声明见 [SF_runtimeConfig.h](../src/app/application/model/SF_runtimeConfig.h) |
| [model/SF_runtimeConfig.h](../src/app/application/model/SF_runtimeConfig.h) | 用编译后的边界选择和网格层数构造网格、IBM 初始化快照。 | `makeMeshRuntimeConfig`、`makeIBMRuntimeConfig`。定义见 [SF_runtimeConfig.cpp](../src/app/application/model/SF_runtimeConfig.cpp) |
| [model/compatibility/SF_caseConfig.cpp](../src/app/application/model/compatibility/SF_caseConfig.cpp) | 读取单次算例的时间区间、输出与分区设置。 | 声明见 [SF_bindingParts.h](../src/app/application/model/SF_bindingParts.h) |
| [model/compatibility/SF_compatibility.cpp](../src/app/application/model/compatibility/SF_compatibility.cpp) | 在既有应用配置与算例描述之间转换输入数据。 | 声明见 [SF_compatibility.h](../src/app/application/model/compatibility/SF_compatibility.h) |
| [model/compatibility/SF_compatibility.h](../src/app/application/model/compatibility/SF_compatibility.h) | 在既有应用配置与算例描述之间转换输入数据。 | `NativeCaseSections`、`CaseAdapter`。定义见 [SF_binding.cpp](../src/app/application/model/SF_binding.cpp)、[SF_compatibility.cpp](../src/app/application/model/compatibility/SF_compatibility.cpp)、[SF_decode.cpp](../src/app/application/model/compatibility/SF_decode.cpp)、[SF_documents.cpp](../src/app/application/model/compatibility/SF_documents.cpp) |
| [model/compatibility/SF_decode.cpp](../src/app/application/model/compatibility/SF_decode.cpp) | 按现有顺序驱动 native 配置解码。 | 声明见 [SF_compatibility.h](../src/app/application/model/compatibility/SF_compatibility.h) |
| [model/compatibility/SF_documents.cpp](../src/app/application/model/compatibility/SF_documents.cpp) | native case 的磁盘查询委托。native 语义不再经过任何中间文档表示。 | 声明见 [SF_compatibility.h](../src/app/application/model/compatibility/SF_compatibility.h) |
| [model/compatibility/SF_fieldConfig.cpp](../src/app/application/model/compatibility/SF_fieldConfig.cpp) | 在需要初值与边界时，将字段数据交给实际消费者。 | 未提取到独立头文件声明 |
| [model/compatibility/SF_gravityConfig.cpp](../src/app/application/model/compatibility/SF_gravityConfig.cpp) | 读取重力及各区域的加速度。 | 未提取到独立头文件声明 |
| [model/compatibility/SF_howConfig.cpp](../src/app/application/model/compatibility/SF_howConfig.cpp) | 读取 HOW 预制所消费的压力迭代和线性求解参数。 | 声明见 [SF_bindingParts.h](../src/app/application/model/SF_bindingParts.h) |
| [model/compatibility/SF_ibmConfig.cpp](../src/app/application/model/compatibility/SF_ibmConfig.cpp) | 读取 IBM 几何、壁面和强制约束参数。 | 未提取到独立头文件声明 |
| [model/compatibility/SF_mrfConfig.cpp](../src/app/application/model/compatibility/SF_mrfConfig.cpp) | 读取旋转区域与参考系参数。 | 未提取到独立头文件声明 |
| [model/compatibility/SF_sources.cpp](../src/app/application/model/compatibility/SF_sources.cpp) | 汇集注册源项与字段边界提供的热输入。 | 未提取到独立头文件声明 |
| [model/compatibility/SF_stateConfig.cpp](../src/app/application/model/compatibility/SF_stateConfig.cpp) | 解读 STATE 选择、视图和字段存储要求。 | 声明见 [SF_bindingParts.h](../src/app/application/model/SF_bindingParts.h) |
| [model/compatibility/SF_thermalConfig.cpp](../src/app/application/model/compatibility/SF_thermalConfig.cpp) | 读取独立温度输运设置。 | 声明见 [SF_bindingParts.h](../src/app/application/model/SF_bindingParts.h) |
| [model/compatibility/SF_turbulenceConfig.cpp](../src/app/application/model/compatibility/SF_turbulenceConfig.cpp) | 解读湍流模型选择与闭合参数。 | 未提取到独立头文件声明 |
| [model/compatibility/SF_wallHeatConfig.cpp](../src/app/application/model/compatibility/SF_wallHeatConfig.cpp) | 读取模型声明的壁面热输入。 | 未提取到独立头文件声明 |
| [model/compatibility/SF_whatConfig.cpp](../src/app/application/model/compatibility/SF_whatConfig.cpp) | 选择并解析 WHAT 的方程与附加数学项。 | 声明见 [SF_bindingParts.h](../src/app/application/model/SF_bindingParts.h) |
| [model/compatibility/SF_whichConfig.cpp](../src/app/application/model/compatibility/SF_whichConfig.cpp) | 将已登记的时间 recipe、算子与线性控制译为数值配置。 | 声明见 [SF_bindingParts.h](../src/app/application/model/SF_bindingParts.h) |
| [model/compatibility/private/SF_decodeTools.cpp](../src/app/application/model/compatibility/private/SF_decodeTools.cpp) | 从参数映射及历史文本中取出子块、选项和字段值，供配置解码使用。 | 声明见 [SF_decodeTools.h](../src/app/application/model/compatibility/private/SF_decodeTools.h) |
| [model/compatibility/private/SF_decodeTools.h](../src/app/application/model/compatibility/private/SF_decodeTools.h) | 公共配置取值。native 调用按当前文档层级读取，历史兼容仅在显式入口启用。 | `option`、`optionBlock`、`optionText`。定义见 [SF_decodeTools.cpp](../src/app/application/model/compatibility/private/SF_decodeTools.cpp) |
| [model/compatibility/private/SF_valueParser.cpp](../src/app/application/model/compatibility/private/SF_valueParser.cpp) | 将配置文本解析为标量、向量、列表及边界条件枚举。 | 声明见 [SF_valueParser.h](../src/app/application/model/compatibility/private/SF_valueParser.h) |
| [model/compatibility/private/SF_valueParser.h](../src/app/application/model/compatibility/private/SF_valueParser.h) | 已解析 native 参数的数值/列表转换；不读取文件或解析字典。 | `valueTrim`、`valueUnquote`、`valueLower`。定义见 [SF_valueParser.cpp](../src/app/application/model/compatibility/private/SF_valueParser.cpp) |
| [model/parsing/SF_ibmConfigParser.h](../src/app/application/model/parsing/SF_ibmConfigParser.h) | 将 IBM 方法、约束、固体运动及能量耦合选项转换为有类型的配置值。 | `parseIBMMethod`、`parseIBMForcingAlgorithm`、`parseIBMConstraintDomain` |
| [model/parsing/SF_modelConfigParser.h](../src/app/application/model/parsing/SF_modelConfigParser.h) | 将源项和湍流模型的配置名称解析为内部选项。 | `parseSourceKinds`、`parseTurbulenceFamily`、`parseTurbulenceModelKind` |
| [model/parsing/SF_numericsParser.h](../src/app/application/model/parsing/SF_numericsParser.h) | 将时间方法、对流重构、通量和扩散选项解析为离散配置。 | `parseConvectionScheme`、`parseEquationFormulation`、`parseReconstructionVariable` |
| [model/parsing/SF_parserCommon.h](../src/app/application/model/parsing/SF_parserCommon.h) | 为文本配置解析统一处理名称大小写及列表分隔符。 | `normalizeToken`、`splitList` |
| [output/SF_fields.cpp](../src/app/application/output/SF_fields.cpp) | 从 active simulation state 构造 ResultWriter 的 field views。 | 声明见 [SF_fields.h](../src/app/application/output/SF_fields.h) |
| [output/SF_fields.h](../src/app/application/output/SF_fields.h) | 暴露 VTK piece layout 与 scalar field composition helpers。 | `registeredStateFields`、`buildMultiBlockVTKPieces`、`needsMultiFieldMPI`。定义见 [SF_fields.cpp](../src/app/application/output/SF_fields.cpp) |
| [output/SF_report.cpp](../src/app/application/output/SF_report.cpp) | 生成 solver configuration、run control 与 timestep 的日志文本。 | 声明见 [SF_report.h](../src/app/application/output/SF_report.h) |
| [output/SF_report.h](../src/app/application/output/SF_report.h) | 把已解析的 solver/runtime 配置格式化为人类可读运行信息。 | `formatTimeValue`、`formatTimeStepStatus`、`broadcastSolverConfig`。定义见 [SF_report.cpp](../src/app/application/output/SF_report.cpp) |

## app/cli

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_cli.cpp](../src/app/cli/SF_cli.cpp) | 解读命令行、检查调用参数并分发给应用或展示入口。 | 声明见 [SF_cli.h](../src/app/cli/SF_cli.h) |
| [SF_cli.h](../src/app/cli/SF_cli.h) | 命令行入口、参数解析与应用启动职责。 | `run`。定义见 [SF_cli.cpp](../src/app/cli/SF_cli.cpp) |
| [SF_explain.cpp](../src/app/cli/SF_explain.cpp) | 集中维护 CLI 帮助、静态模型说明和编译结果的展示。 | 声明见 [SF_explain.h](../src/app/cli/SF_explain.h) |
| [SF_explain.h](../src/app/cli/SF_explain.h) | CLI 的帮助、模型说明和算例报告输出。 | `printHelp`、`printModels`、`printModel`。定义见 [SF_explain.cpp](../src/app/cli/SF_explain.cpp) |
| [SF_resultCommands.cpp](../src/app/cli/SF_resultCommands.cpp) | 实现与求解流程解耦的 result 清理和 ParaView 启动命令。 | 声明见 [SF_resultCommands.h](../src/app/cli/SF_resultCommands.h) |
| [SF_resultCommands.h](../src/app/cli/SF_resultCommands.h) | result 目录清理与 ParaView 后处理命令接口。 | `cleanResult`、`openPostProcessing`。定义见 [SF_resultCommands.cpp](../src/app/cli/SF_resultCommands.cpp) |
| [main.cpp](../src/app/cli/main.cpp) | 命令行入口、参数解析与应用启动职责。 | `main` |

## app/gui

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [Application/SF_application.cpp](../src/app/gui/Application/SF_application.cpp) | 创建和启动桌面 GUI 的应用对象与窗口。 | 声明见 [SF_application.h](../src/app/gui/Application/SF_application.h) |
| [Application/SF_application.h](../src/app/gui/Application/SF_application.h) | 创建和启动桌面 GUI 的应用对象与窗口。 | `run`。定义见 [SF_application.cpp](../src/app/gui/Application/SF_application.cpp) |
| [Application/main.cpp](../src/app/gui/Application/main.cpp) | 桌面应用的进程入口，将启动参数交给 GUI 应用。 | `main` |
| [Controller/SF_controller.cpp](../src/app/gui/Controller/SF_controller.cpp) | GUI 控制器对模型、视图与用户操作的协调。 | 声明见 [SF_controller.h](../src/app/gui/Controller/SF_controller.h) |
| [Controller/SF_controller.h](../src/app/gui/Controller/SF_controller.h) | Controller 层调度入口与协调器定义。 | `GuiController`。定义见 [SF_controller.cpp](../src/app/gui/Controller/SF_controller.cpp) |
| [GUI/SF_GUI.cpp](../src/app/gui/GUI/SF_GUI.cpp) | 组装桌面 GUI 窗口及其交互连接。 | 声明见 [SF_mainWindow.h](../src/app/gui/GUI/SF_mainWindow.h) |
| [GUI/SF_GUI.h](../src/app/gui/GUI/SF_GUI.h) | GUI 控件层调度入口。 | 见本头文件的类型、别名或包含项 |
| [GUI/SF_mainWindow.h](../src/app/gui/GUI/SF_mainWindow.h) | 主窗口接收工作区和项目状态并发出用户操作信号。 | `MainWindow`。定义见 [SF_GUI.cpp](../src/app/gui/GUI/SF_GUI.cpp)、[SF_mainWindowLayout.cpp](../src/app/gui/GUI/SF_mainWindowLayout.cpp)、[SF_mainWindowTree.cpp](../src/app/gui/GUI/SF_mainWindowTree.cpp)、[SF_workspaces.cpp](../src/app/gui/GUI/SF_workspaces.cpp) |
| [GUI/SF_mainWindowLayout.cpp](../src/app/gui/GUI/SF_mainWindowLayout.cpp) | 创建主窗口各区域及其布局。 | 声明见 [SF_mainWindow.h](../src/app/gui/GUI/SF_mainWindow.h) |
| [GUI/SF_mainWindowTree.cpp](../src/app/gui/GUI/SF_mainWindowTree.cpp) | 将项目模块和结果映射为主窗口的树节点与选择。 | 声明见 [SF_mainWindow.h](../src/app/gui/GUI/SF_mainWindow.h) |
| [GUI/SF_workspaces.cpp](../src/app/gui/GUI/SF_workspaces.cpp) | 主窗口选择当前工作区，并向其转交场景、设置和可视化事件。 | 声明见 [SF_mainWindow.h](../src/app/gui/GUI/SF_mainWindow.h) |
| [Geometry/SF_Geometry.h](../src/app/gui/Geometry/SF_Geometry.h) | GUI 几何模块调度入口。 | 见本头文件的类型、别名或包含项 |
| [Geometry/SF_GeometryPanel.cpp](../src/app/gui/Geometry/SF_GeometryPanel.cpp) | 提供顶点、网格划分和几何编辑使用的 Qt 输入控件。 | 声明见 [SF_GeometryPanel.h](../src/app/gui/Geometry/SF_GeometryPanel.h) |
| [Geometry/SF_GeometryPanel.h](../src/app/gui/Geometry/SF_GeometryPanel.h) | 配置树几何节点用的小组件：圆环单选、顶点下拉、三格数值。 | `CircleRadioGroup`、`VerticesRow`、`TripleSpinRow`。定义见 [SF_GeometryPanel.cpp](../src/app/gui/Geometry/SF_GeometryPanel.cpp) |
| [Geometry/SF_blockMeshWorkspace.cpp](../src/app/gui/Geometry/SF_blockMeshWorkspace.cpp) | 编辑结构块、边界面和网格划分，并读写对应的网格字典。 | 声明见 [SF_blockMeshWorkspace.h](../src/app/gui/Geometry/SF_blockMeshWorkspace.h) |
| [Geometry/SF_blockMeshWorkspace.h](../src/app/gui/Geometry/SF_blockMeshWorkspace.h) | 编辑结构块、边界面和网格划分，并读写对应的网格字典。 | `BlockMeshWorkspace`。定义见 [SF_blockMeshWorkspace.cpp](../src/app/gui/Geometry/SF_blockMeshWorkspace.cpp) |
| [Geometry/SF_blockPage.cpp](../src/app/gui/Geometry/SF_blockPage.cpp) | 让几何页与网格页分别显示和编辑同一份已注册的网格定义。 | 声明见 [SF_blockPage.h](../src/app/gui/Geometry/SF_blockPage.h) |
| [Geometry/SF_blockPage.h](../src/app/gui/Geometry/SF_blockPage.h) | 让几何页与网格页分别显示和编辑同一份已注册的网格定义。 | `BlockPage`。定义见 [SF_blockPage.cpp](../src/app/gui/Geometry/SF_blockPage.cpp) |
| [Geometry/SF_editor.cpp](../src/app/gui/Geometry/SF_editor.cpp) | 通过 GUI 操作编辑项目中的几何参数。 | 声明见 [SF_editor.h](../src/app/gui/Geometry/SF_editor.h) |
| [Geometry/SF_editor.h](../src/app/gui/Geometry/SF_editor.h) | 通过 GUI 操作编辑项目中的几何参数。 | `GeometryEditor`。定义见 [SF_editor.cpp](../src/app/gui/Geometry/SF_editor.cpp) |
| [Geometry/SF_sketchModel.cpp](../src/app/gui/Geometry/SF_sketchModel.cpp) | 将局部平面草图和截面转换为拉伸、旋转或放样的块几何。 | 声明见 [SF_sketchModel.h](../src/app/gui/Geometry/SF_sketchModel.h) |
| [Geometry/SF_sketchModel.h](../src/app/gui/Geometry/SF_sketchModel.h) | 将局部平面草图和截面转换为拉伸、旋转或放样的块几何。 | `SketchPlane`、`SketchEdge`、`SketchModel`。定义见 [SF_sketchModel.cpp](../src/app/gui/Geometry/SF_sketchModel.cpp) |
| [Geometry/SF_sketchWorkspace.cpp](../src/app/gui/Geometry/SF_sketchWorkspace.cpp) | 管理平面草图编辑及提交几何实体的交互。 | 声明见 [SF_sketchWorkspace.h](../src/app/gui/Geometry/SF_sketchWorkspace.h) |
| [Geometry/SF_sketchWorkspace.h](../src/app/gui/Geometry/SF_sketchWorkspace.h) | 管理平面草图编辑及提交几何实体的交互。 | `SketchWorkspace`。定义见 [SF_sketchWorkspace.cpp](../src/app/gui/Geometry/SF_sketchWorkspace.cpp) |
| [IO/SF_IO.h](../src/app/gui/IO/SF_IO.h) | GUI 配置文档 IO 层调度入口。 | 见本头文件的类型、别名或包含项 |
| [IO/SF_blockMesh.cpp](../src/app/gui/IO/SF_blockMesh.cpp) | 在受支持的 blockMeshDict 子集与原生网格生成描述之间显式转换。 | 声明见 [SF_blockMesh.h](../src/app/gui/IO/SF_blockMesh.h) |
| [IO/SF_blockMesh.h](../src/app/gui/IO/SF_blockMesh.h) | 在受支持的 blockMeshDict 子集与原生网格生成描述之间显式转换。 | `importBlockMesh`、`exportBlockMesh`。定义见 [SF_blockMesh.cpp](../src/app/gui/IO/SF_blockMesh.cpp) |
| [IO/SF_configDocument.cpp](../src/app/gui/IO/SF_configDocument.cpp) | 保留原生 YAML 文本及其可编辑条目，供 GUI 读取和保存。 | 声明见 [SF_configDocument.h](../src/app/gui/IO/SF_configDocument.h) |
| [IO/SF_configDocument.h](../src/app/gui/IO/SF_configDocument.h) | 保留原生 YAML 文本及其可编辑条目，供 GUI 读取和保存。 | `ConfigEntry`、`ConfigDocument`。定义见 [SF_configDocument.cpp](../src/app/gui/IO/SF_configDocument.cpp) |
| [IO/SF_project.cpp](../src/app/gui/IO/SF_project.cpp) | 从已注册文档解析项目模块、文件和结果位置，供 GUI 操作。 | 声明见 [SF_project.h](../src/app/gui/IO/SF_project.h) |
| [IO/SF_project.h](../src/app/gui/IO/SF_project.h) | GUI 工程与中立配置文档的读写实现。 | `ProjectEntryRef`、`ProjectModule`、`OutputTaskInfo`。定义见 [SF_project.cpp](../src/app/gui/IO/SF_project.cpp) |
| [SF_gui.h](../src/app/gui/SF_gui.h) | GUI 对外汇入口，包含控制器、窗口与项目 IO 的声明。 | 见本头文件的类型、别名或包含项 |
| [SF_workspaceTheme.h](../src/app/gui/SF_workspaceTheme.h) | Qt 画布、VTK 和方程视图共用的显示颜色。 | 见本头文件的类型、别名或包含项 |
| [Setting/SF_settingWorkspace.cpp](../src/app/gui/Setting/SF_settingWorkspace.cpp) | 将设置页的模型选择、预制和结果视口接到同一工作区。 | 声明见 [SF_settingWorkspace.h](../src/app/gui/Setting/SF_settingWorkspace.h) |
| [Setting/SF_settingWorkspace.h](../src/app/gui/Setting/SF_settingWorkspace.h) | 将设置页的模型选择、预制和结果视口接到同一工作区。 | `SettingWorkspace`。定义见 [SF_settingWorkspace.cpp](../src/app/gui/Setting/SF_settingWorkspace.cpp) |
| [Solver/SF_formulaView.cpp](../src/app/gui/Solver/SF_formulaView.cpp) | 把 WHAT 表达式投影为显示公式，并将支持的 LaTeX 子集解析回声明。 | 声明见 [SF_formulaView.h](../src/app/gui/Solver/SF_formulaView.h) |
| [Solver/SF_formulaView.h](../src/app/gui/Solver/SF_formulaView.h) | 把 WHAT 表达式投影为显示公式，并将支持的 LaTeX 子集解析回声明。 | `formulaLatex`、`formulaMathML`、`equationFromLatex`。定义见 [SF_formulaView.cpp](../src/app/gui/Solver/SF_formulaView.cpp) |
| [Solver/SF_solverWorkspace.cpp](../src/app/gui/Solver/SF_solverWorkspace.cpp) | 编辑四轴文档并显示编译得到的方程与执行图。 | 声明见 [SF_solverWorkspace.h](../src/app/gui/Solver/SF_solverWorkspace.h) |
| [Solver/SF_solverWorkspace.h](../src/app/gui/Solver/SF_solverWorkspace.h) | 编辑四轴文档并显示编译得到的方程与执行图。 | `SolverWorkspace`。定义见 [SF_solverWorkspace.cpp](../src/app/gui/Solver/SF_solverWorkspace.cpp) |
| [Splash/SF_splash.cpp](../src/app/gui/Splash/SF_splash.cpp) | GUI 启动画面资源与动画控制。 | 声明见 [SF_splash.h](../src/app/gui/Splash/SF_splash.h) |
| [Splash/SF_splash.h](../src/app/gui/Splash/SF_splash.h) | GUI 启动画面资源与动画控制。 | `SplashScreen`。定义见 [SF_splash.cpp](../src/app/gui/Splash/SF_splash.cpp) |
| [VTKView/SF_VTKView.h](../src/app/gui/VTKView/SF_VTKView.h) | VTKView 层调度入口。 | 见本头文件的类型、别名或包含项 |
| [VTKView/SF_widget.cpp](../src/app/gui/VTKView/SF_widget.cpp) | GUI 右上角 VTK 3D 预览窗口实现。 | 声明见 [SF_widget.h](../src/app/gui/VTKView/SF_widget.h) |
| [VTKView/SF_widget.h](../src/app/gui/VTKView/SF_widget.h) | GUI 内嵌 VTK 结果视图实现。 | `VTKView`。定义见 [SF_widget.cpp](../src/app/gui/VTKView/SF_widget.cpp) |
| [ViewerControls/SF_interactorStyle.cpp](../src/app/gui/ViewerControls/SF_interactorStyle.cpp) | 三维视图交互与工具栏控制实现。 | 未提取到独立头文件声明 |
| [ViewerControls/SF_interactorStyle.h](../src/app/gui/ViewerControls/SF_interactorStyle.h) | ParaView 风格 VTK 鼠标交互。 | 见本头文件的类型、别名或包含项 |
| [ViewerControls/SF_toolbar.cpp](../src/app/gui/ViewerControls/SF_toolbar.cpp) | 三维视图交互与工具栏控制实现。 | 声明见 [SF_toolbar.h](../src/app/gui/ViewerControls/SF_toolbar.h) |
| [ViewerControls/SF_toolbar.h](../src/app/gui/ViewerControls/SF_toolbar.h) | 3D 可视化窗口工具栏。 | `ViewerToolbar`。定义见 [SF_toolbar.cpp](../src/app/gui/ViewerControls/SF_toolbar.cpp) |
| [ViewerControls/SF_viewerControls.h](../src/app/gui/ViewerControls/SF_viewerControls.h) | 3D 预览控制模块调度入口。 | 见本头文件的类型、别名或包含项 |
| [ViewerControls/SF_viewerTypes.h](../src/app/gui/ViewerControls/SF_viewerTypes.h) | 3D 预览控件之间共享的轻量枚举。 | 见本头文件的类型、别名或包含项 |
| [Workspace/SF_workspacePage.h](../src/app/gui/Workspace/SF_workspacePage.h) | 定义各 GUI 页面接收文档、场景和激活通知的共同接口。 | `WorkspaceSceneInputs`、`WorkspacePage`、`SettingPage` |
| [hotKey/SF_hotKey.cpp](../src/app/gui/hotKey/SF_hotKey.cpp) | GUI 快捷键注册与分派实现。 | 声明见 [SF_hotKey.h](../src/app/gui/hotKey/SF_hotKey.h) |
| [hotKey/SF_hotKey.h](../src/app/gui/hotKey/SF_hotKey.h) | sonicGui 热键模块调度入口。 | `ModuleHotKey`、`ModuleHotKeyRouter`、`installDefaultModuleHotKeys`。定义见 [SF_hotKey.cpp](../src/app/gui/hotKey/SF_hotKey.cpp) |

## core/config

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_config.h](../src/core/config/SF_config.h) | config 目录总入口：保留历史兼容 include 面。 | 见本头文件的类型、别名或包含项 |
| [SF_configTypes.h](../src/core/config/SF_configTypes.h) | 求解器配置的强类型值对象入口。 | `NumericsConfig`、`BoundaryConfig`、`InitialConditionConfig` |
| [SF_equationComposition.h](../src/core/config/SF_equationComposition.h) | Case-level model identifiers and equation composition input. | `ThermoDynamicsSelection`、`ThermophysicalContract`、`EquationCompositionConfig` |
| [SF_numericsPolicy.h](../src/core/config/SF_numericsPolicy.h) | 仅由输入参数决定的数值模板与 ILW 阶数规则。 | `isSupportedILWOrder`、`ilwTaylorOrderFromAccuracy`、`requiredGhostLayersForILW`、`requiredBoundaryHalo` |
| [SF_runControl.h](../src/core/config/SF_runControl.h) | 所有求解工作流共用的运行与输出控制值对象。 | `RunControl` |
| [types/SF_boundaryReconstruction.h](../src/core/config/types/SF_boundaryReconstruction.h) | 分别声明物理外面和 IBM Ghost 的重构方法。直接延拓沿用空间模板半径。 | `ExteriorReconstruction`、`GhostReconstruction`、`ViscousWallRecipe`、`WallTemperature` |
| [types/SF_ibmConfigTypes.h](../src/core/config/types/SF_ibmConfigTypes.h) | IBM 方法、几何分类与 forcing 配置值对象。 | `toString`、`IBMForcingConfig`、`IBMConfig` |
| [types/SF_linearSolverConfigTypes.h](../src/core/config/types/SF_linearSolverConfigTypes.h) | 大型稀疏线性求解后端的强类型配置值对象。 | `LinearSolverConfig`、`validateLinearSolverConfig` |
| [types/SF_pressureConfigTypes.h](../src/core/config/types/SF_pressureConfigTypes.h) | 压力基耦合算法配置值对象。 | `toString`、`PressureCouplingConfig`、`PhaseTransportConfig` |
| [types/SF_termRecipe.h](../src/core/config/types/SF_termRecipe.h) | 数学 term 的空间离散职责与 built-in recipe contract。 | `TermRecipe`、`NumericalRecipeSet`、`toString` |
| [types/SF_timeRecipe.h](../src/core/config/types/SF_timeRecipe.h) | 不可变的 built-in 时间离散配方 contract。 | `TimeRecipe`、`builtInTimeRecipe`、`toString` |
| [types/SF_turbulenceConfigTypes.h](../src/core/config/types/SF_turbulenceConfigTypes.h) | 湍流模型选择与常数配置值对象。 | `TurbulenceScalarConfig`、`TurbulenceCoefficients`、`TurbulenceConfig` |

## core/field

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_field.cpp](../src/core/field/SF_field.cpp) | 持有网格点上的守恒数组、坐标、度量及边界元数据。 | 声明见 [SF_field.h](../src/core/field/SF_field.h) |
| [SF_field.h](../src/core/field/SF_field.h) | 持有网格点上的守恒数组、坐标、度量及边界元数据。 | `Field`。定义见 [SF_field.cpp](../src/core/field/SF_field.cpp) |
| [SF_fieldComponents.h](../src/core/field/SF_fieldComponents.h) | Field 组合拥有的网格、边界和 IBM 存储对象。 | `GeometryStorage`、`BoundaryMetadata` |
| [SF_scalarField.cpp](../src/core/field/SF_scalarField.cpp) | 保存与指定网格布局相容的命名标量数组。 | 声明见 [SF_scalarField.h](../src/core/field/SF_scalarField.h) |
| [SF_scalarField.h](../src/core/field/SF_scalarField.h) | 与几何 patch 同网格的通用标量场存储；不要求流体 Q 或 EOS。 | `ScalarField`、`ScalarArrayView`。定义见 [SF_scalarField.cpp](../src/core/field/SF_scalarField.cpp) |

## core/flux

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_flux.cpp](../src/core/flux/SF_flux.cpp) | canonical 面通量容器与访问实现。 | 声明见 [SF_flux.h](../src/core/flux/SF_flux.h) |
| [SF_flux.h](../src/core/flux/SF_flux.h) | 面通量存储容器。 | `FluxField`。定义见 [SF_flux.cpp](../src/core/flux/SF_flux.cpp) |

## core/interfaces

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_boundaryPipeline.h](../src/core/interfaces/SF_boundaryPipeline.h) | Boundary and immersed-boundary ports used by solver execution. | `IBoundaryPipeline`、`IImmersedBoundary`、`ImmersedCouplingPorts` |
| [SF_buildCapabilities.h](../src/core/interfaces/SF_buildCapabilities.h) | 本 binary 真实提供的能力集合。 | `BuildCapabilities` |
| [SF_capability.h](../src/core/interfaces/SF_capability.h) | 可组合求解模块使用的能力标识和值集合。 | `toString`、`CapabilitySet` |
| [SF_equationCoupling.h](../src/core/interfaces/SF_equationCoupling.h) | 附加方程、界面跳跃与主 Navier–Stokes 方程的耦合接口。 | `InterfacePressureJump`、`IInterfaceJumpCondition`、`ILevelSetOperations` |
| [SF_executionRuntime.h](../src/core/interfaces/SF_executionRuntime.h) | 求解算法可见的确定性执行契约；不暴露 MPI、rank 或通信计划。 | `FieldAccess`、`OperatorContract`、`readOwned` |
| [SF_immersedConstraint.h](../src/core/interfaces/SF_immersedConstraint.h) | 浸没体约束校正与拉格朗日乘子诊断的求解器中立接口。 | `ImmersedConstraintResult`、`ImmersedBodyPoint`、`ImmersedBodySystem` |
| [SF_immersedSystem.h](../src/core/interfaces/SF_immersedSystem.h) | 与求解算法解耦的统一浸没系统选择接口。 | `ImmersedVariationalDescriptor`、`ImmersedAlgorithmDescriptor`、`ImmersedFluidPort` |
| [SF_stencilBoundary.h](../src/core/interfaces/SF_stencilBoundary.h) | 浸入分侧样本与几何可见性的借用端口。绑定常黏度和力密度后才可发布机械样本。 | `IStencilBoundary`、`VelocityPressureSample` |
| [SF_immersedTurbulenceBoundary.h](../src/core/interfaces/SF_immersedTurbulenceBoundary.h) | 稳定注入的壁面数值端口，直接写模型原数组，不刷新流动或调度时间。 | `IImmersedTurbulenceBoundary` |
| [SF_interfaces.h](../src/core/interfaces/SF_interfaces.h) | External compatibility umbrella; production code includes exact ports. | 见本头文件的类型、别名或包含项 |
| [SF_log.h](../src/core/interfaces/SF_log.h) | 与求解配置无关的轻量日志接口。 | `setLogOutputEnabled`、`logFromThisProcess`、`broadcast` |
| [SF_observer.h](../src/core/interfaces/SF_observer.h) | 求解器结构化消息及观察者接口。 | `SolverMessage`、`ISolverObserver`、`FunctionObserver` |
| [SF_parallelCoordinatorContract.h](../src/core/interfaces/SF_parallelCoordinatorContract.h) | Solver-visible ownership, synchronization, and reduction port. | `IParallelCoordinator` |
| [SF_scalarEquationData.h](../src/core/interfaces/SF_scalarEquationData.h) | 声明标量方程计算借用的场端口、系数、边界及更新接口。 | `Bounds`、`ScalarBoundaryOptions`、`ScalarFieldInput` |
| [SF_solveStrategy.h](../src/core/interfaces/SF_solveStrategy.h) | 与方程数学内容正交的类型化求解/耦合策略。 | `toString` |
| [SF_solverStepper.h](../src/core/interfaces/SF_solverStepper.h) | Stable timestep state, services, result, and stepper port. | `SolverState`、`SolverServices`、`StepResult` |
| [SF_termKernel.h](../src/core/interfaces/SF_termKernel.h) | 方程源项求值与常量或逐点加速度的编译表示。 | `FieldSource`、`StageConservativeSource`、`CompiledAcceleration` |
| [SF_transportModel.h](../src/core/interfaces/SF_transportModel.h) | 黏性、湍流及界面物性向求解器提供的统一输运闭合接口。 | `TransportCellClosure`、`OnceStepTransportData`、`ITransportModel` |

## core/mesh

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_dimension.h](../src/core/mesh/SF_dimension.h) | 求解维度状态工具。 | `activeDirections`、`inactiveDirectionNormal`、`resetActiveDirections` |
| [SF_meshBoundaryGeometry.h](../src/core/mesh/SF_meshBoundaryGeometry.h) | 中立结构网格边界拓扑和几何查询。 | `BoundarySetInfo`、`axisSize`、`coordinateIndexForAxis`、`isMappedPoint`、`isPhysicalFluidPoint`、`isClassifiedNonFluidPoint` |
| [SF_nodalQuadrature.h](../src/core/mesh/SF_nodalQuadrature.h) | source-canonical 结构网格点的物理对偶体积，不把分区端点当成物理端点。 | `nodalVolume` |

## core/model

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_globalEntityId.h](../src/core/model/SF_globalEntityId.h) | IBM 与分布式装配共享的强类型全局实体身份。 | `GlobalMarkerId`、`GlobalConstraintDofId` |
| [SF_model.cpp](../src/core/model/SF_model.cpp) | 校验参数映射并按名称登记、查找带读取回调的字段视图。 | 声明见 [SF_model.h](../src/core/model/SF_model.h) |
| [SF_model.h](../src/core/model/SF_model.h) | 前端共享的通用模型描述；不依赖具体物理、求解器或磁盘格式。 | `components`、`FieldDescriptor`、`ObjectDescriptor`。定义见 [SF_model.cpp](../src/core/model/SF_model.cpp) |

## core/residual

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_residual.cpp](../src/core/residual/SF_residual.cpp) | GlobalDof/局部残差容器与累加实现。 | 声明见 [SF_residual.h](../src/core/residual/SF_residual.h) |
| [SF_residual.h](../src/core/residual/SF_residual.h) | 守恒残差与源项存储容器。 | `Residual`。定义见 [SF_residual.cpp](../src/core/residual/SF_residual.cpp) |

## core/state

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_distributedField.h](../src/core/state/SF_distributedField.h) | 分布式状态的非拥有字段视图和统一交换语义。 | `DistributedFieldView`、`conservativeView`、`scalarView` |
| [SF_fluidStateModel.h](../src/core/state/SF_fluidStateModel.h) | 可变守恒状态布局与热力学闭合的核心契约。 | `Variable`、`ThermodynamicState`、`EulerState` |
| [SF_idealGasDefaults.h](../src/core/state/SF_idealGasDefaults.h) | 尚未绑定 FluidStateModel 时，legacy 单流体路径使用的显式默认值。 | 见本头文件的类型、别名或包含项 |
| [SF_state.h](../src/core/state/SF_state.h) | 状态层统一公共接口。 | 见本头文件的类型、别名或包含项 |
| [SF_stateBundle.h](../src/core/state/SF_stateBundle.h) | workflow 可提交的非拥有物理状态包。 | `StateBundle` |
| [SF_stateLayout.h](../src/core/state/SF_stateLayout.h) | 方程组主变量与算法更新策略的值类型描述。 | `operator|`、`contains`、`HaloPolicy` |
| [SF_thermodynamicStateCache.h](../src/core/state/SF_thermodynamicStateCache.h) | EOS 派生热力学状态的记忆化缓存（Field 的 derived-data cache）。 | `ThermodynamicStateCache` |
| [SF_valueTypes.h](../src/core/state/SF_valueTypes.h) | 跨模块传递的基础值类型，不依赖 parser 或求解器全局状态。 | `cross`、`dot`、`norm` |
| [SF_variableRegistry.h](../src/core/state/SF_variableRegistry.h) | 与主守恒状态同步推进的通用标量变量注册表。 | `IntegratedVariable`、`VariableRegistry` |

## core/system

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_dataContract.h](../src/core/system/SF_dataContract.h) | 声明状态读取版本、写入影响、数值能力及调用位置约束。 | `StateUse`、`StateEffect`、`CapabilityBinding` |
| [SF_equationIR.h](../src/core/system/SF_equationIR.h) | Composition snapshot of independent WHAT and STATE channels. EquationRegistry owns mathematics; StateRegistry owns base variables. Numerical storage and execution metadata remain separate from mathematical definitions. | `ContributionRecord`、`SystemModification`、`ConstraintDescriptor`。定义见 [SF_systemDescription.cpp](../src/solver/system/SF_systemDescription.cpp)、[SF_systemQuery.cpp](../src/solver/system/SF_systemQuery.cpp) |
| [SF_formula.cpp](../src/core/system/SF_formula.cpp) | Equation AST construction and source-independent composition. | 声明见 [SF_formula.h](../src/core/system/SF_formula.h) |
| [SF_formula.h](../src/core/system/SF_formula.h) | Mathematical expression AST; EquationRegistry is the WHAT authority. | `FormulaExpr`、`FormulaSymbols`、`Equation`。定义见 [SF_formula.cpp](../src/core/system/SF_formula.cpp) |
| [SF_how.h](../src/core/system/SF_how.h) | 以作用域、循环与方程调用构建有序 HOW 声明树。 | `scope`、`call`、`loop` |
| [SF_numericalBinding.h](../src/core/system/SF_numericalBinding.h) | 描述方程与算子出现位置上的 WHICH 方法、输入及参数绑定。 | `FormulaOperatorBinding`、`NumericalBinding` |
| [SF_operationIds.h](../src/core/system/SF_operationIds.h) | Stable built-in operation identities; custom OpIds remain open strings. | 见本头文件的类型、别名或包含项 |
| [SF_provenance.h](../src/core/system/SF_provenance.h) | Composition origin is diagnostic metadata, never runtime dispatch. | `Provenance` |
| [SF_scheduleIds.h](../src/core/system/SF_scheduleIds.h) | 压力耦合循环及外迭代收敛信号使用的声明标识符。 | 见本头文件的类型、别名或包含项 |
| [SF_solveProgram.h](../src/core/system/SF_solveProgram.h) | HOW — ordered equation occurrences and generic scope IR; frozen plan lowering. 执行顺序只来自 CompiledSolvePlan 的 root。 | `Target`、`targetText`、`targetFromSyntax` |
| [SF_sourceProvider.h](../src/core/system/SF_sourceProvider.h) | 模型声明的守恒源与动量加速度提供接口。 | `TermMatchContext`、`SourceTermProviderDescriptor` |
| [SF_stateRegistry.h](../src/core/system/SF_stateRegistry.h) | STATE — base variables and their physical storage/closure contracts. Call input versions do not choose equation destinations, order or numerical recipes. | `CallInputs`、`StateSymbol`、`StateRegistry` |
| [SF_stateViews.h](../src/core/system/SF_stateViews.h) | Compiler output: lazily requested versions of base STATE symbols. | `StateProducer`、`producedBy`、`stateViewPublication` |
| [SF_systemContribution.h](../src/core/system/SF_systemContribution.h) | Model 对方程/约束/闭合/执行策略的中立值贡献。 | `EquationTermContribution`、`ContributionProviderRequirement`、`SystemContribution` |
| [SF_transformationTypes.h](../src/core/system/SF_transformationTypes.h) | Formulation request/status 的中立值对象，不执行 transformation。 | `TransformationDescriptor`、`TransformationMatch`、`TransformationRecord`。定义见 [SF_systemDescription.cpp](../src/solver/system/SF_systemDescription.cpp) |

## infrastructure/execution

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_executionRuntime.cpp](../src/infrastructure/execution/SF_executionRuntime.cpp) | Field freshness、halo 和装配契约的 ExecutionRuntime 实现。 | 声明见 [SF_executionRuntime.h](../src/infrastructure/execution/SF_executionRuntime.h) |
| [SF_executionRuntime.h](../src/infrastructure/execution/SF_executionRuntime.h) | 基于 freshness 和显式 contract 的同步执行 Runtime。 | `RuntimeStatistics`、`Runtime`。定义见 [SF_executionRuntime.cpp](../src/infrastructure/execution/SF_executionRuntime.cpp) |
| [SF_localExecutionRuntime.cpp](../src/infrastructure/execution/SF_localExecutionRuntime.cpp) | Serial execution-contract implementation. | 声明见 [SF_localExecutionRuntime.h](../src/infrastructure/execution/SF_localExecutionRuntime.h) |
| [SF_localExecutionRuntime.h](../src/infrastructure/execution/SF_localExecutionRuntime.h) | Deterministic serial implementation of the execution contract. | `LocalRuntime`。定义见 [SF_localExecutionRuntime.cpp](../src/infrastructure/execution/SF_localExecutionRuntime.cpp) |

## infrastructure/io

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_IO.h](../src/infrastructure/io/SF_IO.h) | 通用对象 IO 入口；具体模型的构造属于 Application/Model。 | 见本头文件的类型、别名或包含项 |
| [SF_caseConfig.h](../src/infrastructure/io/SF_caseConfig.h) | 完整 case 的强类型只读配置。 | `CaseParallelConfig`、`CaseConfig` |
| [SF_resultWriter.h](../src/infrastructure/io/SF_resultWriter.h) | 求解结果输出会话，独立于 case 解析器。 | `ResultWriterConfig`、`ResultWriter`、`PieceLayout`。定义见 [SF_vtkOutput.cpp](../src/infrastructure/io/SF_vtkOutput.cpp) |
| [SF_vtkIndexWriter.cpp](../src/infrastructure/io/SF_vtkIndexWriter.cpp) | 写出引用时序结果或分块数据文件的 VTK 索引。 | 未提取到独立头文件声明 |
| [SF_vtkOutput.cpp](../src/infrastructure/io/SF_vtkOutput.cpp) | 组织 VTK 输出的路径、字段和结果写出操作。 | 声明见 [SF_resultWriter.h](../src/infrastructure/io/SF_resultWriter.h) |
| [SF_vtkPartitionWriter.cpp](../src/infrastructure/io/SF_vtkPartitionWriter.cpp) | 为分区结果写出相应的 VTK 数据或索引。 | 未提取到独立头文件声明 |
| [SF_vtkStructuredWriter.cpp](../src/infrastructure/io/SF_vtkStructuredWriter.cpp) | 把结构点、坐标和字段写为 VTK 结构网格数据。 | 未提取到独立头文件声明 |
| [case/SF_boundaryInput.h](../src/infrastructure/io/case/SF_boundaryInput.h) | 将 YAML 中的外边界和 Ghost 重构设置与有类型的选项互转。 | `methodToken`、`accuracy`、`exterior` |
| [case/SF_case.cpp](../src/infrastructure/io/case/SF_case.cpp) | native case 的配置表示转换与对象归属规则。 | 声明见 [SF_caseDetail.h](../src/infrastructure/io/case/SF_caseDetail.h) |
| [case/SF_case.h](../src/infrastructure/io/case/SF_case.h) | 按注册入口读取和写出原生算例的描述文档。 | `read`、`write`。定义见 [SF_read.cpp](../src/infrastructure/io/case/SF_read.cpp)、[SF_write.cpp](../src/infrastructure/io/case/SF_write.cpp) |
| [case/SF_caseDetail.h](../src/infrastructure/io/case/SF_caseDetail.h) | 供同目录的 native case 读写实现共用的格式规则。 | `SolverRegistryRole`、`SolverSetting`、`objectDirectory`。定义见 [SF_case.cpp](../src/infrastructure/io/case/SF_case.cpp)、[SF_readDict.cpp](../src/infrastructure/io/case/SF_readDict.cpp)、[SF_ruler.cpp](../src/infrastructure/io/case/SF_ruler.cpp) |
| [case/SF_read.cpp](../src/infrastructure/io/case/SF_read.cpp) | 读取 native case 入口，校验文档身份并分派给相应的读取规则。 | 声明见 [SF_case.h](../src/infrastructure/io/case/SF_case.h) |
| [case/SF_readDict.cpp](../src/infrastructure/io/case/SF_readDict.cpp) | 读取字段定义、初始值与边界条件字典。 | 声明见 [SF_caseDetail.h](../src/infrastructure/io/case/SF_caseDetail.h) |
| [case/SF_ruler.cpp](../src/infrastructure/io/case/SF_ruler.cpp) | 登记 native case 各类文档的 IO 角色和读取规则。 | 声明见 [SF_caseDetail.h](../src/infrastructure/io/case/SF_caseDetail.h) |
| [case/SF_write.cpp](../src/infrastructure/io/case/SF_write.cpp) | 规划 native case 的配置文件集合并写出。 | 声明见 [SF_case.h](../src/infrastructure/io/case/SF_case.h) |
| [checkpoint/SF_checkpoint.h](../src/infrastructure/io/checkpoint/SF_checkpoint.h) | 使用已声明的重启字段读写检查点。 | `write`、`read` |
| [field/SF_field.cpp](../src/infrastructure/io/field/SF_field.cpp) | 在中立字段描述与原生 fields 文档之间转换。 | 声明见 [SF_field.h](../src/infrastructure/io/field/SF_field.h) |
| [field/SF_field.h](../src/infrastructure/io/field/SF_field.h) | 在中立字段描述与原生 fields 文档之间转换。 | `decode`、`decodeRegistry`、`encode`。定义见 [SF_field.cpp](../src/infrastructure/io/field/SF_field.cpp) |
| [mesh/SF_generatedMeshWriter.cpp](../src/infrastructure/io/mesh/SF_generatedMeshWriter.cpp) | SFM/生成网格文件的 IO 实现。 | 声明见 [SF_generatedMeshWriter.h](../src/infrastructure/io/mesh/SF_generatedMeshWriter.h) |
| [mesh/SF_generatedMeshWriter.h](../src/infrastructure/io/mesh/SF_generatedMeshWriter.h) | createMesh生成结果的SFM/VTS/VTM写出工具。 | `writeBlockVTK`、`writeMultiZoneSFM`、`writeVTM`。定义见 [SF_generatedMeshWriter.cpp](../src/infrastructure/io/mesh/SF_generatedMeshWriter.cpp) |
| [mesh/SF_meshParameters.cpp](../src/infrastructure/io/mesh/SF_meshParameters.cpp) | Native structuredMesh 参数验证；几何生成内核只接收解析后的 MeshParameters。 | 声明见 [SF_meshParameters.h](../src/infrastructure/io/mesh/SF_meshParameters.h) |
| [mesh/SF_meshParameters.h](../src/infrastructure/io/mesh/SF_meshParameters.h) | 解析并检查结构网格生成输入，返回几何生成器所需的参数。 | `decodeParameters`、`readParameters`。定义见 [SF_meshParameters.cpp](../src/infrastructure/io/mesh/SF_meshParameters.cpp) |
| [mesh/SF_sfmMesh.cpp](../src/infrastructure/io/mesh/SF_sfmMesh.cpp) | SFM/生成网格文件的 IO 实现。 | 声明见 [SF_sfmMesh.h](../src/infrastructure/io/mesh/SF_sfmMesh.h) |
| [mesh/SF_sfmMesh.h](../src/infrastructure/io/mesh/SF_sfmMesh.h) | SFM格式网格文件的读写接口。 | `SFMMeshBlock`、`SFMMeshIO`。定义见 [SF_sfmMesh.cpp](../src/infrastructure/io/mesh/SF_sfmMesh.cpp) |
| [private/SF_casePath.cpp](../src/infrastructure/io/private/SF_casePath.cpp) | case 字典解析器的内部无求解逻辑辅助实现。 | 声明见 [SF_casePath.h](../src/infrastructure/io/private/SF_casePath.h) |
| [private/SF_casePath.h](../src/infrastructure/io/private/SF_casePath.h) | Case path resolution and fatal configuration diagnostics. | `stripTrailingSlash`、`isDirectoryPath`、`parentPath`。定义见 [SF_casePath.cpp](../src/infrastructure/io/private/SF_casePath.cpp) |
| [private/SF_vtkUtils.h](../src/infrastructure/io/private/SF_vtkUtils.h) | VTK writer translation units shared private helpers. | `xmlEscape`、`fileNameOnly`、`outputPrefix` |
| [registry/SF_IORegistry.cpp](../src/infrastructure/io/registry/SF_IORegistry.cpp) | 核对 object、注册身份与文件路径，将注册项解析到对应文档。 | 声明见 [SF_IORegistry.h](../src/infrastructure/io/registry/SF_IORegistry.h) |
| [registry/SF_IORegistry.h](../src/infrastructure/io/registry/SF_IORegistry.h) | SonicFile 的 object/注册角色分派表。它只管理文件语义，不包含物理模型实现。 | `RegistryEntry`、`LoadContext`、`IOHandler`。定义见 [SF_IORegistry.cpp](../src/infrastructure/io/registry/SF_IORegistry.cpp) |
| [serialization/SF_serialization.cpp](../src/infrastructure/io/serialization/SF_serialization.cpp) | 读写 SonicFile 文档、YAML 参数映射及保留的文本注释。 | 声明见 [SF_serialization.h](../src/infrastructure/io/serialization/SF_serialization.h) |
| [serialization/SF_serialization.h](../src/infrastructure/io/serialization/SF_serialization.h) | 读写 SonicFile 文档、YAML 参数映射及保留的文本注释。 | `Document`、`SonicDocument`、`read`。定义见 [SF_serialization.cpp](../src/infrastructure/io/serialization/SF_serialization.cpp) |

## infrastructure/mesh

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [MultiBlockMesh/SF_MultiBlockMesh.cpp](../src/infrastructure/mesh/MultiBlockMesh/SF_MultiBlockMesh.cpp) | 保存已加载的结构块、分区与 halo 交换计划，供调用方按块访问几何和字段。 | 声明见 [SF_MultiBlockMesh.h](../src/infrastructure/mesh/MultiBlockMesh/SF_MultiBlockMesh.h) |
| [MultiBlockMesh/SF_MultiBlockMesh.h](../src/infrastructure/mesh/MultiBlockMesh/SF_MultiBlockMesh.h) | 保存已加载的结构块、分区与 halo 交换计划，供调用方按块访问几何和字段。 | `RawIBMPointData`、`RawMeshBlock`、`MeshBlockField`。定义见 [SF_MultiBlockMesh.cpp](../src/infrastructure/mesh/MultiBlockMesh/SF_MultiBlockMesh.cpp) |
| [SF_LazyMeshLoader.cpp](../src/infrastructure/mesh/SF_LazyMeshLoader.cpp) | 从算例按需加载网格并保留用于后续请求的网格数据。 | 声明见 [SF_LazyMeshLoader.h](../src/infrastructure/mesh/SF_LazyMeshLoader.h) |
| [SF_LazyMeshLoader.h](../src/infrastructure/mesh/SF_LazyMeshLoader.h) | 懒加载网格管理器,类似OpenFOAM的IOobject模式。 | `LazyMeshBlock`、`LazyMeshLoader`。定义见 [SF_LazyMeshLoader.cpp](../src/infrastructure/mesh/SF_LazyMeshLoader.cpp) |
| [SF_cellFaceMesh.cpp](../src/infrastructure/mesh/SF_cellFaceMesh.cpp) | 将结构网格组织为可按单元及面查询的几何。 | 声明见 [SF_cellFaceMesh.h](../src/infrastructure/mesh/SF_cellFaceMesh.h) |
| [SF_cellFaceMesh.h](../src/infrastructure/mesh/SF_cellFaceMesh.h) | 轻量 points/cells/faces/patches 网格拓扑。 | `MeshPoint`、`MeshCell`、`MeshFace`。定义见 [SF_cellFaceMesh.cpp](../src/infrastructure/mesh/SF_cellFaceMesh.cpp) |
| [SF_mesh.cpp](../src/infrastructure/mesh/SF_mesh.cpp) | 结构/多块网格拓扑、度量与加载实现。 | 声明见 [SF_mesh.h](../src/infrastructure/mesh/SF_mesh.h) |
| [SF_mesh.h](../src/infrastructure/mesh/SF_mesh.h) | 结构网格的初始化、度规计算与虚胞生成。 | `Mesh`。定义见 [SF_mesh.cpp](../src/infrastructure/mesh/SF_mesh.cpp) |
| [SF_meshConfig.h](../src/infrastructure/mesh/SF_meshConfig.h) | 网格加载、校验和分解使用的只读运行配置。 | `MeshRuntimeConfig` |
| [communication/SF_communicationPlan.cpp](../src/infrastructure/mesh/communication/SF_communicationPlan.cpp) | 网格接口通信计划与 donor/receiver 拓扑描述。 | 声明见 [SF_communicationPlan.h](../src/infrastructure/mesh/communication/SF_communicationPlan.h) |
| [communication/SF_communicationPlan.h](../src/infrastructure/mesh/communication/SF_communicationPlan.h) | 网格接口通信计划与 donor/receiver 拓扑描述。 | `HaloCellMapping`、`DonorBlockInfo`、`HaloInterfacePoint`。定义见 [SF_communicationPlan.cpp](../src/infrastructure/mesh/communication/SF_communicationPlan.cpp) |
| [communication/SF_remoteStencilCommunication.h](../src/infrastructure/mesh/communication/SF_remoteStencilCommunication.h) | IBM 等几何模块请求远端 stencil 数据的 mesh 通信抽象。 | `RemoteStencilRequest`、`RemoteStencilData`、`IRemoteStencilCommunication` |
| [createMesh/SF_block.cpp](../src/infrastructure/mesh/createMesh/SF_block.cpp) | 描述结构六面体的顶点、分段与网格划分。 | 声明见 [SF_block.h](../src/infrastructure/mesh/createMesh/SF_block.h) |
| [createMesh/SF_block.h](../src/infrastructure/mesh/createMesh/SF_block.h) | 描述结构六面体的顶点、分段与网格划分。 | `calculateTFI`。定义见 [SF_block.cpp](../src/infrastructure/mesh/createMesh/SF_block.cpp) |
| [createMesh/SF_blockFaces.h](../src/infrastructure/mesh/createMesh/SF_blockFaces.h) | 按局部六面体顶点编号构造有向面、面键及块面归属。 | `blockFace`、`faceKey`、`blockFaceOwners` |
| [createMesh/SF_edges.cpp](../src/infrastructure/mesh/createMesh/SF_edges.cpp) | 由端点和定义参数计算直线或圆弧边上的位置。 | 声明见 [SF_edges.h](../src/infrastructure/mesh/createMesh/SF_edges.h) |
| [createMesh/SF_edges.h](../src/infrastructure/mesh/createMesh/SF_edges.h) | 由端点和定义参数计算直线或圆弧边上的位置。 | `ArcGeometry`、`Edge`、`LineEdge`。定义见 [SF_edges.cpp](../src/infrastructure/mesh/createMesh/SF_edges.cpp) |
| [createMesh/SF_meshGen.cpp](../src/infrastructure/mesh/createMesh/SF_meshGen.cpp) | 用给定块、边和网格划分构造结构化插值网格。 | 声明见 [SF_meshGen.h](../src/infrastructure/mesh/createMesh/SF_meshGen.h) |
| [createMesh/SF_meshGen.h](../src/infrastructure/mesh/createMesh/SF_meshGen.h) | 用给定块、边和网格划分构造结构化插值网格。 | `MeshBlock`、`MeshEdge`、`MeshFacePatch`。定义见 [SF_meshGen.cpp](../src/infrastructure/mesh/createMesh/SF_meshGen.cpp) |
| [decompose/SF_meshDecompose.cpp](../src/infrastructure/mesh/decompose/SF_meshDecompose.cpp) | 结构网格 MPI 分解与 ownership 构造实现。 | 声明见 [SF_meshDecompose.h](../src/infrastructure/mesh/decompose/SF_meshDecompose.h) |
| [decompose/SF_meshDecompose.h](../src/infrastructure/mesh/decompose/SF_meshDecompose.h) | 多zone结构网格的全局拓扑组装与MPI分区。 | `CompositeMeshSummary`、`SourcePatchExtent`、`assembleCompositeMesh`。定义见 [SF_meshDecompose.cpp](../src/infrastructure/mesh/decompose/SF_meshDecompose.cpp) |
| [interface/SF_blockInterface.h](../src/infrastructure/mesh/interface/SF_blockInterface.h) | BlockInterface 公共入口。 | 见本头文件的类型、别名或包含项 |
| [interface/SF_meshInterface.h](../src/infrastructure/mesh/interface/SF_meshInterface.h) | 网格 patch 接口的通用拓扑契约；不包含通信后端。 | `StructuredPatchSide`、`StructuredIndexTransform`、`MeshInterface` |
| [interface/SF_periodicInterface.h](../src/infrastructure/mesh/interface/SF_periodicInterface.h) | PeriodicInterface 公共入口。 | 见本头文件的类型、别名或包含项 |
| [interface/SF_processorInterface.h](../src/infrastructure/mesh/interface/SF_processorInterface.h) | ProcessorInterface 公共入口。 | 见本头文件的类型、别名或包含项 |

## infrastructure/mpi

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_domainDecomposition.h](../src/infrastructure/mpi/SF_domainDecomposition.h) | 分布式自由度所有权和连续全局编号。 | `DomainDecomposition` |
| [SF_globalDofResidual.cpp](../src/infrastructure/mpi/SF_globalDofResidual.cpp) | 按共享自由度归并各块的残差贡献。 | 声明见 [SF_globalDofResidual.h](../src/infrastructure/mpi/SF_globalDofResidual.h) |
| [SF_globalDofResidual.h](../src/infrastructure/mpi/SF_globalDofResidual.h) | GlobalDof 残差的 owner 汇总与副本广播。 | `GlobalDofResidualAssembler`。定义见 [SF_globalDofResidual.cpp](../src/infrastructure/mpi/SF_globalDofResidual.cpp) |
| [SF_haloExchange.cpp](../src/infrastructure/mpi/SF_haloExchange.cpp) | 按网格交换计划准备 halo、共享面及自由度残差的通信。 | 声明见 [SF_haloExchange.h](../src/infrastructure/mpi/SF_haloExchange.h) |
| [SF_haloExchange.h](../src/infrastructure/mpi/SF_haloExchange.h) | 基于 Mesh communication plan 的 Field halo 与 processor-face 通量通信。 | `ScalarBlockValues`、`HaloExchange`。定义见 [SF_haloExchange.cpp](../src/infrastructure/mpi/SF_haloExchange.cpp) |
| [SF_parallelContext.cpp](../src/infrastructure/mpi/SF_parallelContext.cpp) | 为当前分区和 rank 配置并行协调器及初次交换。 | 声明见 [SF_parallelContext.h](../src/infrastructure/mpi/SF_parallelContext.h) |
| [SF_parallelContext.h](../src/infrastructure/mpi/SF_parallelContext.h) | Application 装配并行能力的唯一入口。 | `mpiCompiled`、`ParallelContext`。定义见 [SF_parallelContext.cpp](../src/infrastructure/mpi/SF_parallelContext.cpp) |
| [SF_parallelCoordinator.cpp](../src/infrastructure/mpi/SF_parallelCoordinator.cpp) | 根据字段的版本和交换语义调度复制、归约及共享面装配。 | 声明见 [SF_parallelCoordinator.h](../src/infrastructure/mpi/SF_parallelCoordinator.h) |
| [SF_parallelCoordinator.h](../src/infrastructure/mpi/SF_parallelCoordinator.h) | MPI/Halo 实现对 Solver 暴露的统一注册状态协调器。 | `ParallelCoordinator`。定义见 [SF_parallelCoordinator.cpp](../src/infrastructure/mpi/SF_parallelCoordinator.cpp) |
| [SF_parallelTopology.h](../src/infrastructure/mpi/SF_parallelTopology.h) | 从 mesh communication plan 派生的执行单元拓扑。 | `ParallelTopology` |
| [SF_processorFlux.h](../src/infrastructure/mpi/SF_processorFlux.h) | processor interface 上唯一守恒数值通量的装配能力。 | `ProcessorFlux` |
| [SF_reduction.h](../src/infrastructure/mpi/SF_reduction.h) | Reduction、Barrier 和 Broadcast 全局通信能力。 | `ReductionService` |
| [backend/SF_communicationBackend.h](../src/infrastructure/mpi/backend/SF_communicationBackend.h) | infrastructure 并行模块使用的通信后端契约。 | `CommunicationBackend` |
| [backend/SF_mpiBackend.cpp](../src/infrastructure/mpi/backend/SF_mpiBackend.cpp) | MPI/HYPRE 的基础设施后端封装实现。 | 声明见 [SF_mpiBackend.h](../src/infrastructure/mpi/backend/SF_mpiBackend.h) |
| [backend/SF_mpiBackend.h](../src/infrastructure/mpi/backend/SF_mpiBackend.h) | MPI 通信后端；头文件不暴露 mpi.h。 | `MPIBackend`。定义见 [SF_mpiBackend.cpp](../src/infrastructure/mpi/backend/SF_mpiBackend.cpp) |
| [backend/SF_serialBackend.h](../src/infrastructure/mpi/backend/SF_serialBackend.h) | 单进程通信后端。 | `SerialBackend` |

## methods/math

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_math.h](../src/methods/math/SF_math.h) | 通用数学模块统一接口。 | `forwardDiff`、`backwardDiff`、`centralDiff` |
| [SF_newtonian.h](../src/methods/math/SF_newtonian.h) | 牛顿流体应力的无状态本构算子。 | `stress`、`traction` |
| [SF_signature.h](../src/methods/math/SF_signature.h) | 与存储和离散解耦的数学类型、算子身份及构造期规则。 | `Dimensions`、`requireKnown`、`equivalent` |
| [SF_tensor.h](../src/methods/math/SF_tensor.h) | 三维张量的纯代数算子；不依赖 Field、Mesh 或通信模块。 | `Tensor3`、`SymmTensor3`、`transpose` |
| [discrete/SF_repeatedProjection.h](../src/methods/math/discrete/SF_repeatedProjection.h) | 共用采样矩阵的约束最小二乘投影，支持多目标求值。 | `RepeatedProjection`、`projectMany` |
| [discrete/SF_denseLU.h](../src/methods/math/discrete/SF_denseLU.h) | 小型稠密矩阵的带部分主元 LU；奇异时报告错误，不修改主元。 | `DenseLU` |
| [discrete/SF_derivative.h](../src/methods/math/discrete/SF_derivative.h) | 一维非均匀点列求导算子。 | `Sample1D`、`solveLinearSystem`、`finiteDifferenceWeights` |
| [discrete/SF_linearSystem.h](../src/methods/math/discrete/SF_linearSystem.h) | 小型稠密线性方程组求解器。 | `solve` |
| [discrete/SF_polynomial.h](../src/methods/math/discrete/SF_polynomial.h) | 局部多项式基与最小二乘投影矩阵。 | `TensorPoint`、`LeastSquaresPlan`、`powInt` |
| [discrete/SF_taylor.h](../src/methods/math/discrete/SF_taylor.h) | 一维Taylor展开算子。 | `factorial`、`requireOrder`、`buildDerivativeTable` |
| [discrete/SF_weightedProjection.h](../src/methods/math/discrete/SF_weightedProjection.h) | 向量值样本的线性权重代入与投影残差指标。 | `applyWeights`、`projectedPolynomialSmoothness` |
| [frame/SF_localFrame.h](../src/methods/math/frame/SF_localFrame.h) | 局部正交坐标系与坐标投影工具。 | `LocalFrame`、`makeLocalFrame`、`makeLocalFrame2D` |
| [frame/SF_surfaceCurvature.h](../src/methods/math/frame/SF_surfaceCurvature.h) | 局部曲面曲率张量拟合工具。 | `Tensor`、`NormalSample`、`fitTensor` |
| [frame/SF_vector.h](../src/methods/math/frame/SF_vector.h) | 通用三维向量运算接口。 | `Vector3`、`cross`、`dot` |

## methods/numerics

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [Flux/SF_face.h](../src/methods/numerics/Flux/SF_face.h) | 对流通量面几何和状态工具。 | `FaceGeometry`、`loadConservative`、`makeFaceGeometry` |
| [Flux/SF_lowOrder.cpp](../src/methods/numerics/Flux/SF_lowOrder.cpp) | 由相邻守恒态及所选流体侧斜率计算有向面通量并写入面数组。 | 声明见 [SF_lowOrder.h](../src/methods/numerics/Flux/SF_lowOrder.h) |
| [Flux/SF_lowOrder.h](../src/methods/numerics/Flux/SF_lowOrder.h) | 使用相邻守恒状态及已绑定的可选流体支撑计算近壁面通量。 | `storeFaceFlux`。定义见 [SF_lowOrder.cpp](../src/methods/numerics/Flux/SF_lowOrder.cpp) |
| [Flux/SF_lw.cpp](../src/methods/numerics/Flux/SF_lw.cpp) | 用当前时间步长及面法向间距构造 Lax–Wendroff 数值通量。 | 声明见 [SF_lw.h](../src/methods/numerics/Flux/SF_lw.h) |
| [Flux/SF_lw.h](../src/methods/numerics/Flux/SF_lw.h) | 二阶Lax-Wendroff/Richtmyer预测-校正对流通量。 | `flux`、`storeFaceFlux`、`computeAllFluxes`。定义见 [SF_lw.cpp](../src/methods/numerics/Flux/SF_lw.cpp) |
| [Flux/SF_lxF.cpp](../src/methods/numerics/Flux/SF_lxF.cpp) | 计算守恒节点状态的 Lax–Friedrichs 分裂及两态通量。 | 声明见 [SF_lxF.h](../src/methods/numerics/Flux/SF_lxF.h) |
| [Flux/SF_lxF.h](../src/methods/numerics/Flux/SF_lxF.h) | Lax-Friedrichs通量分裂与一阶面通量接口。 | `split`、`flux`、`storeFaceFlux`。定义见 [SF_lxF.cpp](../src/methods/numerics/Flux/SF_lxF.cpp) |
| [Flux/SF_roe.cpp](../src/methods/numerics/Flux/SF_roe.cpp) | 根据左右守恒态和有向面法向计算 Roe 数值通量。 | 声明见 [SF_roe.h](../src/methods/numerics/Flux/SF_roe.h) |
| [Flux/SF_roe.h](../src/methods/numerics/Flux/SF_roe.h) | Roe近似Riemann通量模块。 | `flux`、`storeFaceFlux`、`computeAllFluxes`。定义见 [SF_roe.cpp](../src/methods/numerics/Flux/SF_roe.cpp) |
| [Flux/SF_rusanovEOS.cpp](../src/methods/numerics/Flux/SF_rusanovEOS.cpp) | 由活动状态模型闭合压力及声速，构造 Rusanov 面通量并估算稳定步长。 | 声明见 [SF_rusanovEOS.h](../src/methods/numerics/Flux/SF_rusanovEOS.h) |
| [Flux/SF_rusanovEOS.h](../src/methods/numerics/Flux/SF_rusanovEOS.h) | FluidStateModel/EOS-aware Rusanov 守恒通量基线。 | `faceFlux`、`div`、`deltaT`。定义见 [SF_rusanovEOS.cpp](../src/methods/numerics/Flux/SF_rusanovEOS.cpp) |
| [Flux/SF_sw.cpp](../src/methods/numerics/Flux/SF_sw.cpp) | 构造 Steger–Warming 的正、负分裂通量及面通量。 | 声明见 [SF_sw.h](../src/methods/numerics/Flux/SF_sw.h) |
| [Flux/SF_sw.h](../src/methods/numerics/Flux/SF_sw.h) | Steger-Warming通量矢量分裂与一阶面通量接口。 | `split`、`flux`、`storeFaceFlux`。定义见 [SF_sw.cpp](../src/methods/numerics/Flux/SF_sw.cpp) |
| [SF_numerics.h](../src/methods/numerics/SF_numerics.h) | numerics 模块总调度入口。 | 见本头文件的类型、别名或包含项 |
| [SF_utility.h](../src/methods/numerics/SF_utility.h) | 可复用数值算子与格式辅助接口。 | `finite`、`pressure`、`requirePhysicalState` |
| [convection/SF_TENO5.cpp](../src/methods/numerics/convection/SF_TENO5.cpp) | 用五点模板和 TENO 光滑度选择计算标量重构值。 | 声明见 [SF_TENO5.h](../src/methods/numerics/convection/SF_TENO5.h) |
| [convection/SF_TENO5.h](../src/methods/numerics/convection/SF_TENO5.h) | 五阶 TENO 标量界面重构核。 | `teno5_core`。定义见 [SF_TENO5.cpp](../src/methods/numerics/convection/SF_TENO5.cpp) |
| [convection/SF_WENO3.cpp](../src/methods/numerics/convection/SF_WENO3.cpp) | 由三点标量模板的候选多项式和光滑度权重计算 WENO3 重构值。 | 声明见 [SF_WENO3.h](../src/methods/numerics/convection/SF_WENO3.h) |
| [convection/SF_WENO3.h](../src/methods/numerics/convection/SF_WENO3.h) | 由三点标量模板的候选多项式和光滑度权重计算 WENO3 重构值。 | `weno3_core`。定义见 [SF_WENO3.cpp](../src/methods/numerics/convection/SF_WENO3.cpp) |
| [convection/SF_WENO5.cpp](../src/methods/numerics/convection/SF_WENO5.cpp) | 由五点标量模板的候选多项式和光滑度权重计算 WENO5 重构值。 | 声明见 [SF_WENO5.h](../src/methods/numerics/convection/SF_WENO5.h) |
| [convection/SF_WENO5.h](../src/methods/numerics/convection/SF_WENO5.h) | 由五点标量模板的候选多项式和光滑度权重计算 WENO5 重构值。 | `weno5_core`。定义见 [SF_WENO5.cpp](../src/methods/numerics/convection/SF_WENO5.cpp) |
| [convection/SF_WENO7.cpp](../src/methods/numerics/convection/SF_WENO7.cpp) | 由七点标量模板的候选多项式和光滑度权重计算 WENO7 重构值。 | 声明见 [SF_WENO7.h](../src/methods/numerics/convection/SF_WENO7.h) |
| [convection/SF_WENO7.h](../src/methods/numerics/convection/SF_WENO7.h) | 由七点标量模板的候选多项式和光滑度权重计算 WENO7 重构值。 | `weno7_core`。定义见 [SF_WENO7.cpp](../src/methods/numerics/convection/SF_WENO7.cpp) |
| [convection/SF_riemann.cpp](../src/methods/numerics/convection/SF_riemann.cpp) | 为特征重构和通量分裂提供 Euler 特征矩阵与五分量代数运算。 | 声明见 [SF_riemann.h](../src/methods/numerics/convection/SF_riemann.h) |
| [convection/SF_riemann.h](../src/methods/numerics/convection/SF_riemann.h) | 为特征重构和通量分裂提供 Euler 特征矩阵与五分量代数运算。 | `splitStegerWarming`、`splitLaxFriedrichs`、`buildCharacteristicMatrix`。定义见 [SF_riemann.cpp](../src/methods/numerics/convection/SF_riemann.cpp) |
| [immersed/SF_constraintAlgebra.h](../src/methods/numerics/immersed/SF_constraintAlgebra.h) | IBM 局部 Schur 补和约束质量代数的无状态算子。 | `massDiagonal` |
| [immersed/SF_immersed.h](../src/methods/numerics/immersed/SF_immersed.h) | Field/MPI/IO 无关的 IBM 数值算子总入口。 | 见本头文件的类型、别名或包含项 |
| [immersed/SF_interpolation.h](../src/methods/numerics/immersed/SF_interpolation.h) | IBM 稀疏插值 J u 的无状态数值算子。 | `interpolate` |
| [immersed/SF_linearReproducing.h](../src/methods/numerics/immersed/SF_linearReproducing.h) | 正权 raw kernel 的 affine moment 解；修正后权重可有符号，不做 clipping。 | `linearMomentCoefficients` |
| [immersed/SF_regularizedKernel.h](../src/methods/numerics/immersed/SF_regularizedKernel.h) | IBM 紧支撑核与体积加权归一化的无状态数值算子。 | `wendlandC2`、`volumeWeightedKernel` |
| [immersed/SF_spreading.h](../src/methods/numerics/immersed/SF_spreading.h) | IBM 质量加权伴随传播 J^T M_L Lambda 的无状态算子。 | `spread` |
| [scalar/SF_scalarTransport.h](../src/methods/numerics/scalar/SF_scalarTransport.h) | 通用标量输运、边界和有界性诊断工具。 | `TransportConfig`、`BoundReport`、`parseBoundMode` |
| [state/SF_equationState.h](../src/methods/numerics/state/SF_equationState.h) | FluidStateModel/EOS-aware 状态合法性判断。 | `EquationStateSummary`、`validateEquationState` |
| [state/SF_eulerState.h](../src/methods/numerics/state/SF_eulerState.h) | Euler守恒/原始变量转换与法向characteristic变换。 | `slipWallPressureNormal`、`primitiveFromConservative`、`conservativeFromPrimitive` |
| [state/SF_physicalState.h](../src/methods/numerics/state/SF_physicalState.h) | 守恒状态热力学闭合诊断。 | `StateMinimum`、`PhysicalStateSummary`、`updateMinimum` |
| [structured/SF_canonicalFace.h](../src/methods/numerics/structured/SF_canonicalFace.h) | 结构网格唯一有向面的几何、速度与面积点积、索引和 owner-neighbour 符号契约。 | `Geometry`、`metricCofactor`、`index`、`volumeFlux` |
| [structured/SF_faceAssembly.h](../src/methods/numerics/structured/SF_faceAssembly.h) | 数值面通量存储及结构方向残差装配。 | `shouldCalculateFaceFlux`、`storeFlux`、`assembleConvectiveFluxResidual` |
| [structured/SF_faceGeometry.h](../src/methods/numerics/structured/SF_faceGeometry.h) | 结构网格守恒面度量访问。 | `metricCofactor`、`slipWallFaceNode`、`isSlipTangentFace` |
| [structured/SF_iteration.h](../src/methods/numerics/structured/SF_iteration.h) | 结构网格方向和 cell/face 遍历工具。 | `isDirectionActive`、`dirOffset`、`forInterior` |
| [structured/SF_residualAssembly.h](../src/methods/numerics/structured/SF_residualAssembly.h) | 已装配结构方向通量的空间残差和显式状态更新。 | `localSpatialResidual`、`spatialResidual`、`stageLocalSpatialResidual` |
| [structured/SF_stencil.h](../src/methods/numerics/structured/SF_stencil.h) | 结构方向 stencil 常量、深度检查和状态提取。 | `checkGhostDepth`、`extractStencil` |
| [structured/SF_structured.h](../src/methods/numerics/structured/SF_structured.h) | structured 子目录总调度，汇集结构网格离散基础设施。 | 见本头文件的类型、别名或包含项 |
| [structured/SF_vectorCalculus.h](../src/methods/numerics/structured/SF_vectorCalculus.h) | 结构曲线网格上的共享梯度、速度梯度和旋度算子。 | `offset`、`metric`、`physicalGradient` |
| [viscous/SF_viscous.h](../src/methods/numerics/viscous/SF_viscous.h) | 中心差分黏性通量离散核。 | `TransportProperties`、`Primitive`、`primitiveAt` |

## models/ibm

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_IBM.cpp](../src/models/ibm/SF_IBM.cpp) | IBM 薄 facade 的生命周期和端口转发实现。 | 声明见 [SF_IBM.h](../src/models/ibm/SF_IBM.h) |
| [SF_IBM.h](../src/models/ibm/SF_IBM.h) | IBM 对 application/solver 暴露的薄 facade。 | `IB`。定义见 [SF_IBM.cpp](../src/models/ibm/SF_IBM.cpp) |
| [SF_cellType.h](../src/models/ibm/SF_cellType.h) | IBM单元类型判定工具。 | `isPhysicalCell`、`isIBMReadableCell`、`isIbmNonFluidCell` |
| [SF_compositeIBM.cpp](../src/models/ibm/SF_compositeIBM.cpp) | 多 patch IBM 管理器的配置、几何分发与求解器接口适配。 | 声明见 [SF_compositeIBM.h](../src/models/ibm/SF_compositeIBM.h) |
| [SF_compositeIBM.h](../src/models/ibm/SF_compositeIBM.h) | 复合结构网格的分解前IBM分类与分块后ghost闭合。 | `CompositeIB`。定义见 [SF_compositeIBM.cpp](../src/models/ibm/SF_compositeIBM.cpp) |
| [SF_ibmConfig.h](../src/models/ibm/SF_ibmConfig.h) | IBM/ILW 运行期只读配置，不依赖 parser 全局状态。 | `IBMRuntimeConfig` |
| [SF_ibmExplain.h](../src/models/ibm/SF_ibmExplain.h) | IBM 算法解释快照：由 application inspection 持有，不属于 resolved numerical system 的 authority。 | `ImmersedExplain`、`explainSnapshot`、`renderExplain` |
| [SF_ibmSystemContribution.cpp](../src/models/ibm/SF_ibmSystemContribution.cpp) | IBM 模型注册 boundary 或原生 impulse/projection/block 数学，不拥有 lifecycle。 | 声明见 [SF_ibmSystemContribution.h](../src/models/ibm/SF_ibmSystemContribution.h) |
| [SF_ibmSystemContribution.h](../src/models/ibm/SF_ibmSystemContribution.h) | IBM-owned unknown, constraint, equation, and policy contribution. | `contribute`。定义见 [SF_ibmSystemContribution.cpp](../src/models/ibm/SF_ibmSystemContribution.cpp) |
| [SF_immersedMathematics.h](../src/models/ibm/SF_immersedMathematics.h) | Existing immersed mass/impulse/work relations; no lifecycle or numerical selection. | `signature`、`symbol`、`check` |
| [common/SF_capabilityConfig.cpp](../src/models/ibm/common/SF_capabilityConfig.cpp) | IBM capability 快照构造实现。 | 声明见 [SF_capabilityConfig.h](../src/models/ibm/common/SF_capabilityConfig.h) |
| [common/SF_capabilityConfig.h](../src/models/ibm/common/SF_capabilityConfig.h) | 由 IBM 方法选择生成 workflow capability 快照。 | `configureCapabilities`。定义见 [SF_capabilityConfig.cpp](../src/models/ibm/common/SF_capabilityConfig.cpp) |
| [common/SF_diagnosticsFormat.cpp](../src/models/ibm/common/SF_diagnosticsFormat.cpp) | Ghost/ILW setup 诊断文本格式化实现。 | 声明见 [SF_diagnosticsFormat.h](../src/models/ibm/common/SF_diagnosticsFormat.h) |
| [common/SF_diagnosticsFormat.h](../src/models/ibm/common/SF_diagnosticsFormat.h) | Ghost/ILW setup 诊断文本格式化。 | `formatILWConfiguration`、`formatILWPlans`、`formatPreprocessingTiming`。定义见 [SF_diagnosticsFormat.cpp](../src/models/ibm/common/SF_diagnosticsFormat.cpp) |
| [common/SF_geometrySetup.cpp](../src/models/ibm/common/SF_geometrySetup.cpp) | IBM STL/BVH 几何加载阶段实现。 | 声明见 [SF_geometrySetup.h](../src/models/ibm/common/SF_geometrySetup.h) |
| [common/SF_geometrySetup.h](../src/models/ibm/common/SF_geometrySetup.h) | IBM STL/BVH 几何加载阶段。 | `GeometrySetup`、`loadGeometry`。定义见 [SF_geometrySetup.cpp](../src/models/ibm/common/SF_geometrySetup.cpp) |
| [common/SF_methodSelection.cpp](../src/models/ibm/common/SF_methodSelection.cpp) | IBM 正交方法选择实现。 | 声明见 [SF_methodSelection.h](../src/models/ibm/common/SF_methodSelection.h) |
| [common/SF_methodSelection.h](../src/models/ibm/common/SF_methodSelection.h) | 从唯一 IBMRuntimeConfig 构造正交方法选择。 | `selectMethod`。定义见 [SF_methodSelection.cpp](../src/models/ibm/common/SF_methodSelection.cpp) |
| [common/SF_methodSetup.cpp](../src/models/ibm/common/SF_methodSetup.cpp) | IBM ghost/forcing 方法装配实现。 | 声明见 [SF_methodSetup.h](../src/models/ibm/common/SF_methodSetup.h) |
| [common/SF_methodSetup.h](../src/models/ibm/common/SF_methodSetup.h) | 根据单一 method 选择完成 ghost 或 forcing 方法装配。 | `setupMethod`。定义见 [SF_methodSetup.cpp](../src/models/ibm/common/SF_methodSetup.cpp) |
| [common/SF_setupLog.cpp](../src/models/ibm/common/SF_setupLog.cpp) | IBM setup 的结构化终端日志输出实现。 | 声明见 [SF_setupLog.h](../src/models/ibm/common/SF_setupLog.h) |
| [common/SF_setupLog.h](../src/models/ibm/common/SF_setupLog.h) | IBM setup 的结构化终端日志输出。 | `logGeometryDiagnostics`、`logGhostSetup`、`logForcingSetup`。定义见 [SF_setupLog.cpp](../src/models/ibm/common/SF_setupLog.cpp) |
| [common/SF_stageTime.h](../src/models/ibm/common/SF_stageTime.h) | IBM stage 时间参数的显式合法性契约。 | `validateStageTime` |
| [common/SF_timingFormat.h](../src/models/ibm/common/SF_timingFormat.h) | IBM setup 计时和秒值格式化小工具。 | `elapsedSeconds`、`formatSeconds` |
| [constraint/SF_constraint.h](../src/models/ibm/constraint/SF_constraint.h) | IBM constraint 模块总调度入口。 | 见本头文件的类型、别名或包含项 |
| [constraint/SF_constraintOperator.h](../src/models/ibm/constraint/SF_constraintOperator.h) | IBM 约束拓扑构造的可替换窄接口。 | `IBodyConstraintOperator`、`ISurfaceConstraintOperator` |
| [constraint/variational/SF_constraintBlock.h](../src/models/ibm/constraint/variational/SF_constraintBlock.h) | 与压力/密度算法无关的 IBM J/J^T 约束块。 | `SurfaceConstraintTerm`、`SurfaceConstraintBlock` |
| [constraint/variational/SF_projection.cpp](../src/models/ibm/constraint/variational/SF_projection.cpp) | 离散最小作用量/质量范数投影的局部 KKT 解。 | 声明见 [SF_projection.h](../src/models/ibm/constraint/variational/SF_projection.h) |
| [constraint/variational/SF_projection.h](../src/models/ibm/constraint/variational/SF_projection.h) | 离散最小质量范数 IBM 投影及其驻值诊断。 | `PointProjectionProblem`、`PointProjectionSolution`、`solvePointProjection`。定义见 [SF_projection.cpp](../src/models/ibm/constraint/variational/SF_projection.cpp) |
| [descriptor/SF_algorithmDescriptor.cpp](../src/models/ibm/descriptor/SF_algorithmDescriptor.cpp) | Frozen IBM options; all mathematical inventories live in SystemContribution. | 声明见 [SF_algorithmDescriptor.h](../src/models/ibm/descriptor/SF_algorithmDescriptor.h) |
| [descriptor/SF_algorithmDescriptor.h](../src/models/ibm/descriptor/SF_algorithmDescriptor.h) | 把 IBM 用户选择解析为显式的未知量、约束和求解块描述。 | `ghostCell`、`variational`、`validate`。定义见 [SF_algorithmDescriptor.cpp](../src/models/ibm/descriptor/SF_algorithmDescriptor.cpp) |
| [geoProcessing/SF_STLGeometry.h](../src/models/ibm/geoProcessing/SF_STLGeometry.h) | STL 读取、三角形查询、内外分类和最近点几何工具。 | `Point`、`operator+`、`operator-` |
| [method/SF_fieldAdapter.h](../src/models/ibm/method/SF_fieldAdapter.h) | IBM 方法访问 canonical Field 状态的内部适配器。 | `finiteVector`、`momentumIndex`、`energyIndex` |
| [method/SF_method.cpp](../src/models/ibm/method/SF_method.cpp) | 统一 IBM forcing facade 的配置校验、算法分派和依赖注入。 | 声明见 [SF_method.h](../src/models/ibm/method/SF_method.h) |
| [method/SF_method.h](../src/models/ibm/method/SF_method.h) | 统一 IBM 方法调度 facade 与约束生命周期适配。 | `ImmersedForcingSystem`。定义见 [SF_method.cpp](../src/models/ibm/method/SF_method.cpp)、[SF_methodState.cpp](../src/models/ibm/method/SF_methodState.cpp)、[SF_solution.cpp](../src/models/ibm/method/fictitiousDomain/implicit/SF_solution.cpp)、[SF_prescribed.cpp](../src/models/ibm/method/fictitiousDomain/implicit/prescribed/SF_prescribed.cpp) |
| [method/SF_methodState.cpp](../src/models/ibm/method/SF_methodState.cpp) | 保存最近一次 IBM 约束 mask、乘子和单体 KKT 选择状态。 | 声明见 [SF_method.h](../src/models/ibm/method/SF_method.h) |
| [method/fictitiousDomain/SF_fictitiousDomain.h](../src/models/ibm/method/fictitiousDomain/SF_fictitiousDomain.h) | Fictitious-domain 方法族入口。 | 见本头文件的类型、别名或包含项 |
| [method/fictitiousDomain/SF_selfPropelled.cpp](../src/models/ibm/method/fictitiousDomain/SF_selfPropelled.cpp) | 由虚拟域零合力/零合力矩条件装配并求解三自由度小系统。 | 声明见 [SF_selfPropelled.h](../src/models/ibm/method/fictitiousDomain/SF_selfPropelled.h) |
| [method/fictitiousDomain/SF_selfPropelled.h](../src/models/ibm/method/fictitiousDomain/SF_selfPropelled.h) | DFM 自推进算法共享的广义刚体速度离散求解器。 | `Sample`、`GeneralizedSystem`、`assembleGeneralizedSystem`。定义见 [SF_selfPropelled.cpp](../src/models/ibm/method/fictitiousDomain/SF_selfPropelled.cpp) |
| [method/fictitiousDomain/explicit/selfPropelled/SF_selfPropelled.cpp](../src/models/ibm/method/fictitiousDomain/explicit/selfPropelled/SF_selfPropelled.cpp) | Bhalla Algorithm 2 的显式自推进 DFM：滞后乘子推进并更新下一步约束力。 | 未提取到独立头文件声明 |
| [method/fictitiousDomain/fractionalStep/prescribed/SF_prescribed.cpp](../src/models/ibm/method/fictitiousDomain/fractionalStep/prescribed/SF_prescribed.cpp) | 兼容的给定速度 DFM-FTS 体投影；新 case 应显式选择 algorithm。 | 未提取到独立头文件声明 |
| [method/fictitiousDomain/fractionalStep/selfPropelled/SF_selfPropelled.cpp](../src/models/ibm/method/fictitiousDomain/fractionalStep/selfPropelled/SF_selfPropelled.cpp) | Bhalla Algorithm 3：一阶 FTS 自推进 DFM 的体约束投影。 | 未提取到独立头文件声明 |
| [method/fictitiousDomain/implicit/SF_recovery.cpp](../src/models/ibm/method/fictitiousDomain/implicit/SF_recovery.cpp) | 表面 DLM/KKT 解的状态恢复、伴随传播和作用反作用积分。 | 声明见 [SF_recovery.h](../src/models/ibm/method/fictitiousDomain/implicit/SF_recovery.h) |
| [method/fictitiousDomain/implicit/SF_recovery.h](../src/models/ibm/method/fictitiousDomain/implicit/SF_recovery.h) | 单体 DLM/KKT 解到 Field、乘子场和固体载荷的恢复接口。 | `RecoveryResult`、`recoverSolution`。定义见 [SF_recovery.cpp](../src/models/ibm/method/fictitiousDomain/implicit/SF_recovery.cpp) |
| [method/fictitiousDomain/implicit/SF_solution.cpp](../src/models/ibm/method/fictitiousDomain/implicit/SF_solution.cpp) | 全隐式 DLM/KKT 解的校验、恢复和事务式提交。 | 声明见 [SF_method.h](../src/models/ibm/method/SF_method.h) |
| [method/fictitiousDomain/implicit/prescribed/SF_prescribed.cpp](../src/models/ibm/method/fictitiousDomain/implicit/prescribed/SF_prescribed.cpp) | Bhalla Algorithm 6：给定固体速度的全隐式 DFM/KKT 约束准备。 | 声明见 [SF_method.h](../src/models/ibm/method/SF_method.h) |
| [method/fictitiousDomain/implicit/selfPropelled/SF_selfPropelled.cpp](../src/models/ibm/method/fictitiousDomain/implicit/selfPropelled/SF_selfPropelled.cpp) | Bhalla Algorithm 7：全隐式自推进 DFM 的固体未知量选择与契约校验。 | 未提取到独立头文件声明 |
| [method/ghost/SF_ghost.h](../src/models/ibm/method/ghost/SF_ghost.h) | Ghost/sharp-interface IBM 方法入口。 | 见本头文件的类型、别名或包含项 |
| [method/ghost/SF_ghostCell.h](../src/models/ibm/method/ghost/SF_ghostCell.h) | IBM ghost-cell 守恒量刷新。 | `GhostCellIBM` |
| [method/ghost/SF_ilwClosure.cpp](../src/models/ibm/method/ghost/SF_ilwClosure.cpp) | ghost IBM 的 ILW 样本预处理与高阶 ghost 状态闭合。 | 声明见 [SF_ilwClosure.h](../src/models/ibm/method/ghost/SF_ilwClosure.h) |
| [method/ghost/SF_ilwClosure.h](../src/models/ibm/method/ghost/SF_ilwClosure.h) | IBM ghost-cell 的 ILW 几何前处理与高阶闭合接口。 | `PreprocessStats`、`preprocessIBMGeometry`、`buildGhostStateForCell`。定义见 [SF_ilwClosure.cpp](../src/models/ibm/method/ghost/SF_ilwClosure.cpp) |
| [method/ghost/SF_ilwPlan.h](../src/models/ibm/method/ghost/SF_ilwPlan.h) | IBM-ILW ghost closure 的预计算数据；不属于通用 Field 状态定义。 | `IBMILWFitCandidate`、`IBMILWPointPlan` |
| [method/ghost/SF_ilwStorage.h](../src/models/ibm/method/ghost/SF_ilwStorage.h) | IBM-ILW 专属几何样本和预计算闭合计划存储。 | `Storage` |
| [method/ghost/SF_slipWall.cpp](../src/models/ibm/method/ghost/SF_slipWall.cpp) | ghost IBM 的 Euler 滑移壁面反射与守恒状态重建。 | 声明见 [SF_slipWall.h](../src/models/ibm/method/ghost/SF_slipWall.h) |
| [method/ghost/SF_slipWall.h](../src/models/ibm/method/ghost/SF_slipWall.h) | IBM Euler滑移壁面ghost状态构造。 | `firstOrderEulerWallGhostStateWithVelocity`、`firstOrderEulerWallGhostState`。定义见 [SF_slipWall.cpp](../src/models/ibm/method/ghost/SF_slipWall.cpp) |
| [method/ghost/SF_viscousWall.h](../src/models/ibm/method/ghost/SF_viscousWall.h) | 静止无滑移、绝热壁面的约束二次拟合；计划只保存几何权重。 | `ViscousWallPlan`、`wallBasis`、`wallProjection` |
| [method/ghost/SF_viscousStencil.h](../src/models/ibm/method/ghost/SF_viscousStencil.h) | 由读点侧的截交、局部标架和可见供体生成虚拟样本。 | `ViscousStencil`。定义见 [SF_viscousStencil.cpp](../src/models/ibm/method/ghost/SF_viscousStencil.cpp) |
| [method/ghost/SF_wallContract.cpp](../src/models/ibm/method/ghost/SF_wallContract.cpp) | 声明 Ghost 所读的状态、发布位置和所需的边界操作。 | 声明见 [SF_wallContract.h](../src/models/ibm/method/ghost/SF_wallContract.h) |
| [method/ghost/SF_wallContract.h](../src/models/ibm/method/ghost/SF_wallContract.h) | 声明 Ghost 所读的状态、发布位置和所需的边界操作。 | `declareBoundary`。定义见 [SF_wallContract.cpp](../src/models/ibm/method/ghost/SF_wallContract.cpp) |
| [method/ghost/SF_weightBuilder.h](../src/models/ibm/method/ghost/SF_weightBuilder.h) | IBM ghost-cell 分类、ILW样本缓存和插值权重构建。 | `norm2`、`BuildTiming`、`WeightBuilder` |
| [method/ghost/SF_weightTypes.h](../src/models/ibm/method/ghost/SF_weightTypes.h) | IBM ghost-cell 权重和分类数据结构。 | `DonorWeight`、`GhostCellWeight`、`ClassificationCounts` |
| [method/peskin/SF_peskin.h](../src/models/ibm/method/peskin/SF_peskin.h) | Peskin 原始显式浸没边界法方法族入口。 | 见本头文件的类型、别名或包含项 |
| [method/peskin/original/SF_original.cpp](../src/models/ibm/method/peskin/original/SF_original.cpp) | Bhalla Algorithm 1：Peskin 原始法的显式滞后表面乘子与规则化传播。 | 未提取到独立头文件声明 |
| [method/velocityForcing/SF_velocityForcing.h](../src/models/ibm/method/velocityForcing/SF_velocityForcing.h) | 速度强迫方法族入口。 | 见本头文件的类型、别名或包含项 |
| [method/velocityForcing/brinkman/SF_BP.cpp](../src/models/ibm/method/velocityForcing/brinkman/SF_BP.cpp) | Bhalla Algorithm 5 的 BP 速度强迫：动量方程内施加 Brinkman 罚力。 | 未提取到独立头文件声明 |
| [method/velocityForcing/fractionalStep/SF_FTS.cpp](../src/models/ibm/method/velocityForcing/fractionalStep/SF_FTS.cpp) | Bhalla Algorithm 5 的 FTS 速度强迫：预测后用表面乘子投影速度。 | 未提取到独立头文件声明 |
| [operations/SF_constraintCheckpoint.h](../src/models/ibm/operations/SF_constraintCheckpoint.h) | 可选的只读 IBM 首差异取证；不持有 state，不改变求解顺序。 | `active`、`output`、`state` |
| [operations/SF_diagnostics.cpp](../src/models/ibm/operations/SF_diagnostics.cpp) | IBM 约束、载荷和固体运动日志格式化。 | 声明见 [SF_diagnostics.h](../src/models/ibm/operations/SF_diagnostics.h) |
| [operations/SF_diagnostics.h](../src/models/ibm/operations/SF_diagnostics.h) | IBM 结果的纯格式化接口。 | `describe`。定义见 [SF_diagnostics.cpp](../src/models/ibm/operations/SF_diagnostics.cpp) |
| [operations/SF_fieldOps.h](../src/models/ibm/operations/SF_fieldOps.h) | IBM 对 canonical Field 的无状态读取、校验和写入操作。 | `Index3`、`index3`、`momentumIndex` |
| [operations/SF_kinematics.cpp](../src/models/ibm/operations/SF_kinematics.cpp) | IBM 刚体和变形表面的目标速度恢复。 | 声明见 [SF_kinematics.h](../src/models/ibm/operations/SF_kinematics.h) |
| [operations/SF_kinematics.h](../src/models/ibm/operations/SF_kinematics.h) | IBM 固体广义速度与积分点目标速度的无状态运动学操作。 | `SolidKinematics`、`resolve`、`targetVelocity`。定义见 [SF_kinematics.cpp](../src/models/ibm/operations/SF_kinematics.cpp) |
| [operations/SF_loads.cpp](../src/models/ibm/operations/SF_loads.cpp) | IBM 作用反作用、力矩与离散机械功率。 | 声明见 [SF_loads.h](../src/models/ibm/operations/SF_loads.h) |
| [operations/SF_loads.h](../src/models/ibm/operations/SF_loads.h) | IBM 乘子到流体/固体载荷及功率的无状态转换。 | `forceOnBody`、`torqueOnBody`、`fluidMechanicalPower`。定义见 [SF_loads.cpp](../src/models/ibm/operations/SF_loads.cpp) |
| [operations/SF_validation.cpp](../src/models/ibm/operations/SF_validation.cpp) | IBM 数值状态校验；无效状态直接拒绝且不做隐式兜底。 | 声明见 [SF_validation.h](../src/models/ibm/operations/SF_validation.h) |
| [operations/SF_validation.h](../src/models/ibm/operations/SF_validation.h) | IBM 动态数值状态的 fail-fast 校验操作。 | `requireFinite`、`requirePositive`、`requireIndex`。定义见 [SF_validation.cpp](../src/models/ibm/operations/SF_validation.cpp) |
| [solid/SF_bodyModel.h](../src/models/ibm/solid/SF_bodyModel.h) | IBM 固体运动与动力学的求解器中立对象接口。 | `IBodyModel` |
| [solid/SF_solid.h](../src/models/ibm/solid/SF_solid.h) | IBM 固体运动模型总调度入口。 | 见本头文件的类型、别名或包含项 |
| [solid/rigid/SF_rigidBody.cpp](../src/models/ibm/solid/rigid/SF_rigidBody.cpp) | 刚体构型、速度、惯量方程及 Bhalla 广义速度视图的实现。 | 声明见 [SF_rigidBody.h](../src/models/ibm/solid/rigid/SF_rigidBody.h) |
| [solid/rigid/SF_rigidBody.h](../src/models/ibm/solid/rigid/SF_rigidBody.h) | 表面变分 IBM 的平动/转动刚体状态与构型更新。 | `RigidBodyState`。定义见 [SF_rigidBody.cpp](../src/models/ibm/solid/rigid/SF_rigidBody.cpp) |
| [topology/SF_couplingGraph.cpp](../src/models/ibm/topology/SF_couplingGraph.cpp) | 串行 IBM 稀疏耦合边、对偶体积和 partition-independent 身份构造。 | 声明见 [SF_couplingGraph.h](../src/models/ibm/topology/SF_couplingGraph.h) |
| [topology/SF_couplingGraph.h](../src/models/ibm/topology/SF_couplingGraph.h) | 建立唯一 markerEulerian DOF 边及体积加权插值行。 | `CouplingGraph`。定义见 [SF_couplingGraph.cpp](../src/models/ibm/topology/SF_couplingGraph.cpp) |
| [topology/SF_ibmTopology.h](../src/models/ibm/topology/SF_ibmTopology.h) | IBM 拓扑几何的权威存储：ghost 层、壁面截距、镜像点、法向与壁面速度。 | `IBMGeometry` |
| [topology/SF_markerRegistry.cpp](../src/models/ibm/topology/SF_markerRegistry.cpp) | canonical 表面 marker 的构造与唯一性校验。 | 声明见 [SF_markerRegistry.h](../src/models/ibm/topology/SF_markerRegistry.h) |
| [topology/SF_markerRegistry.h](../src/models/ibm/topology/SF_markerRegistry.h) | 从 STL 表面建立稳定、唯一的串行 Lagrangian marker 注册表。 | `SurfaceMarker`、`MarkerRegistry`。定义见 [SF_markerRegistry.cpp](../src/models/ibm/topology/SF_markerRegistry.cpp) |
| [transfer/SF_transfer.h](../src/models/ibm/transfer/SF_transfer.h) | Lagrangian/Eulerian 与 body-mask 传递算子总入口。 | 见本头文件的类型、别名或包含项 |
| [transfer/body/SF_bodyOperator.cpp](../src/models/ibm/transfer/body/SF_bodyOperator.cpp) | 构造 Eulerian body ownership、对偶体积与相对位置拓扑。 | 声明见 [SF_bodyOperator.h](../src/models/ibm/transfer/body/SF_bodyOperator.h) |
| [transfer/body/SF_bodyOperator.h](../src/models/ibm/transfer/body/SF_bodyOperator.h) | Eulerian body-mask 约束的 canonical 单 patch 拓扑构造器。 | `BodyOperator`。定义见 [SF_bodyOperator.cpp](../src/models/ibm/transfer/body/SF_bodyOperator.cpp) |
| [transfer/surface/SF_surfaceOperator.cpp](../src/models/ibm/transfer/surface/SF_surfaceOperator.cpp) | 构造表面积分点以及归一化 J/S 插值传播权重。 | 声明见 [SF_surfaceOperator.h](../src/models/ibm/transfer/surface/SF_surfaceOperator.h) |
| [transfer/surface/SF_surfaceOperator.h](../src/models/ibm/transfer/surface/SF_surfaceOperator.h) | 表面 Lambda_s 的 Lagrangian 积分点、J 插值和伴随传播算子。 | `SurfaceOperator`。定义见 [SF_surfaceOperator.cpp](../src/models/ibm/transfer/surface/SF_surfaceOperator.cpp) |

## models/initial

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_init.cpp](../src/models/initial/SF_init.cpp) | 初值设置与 legacy 配置迁移实现。 | 声明见 [SF_init.h](../src/models/initial/SF_init.h) |
| [SF_init.h](../src/models/initial/SF_init.h) | 初值设置与 legacy 配置迁移实现。 | `setupAll`。定义见 [SF_init.cpp](../src/models/initial/SF_init.cpp) |

## models/physics

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [EOS/SF_EOS.h](../src/models/physics/EOS/SF_EOS.h) | 相/组分状态方程统一接口。 | `State`、`Model` |
| [EOS/SF_pengRobinsonEOS.h](../src/models/physics/EOS/SF_pengRobinsonEOS.h) | 由密度和比内能闭合 Peng–Robinson 状态；p、T 反演需要显式选根。 | `PengRobinsonEOS` |
| [EOS/SF_perfectGasEOS.h](../src/models/physics/EOS/SF_perfectGasEOS.h) | 由理想气体状态关系在密度、内能、压力和温度间转换。 | `PerfectGasEOS` |
| [EOS/SF_stiffenedGasEOS.h](../src/models/physics/EOS/SF_stiffenedGasEOS.h) | 由 stiffened-gas 关系及参考压力、能量闭合状态。 | `StiffenedGasEOS` |
| [EOS/SF_tabulatedEOS.h](../src/models/physics/EOS/SF_tabulatedEOS.h) | 在同一密度的能量表上插值热力学量，不能表示任意二维状态表。 | `TabulatedPoint`、`TabulatedEOS` |
| [EOS/SF_taitEOS.h](../src/models/physics/EOS/SF_taitEOS.h) | 根据 Tait 状态关系计算流体热力学量。 | `TaitEOS` |
| [SF_sourceContribution.cpp](../src/models/physics/SF_sourceContribution.cpp) | Gravity, MRF, and wall-heat mathematical source contributions. | 声明见 [SF_sourceContribution.h](../src/models/physics/SF_sourceContribution.h) |
| [SF_sourceContribution.h](../src/models/physics/SF_sourceContribution.h) | Physical source models contribute terms to existing equations. | `Target`、`targets`、`contribute`。定义见 [SF_sourceContribution.cpp](../src/models/physics/SF_sourceContribution.cpp) |
| [equationRuntime/SF_equationCoupling.cpp](../src/models/physics/equationRuntime/SF_equationCoupling.cpp) | 把 multiphase/model state 适配为 equation assembly contribution。 | 声明见 [SF_mixtureEquationProvider.h](../src/models/physics/equationRuntime/SF_mixtureEquationProvider.h) |
| [equationRuntime/SF_mixtureEquationProvider.h](../src/models/physics/equationRuntime/SF_mixtureEquationProvider.h) | 暴露 phase/model contribution 到 equation-system coupling 的 contract。 | `registerMixtureState`、`CompositeTransportProvider`、`HomogeneousPhaseChangeProvider`。定义见 [SF_equationCoupling.cpp](../src/models/physics/equationRuntime/SF_equationCoupling.cpp) |
| [fluidStateModel/SF_factory.h](../src/models/physics/fluidStateModel/SF_factory.h) | 从已选流体和 EOS 描述创建实际的状态闭合对象。 | `makeSingleFluidPerfectGas`、`initializeSingleFluidField`、`initializeSingleFluidRestart` |
| [fluidStateModel/SF_homogeneousMultiphaseStateModel.h](../src/models/physics/fluidStateModel/SF_homogeneousMultiphaseStateModel.h) | 从均质多相守恒分量和相物性恢复混合流体状态。 | `Component`、`HomogeneousMultiphaseStateModel` |
| [fluidStateModel/SF_homogeneousPhaseChange.cpp](../src/models/physics/fluidStateModel/SF_homogeneousPhaseChange.cpp) | 将均质相变更新及诊断接入其状态模型。 | 声明见 [SF_homogeneousPhaseChange.h](../src/models/physics/fluidStateModel/SF_homogeneousPhaseChange.h) |
| [fluidStateModel/SF_homogeneousPhaseChange.h](../src/models/physics/fluidStateModel/SF_homogeneousPhaseChange.h) | 无冗余 partialDensity FluidStateModel 的 Lee/RPI 相变源装配。 | `HomogeneousPhaseChange`。定义见 [SF_homogeneousPhaseChange.cpp](../src/models/physics/fluidStateModel/SF_homogeneousPhaseChange.cpp) |
| [fluidStateModel/SF_singleFluidStateModel.cpp](../src/models/physics/fluidStateModel/SF_singleFluidStateModel.cpp) | 定义单流体守恒分量布局以及从守恒态到热力学量的映射。 | 声明见 [SF_singleFluidStateModel.h](../src/models/physics/fluidStateModel/SF_singleFluidStateModel.h) |
| [fluidStateModel/SF_singleFluidStateModel.h](../src/models/physics/fluidStateModel/SF_singleFluidStateModel.h) | 定义单流体守恒分量布局以及从守恒态到热力学量的映射。 | `SingleFluidStateModel`。定义见 [SF_singleFluidStateModel.cpp](../src/models/physics/fluidStateModel/SF_singleFluidStateModel.cpp) |
| [gravity/SF_accelerationProvider.cpp](../src/models/physics/gravity/SF_accelerationProvider.cpp) | 将重力加速度转换为动量和能量方程可装配的贡献。 | 声明见 [SF_accelerationProvider.h](../src/models/physics/gravity/SF_accelerationProvider.h) |
| [gravity/SF_accelerationProvider.h](../src/models/physics/gravity/SF_accelerationProvider.h) | 注册重力的动量、功及加速度贡献。全域常向量同时供边界读取。 | `termProviders`。定义见 [SF_accelerationProvider.cpp](../src/models/physics/gravity/SF_accelerationProvider.cpp) |
| [gravity/SF_gravity.h](../src/models/physics/gravity/SF_gravity.h) | 重力源项物理模型实现。 | `addTranslation` |
| [gravity/SF_phaseGravity.cpp](../src/models/physics/gravity/SF_phaseGravity.cpp) | 重力源项物理模型实现。 | 声明见 [SF_phaseGravity.h](../src/models/physics/gravity/SF_phaseGravity.h) |
| [gravity/SF_phaseGravity.h](../src/models/physics/gravity/SF_phaseGravity.h) | Eulerian 每相重力方程贡献 provider。 | `makePhaseGravitySource`。定义见 [SF_phaseGravity.cpp](../src/models/physics/gravity/SF_phaseGravity.cpp) |
| [heat/SF_phaseWallHeat.cpp](../src/models/physics/heat/SF_phaseWallHeat.cpp) | 壁面热源与相能量耦合实现。 | 声明见 [SF_phaseWallHeat.h](../src/models/physics/heat/SF_phaseWallHeat.h) |
| [heat/SF_phaseWallHeat.h](../src/models/physics/heat/SF_phaseWallHeat.h) | Eulerian 壁面热通量方程贡献 provider。 | `makePhaseWallHeatSource`。定义见 [SF_phaseWallHeat.cpp](../src/models/physics/heat/SF_phaseWallHeat.cpp) |
| [heat/SF_wallFluxProvider.cpp](../src/models/physics/heat/SF_wallFluxProvider.cpp) | 将所选壁面热通量接入源项计算。 | 声明见 [SF_wallFluxProvider.h](../src/models/physics/heat/SF_wallFluxProvider.h) |
| [heat/SF_wallFluxProvider.h](../src/models/physics/heat/SF_wallFluxProvider.h) | Wall-heat-owned energy term registration. | `termProvider`。定义见 [SF_wallFluxProvider.cpp](../src/models/physics/heat/SF_wallFluxProvider.cpp) |
| [heat/SF_wallHeatSource.h](../src/models/physics/heat/SF_wallHeatSource.h) | 壁面热源到守恒能量方程的源项装配。 | `normalizeMode`、`axisCoordinate`、`setAxisCoordinate` |
| [interfaceModel/SF_interfaceModel.cpp](../src/models/physics/interfaceModel/SF_interfaceModel.cpp) | 界面表示模型的创建与统一接口实现。 | 声明见 [SF_interfaceModel.h](../src/models/physics/interfaceModel/SF_interfaceModel.h) |
| [interfaceModel/SF_interfaceModel.h](../src/models/physics/interfaceModel/SF_interfaceModel.h) | 锐界面表示模型的统一物理接口与工厂。 | `Model`、`makeInterfaceModel`。定义见 [SF_interfaceModel.cpp](../src/models/physics/interfaceModel/SF_interfaceModel.cpp) |
| [interfaceModel/levelSet/SF_band.cpp](../src/models/physics/interfaceModel/levelSet/SF_band.cpp) | 由当前水平集值更新窄带内的节点集合。 | 声明见 [SF_band.h](../src/models/physics/interfaceModel/levelSet/SF_band.h) |
| [interfaceModel/levelSet/SF_band.h](../src/models/physics/interfaceModel/levelSet/SF_band.h) | Level Set窄带标记接口。 | `NarrowBand`。定义见 [SF_band.cpp](../src/models/physics/interfaceModel/levelSet/SF_band.cpp) |
| [interfaceModel/levelSet/SF_geometry.cpp](../src/models/physics/interfaceModel/levelSet/SF_geometry.cpp) | 由水平集梯度构造法向，再由法向散度计算曲率。 | 声明见 [SF_geometry.h](../src/models/physics/interfaceModel/levelSet/SF_geometry.h) |
| [interfaceModel/levelSet/SF_geometry.h](../src/models/physics/interfaceModel/levelSet/SF_geometry.h) | 由水平集梯度构造法向，再由法向散度计算曲率。 | `GeometryOptions`、`Geometry`。定义见 [SF_geometry.cpp](../src/models/physics/interfaceModel/levelSet/SF_geometry.cpp) |
| [interfaceModel/levelSet/SF_heaviside.cpp](../src/models/physics/interfaceModel/levelSet/SF_heaviside.cpp) | 计算水平集的阶跃指示函数、正则化指示函数和近似 delta 函数。 | 声明见 [SF_heaviside.h](../src/models/physics/interfaceModel/levelSet/SF_heaviside.h) |
| [interfaceModel/levelSet/SF_heaviside.h](../src/models/physics/interfaceModel/levelSet/SF_heaviside.h) | Level Set正则化Heaviside和Delta函数。 | `Heaviside`。定义见 [SF_heaviside.cpp](../src/models/physics/interfaceModel/levelSet/SF_heaviside.cpp) |
| [interfaceModel/levelSet/SF_hjWeno.cpp](../src/models/physics/interfaceModel/levelSet/SF_hjWeno.cpp) | 计算 Hamilton–Jacobi 水平集所需的单侧 WENO 导数、逆变速度和物理梯度。 | 声明见 [SF_hjWeno.h](../src/models/physics/interfaceModel/levelSet/SF_hjWeno.h) |
| [interfaceModel/levelSet/SF_hjWeno.h](../src/models/physics/interfaceModel/levelSet/SF_hjWeno.h) | Level Set Hamilton-Jacobi WENO一侧导数核。 | `OneSidedDerivative`、`OneSidedGradient`、`HJWenoWeightOptions`。定义见 [SF_hjWeno.cpp](../src/models/physics/interfaceModel/levelSet/SF_hjWeno.cpp) |
| [interfaceModel/levelSet/SF_levelSet.cpp](../src/models/physics/interfaceModel/levelSet/SF_levelSet.cpp) | 把界面几何、材料属性、表面源项与压力跳跃提供给活动的流动方程。 | 声明见 [SF_levelSet.h](../src/models/physics/interfaceModel/levelSet/SF_levelSet.h) |
| [interfaceModel/levelSet/SF_levelSet.h](../src/models/physics/interfaceModel/levelSet/SF_levelSet.h) | Level Set 物理状态与几何/表面力数学。 | `LevelSetModel`。定义见 [SF_levelSet.cpp](../src/models/physics/interfaceModel/levelSet/SF_levelSet.cpp) |
| [interfaceModel/levelSet/SF_levelSetSystemContribution.cpp](../src/models/physics/interfaceModel/levelSet/SF_levelSetSystemContribution.cpp) | 向四轴贡献水平集输运、曲率及其表面作用的声明。 | 声明见 [SF_levelSetSystemContribution.h](../src/models/physics/interfaceModel/levelSet/SF_levelSetSystemContribution.h) |
| [interfaceModel/levelSet/SF_levelSetSystemContribution.h](../src/models/physics/interfaceModel/levelSet/SF_levelSetSystemContribution.h) | Level-set-owned mathematical system contribution. | `signature`、`symbol`、`op`。定义见 [SF_levelSetSystemContribution.cpp](../src/models/physics/interfaceModel/levelSet/SF_levelSetSystemContribution.cpp) |
| [interfaceModel/levelSet/SF_mass.cpp](../src/models/physics/interfaceModel/levelSet/SF_mass.cpp) | 对液相指示量求和，并用水平集整体偏移进行质量校正。 | 声明见 [SF_mass.h](../src/models/physics/interfaceModel/levelSet/SF_mass.h) |
| [interfaceModel/levelSet/SF_mass.h](../src/models/physics/interfaceModel/levelSet/SF_mass.h) | Level Set相质量统计和质量修正接口。 | `MassCorrection`。定义见 [SF_mass.cpp](../src/models/physics/interfaceModel/levelSet/SF_mass.cpp) |
| [interfaceModel/levelSet/SF_properties.cpp](../src/models/physics/interfaceModel/levelSet/SF_properties.cpp) | 由水平集指示量和相属性更新节点上的密度与黏度。 | 声明见 [SF_properties.h](../src/models/physics/interfaceModel/levelSet/SF_properties.h) |
| [interfaceModel/levelSet/SF_properties.h](../src/models/physics/interfaceModel/levelSet/SF_properties.h) | 由Level Set更新两相混合物性缓存。 | `Properties`。定义见 [SF_properties.cpp](../src/models/physics/interfaceModel/levelSet/SF_properties.cpp) |
| [interfaceModel/levelSet/SF_publicationTrace.h](../src/models/physics/interfaceModel/levelSet/SF_publicationTrace.h) | 可选的只读 publication 诊断；关闭时不遍历或复制数组。 | `tracePublication` |
| [interfaceModel/levelSet/SF_state.cpp](../src/models/physics/interfaceModel/levelSet/SF_state.cpp) | 保存水平集、法向、曲率、窄带及材料属性的数组与就绪状态。 | 声明见 [SF_state.h](../src/models/physics/interfaceModel/levelSet/SF_state.h) |
| [interfaceModel/levelSet/SF_state.h](../src/models/physics/interfaceModel/levelSet/SF_state.h) | 保存水平集、法向、曲率、窄带及材料属性的数组与就绪状态。 | `LevelSetField`。定义见 [SF_state.cpp](../src/models/physics/interfaceModel/levelSet/SF_state.cpp) |
| [interfaceModel/levelSet/SF_surfaceTension.cpp](../src/models/physics/interfaceModel/levelSet/SF_surfaceTension.cpp) | 由界面几何与表面张力系数计算连续表面力。 | 声明见 [SF_surfaceTension.h](../src/models/physics/interfaceModel/levelSet/SF_surfaceTension.h) |
| [interfaceModel/levelSet/SF_surfaceTension.h](../src/models/physics/interfaceModel/levelSet/SF_surfaceTension.h) | Level Set连续表面力(CSF)接口。 | `SurfaceTension`。定义见 [SF_surfaceTension.cpp](../src/models/physics/interfaceModel/levelSet/SF_surfaceTension.cpp) |
| [interphaseTransfer/SF_transferLedger.cpp](../src/models/physics/interphaseTransfer/SF_transferLedger.cpp) | 相间质量、动量与能量守恒账本实现。 | 声明见 [SF_transferLedger.h](../src/models/physics/interphaseTransfer/SF_transferLedger.h) |
| [interphaseTransfer/SF_transferLedger.h](../src/models/physics/interphaseTransfer/SF_transferLedger.h) | 相间质量、动量、能量与外部热输入的守恒账本。 | `SourceBundle`、`TransferLedger`。定义见 [SF_transferLedger.cpp](../src/models/physics/interphaseTransfer/SF_transferLedger.cpp) |
| [mrf/SF_frameProvider.cpp](../src/models/physics/mrf/SF_frameProvider.cpp) | 将旋转参考系作用绑定为可供方程使用的源项。 | 声明见 [SF_frameProvider.h](../src/models/physics/mrf/SF_frameProvider.h) |
| [mrf/SF_frameProvider.h](../src/models/physics/mrf/SF_frameProvider.h) | MRF-owned numerical term registrations. | `termProviders`。定义见 [SF_frameProvider.cpp](../src/models/physics/mrf/SF_frameProvider.cpp) |
| [mrf/SF_phaseMRF.cpp](../src/models/physics/mrf/SF_phaseMRF.cpp) | MRF 平动/旋转参考系源项模型实现。 | 声明见 [SF_phaseMRF.h](../src/models/physics/mrf/SF_phaseMRF.h) |
| [mrf/SF_phaseMRF.h](../src/models/physics/mrf/SF_phaseMRF.h) | Eulerian 每相 MRF 方程贡献 provider。 | `makePhaseMRFSource`。定义见 [SF_phaseMRF.cpp](../src/models/physics/mrf/SF_phaseMRF.cpp) |
| [mrf/SF_rotation.h](../src/models/physics/mrf/SF_rotation.h) | MRF 平动/旋转参考系源项模型实现。 | `centrifugalAcceleration`、`coriolisAcceleration`、`rotatingFrameAcceleration` |
| [mrf/SF_sourceAssembly.h](../src/models/physics/mrf/SF_sourceAssembly.h) | MRF 平移/旋转源项共享的状态读取和守恒源装配。 | `cellPosition`、`cellVelocity`、`appliesToZone` |
| [multiphase/SF_levelSetValidation.cpp](../src/models/physics/multiphase/SF_levelSetValidation.cpp) | 核对水平集配置的参数、模型和适用条件。 | 声明见 [SF_phaseValidation.h](../src/models/physics/multiphase/SF_phaseValidation.h) |
| [multiphase/SF_multiphase.cpp](../src/models/physics/multiphase/SF_multiphase.cpp) | 向宿主提供多相状态、物性、边界及方程源项。 | 声明见 [SF_multiphase.h](../src/models/physics/multiphase/SF_multiphase.h) |
| [multiphase/SF_multiphase.h](../src/models/physics/multiphase/SF_multiphase.h) | 向宿主提供多相状态、物性、边界及方程源项。 | `MultiPhaseModel`。定义见 [SF_multiphase.cpp](../src/models/physics/multiphase/SF_multiphase.cpp) |
| [multiphase/SF_multiphaseSystemContribution.cpp](../src/models/physics/multiphase/SF_multiphaseSystemContribution.cpp) | 向求解系统声明均质、混合及热平衡所需的场和方程。 | 声明见 [SF_multiphaseSystemContribution.h](../src/models/physics/multiphase/SF_multiphaseSystemContribution.h) |
| [multiphase/SF_multiphaseSystemContribution.h](../src/models/physics/multiphase/SF_multiphaseSystemContribution.h) | 向求解系统声明均质、混合及热平衡所需的场和方程。 | `contributeHomogeneous`、`contributeThermal`、`contributeMixture`。定义见 [SF_multiphaseSystemContribution.cpp](../src/models/physics/multiphase/SF_multiphaseSystemContribution.cpp) |
| [multiphase/SF_phaseProperties.cpp](../src/models/physics/multiphase/SF_phaseProperties.cpp) | 查询相系统类型、相的身份与符号约定。 | 声明见 [SF_phaseProperties.h](../src/models/physics/multiphase/SF_phaseProperties.h) |
| [multiphase/SF_phaseProperties.h](../src/models/physics/multiphase/SF_phaseProperties.h) | 查询相系统类型、相的身份与符号约定。 | `SpeciesProperties`、`TemperaturePropertyLaw`、`PhaseProperties`。定义见 [SF_phaseProperties.cpp](../src/models/physics/multiphase/SF_phaseProperties.cpp)、[SF_phaseValidation.cpp](../src/models/physics/multiphase/SF_phaseValidation.cpp)、[SF_temperatureProperties.cpp](../src/models/physics/multiphase/SF_temperatureProperties.cpp) |
| [multiphase/SF_phaseValidation.cpp](../src/models/physics/multiphase/SF_phaseValidation.cpp) | 检查相的角色、热物性和多相模型配置是否相容。 | 声明见 [SF_phaseProperties.h](../src/models/physics/multiphase/SF_phaseProperties.h) |
| [multiphase/SF_phaseValidation.h](../src/models/physics/multiphase/SF_phaseValidation.h) | 多相配置校验的内部职责拆分接口。 | `validateLevelSetConfig`。定义见 [SF_levelSetValidation.cpp](../src/models/physics/multiphase/SF_levelSetValidation.cpp) |
| [multiphase/SF_temperatureProperties.cpp](../src/models/physics/multiphase/SF_temperatureProperties.cpp) | 查询相热容、焓温转换、导热系数及相对属性。 | 声明见 [SF_phaseProperties.h](../src/models/physics/multiphase/SF_phaseProperties.h) |
| [phaseChange/Lee/SF_Lee.cpp](../src/models/physics/phaseChange/Lee/SF_Lee.cpp) | Lee 相变模型调度实现。 | 声明见 [SF_phaseChange.h](../src/models/physics/phaseChange/SF_phaseChange.h) |
| [phaseChange/Lee/SF_Lee.h](../src/models/physics/phaseChange/Lee/SF_Lee.h) | Lee 相变模型调度入口。 | 见本头文件的类型、别名或包含项 |
| [phaseChange/Lee/SF_massTransfer.h](../src/models/physics/phaseChange/Lee/SF_massTransfer.h) | Lee 模型质量传递速率计算模块。 | `leeSourcePatch`、`leeSourceLayers`、`isAllPatchName` |
| [phaseChange/Lee/SF_saturation.h](../src/models/physics/phaseChange/Lee/SF_saturation.h) | Lee 模型的饱和物性计算模块。 | `tsatFromClausiusClapeyron`、`saturationTemperature` |
| [phaseChange/RPI/SF_RPI.cpp](../src/models/physics/phaseChange/RPI/SF_RPI.cpp) | 校验壁面沸腾模型输入并计算 RPI 相变传递率。 | 声明见 [SF_RPI.h](../src/models/physics/phaseChange/RPI/SF_RPI.h) |
| [phaseChange/RPI/SF_RPI.h](../src/models/physics/phaseChange/RPI/SF_RPI.h) | RPI-like 壁面沸腾模型调度入口。 | `validateConfig`、`computeRates`。定义见 [SF_RPI.cpp](../src/models/physics/phaseChange/RPI/SF_RPI.cpp) |
| [phaseChange/RPI/SF_closure.cpp](../src/models/physics/phaseChange/RPI/SF_closure.cpp) | 计算 RPI 使用的气泡脱离直径、频率及成核密度等闭合量。 | 声明见 [SF_closure.h](../src/models/physics/phaseChange/RPI/SF_closure.h) |
| [phaseChange/RPI/SF_closure.h](../src/models/physics/phaseChange/RPI/SF_closure.h) | RPI 脱离直径、脱离频率和成核点密度闭式关系。 | `BubbleClosure`、`normalizeChoice`、`validateClosureConfig`。定义见 [SF_closure.cpp](../src/models/physics/phaseChange/RPI/SF_closure.cpp) |
| [phaseChange/RPI/SF_heatFluxPartition.cpp](../src/models/physics/phaseChange/RPI/SF_heatFluxPartition.cpp) | 将壁面热通量按 RPI 闭合分配到各热传递机制。 | 声明见 [SF_heatFluxPartition.h](../src/models/physics/phaseChange/RPI/SF_heatFluxPartition.h) |
| [phaseChange/RPI/SF_heatFluxPartition.h](../src/models/physics/phaseChange/RPI/SF_heatFluxPartition.h) | RPI 壁面热流分配。 | `HeatFluxPartition`、`WallHeatBalance`、`validateHeatFluxConfig`。定义见 [SF_heatFluxPartition.cpp](../src/models/physics/phaseChange/RPI/SF_heatFluxPartition.cpp) |
| [phaseChange/RPI/SF_wallMapping.cpp](../src/models/physics/phaseChange/RPI/SF_wallMapping.cpp) | 将指定沸腾壁面位置与接受 RPI 贡献的网格位置关联。 | 声明见 [SF_wallMapping.h](../src/models/physics/phaseChange/RPI/SF_wallMapping.h) |
| [phaseChange/RPI/SF_wallMapping.h](../src/models/physics/phaseChange/RPI/SF_wallMapping.h) | RPI 壁面 patch 到近壁流体点的拓扑映射。 | `WallCellSample`、`mapWallPatch`。定义见 [SF_wallMapping.cpp](../src/models/physics/phaseChange/RPI/SF_wallMapping.cpp) |
| [phaseChange/SF_HKS.cpp](../src/models/physics/phaseChange/SF_HKS.cpp) | 按 Hertz–Knudsen–Schrage 模型计算相变质量传递率。 | 声明见 [SF_phaseChange.h](../src/models/physics/phaseChange/SF_phaseChange.h) |
| [phaseChange/SF_SchnerrSauer.cpp](../src/models/physics/phaseChange/SF_SchnerrSauer.cpp) | 用 Schnerr–Sauer 空化关系计算相间质量传递率。 | 声明见 [SF_phaseChange.h](../src/models/physics/phaseChange/SF_phaseChange.h) |
| [phaseChange/SF_Stefan.cpp](../src/models/physics/phaseChange/SF_Stefan.cpp) | 按 Stefan 模型计算相变质量传递率。 | 声明见 [SF_phaseChange.h](../src/models/physics/phaseChange/SF_phaseChange.h) |
| [phaseChange/SF_ZGB.cpp](../src/models/physics/phaseChange/SF_ZGB.cpp) | 按 Zwart–Gerber–Belamri 空化关系计算相间质量传递率。 | 声明见 [SF_phaseChange.h](../src/models/physics/phaseChange/SF_phaseChange.h) |
| [phaseChange/SF_enthalpyPorosity.cpp](../src/models/physics/phaseChange/SF_enthalpyPorosity.cpp) | 从焓–孔隙率相变关系生成质量传递贡献。 | 声明见 [SF_phaseChange.h](../src/models/physics/phaseChange/SF_phaseChange.h) |
| [phaseChange/SF_phaseChange.cpp](../src/models/physics/phaseChange/SF_phaseChange.cpp) | 从相变模型选择、相状态和参数组织质量传递计算。 | 声明见 [SF_phaseChange.h](../src/models/physics/phaseChange/SF_phaseChange.h) |
| [phaseChange/SF_phaseChange.h](../src/models/physics/phaseChange/SF_phaseChange.h) | 相变模型调度入口。 | `ModelContext`、`PhaseChangeDiagnostics`、`PhaseChangeRateResult`。定义见 [SF_Lee.cpp](../src/models/physics/phaseChange/Lee/SF_Lee.cpp)、[SF_HKS.cpp](../src/models/physics/phaseChange/SF_HKS.cpp)、[SF_SchnerrSauer.cpp](../src/models/physics/phaseChange/SF_SchnerrSauer.cpp)、[SF_Stefan.cpp](../src/models/physics/phaseChange/SF_Stefan.cpp)、[SF_ZGB.cpp](../src/models/physics/phaseChange/SF_ZGB.cpp)、[SF_enthalpyPorosity.cpp](../src/models/physics/phaseChange/SF_enthalpyPorosity.cpp)、[SF_phaseChange.cpp](../src/models/physics/phaseChange/SF_phaseChange.cpp)、[SF_phaseField.cpp](../src/models/physics/phaseChange/SF_phaseField.cpp)、[SF_saturationProperties.cpp](../src/models/physics/phaseChange/SF_saturationProperties.cpp) |
| [phaseChange/SF_phaseField.cpp](../src/models/physics/phaseChange/SF_phaseField.cpp) | 由迁移率、界面面积密度与相状态计算相场模型的相变贡献。 | 声明见 [SF_phaseChange.h](../src/models/physics/phaseChange/SF_phaseChange.h) |
| [phaseChange/SF_saturationProperties.cpp](../src/models/physics/phaseChange/SF_saturationProperties.cpp) | 从饱和性质及当前相状态计算质量传递贡献。 | 声明见 [SF_phaseChange.h](../src/models/physics/phaseChange/SF_phaseChange.h) |
| [phaseSystem/SF_eulerianEulerian.cpp](../src/models/physics/phaseSystem/SF_eulerianEulerian.cpp) | 建立双欧拉相状态、共享压力及相方程使用的属性和源项。 | 声明见 [SF_eulerianEulerian.h](../src/models/physics/phaseSystem/SF_eulerianEulerian.h) |
| [phaseSystem/SF_eulerianEulerian.h](../src/models/physics/phaseSystem/SF_eulerianEulerian.h) | 每相独立 U/rho/T、共享压力的 Eulerian–Eulerian PhaseSystem。 | `EulerianEulerianPhaseSystem`。定义见 [SF_eulerianEulerian.cpp](../src/models/physics/phaseSystem/SF_eulerianEulerian.cpp) |
| [phaseSystem/SF_phaseBoundary.cpp](../src/models/physics/phaseSystem/SF_phaseBoundary.cpp) | 按相的边界配置准备分相场的边界数据。 | 声明见 [SF_phaseBoundary.h](../src/models/physics/phaseSystem/SF_phaseBoundary.h) |
| [phaseSystem/SF_phaseBoundary.h](../src/models/physics/phaseSystem/SF_phaseBoundary.h) | 独立相标量和速度边界条件实现。 | `PhaseBoundaryApplicator`。定义见 [SF_phaseBoundary.cpp](../src/models/physics/phaseSystem/SF_phaseBoundary.cpp) |
| [phaseSystem/SF_phaseSource.cpp](../src/models/physics/phaseSystem/SF_phaseSource.cpp) | 登记相方程的源项，并向相的源项工作区累加各项贡献。 | 声明见 [SF_phaseSource.h](../src/models/physics/phaseSystem/SF_phaseSource.h) |
| [phaseSystem/SF_phaseSource.h](../src/models/physics/phaseSystem/SF_phaseSource.h) | 与方程装配解耦的 Eulerian 相源项接口和注册表。 | `PhaseEquationSource`、`PhaseSourceRegistry`。定义见 [SF_phaseSource.cpp](../src/models/physics/phaseSystem/SF_phaseSource.cpp) |
| [phaseSystem/SF_phaseState.cpp](../src/models/physics/phaseSystem/SF_phaseState.cpp) | 构造各相守恒或原始变量的场存储与初始化数据。 | 声明见 [SF_phaseState.h](../src/models/physics/phaseSystem/SF_phaseState.h) |
| [phaseSystem/SF_phaseState.h](../src/models/physics/phaseSystem/SF_phaseState.h) | Eulerian 多流体每相独立状态；不写入主 Field 守恒量槽位。 | `PhasePrimaryState`、`PhasePrimitiveCache`、`PhaseState`。定义见 [SF_phaseState.cpp](../src/models/physics/phaseSystem/SF_phaseState.cpp) |
| [phaseSystem/SF_phaseSystem.cpp](../src/models/physics/phaseSystem/SF_phaseSystem.cpp) | 向分相装配提供相列表、共享压力、源项和几何入口。 | 声明见 [SF_phaseSystem.h](../src/models/physics/phaseSystem/SF_phaseSystem.h) |
| [phaseSystem/SF_phaseSystem.h](../src/models/physics/phaseSystem/SF_phaseSystem.h) | 单速度与多速度相系统共享的抽象边界。 | `PhasePairMomentumCoupling`、`PhaseEquationSources`、`PhaseSystem`。定义见 [SF_phaseSystem.cpp](../src/models/physics/phaseSystem/SF_phaseSystem.cpp) |
| [phaseSystem/interphase/SF_drag.cpp](../src/models/physics/phaseSystem/interphase/SF_drag.cpp) | 计算连续相与分散相间的曳力交换。 | 声明见 [SF_interphase.h](../src/models/physics/phaseSystem/interphase/SF_interphase.h) |
| [phaseSystem/interphase/SF_heatTransfer.cpp](../src/models/physics/phaseSystem/interphase/SF_heatTransfer.cpp) | 计算相间热交换对各相能量平衡的贡献。 | 声明见 [SF_interphase.h](../src/models/physics/phaseSystem/interphase/SF_interphase.h) |
| [phaseSystem/interphase/SF_interphase.cpp](../src/models/physics/phaseSystem/interphase/SF_interphase.cpp) | 组织分相方程使用的相间交换闭合。 | 声明见 [SF_interphase.h](../src/models/physics/phaseSystem/interphase/SF_interphase.h) |
| [phaseSystem/interphase/SF_interphase.h](../src/models/physics/phaseSystem/interphase/SF_interphase.h) | Eulerian–Eulerian 相间力、换热和相变调度。 | `Context`、`PairContext`、`compute`。定义见 [SF_drag.cpp](../src/models/physics/phaseSystem/interphase/SF_drag.cpp)、[SF_heatTransfer.cpp](../src/models/physics/phaseSystem/interphase/SF_heatTransfer.cpp)、[SF_interphase.cpp](../src/models/physics/phaseSystem/interphase/SF_interphase.cpp)、[SF_lift.cpp](../src/models/physics/phaseSystem/interphase/SF_lift.cpp)、[SF_massTransfer.cpp](../src/models/physics/phaseSystem/interphase/SF_massTransfer.cpp)、[SF_turbulentDispersion.cpp](../src/models/physics/phaseSystem/interphase/SF_turbulentDispersion.cpp)、[SF_wallLubrication.cpp](../src/models/physics/phaseSystem/interphase/SF_wallLubrication.cpp) |
| [phaseSystem/interphase/SF_lift.cpp](../src/models/physics/phaseSystem/interphase/SF_lift.cpp) | 计算相间升力对动量交换的贡献。 | 声明见 [SF_interphase.h](../src/models/physics/phaseSystem/interphase/SF_interphase.h) |
| [phaseSystem/interphase/SF_massTransfer.cpp](../src/models/physics/phaseSystem/interphase/SF_massTransfer.cpp) | 计算双欧拉相间质量交换及其关联贡献。 | 声明见 [SF_interphase.h](../src/models/physics/phaseSystem/interphase/SF_interphase.h) |
| [phaseSystem/interphase/SF_turbulentDispersion.cpp](../src/models/physics/phaseSystem/interphase/SF_turbulentDispersion.cpp) | 计算湍流扩散力对相间动量交换的贡献。 | 声明见 [SF_interphase.h](../src/models/physics/phaseSystem/interphase/SF_interphase.h) |
| [phaseSystem/interphase/SF_wallLubrication.cpp](../src/models/physics/phaseSystem/interphase/SF_wallLubrication.cpp) | 计算壁面润滑力对相间动量交换的贡献。 | 声明见 [SF_interphase.h](../src/models/physics/phaseSystem/interphase/SF_interphase.h) |

## models/turbulence

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [DNS/SF_DNS.cpp](../src/models/turbulence/DNS/SF_DNS.cpp) | DNS 无湍流闭式分支及能力声明。 | 声明见 [SF_DNS.h](../src/models/turbulence/DNS/SF_DNS.h) |
| [DNS/SF_DNS.h](../src/models/turbulence/DNS/SF_DNS.h) | DNS 无湍流闭式分支及能力声明。 | `DirectNumericalSimulationModel`。定义见 [SF_DNS.cpp](../src/models/turbulence/DNS/SF_DNS.cpp) |
| [LES/SF_LES.cpp](../src/models/turbulence/LES/SF_LES.cpp) | LES 湍流模型选择与代数闭合实现。 | 声明见 [SF_LES.h](../src/models/turbulence/LES/SF_LES.h) |
| [LES/SF_LES.h](../src/models/turbulence/LES/SF_LES.h) | LES 湍流模型选择与推进实现。 | `SmagorinskyModel`。定义见 [SF_LES.cpp](../src/models/turbulence/LES/SF_LES.cpp) |
| [RAS/SF_RAS.cpp](../src/models/turbulence/RAS/SF_RAS.cpp) | 在 RAS 模型的已有输运标量和场上更新初始化数据与闭合量。 | 声明见 [SF_RAS.h](../src/models/turbulence/RAS/SF_RAS.h) |
| [RAS/SF_RAS.h](../src/models/turbulence/RAS/SF_RAS.h) | RAS 两方程模型共用的标量初始化和涡黏度缓存更新接口。 | `RASModelBase`。定义见 [SF_RAS.cpp](../src/models/turbulence/RAS/SF_RAS.cpp) |
| [RAS/SF_kEpsilon.cpp](../src/models/turbulence/RAS/SF_kEpsilon.cpp) | 由 k、ε 及模型参数生成 k–ε 闭合所需的系数。 | 声明见 [SF_kEpsilon.h](../src/models/turbulence/RAS/SF_kEpsilon.h) |
| [RAS/SF_kEpsilon.h](../src/models/turbulence/RAS/SF_kEpsilon.h) | 由 k、ε 及模型参数生成 k–ε 闭合所需的系数。 | `KEpsilonModel`。定义见 [SF_kEpsilon.cpp](../src/models/turbulence/RAS/SF_kEpsilon.cpp) |
| [RAS/SF_kOmegaSST.cpp](../src/models/turbulence/RAS/SF_kOmegaSST.cpp) | 由 k、ω 及近壁信息计算 SST 闭合。 | 声明见 [SF_kOmegaSST.h](../src/models/turbulence/RAS/SF_kOmegaSST.h) |
| [RAS/SF_kOmegaSST.h](../src/models/turbulence/RAS/SF_kOmegaSST.h) | 由 k、ω 及近壁信息计算 SST 闭合。 | `KOmegaSSTModel`。定义见 [SF_kOmegaSST.cpp](../src/models/turbulence/RAS/SF_kOmegaSST.cpp) |
| [SF_equationModelOps.cpp](../src/models/turbulence/SF_equationModelOps.cpp) | 为已选择的湍流模型提供输运和闭合计算操作。 | 声明见 [SF_equationModelOps.h](../src/models/turbulence/SF_equationModelOps.h) |
| [SF_equationModelOps.h](../src/models/turbulence/SF_equationModelOps.h) | Eulerian 湍流方程闭式共享的几何与微分算子。 | `isPhysical`、`strainSquared`、`vorticityMagnitude`。定义见 [SF_equationModelOps.cpp](../src/models/turbulence/SF_equationModelOps.cpp) |
| [SF_equationModels.h](../src/models/turbulence/SF_equationModels.h) | Eulerian 湍流 EquationSystem 的模型闭式调度接口。 | `prepareKEpsilon`、`prepareKOmegaSST`、`prepareSmagorinsky`。定义见 [SF_kEpsilonEquation.cpp](../src/models/turbulence/SF_kEpsilonEquation.cpp)、[SF_kOmegaSSTEquation.cpp](../src/models/turbulence/SF_kOmegaSSTEquation.cpp)、[SF_smagorinskyEquation.cpp](../src/models/turbulence/SF_smagorinskyEquation.cpp) |
| [SF_equationSystem.cpp](../src/models/turbulence/SF_equationSystem.cpp) | 组合活动的湍流输运方程、模型状态及对动量和能量的系数输出。 | 声明见 [SF_equationSystem.h](../src/models/turbulence/SF_equationSystem.h) |
| [SF_equationSystem.h](../src/models/turbulence/SF_equationSystem.h) | 可注册到求解工作流的湍流输运方程系统。 | `TransportEquationState`、`PhaseEquationState`、`EquationSystem`。定义见 [SF_equationSystem.cpp](../src/models/turbulence/SF_equationSystem.cpp) |
| [SF_eulerianTransportMathematics.h](../src/models/turbulence/SF_eulerianTransportMathematics.h) | 相质量加权湍流 WHAT；对应既有 Eulerian 半隐式输运及模型闭合。 | `eulerianTransportMathematics` |
| [SF_kEpsilonEquation.cpp](../src/models/turbulence/SF_kEpsilonEquation.cpp) | 为 k–ε 模型提供输运方程的数值操作。 | 声明见 [SF_equationModels.h](../src/models/turbulence/SF_equationModels.h) |
| [SF_kOmegaSSTEquation.cpp](../src/models/turbulence/SF_kOmegaSSTEquation.cpp) | 为 k–ω SST 提供输运方程的数值操作。 | 声明见 [SF_equationModels.h](../src/models/turbulence/SF_equationModels.h) |
| [SF_smagorinskyEquation.cpp](../src/models/turbulence/SF_smagorinskyEquation.cpp) | 为 Smagorinsky 亚格子模型提供代数闭合操作。 | 声明见 [SF_equationModels.h](../src/models/turbulence/SF_equationModels.h) |
| [SF_transportMathematics.h](../src/models/turbulence/SF_transportMathematics.h) | 构造单流体 RAS 输运方程、涡黏度和应力的数学关系。 | `mathematicalSignature`、`mathematicalSymbol`、`faceMassDivergence` |
| [SF_turbulence.cpp](../src/models/turbulence/SF_turbulence.cpp) | 组织湍流模型的配置、字段和流动方程所需的闭合操作。 | 声明见 [SF_turbulence.h](../src/models/turbulence/SF_turbulence.h) |
| [SF_turbulence.h](../src/models/turbulence/SF_turbulence.h) | 湍流模型调度层与公共状态定义。 | `ScalarFields`、`IModel`、`Manager`。定义见 [SF_turbulence.cpp](../src/models/turbulence/SF_turbulence.cpp) |
| [SF_turbulenceSystemContribution.cpp](../src/models/turbulence/SF_turbulenceSystemContribution.cpp) | Turbulence unknown, equation, closure, and schedule contributions. | 声明见 [SF_turbulenceSystemContribution.h](../src/models/turbulence/SF_turbulenceSystemContribution.h) |
| [SF_turbulenceSystemContribution.h](../src/models/turbulence/SF_turbulenceSystemContribution.h) | Turbulence-owned mathematical equation contribution contract. | `SystemContributionSpec`、`contribute`。定义见 [SF_turbulenceSystemContribution.cpp](../src/models/turbulence/SF_turbulenceSystemContribution.cpp) |

## solver/algorithm

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_conservativeRHS.cpp](../src/solver/algorithm/SF_conservativeRHS.cpp) | Density-based stage RHS 的共享编排；不拥有 RK 或 timestep commit。 | 声明见 [SF_conservativeRHS.h](../src/solver/algorithm/SF_conservativeRHS.h) |
| [SF_conservativeRHS.h](../src/solver/algorithm/SF_conservativeRHS.h) | Density-based single/multi patch 共用的 stage RHS 契约。 | `validateConvectionGeometry`、`validateTimestepState`、`assembleAllPatches`。定义见 [SF_conservativeRHS.cpp](../src/solver/algorithm/SF_conservativeRHS.cpp) |
| [SF_equationBinding.cpp](../src/solver/algorithm/SF_equationBinding.cpp) | 为普通方程调用查找状态视图、边界值和区间提交端口。 | 声明见 [SF_equationBinding.h](../src/solver/algorithm/SF_equationBinding.h) |
| [SF_equationBinding.h](../src/solver/algorithm/SF_equationBinding.h) | 为普通方程调用查找状态视图、边界值和区间提交端口。 | `equationData`、`fieldPort`、`extendNearestInterior`。定义见 [SF_equationBinding.cpp](../src/solver/algorithm/SF_equationBinding.cpp) |
| [SF_faceBinding.cpp](../src/solver/algorithm/SF_faceBinding.cpp) | 将预测速度及动量响应接入面通量构造，并管理预测与校正通量的发布。 | 声明见 [SF_faceBinding.h](../src/solver/algorithm/SF_faceBinding.h) |
| [SF_faceBinding.h](../src/solver/algorithm/SF_faceBinding.h) | 将预测速度及动量响应接入面通量构造，并管理预测与校正通量的发布。 | `bindFaceFlux`、`FaceFluxExecution`。定义见 [SF_faceBinding.cpp](../src/solver/algorithm/SF_faceBinding.cpp) |
| [SF_flowOperations.cpp](../src/solver/algorithm/SF_flowOperations.cpp) | 原 flow/RK/pressure workspace 的稳定 owner；只绑定冻结的单操作内核。 | 声明见 [SF_flowOperations.h](../src/solver/algorithm/SF_flowOperations.h) |
| [SF_flowOperations.h](../src/solver/algorithm/SF_flowOperations.h) | 为编译操作提供守恒流场、RK 及压力计算工作区和回调。 | `FlowOperations`。定义见 [SF_flowOperations.cpp](../src/solver/algorithm/SF_flowOperations.cpp) |
| [SF_highOrderTrace.h](../src/solver/algorithm/SF_highOrderTrace.h) | 读取阶段状态、残差和面数组以追踪高阶离散的首次差异。 | `enabled`、`selectedStep`、`Context` |
| [SF_iteration.h](../src/solver/algorithm/SF_iteration.h) | Physical-time transient base and solution-relaxation arithmetic. | `snapshotValues`、`fixedTimeCandidate`、`relaxSolution` |
| [SF_patchWorkspace.h](../src/solver/algorithm/SF_patchWorkspace.h) | 一个 density-based patch 在一次算法生命周期内使用的临时数值工作区。 | `PatchWorkspace` |
| [SF_pressureProviderBinding.cpp](../src/solver/algorithm/SF_pressureProviderBinding.cpp) | One-time construction from the selected method and actual resource contract. | 声明见 [SF_pressureProviderBinding.h](../src/solver/algorithm/SF_pressureProviderBinding.h) |
| [SF_pressureProviderBinding.h](../src/solver/algorithm/SF_pressureProviderBinding.h) | 从已编译的压力操作、边界和数值输入绑定对应的压力工作区。 | `PressureProviderBinding`、`bindPressureProvider`。定义见 [SF_pressureProviderBinding.cpp](../src/solver/algorithm/SF_pressureProviderBinding.cpp) |
| [SF_singleFluidBinding.cpp](../src/solver/algorithm/SF_singleFluidBinding.cpp) | 将已编译的单流体调用、区间和状态端口绑定到运行操作表。 | 声明见 [SF_singleFluidBinding.h](../src/solver/algorithm/SF_singleFluidBinding.h) |
| [SF_singleFluidBinding.h](../src/solver/algorithm/SF_singleFluidBinding.h) | 将已编译的单流体调用、区间和状态端口绑定到运行操作表。 | `bindSingleFluidOperations`。定义见 [SF_singleFluidBinding.cpp](../src/solver/algorithm/SF_singleFluidBinding.cpp) |
| [SF_singleFluidStepper.cpp](../src/solver/algorithm/SF_singleFluidStepper.cpp) | 接入借用的状态、操作表及已编译计划，通过执行器推进单流体计算。 | 声明见 [SF_singleFluidStepper.h](../src/solver/algorithm/SF_singleFluidStepper.h) |
| [SF_singleFluidStepper.h](../src/solver/algorithm/SF_singleFluidStepper.h) | 接入借用的状态、操作表及已编译计划，通过执行器推进单流体计算。 | `SingleFluidStepper`。定义见 [SF_singleFluidStepper.cpp](../src/solver/algorithm/SF_singleFluidStepper.cpp) |
| [SF_stageFlux.h](../src/solver/algorithm/SF_stageFlux.h) | 借用 solver workspace 的 canonical stage 质量通量；无独立数值数组。 | `StageFluxIdentity`、`StageFluxPublication`、`StageMassFluxView` |
| [eulerian/SF_eulerianStepper.cpp](../src/solver/algorithm/eulerian/SF_eulerianStepper.cpp) | 双欧拉运行时状态与数值回调绑定；顺序只来自 CompiledSolvePlan。 | 声明见 [SF_eulerianStepper.h](../src/solver/algorithm/eulerian/SF_eulerianStepper.h) |
| [eulerian/SF_eulerianStepper.h](../src/solver/algorithm/eulerian/SF_eulerianStepper.h) | 借用相/模型/边界资源，持有数值 workspace 与冻结计划的操作回调。 | `EulerianStepper`。定义见 [SF_eulerianStepper.cpp](../src/solver/algorithm/eulerian/SF_eulerianStepper.cpp) |
| [eulerian/equation/SF_equations.h](../src/solver/algorithm/eulerian/equation/SF_equations.h) | Eulerian 每相方程、Rhie–Chow 面通量和共享压力方程装配。 | `PhaseEquationAssembler`。定义见 [SF_phase.cpp](../src/solver/algorithm/eulerian/equation/SF_phase.cpp)、[SF_pressure.cpp](../src/solver/algorithm/eulerian/equation/SF_pressure.cpp)、[SF_timeStep.cpp](../src/solver/algorithm/eulerian/equation/SF_timeStep.cpp)、[SF_transport.cpp](../src/solver/algorithm/eulerian/equation/SF_transport.cpp) |
| [eulerian/equation/SF_phase.cpp](../src/solver/algorithm/eulerian/equation/SF_phase.cpp) | 双欧拉每相连续、动量和能量离散系统的组装求解。 | 声明见 [SF_equations.h](../src/solver/algorithm/eulerian/equation/SF_equations.h) |
| [eulerian/equation/SF_pressure.cpp](../src/solver/algorithm/eulerian/equation/SF_pressure.cpp) | 双欧拉共享压力方程及所有相压力贡献的装配。 | 声明见 [SF_equations.h](../src/solver/algorithm/eulerian/equation/SF_equations.h) |
| [eulerian/equation/SF_summary.h](../src/solver/algorithm/eulerian/equation/SF_summary.h) | Eulerian 方程组一次装配/求解的聚合诊断。 | `StepSummary` |
| [eulerian/equation/SF_timeStep.cpp](../src/solver/algorithm/eulerian/equation/SF_timeStep.cpp) | 双欧拉 CFL、扩散与相间刚性限制的局部时间步估计。 | 声明见 [SF_equations.h](../src/solver/algorithm/eulerian/equation/SF_equations.h) |
| [eulerian/equation/SF_transport.cpp](../src/solver/algorithm/eulerian/equation/SF_transport.cpp) | 双欧拉面输运系数、梯度和通量的结构网格算子。 | 声明见 [SF_equations.h](../src/solver/algorithm/eulerian/equation/SF_equations.h)、[SF_transport.h](../src/solver/algorithm/eulerian/equation/SF_transport.h) |
| [eulerian/equation/SF_transport.h](../src/solver/algorithm/eulerian/equation/SF_transport.h) | Eulerian 守恒标量输运方程的统一矩阵装配接口。 | `assembleTransportEquation`。定义见 [SF_transport.cpp](../src/solver/algorithm/eulerian/equation/SF_transport.cpp) |
| [eulerian/equation/SF_workspace.cpp](../src/solver/algorithm/eulerian/equation/SF_workspace.cpp) | 双欧拉方程临时数组与矩阵结构的可复用工作区。 | 声明见 [SF_workspace.h](../src/solver/algorithm/eulerian/equation/SF_workspace.h) |
| [eulerian/equation/SF_workspace.h](../src/solver/algorithm/eulerian/equation/SF_workspace.h) | Eulerian 求解临时量与每相 canonical face flux。 | `PhaseFaceFlux`、`TurbulenceTimeLevel`、`PhaseSolverWorkspace`。定义见 [SF_workspace.cpp](../src/solver/algorithm/eulerian/equation/SF_workspace.cpp) |
| [immersed/SF_constraintOps.cpp](../src/solver/algorithm/immersed/SF_constraintOps.cpp) | ibm.constraint.project 的现有数值实现与 provider 校验。 | 声明见 [SF_constraintOps.h](../src/solver/algorithm/immersed/SF_constraintOps.h) |
| [immersed/SF_constraintOps.h](../src/solver/algorithm/immersed/SF_constraintOps.h) | IBM constraint Plan operation 的数值入口。 | `projectConstraint`。定义见 [SF_constraintOps.cpp](../src/solver/algorithm/immersed/SF_constraintOps.cpp) |
| [immersed/SF_immersedBinding.cpp](../src/solver/algorithm/immersed/SF_immersedBinding.cpp) | 把 IBM 约束和边界准备所需的运行资源接到计划已选的操作。 | 声明见 [SF_immersedBinding.h](../src/solver/algorithm/immersed/SF_immersedBinding.h) |
| [immersed/SF_immersedBinding.h](../src/solver/algorithm/immersed/SF_immersedBinding.h) | 把 IBM 约束和边界准备所需的运行资源接到计划已选的操作。 | `bindImmersedOperations`。定义见 [SF_immersedBinding.cpp](../src/solver/algorithm/immersed/SF_immersedBinding.cpp) |
| [immersed/SF_immersedStrategy.cpp](../src/solver/algorithm/immersed/SF_immersedStrategy.cpp) | 把 ghost IBM 或 forcing IBM 接入算法阶段而不暴露具体方法。 | 声明见 [SF_immersedStrategy.h](../src/solver/algorithm/immersed/SF_immersedStrategy.h) |
| [immersed/SF_immersedStrategy.h](../src/solver/algorithm/immersed/SF_immersedStrategy.h) | IBM enforcement 的算法侧能力描述，不包含具体 Field/MPI 实现。 | `StrategyContract`、`contract`、`validateProjectionProvider`。定义见 [SF_immersedStrategy.cpp](../src/solver/algorithm/immersed/SF_immersedStrategy.cpp) |
| [interface/SF_advection.cpp](../src/solver/algorithm/interface/SF_advection.cpp) | 用速度场与选定的水平集空间导数推进界面输运。 | 声明见 [SF_advection.h](../src/solver/algorithm/interface/SF_advection.h) |
| [interface/SF_advection.h](../src/solver/algorithm/interface/SF_advection.h) | 用速度场与选定的水平集空间导数推进界面输运。 | `AdvectOptions`、`Advect`。定义见 [SF_advection.cpp](../src/solver/algorithm/interface/SF_advection.cpp) |
| [interface/SF_levelSetBinding.cpp](../src/solver/algorithm/interface/SF_levelSetBinding.cpp) | 把界面输运阶段与已实现的状态视图、状态发布操作接线。 | 声明见 [SF_levelSetBinding.h](../src/solver/algorithm/interface/SF_levelSetBinding.h) |
| [interface/SF_levelSetBinding.h](../src/solver/algorithm/interface/SF_levelSetBinding.h) | 把界面输运阶段与已实现的状态视图、状态发布操作接线。 | `bindLevelSetOperations`。定义见 [SF_levelSetBinding.cpp](../src/solver/algorithm/interface/SF_levelSetBinding.cpp) |
| [interface/SF_levelSetOperations.cpp](../src/solver/algorithm/interface/SF_levelSetOperations.cpp) | 实现 single/multi-patch interface equation coupling 与同步声明。 | 声明见 [SF_levelSetOperations.h](../src/solver/algorithm/interface/SF_levelSetOperations.h) |
| [interface/SF_levelSetOperations.h](../src/solver/algorithm/interface/SF_levelSetOperations.h) | 暴露 OneFluid interface transport、jump 与 source coupling contract。 | `interfaceNormalView`、`InterfaceEquationProvider`、`MultiPatchInterfaceEquationProvider`。定义见 [SF_levelSetOperations.cpp](../src/solver/algorithm/interface/SF_levelSetOperations.cpp) |
| [interface/SF_reinitialization.cpp](../src/solver/algorithm/interface/SF_reinitialization.cpp) | 在固定参考水平集下执行重初始化的伪时间阶段。 | 声明见 [SF_reinitialization.h](../src/solver/algorithm/interface/SF_reinitialization.h) |
| [interface/SF_reinitialization.h](../src/solver/algorithm/interface/SF_reinitialization.h) | 在固定参考水平集下执行重初始化的伪时间阶段。 | `ReinitOptions`、`Reinit`、`Workspace`。定义见 [SF_reinitialization.cpp](../src/solver/algorithm/interface/SF_reinitialization.cpp) |
| [pressure/SF_pressureOperators.cpp](../src/solver/algorithm/pressure/SF_pressureOperators.cpp) | Structured constant-density pressure operations. | 声明见 [SF_pressureOperators.h](../src/solver/algorithm/pressure/SF_pressureOperators.h) |
| [pressure/SF_pressureOperators.h](../src/solver/algorithm/pressure/SF_pressureOperators.h) | Constant-density pressure-constraint numerical leaves. | `PressureOperationSummary`、`PressureOperators`。定义见 [SF_pressureOperators.cpp](../src/solver/algorithm/pressure/SF_pressureOperators.cpp) |
| [pressureBased/SF_corrector.cpp](../src/solver/algorithm/pressureBased/SF_corrector.cpp) | 在守恒字段上装配压力修正并发布动量与总能量。迭代由已编译计划调度。 | 声明见 [SF_corrector.h](../src/solver/algorithm/pressureBased/SF_corrector.h) |
| [pressureBased/SF_corrector.h](../src/solver/algorithm/pressureBased/SF_corrector.h) | 在守恒字段上装配压力修正并发布动量与总能量。 | `CorrectionSummary`、`Corrector`。定义见 [SF_corrector.cpp](../src/solver/algorithm/pressureBased/SF_corrector.cpp) |
| [pressureBased/SF_kkt.cpp](../src/solver/algorithm/pressureBased/SF_kkt.cpp) | 压力、速度、表面乘子与可选刚体广义速度的单体 KKT 装配。 | 声明见 [SF_kkt.h](../src/solver/algorithm/pressureBased/SF_kkt.h) |
| [pressureBased/SF_kkt.h](../src/solver/algorithm/pressureBased/SF_kkt.h) | 表面 IBM 的压力—速度—乘子—刚体单体 KKT 校正器。 | `KKTCorrectionSummary`、`MonolithicKKT`。定义见 [SF_kkt.cpp](../src/solver/algorithm/pressureBased/SF_kkt.cpp) |
| [pressureBased/SF_kktDofs.cpp](../src/solver/algorithm/pressureBased/SF_kktDofs.cpp) | 构造互不碰撞的 pressure/velocity/constraint/solid DOF 空间。 | 声明见 [SF_kktDofs.h](../src/solver/algorithm/pressureBased/SF_kktDofs.h) |
| [pressureBased/SF_kktDofs.h](../src/solver/algorithm/pressureBased/SF_kktDofs.h) | KKT 数学自由度身份与本地解向量槽位的独立布局。 | `KKTSubspace`、`activeKKTSubspace`、`KKTLayout`。定义见 [SF_kktDofs.cpp](../src/solver/algorithm/pressureBased/SF_kktDofs.cpp) |
| [pressureBased/SF_pressureJump.cpp](../src/solver/algorithm/pressureBased/SF_pressureJump.cpp) | 锐利界面压力跳跃对压力方程的离散修正。 | 声明见 [SF_pressureJump.h](../src/solver/algorithm/pressureBased/SF_pressureJump.h) |
| [pressureBased/SF_pressureJump.h](../src/solver/algorithm/pressureBased/SF_pressureJump.h) | 压力校正离散使用的已知锐界面跳跃变换。 | `FaceCorrectionJump`、`pressureCorrectionJump`。定义见 [SF_pressureJump.cpp](../src/solver/algorithm/pressureBased/SF_pressureJump.cpp) |
| [scalar/SF_affineBinding.cpp](../src/solver/algorithm/scalar/SF_affineBinding.cpp) | 绑定单元局部仿射关系的输入视图及目标写回操作。 | 声明见 [SF_affine.h](../src/solver/system/SF_affine.h) |
| [scalar/SF_blockBinding.cpp](../src/solver/algorithm/scalar/SF_blockBinding.cpp) | 为已编译的标量块绑定矩阵装配、求解工作区及状态写回。 | 声明见 [SF_block.h](../src/solver/system/SF_block.h) |
| [scalar/SF_cellBinding.cpp](../src/solver/algorithm/scalar/SF_cellBinding.cpp) | 按一次 cell 方程调用绑定输入、边界、阶段工作区及输出发布。 | 声明见 [SF_cellBinding.h](../src/solver/algorithm/scalar/SF_cellBinding.h)、[SF_cell.h](../src/solver/system/SF_cell.h) |
| [scalar/SF_cellBinding.h](../src/solver/algorithm/scalar/SF_cellBinding.h) | 按一次 cell 方程调用绑定输入、边界、阶段工作区及输出发布。 | `CellEquationExecution`。定义见 [SF_cellBinding.cpp](../src/solver/algorithm/scalar/SF_cellBinding.cpp) |
| [scalar/SF_scalarBinding.cpp](../src/solver/algorithm/scalar/SF_scalarBinding.cpp) | 绑定标量输运的实际离散、边界及工作区，按计划准备和发布各阶段状态。 | 声明见 [SF_scalarMethod.h](../src/solver/system/SF_scalarMethod.h) |
| [scalar/SF_sstBinding.cpp](../src/solver/algorithm/scalar/SF_sstBinding.cpp) | 将 SST 闭合所需的字段端口及系数更新接入运行操作表。 | 声明见 [SF_sstMethod.h](../src/solver/system/SF_sstMethod.h) |
| [time/SF_explicit.cpp](../src/solver/algorithm/time/SF_explicit.cpp) | 显式时间离散的 stage 数学与临时状态管理。 | 声明见 [SF_explicit.h](../src/solver/algorithm/time/SF_explicit.h) |
| [time/SF_explicit.h](../src/solver/algorithm/time/SF_explicit.h) | 显式时间离散的单 stage 数学与临时状态 contract。 | `ScalarRKStorage`、`RKStorage`、`Workspace`。定义见 [SF_explicit.cpp](../src/solver/algorithm/time/SF_explicit.cpp) |
| [time/SF_stageGroup.cpp](../src/solver/algorithm/time/SF_stageGroup.cpp) | 把各时间参与者的快照、RHS、推进和发布回调绑定到已有阶段计划。 | 声明见 [SF_stageGroup.h](../src/solver/algorithm/time/SF_stageGroup.h) |
| [time/SF_stageGroup.h](../src/solver/algorithm/time/SF_stageGroup.h) | 把各时间参与者的快照、RHS、推进和发布回调绑定到已有阶段计划。 | `TemporalCallbacks`、`bindStageGroup`。定义见 [SF_stageGroup.cpp](../src/solver/algorithm/time/SF_stageGroup.cpp) |
| [time/SF_time.cpp](../src/solver/algorithm/time/SF_time.cpp) | runTime/timeStep/maxDeltaT 的统一时间循环驱动。 | 声明见 [SF_time.h](../src/solver/algorithm/time/SF_time.h) |
| [time/SF_time.h](../src/solver/algorithm/time/SF_time.h) | 所有方程系统共享的 runTime/timeStep/endTime 驱动器。 | `AdvanceResult`、`DriverCallbacks`、`Driver`。定义见 [SF_time.cpp](../src/solver/algorithm/time/SF_time.cpp) |
| [transport/SF_onceStep.cpp](../src/solver/algorithm/transport/SF_onceStep.cpp) | 对已选输运场应用边界、扩散系数和单次更新。 | 声明见 [SF_transportBinding.h](../src/solver/algorithm/transport/SF_transportBinding.h) |
| [transport/SF_transportBinding.cpp](../src/solver/algorithm/transport/SF_transportBinding.cpp) | 将输运场边界、初始化和校正操作绑定到运行计划。 | 声明见 [SF_transportBinding.h](../src/solver/algorithm/transport/SF_transportBinding.h) |
| [transport/SF_transportBinding.h](../src/solver/algorithm/transport/SF_transportBinding.h) | 将输运场边界、初始化和校正操作绑定到运行计划。 | `initializeTransport`、`applyTransportBoundary`、`updateOnceStepTransport`。定义见 [SF_onceStep.cpp](../src/solver/algorithm/transport/SF_onceStep.cpp)、[SF_transportBinding.cpp](../src/solver/algorithm/transport/SF_transportBinding.cpp) |

## solver/boundary

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_applicator.h](../src/solver/boundary/SF_applicator.h) | 将边界配置值应用到 Field 的 boundary 模块适配器。 | `Applicator` |
| [SF_boundary.cpp](../src/solver/boundary/SF_boundary.cpp) | 物理边界共用的镜像索引与度量复制工具。 | 声明见 [SF_boundary.h](../src/solver/boundary/SF_boundary.h) |
| [SF_boundary.h](../src/solver/boundary/SF_boundary.h) | 物理边界条件统一调度入口。 | `AlwaysFalse`、`copyMetrics`、`getMirrorIJK`。定义见 [SF_boundary.cpp](../src/solver/boundary/SF_boundary.cpp) |
| [SF_boundaryGeometry.h](../src/solver/boundary/SF_boundaryGeometry.h) | 边界 EMPTY 维度配置；中立网格几何位于 core/mesh。 | `add`、`activeBoundaryAxisForSet`、`analyzeBoundarySet` |
| [SF_immersedLinks.h](../src/solver/boundary/SF_immersedLinks.h) | 按读点侧绑定压力预测与黏性项的轴向和切向支撑，分开连通面与独立壁侧的牵引编号。 | `ImmersedLinks`。定义见 [SF_immersedLinks.cpp](../src/solver/boundary/SF_immersedLinks.cpp) |
| [SF_planeWall.h](../src/solver/boundary/SF_planeWall.h) | 选择整面定值速度或定压开口的相容支撑，按端口发布守恒外层、物理边界压力或速度迹与域外压力。 | `PlaneWall`。定义见 [SF_planeWall.cpp](../src/solver/boundary/SF_planeWall.cpp) |
| [SF_pipeline.cpp](../src/solver/boundary/SF_pipeline.cpp) | 按边界集合调度 algebraic 或 ILW 重建闭合。 | 声明见 [SF_pipeline.h](../src/solver/boundary/SF_pipeline.h) |
| [SF_pipeline.h](../src/solver/boundary/SF_pipeline.h) | fitted/IBM geometry 与 algebraic/ILW 重构的统一边界管线。 | `Pipeline`、`Services`。定义见 [SF_pipeline.cpp](../src/solver/boundary/SF_pipeline.cpp) |
| [SF_scalarBoundary.cpp](../src/solver/boundary/SF_scalarBoundary.cpp) | 按字段和 patch 配置设置输运标量的固定值、零梯度或 empty 边界。 | 声明见 [SF_scalarBoundary.h](../src/solver/boundary/SF_scalarBoundary.h) |
| [SF_scalarBoundary.h](../src/solver/boundary/SF_scalarBoundary.h) | 节点标量边界：fixedValue 镜像，多层 zeroGradient 常值延拓，EMPTY 两平面复制。 | `applyNodeScalarBoundary`、`applyTransportScalarBoundary`。定义见 [SF_scalarBoundary.cpp](../src/solver/boundary/SF_scalarBoundary.cpp) |
| [SF_slip.cpp](../src/solver/boundary/SF_slip.cpp) | 绑定 Cartesian 平直滑移半控制体，并为当前阶段准备几何壁外的反射状态。 | 声明见 [SF_slip.h](../src/solver/boundary/SF_slip.h) |
| [SF_slip.h](../src/solver/boundary/SF_slip.h) | 绑定 Cartesian 平直滑移半控制体，并为当前阶段准备几何壁外的反射状态。 | `bind`、`prepare`。定义见 [SF_slip.cpp](../src/solver/boundary/SF_slip.cpp) |
| [SF_thermodynamicClosure.cpp](../src/solver/boundary/SF_thermodynamicClosure.cpp) | 边界 primitive 状态到守恒能量/热力学状态的闭合。 | 声明见 [SF_thermodynamicClosure.h](../src/solver/boundary/SF_thermodynamicClosure.h) |
| [SF_thermodynamicClosure.h](../src/solver/boundary/SF_thermodynamicClosure.h) | 标量热力学边界适配：压力输入转化为守恒总能量闭合。 | `pressureAt`、`temperatureAt`、`setEnergyFromPressure`。定义见 [SF_thermodynamicClosure.cpp](../src/solver/boundary/SF_thermodynamicClosure.cpp) |
| [law/SF_law.h](../src/solver/boundary/law/SF_law.h) | 与重构格式无关的物理边界定律标识。 | 见本头文件的类型、别名或包含项 |
| [reconstruction/ILW/SF_ILW.cpp](../src/solver/boundary/reconstruction/ILW/SF_ILW.cpp) | ILW 边界重建方法族的类型调度入口。 | 声明见 [SF_ILW.h](../src/solver/boundary/reconstruction/ILW/SF_ILW.h) |
| [reconstruction/ILW/SF_ILW.h](../src/solver/boundary/reconstruction/ILW/SF_ILW.h) | ILW物理边界调度入口。 | `isGhostCell`、`nearestInteriorCell`、`boundaryAxis`。定义见 [SF_ILW.cpp](../src/solver/boundary/reconstruction/ILW/SF_ILW.cpp) |
| [reconstruction/ILW/SF_pressureOpening.h](../src/solver/boundary/reconstruction/ILW/SF_pressureOpening.h) | 恒密度定压开口的法向速度相容与第一层外压。 | `PressureOpening`。定义见 [SF_pressureOpening.cpp](../src/solver/boundary/reconstruction/ILW/SF_pressureOpening.cpp) |
| [reconstruction/ILW/SF_wallAlgorithm.h](../src/solver/boundary/reconstruction/ILW/SF_wallAlgorithm.h) | 平壁、定压开口和 Ghost 共用的局部取样、相容投影与写回。 | `WallEvaluation::apply`、`WallEvaluation::evaluate` |
| [reconstruction/ILW/SF_wallPolynomial.h](../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.h) | 热力或纯机械相容方程、均匀体力的静压差及展向偏置、局部多项式。 | `WallProjection`、`planeProjection`、`jointProjection`。定义见 [SF_wallPolynomial.cpp](../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.cpp) |
| [reconstruction/ILW/SF_boundaryClosure.cpp](../src/solver/boundary/reconstruction/ILW/SF_boundaryClosure.cpp) | ILW 特征边界、Taylor 外推和常系数扩散的直接延拓。 | 声明见 [SF_boundaryClosure.h](../src/solver/boundary/reconstruction/ILW/SF_boundaryClosure.h) |
| [reconstruction/ILW/SF_boundaryClosure.h](../src/solver/boundary/reconstruction/ILW/SF_boundaryClosure.h) | ILW 物理边界相容关系、常系数扩散奇偶延拓及 Taylor 外推。 | `DiffusionParity`、`BoundaryNormal`、`TangentialAxes`、`activeTangentialAxes`。定义见 [SF_boundaryClosure.cpp](../src/solver/boundary/reconstruction/ILW/SF_boundaryClosure.cpp) |
| [reconstruction/ILW/SF_empty.cpp](../src/solver/boundary/reconstruction/ILW/SF_empty.cpp) | ILW 管线中的 empty 非活动维边界处理。 | 声明见 [SF_empty.h](../src/solver/boundary/reconstruction/ILW/SF_empty.h) |
| [reconstruction/ILW/SF_empty.h](../src/solver/boundary/reconstruction/ILW/SF_empty.h) | ILW empty边界条件。 | `applyScalar`、`applyVector3`。定义见 [SF_empty.cpp](../src/solver/boundary/reconstruction/ILW/SF_empty.cpp) |
| [reconstruction/ILW/SF_fixedValue.cpp](../src/solver/boundary/reconstruction/ILW/SF_fixedValue.cpp) | ILW FixedValue：从当前内点发布实边界与高阶 Taylor ghost。 | 声明见 [SF_fixedValue.h](../src/solver/boundary/reconstruction/ILW/SF_fixedValue.h) |
| [reconstruction/ILW/SF_fixedValue.h](../src/solver/boundary/reconstruction/ILW/SF_fixedValue.h) | 高阶 ILW 固定值边界条件。 | `applyScalar`、`applyVector3`。定义见 [SF_fixedValue.cpp](../src/solver/boundary/reconstruction/ILW/SF_fixedValue.cpp) |
| [reconstruction/ILW/SF_symmetry.cpp](../src/solver/boundary/reconstruction/ILW/SF_symmetry.cpp) | 对称面：标量/切向速度为偶延拓，法向速度为奇延拓。 | 声明见 [SF_symmetry.h](../src/solver/boundary/reconstruction/ILW/SF_symmetry.h) |
| [reconstruction/ILW/SF_symmetry.h](../src/solver/boundary/reconstruction/ILW/SF_symmetry.h) | ILW对称/滑移边界条件。 | `applyScalar`、`applyVector3`。定义见 [SF_symmetry.cpp](../src/solver/boundary/reconstruction/ILW/SF_symmetry.cpp) |
| [reconstruction/ILW/SF_zeroGradient.cpp](../src/solver/boundary/reconstruction/ILW/SF_zeroGradient.cpp) | ILW ZeroGradient：从当前内点发布实边界与高阶 Taylor ghost。 | 声明见 [SF_zeroGradient.h](../src/solver/boundary/reconstruction/ILW/SF_zeroGradient.h) |
| [reconstruction/ILW/SF_zeroGradient.h](../src/solver/boundary/reconstruction/ILW/SF_zeroGradient.h) | 高阶ILW零梯度边界条件。 | `applyScalar`、`applyVector3`。定义见 [SF_zeroGradient.cpp](../src/solver/boundary/reconstruction/ILW/SF_zeroGradient.cpp) |
| [reconstruction/SF_reconstruction.cpp](../src/solver/boundary/reconstruction/SF_reconstruction.cpp) | 根据用户选择创建线性或 ILW 边界重建器。 | 声明见 [SF_reconstruction.h](../src/solver/boundary/reconstruction/SF_reconstruction.h) |
| [reconstruction/SF_reconstruction.h](../src/solver/boundary/reconstruction/SF_reconstruction.h) | 物理边界定律与具体重构方法之间的统一调度接口。 | `applyScalar`、`applyVector`。定义见 [SF_reconstruction.cpp](../src/solver/boundary/reconstruction/SF_reconstruction.cpp) |
| [reconstruction/linear/SF_empty.cpp](../src/solver/boundary/reconstruction/linear/SF_empty.cpp) | 线性重建中的 empty 非活动维边界实现。 | 声明见 [SF_empty.h](../src/solver/boundary/reconstruction/linear/SF_empty.h) |
| [reconstruction/linear/SF_empty.h](../src/solver/boundary/reconstruction/linear/SF_empty.h) | 代数型empty边界条件。 | `applyScalar`、`applyVector3`。定义见 [SF_empty.cpp](../src/solver/boundary/reconstruction/linear/SF_empty.cpp) |
| [reconstruction/linear/SF_fixedValue.cpp](../src/solver/boundary/reconstruction/linear/SF_fixedValue.cpp) | 线性 ghost 层的 fixedValue 标量/向量实现。 | 声明见 [SF_fixedValue.h](../src/solver/boundary/reconstruction/linear/SF_fixedValue.h) |
| [reconstruction/linear/SF_fixedValue.h](../src/solver/boundary/reconstruction/linear/SF_fixedValue.h) | 代数型固定值边界条件。 | `applyScalar`、`applyVector3`。定义见 [SF_fixedValue.cpp](../src/solver/boundary/reconstruction/linear/SF_fixedValue.cpp) |
| [reconstruction/linear/SF_linear.cpp](../src/solver/boundary/reconstruction/linear/SF_linear.cpp) | 普通物理边界条件的线性重建分派器。 | 声明见 [SF_linear.h](../src/solver/boundary/reconstruction/linear/SF_linear.h) |
| [reconstruction/linear/SF_linear.h](../src/solver/boundary/reconstruction/linear/SF_linear.h) | 线性/代数型物理边界重构调度入口。 | `setFixedValueScalar`、`setFixedValueVector3`、`setZeroGradientScalar`。定义见 [SF_linear.cpp](../src/solver/boundary/reconstruction/linear/SF_linear.cpp) |
| [reconstruction/linear/SF_symmetry.cpp](../src/solver/boundary/reconstruction/linear/SF_symmetry.cpp) | 线性对称边界的法向速度反射实现。 | 声明见 [SF_symmetry.h](../src/solver/boundary/reconstruction/linear/SF_symmetry.h) |
| [reconstruction/linear/SF_symmetry.h](../src/solver/boundary/reconstruction/linear/SF_symmetry.h) | 代数型对称边界条件。 | `applyScalar`、`applyVector3`。定义见 [SF_symmetry.cpp](../src/solver/boundary/reconstruction/linear/SF_symmetry.cpp) |
| [reconstruction/linear/SF_zeroGradient.cpp](../src/solver/boundary/reconstruction/linear/SF_zeroGradient.cpp) | 线性 ghost 层的 zeroGradient 标量/向量实现。 | 声明见 [SF_zeroGradient.h](../src/solver/boundary/reconstruction/linear/SF_zeroGradient.h) |
| [reconstruction/linear/SF_zeroGradient.h](../src/solver/boundary/reconstruction/linear/SF_zeroGradient.h) | 代数型零梯度边界条件。 | `applyScalar`、`applyVector3`。定义见 [SF_zeroGradient.cpp](../src/solver/boundary/reconstruction/linear/SF_zeroGradient.cpp) |

## solver/discretization

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_cellEquation.h](../src/solver/discretization/SF_cellEquation.h) | Cell-vector Upwind1/Central2 contributions and explicit numerical update. | `Stencil`、`centralGradient`、`Contribution` |
| [SF_deltaT.h](../src/solver/discretization/SF_deltaT.h) | CFL 条件时间步长估算。 | `deltaT` |
| [SF_discretization.h](../src/solver/discretization/SF_discretization.h) | FDM 离散算子总头文件。 | 见本头文件的类型、别名或包含项 |
| [SF_formulaOperator.h](../src/solver/discretization/SF_formulaOperator.h) | Numerical-provider contract for Equation AST operator occurrences. | `FormulaValues`、`FormulaLinearTerm` |
| [SF_sstClosure.h](../src/solver/discretization/SF_sstClosure.h) | SST 窄数学核；不拥有模型、物理数组或时间循环。 | `SstParameters`、`SstValues`、`sstEddyViscosity` |
| [convection/SF_WENO.h](../src/solver/discretization/convection/SF_WENO.h) | WENO界面重构和Flux模块通量方法的统一装配入口。 | `scalarWENOStencilWidth`、`fillScalarWENOStencils`、`characteristicWENOFaceFlux` |
| [convection/SF_convection.h](../src/solver/discretization/convection/SF_convection.h) | 对流项离散层调度入口。 | 见本头文件的类型、别名或包含项 |
| [convection/SF_div.h](../src/solver/discretization/convection/SF_div.h) | 对流通量散度离散算子 (convective flux divergence). | `wenoDiv`、`div`、`divDispatch` |
| [convection/SF_facePlan.h](../src/solver/discretization/convection/SF_facePlan.h) | 为结构网格对流绑定局部面操作及可读支撑。 | `FacePlan`、`wenoOffsets`、`classifyFace` |
| [convection/SF_fdWeno.h](../src/solver/discretization/convection/SF_fdWeno.h) | 沿有向面将六个守恒节点的分裂通量投影到特征空间并作五阶重构。 | `normalVelocity`、`closeNode`、`face` |
| [convection/SF_scalarUpwind.h](../src/solver/discretization/convection/SF_scalarUpwind.h) | 节点面速度/质量通量的标量 Upwind1；不选择状态版本或时间算法。 | `scalarMetricUpwind1`、`conservativeScalarAdvection`、`scalarVelocityUpwind1` |
| [diffusion/SF_diffusion.h](../src/solver/discretization/diffusion/SF_diffusion.h) | 扩散项离散层调度入口。 | 见本头文件的类型、别名或包含项 |
| [diffusion/SF_formulaCentral2.h](../src/solver/discretization/diffusion/SF_formulaCentral2.h) | Cartesian Central2 provider for div(nu * grad(X)). | `central2StageKernel`、`central2ArithmeticKernel`、`nodalCentral2Linear` |
| [diffusion/SF_laplacian.h](../src/solver/discretization/diffusion/SF_laplacian.h) | 粘性扩散项离散算子 (viscous flux divergence). | `laplacian`、`laplacianDispatch` |
| [eulerian/SF_eulerian.h](../src/solver/discretization/eulerian/SF_eulerian.h) | Eulerian 压力步进器内部结构网格算子。 | `offset`、`metric`、`faceCofactor` |
| [pressure/SF_rhieChow.h](../src/solver/discretization/pressure/SF_rhieChow.h) | Collocated pressure/velocity face coupling, independent of PISO. | `FaceResult`、`predict`、`correct` |
| [source/SF_scalarFeedback.h](../src/solver/discretization/source/SF_scalarFeedback.h) | 由同一阶段的标量反馈计算线性体力密度及其机械功。 | `linearScalarFeedback` |
| [source/SF_source.h](../src/solver/discretization/source/SF_source.h) | 源项离散层调度入口。 | 见本头文件的类型、别名或包含项 |
| [source/SF_sourceTerm.h](../src/solver/discretization/source/SF_sourceTerm.h) | Execute already-compiled conservative source terms in declaration order. | `Sp` |
| [structured/SF_structured.h](../src/solver/discretization/structured/SF_structured.h) | 结构网格离散辅助调度入口。 | 见本头文件的类型、别名或包含项 |

## solver/equation

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_equation.h](../src/solver/equation/SF_equation.h) | Equation 层总调度入口。 | 见本头文件的类型、别名或包含项 |
| [compressible/SF_compressible.cpp](../src/solver/equation/compressible/SF_compressible.cpp) | 单流体可压缩守恒方程项及源项表达式的组装。 | 声明见 [SF_compressible.h](../src/solver/equation/compressible/SF_compressible.h) |
| [compressible/SF_compressible.h](../src/solver/equation/compressible/SF_compressible.h) | 可压缩守恒方程定义及其离散绑定入口。 | `AssemblyContext`、`System`。定义见 [SF_compressible.cpp](../src/solver/equation/compressible/SF_compressible.cpp) |

## solver/linearAlgebra

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_blockSchur.h](../src/solver/linearAlgebra/SF_blockSchur.h) | 串行 KKT 块消元：速度对角近似、刚体稠密块及压力/乘子交叉耦合。 | `BlockSchur` |
| [SF_distributedConstraintLayout.cpp](../src/solver/linearAlgebra/SF_distributedConstraintLayout.cpp) | ConstraintGlobalDof owner row layout 的纯 infrastructure 实现。 | 声明见 [SF_distributedConstraintLayout.h](../src/solver/linearAlgebra/SF_distributedConstraintLayout.h) |
| [SF_distributedConstraintLayout.h](../src/solver/linearAlgebra/SF_distributedConstraintLayout.h) | 将 ConstraintGlobalDof 映射到 owner-only 的连续线性代数行。 | `DistributedConstraintLayout`。定义见 [SF_distributedConstraintLayout.cpp](../src/solver/linearAlgebra/SF_distributedConstraintLayout.cpp) |
| [SF_distributedRowMap.cpp](../src/solver/linearAlgebra/SF_distributedRowMap.cpp) | GlobalDofId 到 owner 与分布式线性行号的独立映射。 | 声明见 [SF_distributedRowMap.h](../src/solver/linearAlgebra/SF_distributedRowMap.h) |
| [SF_distributedRowMap.h](../src/solver/linearAlgebra/SF_distributedRowMap.h) | 压力基迁移期间的分布式矩阵行号适配层。 | `DistributedRowMap`、`makeDistributedRowMap`。定义见 [SF_distributedRowMap.cpp](../src/solver/linearAlgebra/SF_distributedRowMap.cpp) |
| [SF_globalDofSystem.cpp](../src/solver/linearAlgebra/SF_globalDofSystem.cpp) | 以 GlobalDofId 装配守恒残差和稀疏线性行。 | 声明见 [SF_globalDofSystem.h](../src/solver/linearAlgebra/SF_globalDofSystem.h) |
| [SF_globalDofSystem.h](../src/solver/linearAlgebra/SF_globalDofSystem.h) | MPI/HYPRE 无关的 GlobalDof 方程行与分布式线性系统边界。 | `GlobalDofId`、`GlobalDofCoefficient`、`GlobalDofRow`。定义见 [SF_globalDofSystem.cpp](../src/solver/linearAlgebra/SF_globalDofSystem.cpp) |
| [SF_linearAlgebra.cpp](../src/solver/linearAlgebra/SF_linearAlgebra.cpp) | 稀疏系统校验、结构复用会话与后端无关求解入口。 | 声明见 [SF_linearAlgebra.h](../src/solver/linearAlgebra/SF_linearAlgebra.h) |
| [SF_linearAlgebra.h](../src/solver/linearAlgebra/SF_linearAlgebra.h) | 分布式稀疏线性系统与求解服务接口。 | `SparseRow`、`SparseSystem`、`SolveResult`。定义见 [SF_linearAlgebra.cpp](../src/solver/linearAlgebra/SF_linearAlgebra.cpp) |
| [backend/hypre/SF_hypreBackend.cpp](../src/solver/linearAlgebra/backend/hypre/SF_hypreBackend.cpp) | HYPRE ParCSR 线性代数后端实现。 | 声明见 [SF_hypre.h](../src/solver/linearAlgebra/hypre/SF_hypre.h) |
| [backend/hypre/SF_hypreControls.h](../src/solver/linearAlgebra/backend/hypre/SF_hypreControls.h) | 用户声明的 HYPRE AMG 参数映射；预条件周期固定一次、零求解容差。 | `hypreCheck`、`configureAMGCycle` |
| [backend/hypre/SF_schurPreconditioner.h](../src/solver/linearAlgebra/backend/hypre/SF_schurPreconditioner.h) | HYPRE FGMRES 的串行 Schur 回调适配；MPI/HYPRE 对象只存在于后端。 | `SchurVector`、`SchurPreconditioner` |
| [hypre/SF_hypre.h](../src/solver/linearAlgebra/hypre/SF_hypre.h) | HYPRE IJ/ParCSR 后端入口。 | `hypreBackendLinked`、`HypreSolverSession`。定义见 [SF_hypreBackend.cpp](../src/solver/linearAlgebra/backend/hypre/SF_hypreBackend.cpp) |
| [hypre/SF_hypreUnavailable.cpp](../src/solver/linearAlgebra/hypre/SF_hypreUnavailable.cpp) | 未链接 HYPRE 时提供明确失败的后端占位实现。 | 未提取到独立头文件声明 |

## solver/run

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_planExecutor.cpp](../src/solver/run/SF_planExecutor.cpp) | 解释 CompiledSolvePlan 的结构化 control flow。 | 声明见 [SF_planExecutor.h](../src/solver/run/SF_planExecutor.h) |
| [SF_planExecutor.h](../src/solver/run/SF_planExecutor.h) | Runtime-neutral traversal of structured compiled control flow. | `PlanTraceContext`、`LoopSignalState`、`ExecutionContext`。定义见 [SF_planExecutor.cpp](../src/solver/run/SF_planExecutor.cpp) |
| [SF_residual.cpp](../src/solver/run/SF_residual.cpp) | 按循环声明采样残差并计算归一化误差和继续迭代的条件。 | 声明见 [SF_residual.h](../src/solver/run/SF_residual.h) |
| [SF_residual.h](../src/solver/run/SF_residual.h) | 已冻结残差的采样、范数、归一化和停止判据；不更新物理量。 | `ResidualEvaluation`。定义见 [SF_residual.cpp](../src/solver/run/SF_residual.cpp) |

## solver/system

| 文件 | 职责 | 接口位置 |
| --- | --- | --- |
| [SF_affine.cpp](../src/solver/system/SF_affine.cpp) | 针对 HOW 目标分解局部仿射等式，生成系数和状态读取契约。 | 声明见 [SF_affine.h](../src/solver/system/SF_affine.h) |
| [SF_affine.h](../src/solver/system/SF_affine.h) | 针对 HOW 目标分解局部仿射等式，生成系数和状态读取契约。 | `CompiledAffineEquation`、`compileLocalAffine`、`bindAffine`。定义见 [SF_affineBinding.cpp](../src/solver/algorithm/scalar/SF_affineBinding.cpp)、[SF_affine.cpp](../src/solver/system/SF_affine.cpp) |
| [SF_block.cpp](../src/solver/system/SF_block.cpp) | 由标量块的 WHAT 和目标绑定产生稳态线性装配所需的数值契约。 | 声明见 [SF_block.h](../src/solver/system/SF_block.h) |
| [SF_block.h](../src/solver/system/SF_block.h) | 由标量块的 WHAT 和目标绑定产生稳态线性装配所需的数值契约。 | `CompiledLinearBlock`、`linearBlockMethod`、`bindBlock`。定义见 [SF_blockBinding.cpp](../src/solver/algorithm/scalar/SF_blockBinding.cpp)、[SF_block.cpp](../src/solver/system/SF_block.cpp) |
| [SF_builtinNumerics.cpp](../src/solver/system/SF_builtinNumerics.cpp) | 按方程调用和实际算子位置合并 WHICH 选择、默认参数及所需输入。 | 声明见 [SF_numericalSelection.h](../src/solver/system/SF_numericalSelection.h)、[SF_runtimeRequirements.h](../src/solver/system/SF_runtimeRequirements.h) |
| [SF_builtinProviders.cpp](../src/solver/system/SF_builtinProviders.cpp) | 将已选内置数值能力绑定到方程数学并核对守恒阶段的覆盖。 | 声明见 [SF_methodObjects.h](../src/solver/system/SF_methodObjects.h) |
| [SF_builtinState.cpp](../src/solver/system/SF_builtinState.cpp) | 将内置状态符号解析为字段存储或借用的物性视图。 | 声明见 [SF_builtinState.h](../src/solver/system/SF_builtinState.h) |
| [SF_builtinState.h](../src/solver/system/SF_builtinState.h) | Solver-owned catalog of ordinary physical variables. Models still declare their requirements; users declare only new variables, initialization and boundaries. | `builtinState`、`BuiltinStateCatalog`、`requireTargetStates`。定义见 [SF_builtinState.cpp](../src/solver/system/SF_builtinState.cpp) |
| [SF_caseClassification.h](../src/solver/system/SF_caseClassification.h) | EXPLAIN-ONLY 案例分类事实。 | `CaseClassification` |
| [SF_cell.cpp](../src/solver/system/SF_cell.cpp) | 将单元方程的 AST、空间算子和动量响应降低为一次调用的编译产物。 | 声明见 [SF_cell.h](../src/solver/system/SF_cell.h) |
| [SF_cell.h](../src/solver/system/SF_cell.h) | 将单元方程的 AST、空间算子和动量响应降低为一次调用的编译产物。 | `CompiledCellGradient`、`CompiledCellEquation`、`cellEquation`。定义见 [SF_cellBinding.cpp](../src/solver/algorithm/scalar/SF_cellBinding.cpp)、[SF_cell.cpp](../src/solver/system/SF_cell.cpp) |
| [SF_compiledTimeRecipe.h](../src/solver/system/SF_compiledTimeRecipe.h) | Temporal-method output consumed by the existing stage backend. | `TimeStage`、`CompiledTimeRecipe`、`responseWeight`、`outputAbscissa` |
| [SF_couplingPreset.h](../src/solver/system/SF_couplingPreset.h) | 描述一次耦合预制选择及用于展开其过程的输入。 | `CouplingPresetRequest` |
| [SF_declarations.cpp](../src/solver/system/SF_declarations.cpp) | 把原生方程表达式、执行树、残差和离散选择解码为编译声明。 | 声明见 [SF_declarations.h](../src/solver/system/SF_declarations.h) |
| [SF_declarations.h](../src/solver/system/SF_declarations.h) | 普通 native 输入解码为现役四轴 IR，不解释数值算法。 | `formula`、`execution`、`residuals`。定义见 [SF_declarations.cpp](../src/solver/system/SF_declarations.cpp) |
| [SF_equationContribution.cpp](../src/solver/system/SF_equationContribution.cpp) | Unified system composition 与显式 modification 语义。 | 声明见 [SF_equationContribution.h](../src/solver/system/SF_equationContribution.h) |
| [SF_equationContribution.h](../src/solver/system/SF_equationContribution.h) | Builtin、model 与 user 共用的 equation-system composition contract。 | `SystemCompositionBuilder`。定义见 [SF_equationContribution.cpp](../src/solver/system/SF_equationContribution.cpp) |
| [SF_eulerianAssembly.cpp](../src/solver/system/SF_eulerianAssembly.cpp) | 解析分相装配需要的输入并核对 HOW 与已绑定的装配操作。 | 声明见 [SF_eulerianAssembly.h](../src/solver/system/SF_eulerianAssembly.h)、[SF_runtimeRequirements.h](../src/solver/system/SF_runtimeRequirements.h) |
| [SF_eulerianAssembly.h](../src/solver/system/SF_eulerianAssembly.h) | 由 AST/STATE/WHICH 编译的双欧拉实现契约；不是另一份数学方程。 | `CompiledEulerianAssemblyContract`、`eulerianAssemblyContract`、`toString`。定义见 [SF_eulerianAssembly.cpp](../src/solver/system/SF_eulerianAssembly.cpp) |
| [SF_eulerianCoupling.cpp](../src/solver/system/SF_eulerianCoupling.cpp) | 把分相耦合预制展开为有序的方程调用、循环和提交。 | 声明见 [SF_eulerianCoupling.h](../src/solver/system/SF_eulerianCoupling.h) |
| [SF_eulerianCoupling.h](../src/solver/system/SF_eulerianCoupling.h) | 把分相耦合预制展开为有序的方程调用、循环和提交。 | `applyEulerianExecution`、`addEulerianMethods`。定义见 [SF_eulerianCoupling.cpp](../src/solver/system/SF_eulerianCoupling.cpp)、[SF_eulerianMethods.cpp](../src/solver/system/SF_eulerianMethods.cpp) |
| [SF_eulerianMethods.cpp](../src/solver/system/SF_eulerianMethods.cpp) | 登记分相方法支持的方程、源项及对应执行操作。 | 声明见 [SF_eulerianCoupling.h](../src/solver/system/SF_eulerianCoupling.h) |
| [SF_eulerianRelations.cpp](../src/solver/system/SF_eulerianRelations.cpp) | 为分相守恒和平衡压力定义可引用的数学关系。 | 声明见 [SF_eulerianRelations.h](../src/solver/system/SF_eulerianRelations.h) |
| [SF_eulerianRelations.h](../src/solver/system/SF_eulerianRelations.h) | 现有双欧拉内核的数学关系；不含时间步或耦合顺序。 | `signature`、`symbol`、`op`。定义见 [SF_eulerianRelations.cpp](../src/solver/system/SF_eulerianRelations.cpp) |
| [SF_eulerianTurbulence.cpp](../src/solver/system/SF_eulerianTurbulence.cpp) | 登记分相湍流方法并核对其执行过程及状态绑定。 | 声明见 [SF_eulerianTurbulence.h](../src/solver/system/SF_eulerianTurbulence.h) |
| [SF_eulerianTurbulence.h](../src/solver/system/SF_eulerianTurbulence.h) | Eulerian 湍流编译绑定；不持有数组，不复制数学或运行时状态。 | `EulerianTurbulencePhaseBinding`、`CompiledEulerianTurbulenceContract`、`eulerianTurbulenceContract`。定义见 [SF_eulerianTurbulence.cpp](../src/solver/system/SF_eulerianTurbulence.cpp) |
| [SF_executionContract.cpp](../src/solver/system/SF_executionContract.cpp) | 校验调用位置、系数发布、方程覆盖及状态版本之间的数据依赖。 | 声明见 [SF_executionContract.h](../src/solver/system/SF_executionContract.h) |
| [SF_executionContract.h](../src/solver/system/SF_executionContract.h) | 校验调用位置、系数发布、方程覆盖及状态版本之间的数据依赖。 | `composeDefaultPlacement`、`validatePlacement`、`bindCoefficientContracts`。定义见 [SF_executionContract.cpp](../src/solver/system/SF_executionContract.cpp) |
| [SF_formulaCompiler.cpp](../src/solver/system/SF_formulaCompiler.cpp) | Structural AST compilation; numerical mathematics belongs to providers. | 声明见 [SF_formulaCompiler.h](../src/solver/system/SF_formulaCompiler.h) |
| [SF_formulaCompiler.h](../src/solver/system/SF_formulaCompiler.h) | Typed structural extraction and numerical value-provider binding. | `FormulaNode`、`FormulaStructure`、`inspectFormula`。定义见 [SF_formulaCompiler.cpp](../src/solver/system/SF_formulaCompiler.cpp) |
| [SF_formulaStorage.cpp](../src/solver/system/SF_formulaStorage.cpp) | 将已实现的单 patch 场存储借给单元公式读取器和输出绑定。 | 声明见 [SF_formulaStorage.h](../src/solver/system/SF_formulaStorage.h) |
| [SF_formulaStorage.h](../src/solver/system/SF_formulaStorage.h) | Non-owning, single-patch cell binding for compiled Equation methods. | `bindFormulaCellValues`。定义见 [SF_formulaStorage.cpp](../src/solver/system/SF_formulaStorage.cpp) |
| [SF_fusedSpatial.cpp](../src/solver/system/SF_fusedSpatial.cpp) | 既有融合后端的操作数限制、term 能力和 lowering；保留原数学及执行顺序。 | 声明见 [SF_fusedSpatial.h](../src/solver/system/SF_fusedSpatial.h) |
| [SF_fusedSpatial.h](../src/solver/system/SF_fusedSpatial.h) | 既有融合流体/压力后端的 AST 能力与空间 lowering；不定义公共数学规则。 | `lower`、`registerProviders`。定义见 [SF_fusedSpatial.cpp](../src/solver/system/SF_fusedSpatial.cpp) |
| [SF_immersedMethods.cpp](../src/solver/system/SF_immersedMethods.cpp) | 登记浸入边界数值方法并核对所选数学和状态绑定。 | 声明见 [SF_immersedMethods.h](../src/solver/system/SF_immersedMethods.h) |
| [SF_immersedMethods.h](../src/solver/system/SF_immersedMethods.h) | Immutable selected IBM mathematical/storage implementation; no runtime routing. | `CompiledImmersedContract`、`addImmersedMethods`、`validateImmersedComposition`。定义见 [SF_immersedMethods.cpp](../src/solver/system/SF_immersedMethods.cpp) |
| [SF_levelSetMethods.cpp](../src/solver/system/SF_levelSetMethods.cpp) | 向方法目录登记水平集方程与相关数值操作的编译入口。 | 声明见 [SF_levelSetMethods.h](../src/solver/system/SF_levelSetMethods.h) |
| [SF_levelSetMethods.h](../src/solver/system/SF_levelSetMethods.h) | 向方法目录登记水平集方程与相关数值操作的编译入口。 | `addLevelSetMethods`。定义见 [SF_levelSetMethods.cpp](../src/solver/system/SF_levelSetMethods.cpp) |
| [SF_lowering.cpp](../src/solver/system/SF_lowering.cpp) | 四轴引用解析、所选 provider 编译与控制流冻结；不访问运行时场数值。 | 声明见 [SF_lowering.h](../src/solver/system/SF_lowering.h) |
| [SF_lowering.h](../src/solver/system/SF_lowering.h) | 唯一四轴编译协调入口；普通函数，无场数组、clock 或运行时生命周期。 | `compileProgram`、`compileSystem`、`validateTemporalPlan`。定义见 [SF_lowering.cpp](../src/solver/system/SF_lowering.cpp) |
| [SF_methodObjects.cpp](../src/solver/system/SF_methodObjects.cpp) | 编译期数值实现注册；不拥有 HOW 编译或执行。 | 声明见 [SF_methodObjects.h](../src/solver/system/SF_methodObjects.h) |
| [SF_methodObjects.h](../src/solver/system/SF_methodObjects.h) | Numerical method contracts; HOW supplies the output, methods supply mathematical realization and transitional backend lowering. | `compileDirectEquation`、`validateCompiledConservativeStage`、`validateDirectProgram`。定义见 [SF_builtinProviders.cpp](../src/solver/system/SF_builtinProviders.cpp)、[SF_methodObjects.cpp](../src/solver/system/SF_methodObjects.cpp) |
| [SF_multiphaseMethods.cpp](../src/solver/system/SF_multiphaseMethods.cpp) | 登记多相平衡方程的数值实现与绑定条件。 | 声明见 [SF_multiphaseMethods.h](../src/solver/system/SF_multiphaseMethods.h) |
| [SF_multiphaseMethods.h](../src/solver/system/SF_multiphaseMethods.h) | 登记多相平衡方程的数值实现与绑定条件。 | `addMultiphaseMethods`。定义见 [SF_multiphaseMethods.cpp](../src/solver/system/SF_multiphaseMethods.cpp) |
| [SF_numericalCompiler.cpp](../src/solver/system/SF_numericalCompiler.cpp) | Bind selected Equation AST occurrences to spatial numerical providers. | 声明见 [SF_numericalCompiler.h](../src/solver/system/SF_numericalCompiler.h) |
| [SF_numericalCompiler.h](../src/solver/system/SF_numericalCompiler.h) | 绑定已编译方程的数值方法，核对实际调用与外边界的相容条件。 | `resolveSpatialInputs`、`requireConservativeInputs`、`compileCall`。定义见 [SF_numericalCompiler.cpp](../src/solver/system/SF_numericalCompiler.cpp) |
| [SF_numericalSelection.h](../src/solver/system/SF_numericalSelection.h) | 解析每次方程调用实际选用的 WHICH 绑定。 | `NumericalSelection`、`ResolvedBinding`、`appliesToCall`。定义见 [SF_builtinNumerics.cpp](../src/solver/system/SF_builtinNumerics.cpp) |
| [SF_numericalSystem.h](../src/solver/system/SF_numericalSystem.h) | WHICH — 数学 term 到 built-in numerical recipe 的冻结绑定。 NumericalCompiler 的冻结输出；不持有 Field、MPI 或执行循环。 | `CompiledNumericalSystem`、`BoundaryExecutionInputs`、`ConservativeExecutionInputs`、`CompiledTimeIntegration`、`TimeStepPolicy` |
| [SF_physicsTemplate.h](../src/solver/system/SF_physicsTemplate.h) | Physical-system preset provenance shared by composition and explain. | `toString`。定义见 [SF_systemDescription.cpp](../src/solver/system/SF_systemDescription.cpp) |
| [SF_presets.cpp](../src/solver/system/SF_presets.cpp) | COMPOSE — built-in 物理方程 bundle 的四模块贡献。 | 声明见 [SF_presets.h](../src/solver/system/SF_presets.h) |
| [SF_presets.h](../src/solver/system/SF_presets.h) | COMPOSE — built-in 物理方程 bundle 贡献入口。 | `addFluidDeclarations`、`declareThermodynamics`、`addConstantDensityFluid`。定义见 [SF_presets.cpp](../src/solver/system/SF_presets.cpp) |
| [SF_pressureCoupling.cpp](../src/solver/system/SF_pressureCoupling.cpp) | pressure-constraint coupling preset 的匹配与贡献实现。 | 声明见 [SF_pressureCoupling.h](../src/solver/system/SF_pressureCoupling.h) |
| [SF_pressureCoupling.h](../src/solver/system/SF_pressureCoupling.h) | Pressure coupling contributes mathematics, generic HOW and independent WHICH. Single-fluid and Eulerian counts/order live only in their native HOW. | `compileProjectionStages`、`validatePressureProgram`、`PressureCouplingInputs`、`pressureCouplingInputs`。定义见 [SF_pressureCoupling.cpp](../src/solver/system/SF_pressureCoupling.cpp) |
| [SF_pressureWhat.cpp](../src/solver/system/SF_pressureWhat.cpp) | 定义速度及守恒形式下的压力约束和通量发布数学关系。 | 声明见 [SF_pressureWhat.h](../src/solver/system/SF_pressureWhat.h) |
| [SF_pressureWhat.h](../src/solver/system/SF_pressureWhat.h) | 定义速度及守恒形式下的压力约束和通量发布数学关系。 | `signature`、`symbol`、`op`。定义见 [SF_pressureWhat.cpp](../src/solver/system/SF_pressureWhat.cpp) |
| [SF_providerCatalog.cpp](../src/solver/system/SF_providerCatalog.cpp) | 按 WHICH 已选方法查找数值实现并核对所需能力。 | 声明见 [SF_providerCatalog.h](../src/solver/system/SF_providerCatalog.h) |
| [SF_providerCatalog.h](../src/solver/system/SF_providerCatalog.h) | 按 WHICH 已选方法查找数值实现并核对所需能力。 | `ProviderDescriptor`、`ProviderCatalog`。定义见 [SF_providerCatalog.cpp](../src/solver/system/SF_providerCatalog.cpp) |
| [SF_providerResolver.cpp](../src/solver/system/SF_providerResolver.cpp) | Freeze method-declared provider ownership and validate its capabilities. | 声明见 [SF_providerResolver.h](../src/solver/system/SF_providerResolver.h) |
| [SF_providerResolver.h](../src/solver/system/SF_providerResolver.h) | Compiled operation capability 与现有 numerical provider 的唯一绑定点。 | `compileExecutionCapabilities`、`compileOperationBindings`、`reportOperationBindings`。定义见 [SF_providerResolver.cpp](../src/solver/system/SF_providerResolver.cpp) |
| [SF_resolvedSimulationSystem.h](../src/solver/system/SF_resolvedSimulationSystem.h) | 启动阶段完整解析结果：每一阶段只有一个明确 authority。 | `ResolvedSimulationSystem`、`CompilationResult`、`programOf`。定义见 [SF_systemQuery.cpp](../src/solver/system/SF_systemQuery.cpp) |
| [SF_runtimeRequirements.h](../src/solver/system/SF_runtimeRequirements.h) | RUNTIME — 编译/运行边界的 capability 结果、workspace 与 provider/runtime-service 需求。不属于 solve-plan IR。 | `ResolvedOperationBinding`、`RuntimeReport`、`ExecutionCapabilitySignature`。定义见 [SF_builtinNumerics.cpp](../src/solver/system/SF_builtinNumerics.cpp)、[SF_eulerianAssembly.cpp](../src/solver/system/SF_eulerianAssembly.cpp)、[SF_systemQuery.cpp](../src/solver/system/SF_systemQuery.cpp) |
| [SF_scalarMethod.cpp](../src/solver/system/SF_scalarMethod.cpp) | 把普通标量方程的算子位置及资源需求编译为不可变的 RHS 契约。 | 声明见 [SF_scalarMethod.h](../src/solver/system/SF_scalarMethod.h) |
| [SF_scalarMethod.h](../src/solver/system/SF_scalarMethod.h) | 把普通标量方程的算子位置及资源需求编译为不可变的 RHS 契约。 | `CompiledScalarEquation`、`Diffusion`、`NormalEquation`。定义见 [SF_scalarBinding.cpp](../src/solver/algorithm/scalar/SF_scalarBinding.cpp)、[SF_scalarMethod.cpp](../src/solver/system/SF_scalarMethod.cpp) |
| [SF_singleFluidPreset.cpp](../src/solver/system/SF_singleFluidPreset.cpp) | 可读的内置守恒 NS 声明及显式默认调用；不执行数值操作。 | 声明见 [SF_singleFluidPreset.h](../src/solver/system/SF_singleFluidPreset.h) |
| [SF_singleFluidPreset.h](../src/solver/system/SF_singleFluidPreset.h) | 内置守恒方程及默认四轴组合；不拥有数值执行。 | `singleFluidDefaults`、`singleFluidEquations`、`velocityMomentum`。定义见 [SF_singleFluidPreset.cpp](../src/solver/system/SF_singleFluidPreset.cpp) |
| [SF_solvePlan.cpp](../src/solver/system/SF_solvePlan.cpp) | 冻结已编译 method/temporal 控制流，不推断旧策略或数学 target。 | 声明见 [SF_solvePlan.h](../src/solver/system/SF_solvePlan.h) |
| [SF_solvePlan.h](../src/solver/system/SF_solvePlan.h) | 已编译 method/temporal 控制流到唯一 structured plan。 | `SolvePlanner`。定义见 [SF_solvePlan.cpp](../src/solver/system/SF_solvePlan.cpp) |
| [SF_sstMethod.cpp](../src/solver/system/SF_sstMethod.cpp) | 把 SST 系数关系的输入、输出与方法参数编译成闭合调用契约。 | 声明见 [SF_sstMethod.h](../src/solver/system/SF_sstMethod.h) |
| [SF_sstMethod.h](../src/solver/system/SF_sstMethod.h) | SST 数学实现的不可变输入输出契约；不拥有物理场或执行过程。 | `CompiledSstClosure`、`compileSstClosure`、`bindSst`。定义见 [SF_sstBinding.cpp](../src/solver/algorithm/scalar/SF_sstBinding.cpp)、[SF_sstMethod.cpp](../src/solver/system/SF_sstMethod.cpp) |
| [SF_stateRealization.cpp](../src/solver/system/SF_stateRealization.cpp) | STATE REALIZATION 编译实现（role 分组只读 executable system）。 | 声明见 [SF_stateRealization.h](../src/solver/system/SF_stateRealization.h) |
| [SF_stateRealization.h](../src/solver/system/SF_stateRealization.h) | STATE compiler output: base roles/storage and lazy semantic views. Role summaries are reporting/backend capability data; they never schedule HOW. | `resolveCallInputs`、`fieldPublications`、`RealizedRoleGroup`。定义见 [SF_stateRealization.cpp](../src/solver/system/SF_stateRealization.cpp) |
| [SF_stateRealizer.cpp](../src/solver/system/SF_stateRealizer.cpp) | Resolved unknown runtime binding implementation. | 声明见 [SF_stateRealizer.h](../src/solver/system/SF_stateRealizer.h) |
| [SF_stateRealizer.h](../src/solver/system/SF_stateRealizer.h) | STATE runtime: bind physical authorities and realize requested views. | `RealizedUnknown`、`RealizedStateView`、`StateRealization`。定义见 [SF_stateRealizer.cpp](../src/solver/system/SF_stateRealizer.cpp) |
| [SF_systemBuilder.cpp](../src/solver/system/SF_systemBuilder.cpp) | Compile the composed WHAT, STATE, HOW and WHICH. | 声明见 [SF_systemBuilder.h](../src/solver/system/SF_systemBuilder.h) |
| [SF_systemBuilder.h](../src/solver/system/SF_systemBuilder.h) | 从冻结配置构造 ResolvedSimulationSystem。 | `build`。定义见 [SF_systemBuilder.cpp](../src/solver/system/SF_systemBuilder.cpp) |
| [SF_systemDescription.cpp](../src/solver/system/SF_systemDescription.cpp) | Explain/IR 枚举的稳定字符串（WHAT/ORDER description formatting）。 | 声明见 [SF_equationIR.h](../src/core/system/SF_equationIR.h)、[SF_transformationTypes.h](../src/core/system/SF_transformationTypes.h)、[SF_physicsTemplate.h](../src/solver/system/SF_physicsTemplate.h) |
| [SF_systemPrinter.cpp](../src/solver/system/SF_systemPrinter.cpp) | 打印 case 最终数学身份，不参与求解和状态修改。 | 声明见 [SF_systemPrinter.h](../src/solver/system/SF_systemPrinter.h) |
| [SF_systemPrinter.h](../src/solver/system/SF_systemPrinter.h) | ResolvedSimulationSystem 的稳定启动日志格式化。 | `describe`。定义见 [SF_systemPrinter.cpp](../src/solver/system/SF_systemPrinter.cpp) |
| [SF_systemQuery.cpp](../src/solver/system/SF_systemQuery.cpp) | 查询组合选择、方程系统和已编译运行需求。 | 声明见 [SF_equationIR.h](../src/core/system/SF_equationIR.h)、[SF_resolvedSimulationSystem.h](../src/solver/system/SF_resolvedSimulationSystem.h)、[SF_runtimeRequirements.h](../src/solver/system/SF_runtimeRequirements.h)、[SF_systemQuery.h](../src/solver/system/SF_systemQuery.h) |
| [SF_systemQuery.h](../src/solver/system/SF_systemQuery.h) | 按方程或操作标识查询已声明的系统成员。 | `usesEquation`、`hasOperation`。定义见 [SF_systemQuery.cpp](../src/solver/system/SF_systemQuery.cpp) |
| [SF_systemValidator.cpp](../src/solver/system/SF_systemValidator.cpp) | 启动阶段统一拒绝未声明未知量、悬空约束和缺失执行能力。 | 声明见 [SF_systemValidator.h](../src/solver/system/SF_systemValidator.h) |
| [SF_systemValidator.h](../src/solver/system/SF_systemValidator.h) | ResolvedSimulationSystem 的引用完整性和 backend 能力校验。 | `validate`。定义见 [SF_systemValidator.cpp](../src/solver/system/SF_systemValidator.cpp) |
| [SF_termProviderCatalog.cpp](../src/solver/system/SF_termProviderCatalog.cpp) | Model-independent term capabilities, independent of equation IDs and solve policy. | 声明见 [SF_termProviderCatalog.h](../src/solver/system/SF_termProviderCatalog.h) |
| [SF_termProviderCatalog.h](../src/solver/system/SF_termProviderCatalog.h) | Deterministic numerical-provider selection for compiled equation terms. | `selectFormulaBinding`、`TermProviderDescriptor`、`ResolvedTermProvider`。定义见 [SF_termProviderCatalog.cpp](../src/solver/system/SF_termProviderCatalog.cpp) |
| [SF_transformation.cpp](../src/solver/system/SF_transformation.cpp) | Equation system transformer registry、match、validation 与 application。 | 声明见 [SF_transformation.h](../src/solver/system/SF_transformation.h) |
| [SF_transformation.h](../src/solver/system/SF_transformation.h) | RawEquationSystem 到 ExecutableEquationSystem 的统一 transformation contract。 Transformation IR（descriptor/match/record）也在此声明。 | `ExecutableEquationSystemBuilder`、`IEquationSystemTransformer`、`TransformerRegistry`。定义见 [SF_transformation.cpp](../src/solver/system/SF_transformation.cpp) |

