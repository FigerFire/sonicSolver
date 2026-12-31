# sonicGui native architecture

GUI 只操作已注册的 SonicFile native case；不再创建或读取 OpenFOAM-like 配置、dictionary、Allrun/backend 或 .foam。数学与执行 authority 来自同一个 WHAT/STATE/HOW/WHICH compiler。

|目录|真实职责|
|---|---|
|Application|Qt 应用、Splash、MainWindow/Controller 生命周期|
|GUI|窗口、注册文档树、原生文本编辑、configured-enabled 菜单、结果任务与进度|
|IO|CaseProject/ConfigDocument：CaseIO reader/writer、共享 native creation、staged validation/rollback|
|Controller|typed case validation、QProcess 的 native serial/MPI、一步预览、mesh生成和结果加载|
|Geometry|点/线/arc草图与native typed参数视图；显式 blockMeshDict 转换与监听|
|VTKView|SFM/STL/VTS/VTU/VTM/PVD；Pressure/native p默认着色、相机/切片/时间帧|
|ViewerControls/hotKey|显示控制与输入路由，不解释CFD数学|
|Resources/Splash|图标、配色、启动动画；无runtime authority|

`CaseProject::open` 在 GUI 中补齐缺失的 SonicFile 草稿文档并保留已有文件。新建
generation 只包含空几何列表。进入 Setting 后可填充缺失的运行、方程、算法、模型和字段设置。
命令行 init 仍由 `Application::createNativeCase` 提供。文件 object 与目录对应，
solvers 目录的 object 是 solver。子文件通过 registry 显式注册。

导航来自 CaseIO 真正加载的文档、文件头identity和typed对象。未注册文件不加载；模型存在与enabled:false区分。新增optional turbulence/IBM/MRF默认inactive并更新registry。复杂WHAT/HOW采用原生YAML文本编辑，保存先经过生产 reader/ModelLoader/inspection，再原子替换，失败恢复原文件；不使用regex模拟YAML AST，不新增GUI数学注册表。删除模块可编辑registry，保存仍检查其引用与数学依赖。

网格参数从registered generation（structuredMesh role）取得；同一MeshParameters冻结后由MeshGen生成SFM。Geometry 的平面草图、拉伸和旋转写入同一份 native generation。SFM导入使用生产mesh loader验证，普通import不覆盖已有payload；显式regeneration可以原子替换并重新注册。STL导入是geometry contribution，不自动打开IBM。网格仍由 MeshGen/TFI 对已注册声明生成。

GUI运行是 `sonicSolver run CASE`，MPI参数来自同一typed runtime，经QProcess隔离。日常预览复制到算例的 .sonic/preview，仓库测试入口使用 test/guiNativePreview，执行 `sonicSolver steps 1 CASE`；正常完成后加载PVD，不能以首个输出事件杀进程来伪造一步。PVD标签为提交后的physical time，step只用于文件编号；任务/进度读取真实runtime与PVD。

构建：`./sonicMake.sh -gui`。需要自定义树时支持 SONIC_BUILD_DIR、SONIC_CMAKE_GENERATOR、SONIC_JOBS；正常默认流程不变。Qt6/VTK9.6已在本轮构建验证；离屏平台不能创建OpenGL时只算Qt/QProcess验证，host Cocoa窗口截图才证明实际VTK渲染。

测试hooks仅用于仓库test/验收：SONIC_GUI_WORKSPACE、SONIC_GUI_TEST_ACTION（run/preview/mesh）、SONIC_GUI_TEST_RESULT、SONIC_GUI_SCREENSHOT。QtCore工程harness拒绝仓库test/之外的工作目录。实际source/命令/配置/结果与能力边界见[本轮报告](../../../docs/native-architecture-closure.md)及[IO契约](../../../docs/native-io-gui-contract.md)。


## 四模式工作区

顶部 Geometry / Mesh / Solver / Setting 替代公开 GEO/MESH 双态切换。
`GUI/SF_workspaces.cpp` 负责模式分发和导航过滤，`Solver/` 负责四轴展示和编辑投影，
`Geometry/SF_blockMeshWorkspace.*` 负责 dictionary 和 block cells/grading 交互，
`IO/SF_blockMesh.*` 是显式几何格式转换。标签栏统一驱动当前场景。

Geometry 可显式导入和监听 blockMeshDict，写入已注册的 `mesh/generation.yaml`。
Mesh 在同一文档中编辑 cells、grading、nGhost 和 patch。Mesh 顶栏右端的「生成网格」
调用 `sonicSolver createMesh GENERATION OUTPUT.sfm`，只读取网格声明。
GUI 生成成功后更新 SFM 和 `mesh/mesh.yaml`，求解配置文件不参与这条生成链路。
布种预览只绘制着色外壳和按 grading 排列的黄色边种点。

算例根目录的 `log` 以 UTF-8 JSON Lines 追加记录 GUI 操作，包括打开算例、
保存声明、草图和网格编辑以及进程命令。Geometry 的「撤回删除」恢复当前
会话内最近删除的 Body 或草图。保存过的新几何编辑会使较早的文件快照失效。

Solver 新增 Qt WebEngineWidgets 依赖以离线渲染 WHAT 的 MathML。LaTeX 子集编辑仅能写回
已声明的 add 方程；Algorithm 图展示编译 HOW，可调整显式 execution 同作用域顺序。
预制模型/算法模式下 Solver 只读。其他边界见 [实现记录](../../../docs/gui-four-workspaces.md)。
本轮只有生产构建，没有运行界面验收或数值测试。


## Geometry 中的 Sketch 和 Body

上方按钮依次为模式切换、点、直线、弧线、裁剪、拉伸和旋转。草图工具仅在 Sketch 启用。
左侧输入两个 XYZ 点，Point 1 在平面上，法向由 Point 1 指向 Point 2。应用后相机锁定为
平面的正交正视图，滚轮缩放，中键平移。点工具可单击放点，也可输入平面局部坐标
`u, v` 或位于平面上的 `x, y, z`。绘线按起点、终点，绘弧再多选一个经过点。
靠近现有点时吸附。裁剪按当前线或圆弧的交点与标记点切分，移除点击的一段。

切到 Body 后，左侧列出闭合轮廓并在 VTK 中高亮当前选择。四边轮廓每个拉伸截面生成
一个 hex，四边须有四个不同的凸角。完整圆须由同心、同半径的圆弧闭合，例如两条半圆。
圆截面生成中心一块和外围四块。拉伸长度用物理坐标单位，正方向沿草图法向。
旋转由两个 XYZ 点定义有向轴，角度采用右手规则，每段最多 90°，完整一周复用接缝顶点。
切过轴或生成退化、翻转 hex 的轮廓会报错。

实体默认追加，也可在操作窗口选择替换拓扑及几何 patch。成功后同一份已注册的
`mesh/generation.yaml` 驱动 Body 预览、Mesh 和字典导出。勾选导出后选择
`blockMeshDict` 的写入路径。每条弧边只保存两个顶点引用和一个经过点。
草图保存在当前会话，Body 提交后保存实体。新实体的布种和初边值可在 Mesh 与 Setting 配置。

## 组合应用与独立应用

| CMake target / 安装 component | 页面 | GUI 依赖 |
| --- | --- | --- |
| `sonicGui` | Geometry、Mesh、Solver、Setting | Qt Widgets、VTK、Qt WebEngine |
| `sonicGeometry` | blockMeshDict、几何拓扑 | Qt Widgets、VTK |
| `sonicMesh` | cells/grading、网格生成 | Qt Widgets、VTK |
| `sonicSolverEditor` | WHAT / WHICH / HOW / STATE 编辑 | Qt Widgets、Qt WebEngine |
| `sonicSetting` | 模型、场、预制、网格模型及后处理 | Qt Widgets、VTK |

各页面独立持有控件和显示生命周期。MainWindow 负责组装标签，Controller 与 CaseProject
维护共享项目会话和 native 保存。独立 Solver 编辑器直接允许四轴编辑。组合应用继续由
Setting 控制预制/自定义编辑锁。多个应用可以依次打开同一个 native case。保存期间使用
算例内的文件锁。若某个待写文档在其他进程中已更新，保存会要求重新打开算例。

`BUILD_GUI=ON` 默认配置以上五个目标。只想配置其中一个时设置
`SONIC_GUI_APPS`（多个目标用分号分隔）。例如仅构建 Solver 编辑器：

```sh
cmake -S . -B build-solver-editor -DBUILD_GUI=ON -DBUILD_TESTS=OFF -DSONIC_GUI_APPS=sonicSolverEditor
cmake --build build-solver-editor --target sonicSolverEditor
cmake --install build-solver-editor --component sonicSolverEditor --prefix "$PWD/dist"
```

组合发布的安装 component 是 `sonicGui`，替换上面最后两行的 target/component 即可。
正常构建的 macOS Bundle 带独立标识。启用 `BUILD_CLI` 时，Mesh、Solver 编辑器、Setting
及组合应用一并携带同版本的 `sonicSolver` 命令行助手。Geometry 打开和编辑算例无需
启动命令行助手。禁用 `BUILD_CLI` 时，运行和网格生成使用环境中的 `sonicSolver`。

macOS 发布暂存可在配置时启用 `-DSONIC_GUI_DEPLOY_MACOS=ON`。安装相应 component 时
调用所选 Qt 的 `macdeployqt` 收集依赖和插件并做本地临时签名。请将 `--prefix` 指向支持
框架符号链接的磁盘，例如 APFS 上的发布目录。发布前仍需使用发行环境对依赖、正式签名、
独立运行和实际交互做验收。MPI case 还需要有效的 MPI 运行环境。
