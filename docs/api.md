# 从声明找到执行代码

[完整源码与接口清单](interfaces.md)可直接在仓库中阅读。[文件索引](../build/api/html/files.html)按目录浏览整个生产源码。[类型](../build/api/html/annotated.html)、[成员](../build/api/html/functions.html)与[命名空间](../build/api/html/namespaces.html)可以按 C++ 名称检索。接口页给出返回类型、参数、源文件和可跳转的定义。头文件内联的数值核也在索引中。没有同名头文件的实现可能定义在另一个接口下，例如 `bindScalar` 在 [SF_scalarMethod.h](../src/solver/system/SF_scalarMethod.h) 声明，在 [SF_scalarBinding.cpp](../src/solver/algorithm/scalar/SF_scalarBinding.cpp) 实现。

## 跟踪一次调用

| 想知道什么 | 阅读入口 | 查什么 |
| --- | --- | --- |
| 用户写入的内容如何变成系统描述 | [CaseIO](../src/infrastructure/io/case/SF_case.h)、[组合入口](../src/app/application/SF_compose.cpp) | 分清注册文档、模型声明和已经分配的运行状态 |
| 方程、数据版本、过程、离散分别在哪里 | [WHAT](../src/core/system/SF_formula.h)、[STATE](../src/core/system/SF_stateRegistry.h)、[HOW](../src/core/system/SF_how.h)、[WHICH](../src/core/system/SF_numericalBinding.h) | 从调用标识找到被引用的方程、目标、读取版本及算子位置 |
| 选择何时变为真正要执行的代码 | [数值编译](../src/solver/system/SF_numericalCompiler.cpp)、[计划](../src/solver/system/SF_solvePlan.h)、[执行器](../src/solver/run/SF_planExecutor.h) | 找到调用的算子绑定、编译出的叶节点以及它调用的已注册操作 |
| 场何时可读，谁保存中间量 | [状态实现](../src/solver/system/SF_stateRealizer.h)、[patch 工作区](../src/solver/algorithm/SF_patchWorkspace.h)、[阶段绑定](../src/solver/algorithm/time/SF_stageGroup.cpp) | 区分物理 Q、步首快照、RHS 和阶段发布。检查读者及其存储的寿命 |
| 如何找到同族算法的出口 | [时间 recipe](../src/core/config/types/SF_timeRecipe.h)、[空间 recipe](../src/core/config/types/SF_termRecipe.h)、[对流装配](../src/solver/discretization/convection/SF_div.h) | 时间方法提交阶段权重，WENO 核返回标量重构值，面通量核返回有向通量；几层的输入输出不同 |
| 结果如何共享或输出 | [并行接口](../src/core/interfaces/SF_parallelCoordinatorContract.h)、[残差装配](../src/methods/numerics/structured/SF_residualAssembly.h)、[结果写出](../src/infrastructure/io/SF_resultWriter.h) | 用 COPY 表示同一值的分发，用 SUM 表示独立贡献的累加；写出端只读取已发布结果 |

## 例子：圆柱肩部的一个守恒节点

1. [WeightBuilder](../src/models/ibm/method/ghost/SF_weightBuilder.h) 生成几何及供体计划。[buildViscousWallPlan](../src/models/ibm/method/ghost/SF_viscousWall.h) 为每个 Ghost 返回供体索引和投影权重。几何预处理没有生成未来阶段的速度。
2. [GhostCellIBM::apply](../src/models/ibm/method/ghost/SF_ghostCell.h) 按已绑定的方法调用闭合。本轮圆柱选用 ConstrainedPolynomial。它读取本阶段真实供体的 Q，写回 Ghost 的密度、三分量动量及总能量。外部平直滑移壁的[半控制体准备](../src/solver/boundary/SF_slip.cpp)是另一处代码。
3. [面计划](../src/solver/discretization/convection/SF_facePlan.h) 根据几何和模板确定支撑。流体–Ghost 面可由[相邻态核](../src/methods/numerics/Flux/SF_lowOrder.cpp)计算。Roe 选择进入两态通量计算；其输出是面通量，不直接修改单元速度。实际采用的黏性核从[面梯度](../src/methods/numerics/viscous/SF_viscous.h)计算牵引。
4. [有向面差](../src/methods/numerics/structured/SF_residualAssembly.h)给出指定节点和守恒分量的强残差。[显式阶段](../src/solver/algorithm/time/SF_explicit.cpp)使用阶段配方更新状态。[冻结肩部数据](../test/cylinder-wake/slip-closure/shear-evidence/frozen-shape/result/shoulder-faces.csv)正是在这些接口间比较两种速度基的变化。

## 怎样维护索引

注释组织参考 OpenFOAM v1912 中的 `freestreamFvPatchField.H` 及配套实现。头文件说明对象用途、用法和对外契约，具体数值推导放在实现旁。SonicSolver 沿用现有 Doxygen 标记，公开边界不变。

在仓库根目录执行 `doxygen docs/Doxyfile` 可重建离线 HTML，不需要编译、链接或运行算例。生成物在 `build/api/html/`，不提交。源文件头记录职责；公开声明处说明计算结果、写回位置及有意义的约束。简单同族访问器共用头文件中的接口说明。新增数学或方法时先找到实际声明，避免给索引另造包装 API。

覆盖范围为 `src/` 下非隐藏的 C++ 源文件和头文件，包括 GUI、串行与并行后端，以及当前 case 没有选中的方法。文件索引表示源码存在；具体可执行的组合仍由编译描述及运行绑定决定。测试、算例、构建脚本、生成文件与第三方库不在这份生产 API 中。

离线 HTML 可按需重建。需要同步仓库中的逐文件清单时，从仓库根目录执行以下两条命令。XML 中的声明路径与定义路径用于处理同名文件和一对多实现。

```sh
{ cat docs/Doxyfile; printf '\nGENERATE_XML = YES\nXML_PROGRAMLISTING = NO\nGENERATE_HTML = NO\n'; } | doxygen -
python3 scripts/api-map.py build/api/xml
```
