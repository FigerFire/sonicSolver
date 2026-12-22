# 2026-12-14 压力矩阵与标量扩散验收

路径均相对 test/validation1214。基线输入来自[上一轮](../validation1213/README.md)生成的 longSST 与 ilw16、32、64、128。若本地没有这些输入，在 test/validation1213 空算例目录环境按原报告运行 setup.py 和 cases.py，并运行 ilw16 生成对照末帧。独立副本均不覆盖已有目录。各例日志见目录内 run.log，场与矩阵见 result/。无 IBM，无 MPI，单块串行。大文件仅留在本地。

## 先审计压力

沿用上一轮二进制 5e93ab2401f6222d714d4cfb86c035773361f8e51177974a9cf5c1599cc18cc6。pressure 复制 longSST 输入，唯一变化为打开串行追踪。

```sh
python3 -c "import shutil; shutil.copytree('../validation1213/longSST','pressure',ignore=shutil.ignore_patterns('result','*.log'))"
SF_PRESSURE_TRACE_DIR="$PWD/pressure/result/trace" SF_PRESSURE_TRACE_STEP=9999 ../../build/sonicSolver run pressure >pressure/run.log 2>&1
python3 pressure.py >pressure.txt
cmp pressure/result/Poiseuille_010000.vts ../validation1213/longSST/result/Poiseuille_010000.vts
```

启动通道域 [−0.5,0.5]² × [0,0.01] m，16×16×1 单元，17×17×2 节点。常密度连续性约束、动量、fixedVolume SST k 与 ω 输运，湍黏度反馈动量，无能量。ρ=1，μ=0.1，Pr=0.72，初始 p=101325、U=0、k=0.001、ω=1。左右定压 101325.05/101324.95，ρ 固定 1，U 零梯度。上下静止无滑移，p、ρ 零梯度。四面 k、ω 固定初值，前后 empty，无 ILW。partitionedFixedEuler，PISO 一预测两校正，无额外非正交校正，RhieChow、primitiveUpwind1、Central2 黏性，SST 用修正体积通量一阶迎风与算术面 Central2。CFL 0.5，最大 dt 0.0001，设置并实际从 0 到 1 s 共 10000 步，初值及每 500 步输出。压力 HYPRE flexGMRES 与 BoomerAMG，相对容差 1e-10，绝对容差 1e-12。

SF_pressureOperators::assemblePressure 用正面响应之和作对角，邻点取负，右端为负净流出。定压面保留对角贡献。SF_hypreBackend.cpp 在调用 Krylov 前以绝对或相对判据检查初值。用 [pressure.py](pressure.py) 从 result/trace/state-*-accepted-matrix.csv 按原始 GlobalDof 重建两次末校正。每次 450 行，正对角、负非对角、对称、弱对角占优，60 行严格占优，每个连通分量均可达严格占优行。

|从零计步|右端二范数|复算残差二范数|相对残差|最大修正量|
|---|---:|---:|---:|---:|
|0|4.033e-14|4.033e-14|1|0|
|9999|5.5905e-13|5.5905e-13|1|0|

零初值使残差等于右端，绝对容差已满足。末次散度 2.41305e-9 是单位体积的最大值，与矩阵右端二范数量纲和归一化不同。[迭代分布](pressure.txt) 中 20000 次校正有 15763 次零迭代。只独立复算表中两次。重跑末帧字节完全一致。未检查纯 Neumann 参考行、分布式矩阵或每次非零迭代的终残差。压力算法和容差未改动。

## 显式纯标量扩散

```sh
cmake --build ../../build --target sonicSolver -j 6 >build.log 2>&1
python3 verify.py >metrics.txt 2>verify.log
../../build/sonicSolver explain high16 >explain.log 2>&1
```

最终 build/sonicSolver SHA256 为 21b0a1bde758c88c18b42890c9a1d1324757caf3cb1ad8eca4f5143b0076edba。[verify.py](verify.py) 逐例调用 ../../build/sonicSolver run 目录名。[实测数据](metrics.txt) 依次列目录、场、全节点最大绝对误差、加密阶、RMS。无内部 stage 快照。

域 [0,1] × [0,0.25] × [0,0.01]，按一致单位，N×4×4 均匀单元，(N+1)×5×5 节点，横向均 empty。纯 q_t=D q_xx，无流场、物性闭合、对流或源项。节点初值取以下解析解 t=0 的值。

- dye 为 1−x+0.2 sin(kx) exp(−0.03 k²t)，D=0.03，左右固定 1 和 0，时间导数均零。
- salt 为 1+0.25 cos(kx) exp(−0.08 k²t)，D=0.08，两端零法向梯度。

各目录数字后缀为 N。除下列例外，均 classicalRK4、CFL 0.5、最大 dt 0.0001，设置并实际从 0 到 0.02 共 200 步，初值与第 200 步写 nativePair。

|目录|相对同 N 的 ilw 基线|验证结果|
|---|---|---|
|baseline16|原 Central2、ILW5、NG=3，k=π|末帧逐字节相同|
|reject516|N=16，仅改 Central6，保留 ILW5|绑定时按预期拒绝，未推进|
|high16、high32、high64、high128|Central6、ILW7、NG=4，k=π|32→64 两场 6.13、7.08 阶，128 已接近舍入误差|
|wave16、wave32、wave64、wave128|同 high，将 k 改为 3π|16→32 为 4.81、7.01 阶，32→64 为 5.99、7.04 阶，64→128 为 6.56、7.15 阶|
|cfl128|同 high128，最大 dt 0.001，终止步 2，每步写|两步均 0.000126，终时约 0.000252，先触发步数上限|

初次调试副本 initial 与 ng3 含相同的 baseline16 和 reject516，前者分析脚本误读日志格式，已修正。ng3/high16 仅保留三层 ghost，网格读取阶段按预期拒绝。firstBuild 与 secondBuild 保存此前同配置的独立结果，最终与 secondBuild 的 metrics.txt 完全一致。

## 实现与范围

只改变空间离散选择及对应显式步长。WHAT、STATE、边界准备 → stage RHS → RK 提交顺序、存储、工作区、通信与依赖方向不变。WHICH 增加 ScalarDiffusionCentral6，复用现有显式标量后端。SF_formulaCentral6.h 在均匀线上用半径 3 的中心差分，内点六阶。ILW7 的外点误差经过二阶导数除以 h²，近壁设计精度为五阶。时间步选择及 stage 核验采用内部无量纲谱半径的一半 136/45，cfl128 预期 dt=0.5/((136/45)×0.08×128²)。未证明全部边界闭合的稳定区间。观测高于六阶的结果只适用于当前解析解。未验收 ILW9、其他时间配方、多维、变系数、流动黏性或 MPI。
