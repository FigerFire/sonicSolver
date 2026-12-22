# 2026-12-13 数值验收

本轮只增加测试输入生成、独立内核驱动、结果分析和记录。生产代码、公共接口、依赖、状态和工作区归属、执行顺序、MPI 与数值算法均未修改。沿用已有 build/sonicSolver，SHA256 为 5e93ab2401f6222d714d4cfb86c035773361f8e51177974a9cf5c1599cc18cc6。本轮仅重新编译独立内核测试。

## 复现及证据

在 test/validation1213 下从无同名算例的工作副本执行。生成脚本拒绝覆盖已有目录。每个下列算例名就是相对路径，输入见其 fields、mesh、models、solvers，日志为 run.log，场为 result/ 下的 VTS。未保存内部 stage checkpoint。日志和大场留在本地，[逐项数据](metrics.txt)和[内核数据](ghost.txt)保留。全部从 t=0 开始并输出初值，长度和时间按输入一致单位解释，通道与激波管按 SI 解释。均无 IBM 或移动壁面。

```sh
python3 setup.py
python3 cases.py
python3 channel.py
for d in longSST laminar sod1 plain16 plain32 plain64 plain128 ilw16 ilw32 ilw64 ilw128
do
  ../../build/sonicSolver run "$d" >"$d/run.log" 2>&1 || exit 1
done
mpirun -np 2 ../../build/sonicSolver run sod2 >sod2/run.log 2>&1
mpirun -np 4 ../../build/sonicSolver run sod4 >sod4/run.log 2>&1
python3 kernel.py >compile.log 2>&1 && ./ghost >ghost.txt
python3 metrics.py >metrics.txt
```

## 两标量扩散

cases.py 分别从 ../acceptance1213/final/plain 和 ilw 复制注册输入，替换网格、初值与时间控制。单块串行，域 [0,1] × [0,0.25] × [0,0.01]，N × 4 × 4 个均匀单元，(N+1) × 5 × 5 节点，三层 ghost。横向四面 empty。只解 q_t = D q_xx，无流动、EOS、对流或源项。两场在各节点取下式 t=0 的值。

- dye 为 1−x+0.2 sin(πx) exp(−0.03π²t)，D=0.03，左右固定 1 和 0，边值时间导数均为零。
- salt 为 1+0.25 cos(πx) exp(−0.08π²t)，D=0.08，两端零法向梯度。

classicalRK4，ScalarDiffusionCentral2，plain 用 Linear，ilw 用 ILW5。CFL 0.5，最大步长 0.0001，终止与实跑均为 200 步、t=0.02，每 200 步写 nativePair。以下为终帧对解析解的全节点最大绝对误差。metrics.txt 同列加密阶 log₂(E粗/E细) 和 RMS。

|目录|N|dye|salt|
|---|---:|---:|---:|
|plain16|16|3.778e-6|1.247e-5|
|plain32|32|9.453e-7|3.120e-6|
|plain64|64|2.364e-7|7.802e-7|
|plain128|128|5.910e-8|1.951e-7|
|ilw16|16|3.778e-6|1.197e-5|
|ilw32|32|9.453e-7|3.092e-6|
|ilw64|64|2.364e-7|7.794e-7|
|ilw128|128|5.910e-8|1.950e-7|

最后一次加密阶为 1.9985–1.9999。两套 dye 最大误差相同，salt 粗网格略有差异。二阶内部离散下，这组结果仅支持整体二阶。

## 独立 ILW 内核

ghost.cpp 直接链接生产 SF_boundaryClosure.cpp.o，kernel.py 从 build/compile_commands.json 取得编译选项，完整命令见本地 compile.txt。外法向坐标 x，解析解 exp(x+0.03t)，t=0 处 x=0 固定值 1，时间导数 0.03，D=0.03，法向对流速度 0。normalPolynomial 取阶数 5、四个内部点 −jh，比较三层外点 jh 与 exp(jh)。h=1/N，N 为 8、16、32、64、128。三层末次最大点误差依次 2.63e-12、4.22e-11、2.14e-10，末次加密阶均约 4.99。仅覆盖标量 Dirichlet 内核，无全场推进、并行或 EOS。

## 启动通道

longSST 与 laminar 均取 ../acceptance1213/final/sst，单块串行，域 [−0.5,0.5]² × [0,0.01] m，16 × 16 × 1 单元，17 × 17 × 2 节点。常密度连续性约束和动量，主变量 p、U，rhoConst ρ=1，μ=0.1，Pr=0.72，未解能量。初始 U=0、p=101325。左右定压 101325.05、101324.95，ρ 固定 1，U 零梯度。上下静止无滑移，p、ρ 零梯度。前后 empty，无 ILW。PISO 一次预测两次压力校正，无额外非正交校正，RhieChow、primitiveUpwind1、Central2 黏性。压力用 HYPRE flexGMRES 和 BoomerAMG，相对/绝对容差 1e-10、1e-12。CFL 0.5，最大步长 0.0001，两例均设置并达到 10000 步、t=1 s，每 500 步写 Poiseuille，各 21 帧均有限。

- longSST 只延长时间和调整输出。partitionedFixedEuler，fixedVolume k–ω SST，修正体积通量一阶迎风、算术面系数 Central2，湍黏度反馈动量。初始及四个非空面固定 k=0.001、ω=1。末帧最大 Ux=0.07660282，k 在 [0.000951414,0.001]，ω 在 [0.953616,1]，μt 在 [0.000997690,0.001001684]。初帧闭合前 μt=0。两输运方程共 20000 条收敛记录。末次压力校正前后最大散度均为 2.41305e-9，迭代 0 次、相对残差 1，不能据此认定压力相对容差达标。仅支持本配置运行稳定，固定壁面 k、ω 未经湍流实验校准。
- laminar 通过 channel.py 取消湍流注册和 k、ω 初边值，改 forwardEuler 和 central2Explicit。时间策略也有变化，两算例差值不能单独归因于湍黏度。按压降驱动加速度 0.1、运动黏度 0.1，令 s=y+0.5，瞬态解析 Ux 为 0.5s(1−s) 减去奇数 m 的 4 sin(mπs) exp(−0.1m²π²t)/(mπ)³ 之和。正时间截至 m=39，初值直接取零。每帧比较 x=0 两个 z 平面共 34 点。metrics.txt 依次列时间、全域最大 Ux、解析中心速度、截面最大误差与 RMS。最大全时采样误差 6.359e-5 出现在 t=0.1，末帧最大速度 0.07687624，解析中心 0.07691906，截面最大误差 4.363e-5，RMS 2.654e-5。未做通道网格收敛或稳态判定。

## Sod 分区一致性

cases.py 从 ../acceptance1213/seed 取配置，改用 ../Sod/sodCase/fields/internalField.yaml，重建均匀网格、调整步数与输出。域 [0,1] × [0,0.25] × [0,0.01] m，100 × 10 × 1 单元，101 × 11 × 2 节点，三层 ghost。sod1 串行，sod2 和 sod4 分别按 [2,1,1]、[4,1,1] 分区，仅改变并行设置。质量、动量、总能量守恒，ρ、ρU、ρE，perfectGas、hConst，γ=1.4、R=287.05、μ=0、Pr=0.72。初始静止，x≤0.5 取 ρ=1、p=100000，右侧 0.125、10000。左右及 sideWalls 零梯度，frontBack empty。forwardEuler、teno5Steger、StegerWarming，无黏性或 ILW。CFL 0.3，最大步长 0.001，终止时间 0.01，先抵达 20 步上限，实际 t=7.781054e-5，每 10 步写 seed。

20 步时间与 dt 在日志精度下一致。第 0、10、20 步按坐标对齐 2222 个点，2/4 rank 各有 22/66 个重复节点，所比字段副本差均为零。末帧相对串行最大绝对差依次为 ρ 4.44e-16、p 5.82e-11、三向动量密度 1.225e-13、3.347e-14、0，总能量密度 1.164e-10。metrics.txt 的 range 为各字段最小、最大和未加权节点和。结果支持短程输出一致性，未验证逐位相等、体积分守恒、Riemann 解析误差、内部共享面通量或 GlobalDof 归并。未覆盖 Fast Sweeping、IBM 高阶壁面或压力与 SST 的 MPI 路径。
