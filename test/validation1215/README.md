# 2026-12-15 对称扩散与一维回归

在仓库根执行 `cmake --build build --target sonicSolver -j 6` 构建成功，日志 build/central6even.log。
二进制 SHA256 为 d3a77b12f5ce74ff998431671b24a908d0b515641024580755669104eb92064d。
在 test/validation1215 的无同名算例工作副本执行 `python3 verify.py >metrics.txt 2>verify.log`。
[脚本](verify.py) 依赖[上一轮](../validation1214/README.md)的 high16/32/64/128 输入与末帧，
逐例执行 `../../build/sonicSolver run 目录名`，日志在各目录 run.log，场为 result/nativePair_*.vts。
[测量记录](metrics.txt) 与脚本保留，场和日志本地保存。无内部 stage 快照。
全部单块串行，均匀 Cartesian，NG=4，尺寸按一致单位，初始 t=0 并写初值，CFL=0.5，
最大步长 0.0001。仅两个标量扩散方程，无流场、对流、源、EOS、IBM 或湍流。

## 二维空间制造解

从 ../validation1214/high16 复制注册输入，替换网格、初边值、方法与时间控制。
目录后缀 N 对应 [0,1]² × [0,0.01] 上 N×N×1 单元，(N+1)²×2 节点。
前后 empty，左右上下两个标量均 symmetry，Linear 配置，无 ILW。
WHICH 为 ScalarDiffusionCentral6Even。令 k=2π，初始 dye=q=1+0.2 cos(kx)cos(ky)，
salt=s=0.03+0.01 cos(kx)。s 解常系数 0.08 的扩散，q 解 div(D grad q)。
constant 取 D=0.03，variable 将 s 的量纲设为长度²/时间并绑定 D=s 的 Stage 值。
设置和实跑均为 forwardEuler 一步至 0.0001，每步输出。用全节点 (q¹−q⁰)/dt
对照初始解析扩散率 −0.4 k²D cos(kx)cos(ky)，变系数另加 0.002 k²sin²(kx)cos(ky)。
这样直接测空间算子，不据此推断时间精度。按两 z 平面平均、两轴梯形积分检查单位面积积分变化。

|目录|扩散率最大绝对误差|加密阶|q 积分变化|s 积分变化|
|---|---:|---:|---:|---:|
|constant16|3.029e-6|—|−1.648e-17|4.337e-19|
|constant32|4.819e-8|5.974|−6.072e-18|4.337e-19|
|constant64|7.563e-10|5.994|1.870e-18|5.421e-20|
|variable16|3.360e-5|—|−9.975e-18|4.337e-19|
|variable32|5.610e-7|5.904|−2.168e-19|4.337e-19|
|variable64|8.914e-9|5.976|−1.057e-18|5.421e-20|

判据为每次加密阶大于 5，两场积分变化绝对值小于 1e-13。六例均满足。
未验证长期稳定性、间断 D、一般非对称边界、三维、MPI 或 NS 应力。

## 一维冻结回归

ilw16、ilw32、ilw64、ilw128 分别从同后缀 high 复制，未改变任何输入。
域 [0,1] × [0,0.25] × [0,0.01]，N×4×4 单元，(N+1)×5×5 节点。
dye 初值 1−x+0.2 sin(πx)，D=0.03，两端定值 1、0 且时间导数为零；
salt 初值 1+0.25 cos(πx)，D=0.08，两端零梯度。横向 empty。
ScalarDiffusionCentral6、ILW7、classicalRK4，配置和实际均 200 步至 0.02，每 200 步输出。
四例各自的 nativePair_000200.vts 与对应冻结文件逐字节一致。未比较每个内部阶段。
