# 2026-12-17　分侧模板、热边界与三维平壁投影

[局部数值记录](unified-kernel.txt) · [逐例退出码、阶段复算、各帧统计和基线比较](unified-plane.txt)

## 复现和范围

生产构建成功，见 build-unified.log。以下命令在 test/ghost1216 内执行。复现请另选未使用的目录名。独立程序各自的 build.txt、build.log、check、errors.log 和 result/metrics.txt 在对应目录。整机使用 planeUnified.log 首行 SHA256 标识的 sonicSolver，每例目录中有 run.log、result/checkpoints 和 result 下的 VTS。

~~~sh
python3 local.py localUnified >localUnified.log 2>&1
python3 local.py spatial surface >spatial.log 2>&1
python3 cases.py planeUnified >planeUnified.log 2>&1
python3 review.py planeUnified >planeUnified/verified.txt
~~~

localUnified 当时只含 wallKernel、section、operators。当前脚本默认还包含 surface，可显式指定前三项。前三例分别沿用[原报告第 3、4 节](README.md)的变量重排、Poiseuille、Stokes、曲壁、几何拒绝、薄板及加密设置。独立测试均无时间推进、输出周期、外边界或 MPI。operators 新增斜板斜率 0.4、相位 0.37、17×21×1、间距 0.1 的七路对比。保持五阶无滑移绝热和 Central6，逐一切换下表对流，23 个隔断面。改变上侧剪切后下侧残差变化均为零。与各侧解析延拓比较，组合残差最大绝对差 2.655e-13 以内。

spatial/surface 为[独立投影](surface.cpp)，无 EOS、网格求解器或通量。局部平面 y=0，y 朝流体，两个切向 x、z。每阶 r 取 m=r+1，供体为 0.05(i+0.13,j+0.37,k−0.17)，i、k 从 −m 到 m，j 从 0 到 m，目标为 0.05(0.41,−1.63,−0.25)。局部单位，黏度 0.12，阻抗 3。三分量无滑移二次速度与线性压力同时拟合，温度分别绝热、定值 3、法向梯度 −0.41，另测二维正负 0.41。定温光滑解 T=3+y exp(0.4x−1.7y+0.9z) 的步长从 0.08 连续减半至 0.005。末次温度延拓观测阶依次为 2.992、3.982、4.973、5.960、6.735。该指标只针对局部函数值，未测三维 PDE 残差。

## 平壁短步

各目录前缀为 planeUnified/。逐例继承[原报告第 5.1～5.3 节](README.md)的来源、方程、物性、网格、边界、控制和各同名变更，下表列出增量。串行单块，100×20×1 单元，y=4.35 m 处静止无滑移，默认绝热五阶 ViscousCompatibility，外边界 Linear，EulerILW 关闭，特征重构和 Central6。15 个正例均从 0 起以 classicalRK4 实走三步，每步 1e-5 s 并输出，达到 endStep 时为 3e-5 s，配置 endTime 为 0.001 s。14 个反例均在首步前按预期拒绝。

|目录|相对原设置的变化和目的|
|---|---|
|rest、shear、noInitial、shear1～4|保持原设置，检查静止、剪切、初帧开关和阶数。与 planeAcceptance 同名目录比较，忽略文件名进程号，全部 CSV 和 VTS 字节相同|
|state3、state7、teno|从 shear 切换到 StateWENO 的 WENO3、WENO7、TENO5，保持 LF。state7 四层 halo，1420 个分侧支撑面|
|fdWeno|从 rest 改为 FDWENO5 和 LF stencilMax，原拒绝例转正|
|fdSW、fdChar|从 shear 改为 FDWENO5，分别使用 StegerWarming、LF characteristicStencilMax|
|hot、gradient|从 rest 改为 stationaryNoSlip，分别指定 288.2 K 和向流体 0.01 K/m。末帧最大能量密度变化分别为 0.0204173 和 0.000617922 J/m³|
|badTemp|无效壁温，检查输入拒绝。其余 13 个反例沿用同名设置，包括 threeD 仍拒绝三维整机|

首步复算中四个带权残差相消时，高精度求和与顺序求和出现约 5.56e−42 差异。review.py 保留生产顺序的 4 ULP 比较，另按绝对贡献和与状态尺度的较大者检查独立求和。未修改推进算法。没有运行圆柱联合验收、薄壁整机、MPI 或长期稳定性测试。
