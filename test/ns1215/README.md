# 2026-12-15 黏性与热传导验收

构建命令为仓库根目录下 `cmake --build build --target sonicSolver -j 8`，最终日志 test/ns1215/build4.log，成功，另有两条 JSON 比较弃用警告。最终二进制 SHA256 为 6259fe68a9b2869b4cfc93d2d1db98dab1749a39c1ee6dcb1883c2601417f68f。以下命令在 test/ns1215 执行。脚本要求无同名输出目录，不覆盖基线。每例输入在对应目录下，运行命令为 ../../build/sonicSolver run 目录名，日志为 run.log，场与 PVD 在 result/。preliminary 存放修正配方显示名称与 CFL 系数前的同配置试跑，不作为最终证据。

```sh
clang++ -std=c++17 -O2 -I../../src manufactured.cpp -o manufactured
./manufactured >metrics.txt
./manufactured oblique >oblique.txt
python3 uniform.py >uniform.txt
python3 cases.py
python3 ../ilw1215/cylinder.py >cylinder.txt
```

## 直接调用生产面通量核

[manufactured.cpp](manufactured.cpp) 在 [0,2π)² 取 N×N 周期点，N=16、32、64、128。坐标及物性按一致单位。相位 θ=x+b y，两例分别取 b=1、2。直接在轴向与横向采样解析场，U=(sinθ, cosθ, sinθ)，T=3+sinθ，μ=2+0.1sinθ，κ=3+0.2cosθ。以 r=(1,b,0) 和撇号表示相位导数，A=|r|²U′+r(r·U′)/3，动量解析值 M=(μA)′，热传导 H=|r|²(κT′)′，总能量 U·M+μU′·A+H。另将速度清零单测 H。逐点比较正负面通量差除以网格间距。无时间推进、对流、边界填充、EOS、IBM、MPI 或文件场输出。

[同频](metrics.txt)和[斜波](oblique.txt)各行先列 N，再按三个动量分量、总能量、独立热传导依次列最大绝对误差与加密阶。64→128 的观测阶分别为 5.993、5.992、5.994、5.980、5.990 和 5.969、5.977、5.979、5.963、5.973。两例后两次加密均超过五阶。结果只适用于生产面通量核的光滑空间离散。

## 整机算例

三例均复制 test/IBM/cylinderFlowViscousGhost，正式方程预设已从 compressible 迁至 conservativeExplicit。共同设置如下。单块串行 [1,1,1]，域 [0,100]×[0,20]×[0,0.1]，100×20×1 单元，101×21×2 节点，NG=3。坐标按输入一致单位。质量、动量、总能量，主变量 ρ、ρU、ρE，perfectGas/hConst，γ=1.4，R=287.05，μ=1.7894e-5，Pr=0.72，DNS。文件中的 k、epsilon 不推进。初始及左侧固定 U=(2.36643,0,0)，p=101325，ρ=1.225，右侧和 sideWalls 零梯度，frontBack empty。外边界 Linear，无 ILW。classicalRK4，StateWENO5 特征重构、LaxFriedrichs 共享通量，CFL=0.3，最大 dt=1e-5，初时 0，写初值，无步数上限。

- uniform 取消几何和 IBM 注册，选择 CENTRAL6，终时和写间隔均为 1e-5。实际一步到终时。日志确认两个扩散项都使用 central6Explicit 与半径 3。[初末最大差](uniform.txt) 为密度、压力和总能量密度零，速度分量最大差 1.49e-16。只证明常场保持与调用链。
- reject 保留圆柱，仅改 CENTRAL6。圆柱轴线约 (20,10)，直径约 10，STL 的 z 范围 [−2.5,2.5]。GhostCell IBM 静止无滑移绝热，ConstrainedPolynomial、LowOrder，未启用 ILW。终时 0.02、写间隔 0.01。编译期按预期拒绝，提示 immersed.ghost 需要 CENTRAL2，未推进。
- cylinder 保留正式输入，与 reject 的唯一区别是 CENTRAL2。与[上轮已迁移副本](../ilw1215/README.md)在同一网格和时间比较三帧 VTS 全文件，另按 PVD 检查有限性与未隐藏节点极值。未比较每个内部阶段、力系数或尾流频率。未测试两个 SST 配置。

cylinder 实跑 2000 步至 0.02，0、0.01、0.02 三帧 VTS 全部与冻结副本逐字节一致。[逐帧统计](cylinder.txt)中每帧都有 4102 个未隐藏节点、138 个 ghost、2 个内部节点，所有数组有限。
