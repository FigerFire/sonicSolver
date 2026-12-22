# 2026-12-15 多维 ILW 与圆柱验收

使用既有 build/sonicSolver，SHA256 为 5ffb3ff68dea496c6291ebb2e4b2dba6d473fe8e2a8cff3241506d17b2b82f83。本轮未改生产源码或重建。所有算例单块串行，初始 t=0，输出初值。目录名相对 test/ilw1215。每例输入在同名目录，日志为 run.log，场在 result/。无内部 stage 快照。以下是空目录副本复现命令，两个阶数的生成脚本已合并为 verify.py。

```sh
python3 verify.py --order 7 >metrics.txt
python3 verify.py --order 9 >nine.txt
mkdir ../regression1215
(cd ../regression1215 && python3 ../validation1215/verify.py >metrics.txt && cmp metrics.txt ../validation1215/metrics.txt)
python3 -c "import shutil;shutil.copytree('../IBM/cylinderFlowViscousGhost','cylinder',ignore=shutil.ignore_patterns('result','._*'))"
sed -i '' 's/preset: compressible/preset: conservativeExplicit/' cylinder/solvers/equations.yaml
../../build/sonicSolver run cylinder >cylinder/run.log 2>&1
python3 cylinder.py >cylinder.txt
```

## 二维扩散率

脚本逐例执行 ../../build/sonicSolver run 目录名。从 ../validation1215/constantN 复制，替换 WHICH、边界重构、初边值，ILW9 增加一层 ghost。N 为目录数字后缀。域 [0,1]² × [0,0.01]，按一致单位，N×N×1 单元，(N+1)×(N+1)×2 节点。两场均解 q_t=D Δq，dye 和 salt 的 D 分别为 0.03、0.08。无流动、EOS、IBM 或源项。Central6、forwardEuler、CFL 0.5、最大 dt 0.0001，设置并实际一步至 0.0001，每步输出 nativePair。前后 empty。

- mixed16、mixed32、mixed64 用 ILW7、NG=4。两场初值均为 1+0.2 sin(2πx)cos(2πy)，左右定值 1，时间导数为 0，上下零梯度。
- corner16、corner32、corner64 同阶，初值改成 1+0.2 sin(2πx)sin(2πy)，四边定值 1，时间导数为 0。
- ninemixed16、ninemixed32、ninemixed64 和 ninecorner16、ninecorner32、ninecorner64 分别对照上述同名组，改 ILW9、NG=5。

全节点比较 (q¹−q⁰)/dt 与 −8π²D(q⁰−1)，包括边和角。两种面组合的最大误差相同。[ILW7 记录](metrics.txt)和[ILW9 记录](nine.txt)按 dye、salt 列出最大绝对误差与加密阶。

|阶数|N=16|N=32|N=64|末次观测阶|
|---|---|---|---|---|
|7|8.51e-6 / 2.27e-5|3.41e-7 / 9.09e-7|1.13e-8 / 3.00e-8|4.919 / 4.919|
|9|3.03e-6 / 8.08e-6|4.82e-8 / 1.28e-7|7.56e-10 / 2.02e-9|5.994 / 5.993|

ILW7 趋近五阶，当前两次加密均未达到严格五阶门槛。ILW9 两次均超过五阶。仅验收空间扩散率，不外推到时间精度、长期稳定性、变系数一般壁面、三维或 MPI。

## 原有回归

../regression1215 下 ilw16、ilw32、ilw64、ilw128 和 constant16、constant32、constant64、variable16、variable32、variable64 均由[原脚本及逐例配置](../validation1215/README.md)原样复跑，仅换本轮二进制与输出目录。前四例均完成 200 步至 0.02，末帧逐字节相同。后六例各一步至 0.0001，常系数、变系数误差和积分变化与[原记录](../validation1215/metrics.txt)逐字节一致。首次在 replay 子目录执行因相对输入路径不符，在启动求解前退出，已改在同级目录执行。

## 圆柱

legacy 是 ../IBM/cylinderFlowViscousGhost 原输入副本，旧 compressible 预设在解析时被拒绝，未推进。cylinder 仅将方程预设显式迁移为 conservativeExplicit。保持原始输入目录不变。域 [0,100]×[0,20]×[0,0.1]，100×20×1 单元，101×21×2 节点，NG=3。按输入一致单位，STL 圆柱轴线约 (20,10)，直径约 10，z 从 −2.5 到 2.5。单 rank，split=[1,1,1]。

求解 ρ、ρU、ρE 的质量、动量及能量方程，perfectGas/hConst，γ=1.4，R=287.05，μ=1.7894e-5，Pr=0.72。初始及左侧固定 U=(2.36643,0,0)，p=101325，ρ=1.225，右侧及 sideWalls 零梯度，frontBack empty。DNS，保留的 k=0.005、epsilon=0.0005 未参与输运。classicalRK4，StateWENO5 特征重构、LaxFriedrichs 共享通量、Central2 黏性与导热。外边界 Linear。GhostCell IBM 静止无滑移绝热，ConstrainedPolynomial，近壁显式指定 LowOrder，未启用 ILW。CFL 0.3，最大 dt=1e-5，终时 0.02，无步数上限，每 0.01 输出。检查 PVD 和全部 VTS 数值有限性，极值统计仅取 vtkGhostType=0。未验证阻力、脱涡频率或壁面误差。

实跑 2000 步至 0.02，0、0.01、0.02 三帧均有限。[逐帧统计](cylinder.txt)显示末帧 4102 个未隐藏节点、138 个 ghost、2 个内部节点。末帧未隐藏节点 ρ 为 1.21942–1.23155，p 为 100696.34–102026.22，T 为 287.586–288.708。
