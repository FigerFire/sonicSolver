# 刚体叶轮最近面复用对照

四组从 [motionCycle](../motionCycle/README.md) 同名目录复制 case.yaml、fields、models、solvers、mesh。仅改变最近面查询和计数，旧结果原地保留。构建用仓库根 cmake --build build --target sonicSolver -j 8，日志 build/localMotion2.log。下列命令在本目录的干净复现副本中执行。各组 run.log 和 result/impellerWall_*.vts 在组内，无独立 checkpoint。

```sh
export TMPDIR=$PWD
for c in stage step cover cycle; do
  mkdir $c
  cp -R ../motionCycle/$c/{case.yaml,models,fields,solvers,mesh} $c/
  (cd $c && ../../../../build/sonicSolver run . >run.log 2>&1)
done
python3 review.py >evidence.txt
```

单块串行 1×1×1，Cartesian x,z 均 ±0.154 m，y 为 [0.18,0.56] m，32×40×32 单元，33×41×33 节点，间距 (9.625,9.5,9.625) mm，halo 3。原始 impellerWall.stl 乘 0.001，37032 面，半径约 0.11372 m，y 为 [0.23870001,0.49970001] m。绕原点 +Y 轴右手 60 rpm，零平移，motionCFL=0.5。

densityBase 以 ρ、ρU、ρE 推进质量、动量、总能量。perfectGas γ=1.4、R=287.05、hConst、μ=1.7894×10⁻⁵ Pa s、Pr=0.72，DNS，无额外输运、MRF 或压力校正。静止空气 ρ=1.225 kg/m³、p=101325 Pa。Left、Right、sideWalls、frontBack 所有外面 ρ、U、p 均 Linear zeroGradient。三维绝热无滑移二次 ConstrainedPolynomial，近壁 LowOrder，未启用高阶 ILW。classicalRK4，StateWENO5 特征重构，共享面 LaxFriedrichs，CENTRAL2。startTime=0，endTime=0.001 s，CFL=0.3，初始和每步输出。按 endStep 停止，实际 dt 均等于 maxDeltaT。RK4 阶段时间分数 0、½、½、1。

前三组均 3 步、dt=1e-8 s，止于 3e-8 s。stage 是原姿态，逐阶段更新。其余步末更新，step 预转 0.0013328312233208803 rad，第二步暴露四点。cover 预转 0.0010013962529897389 rad，第二步覆盖四点。cycle 预转 0.992609077976164 rad，改为 16 步、dt=2e-6 s，止于 3.2e-5 s，第 2、6、7 步分别新增 4、覆盖 3、覆盖 1。

[逐帧统计](evidence.txt)中 BVH 和直接投影只统计初始化后的最近面查询，不含可见性线段查询和射线。每组初始化均全查 44649 点。计时覆盖 SDF 分类段，未包括投影计划和流场推进。节点和分量依次是密度、三分量动量密度、总能量密度。未作体积积分、壁面功和外边界通量平衡，不能从中推断物理守恒误差。未覆盖 MPI、长程旋转、独立通量或高阶运动壁。

四组 29 帧及所有迁移日志逐字节一致。stage、step、cover、cycle 减少的完整最近面搜索分别为 35610、17434、17474、29247 次，占 13.29%、13.02%、13.05%、4.09%。cycle 迁移净密度节点和变化 −0.00250976，全程 +0.277144。没有同条件优化前速度基准，不能声称整体加速。
