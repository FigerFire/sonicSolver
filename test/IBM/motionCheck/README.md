# 指定刚体叶轮跨界验收

输入来自 ../impellerWall，原结果未覆盖。两组均用该目录已缩放到 m 的 STL 与 mesh.sfm。原始文件来自 test/createMesh/mesh/impellerWall.stl，顶点乘 0.001，37032 面，半径约 0.11372 m，y 范围 [0.23870001,0.49970001] m。固定单块 x,z 为 ±0.154 m，y 为 [0.18,0.56] m，32×40×32 单元，33×41×33 节点，间距 (9.625,9.5,9.625) mm，halo 3，串行 1×1×1。

共同求解质量、动量、总能量，densityBase，ρ、ρU、ρE，perfectGas γ=1.4、R=287.05，hConst，μ=1.7894×10⁻⁵ Pa s，Pr=0.72，DNS，无额外输运、MRF、重力或压力校正。静止初场 1.225 kg/m³、101325 Pa。Left、Right、sideWalls、frontBack 所有外面 ρ、U、p 均 Linear zeroGradient。三维绝热无滑移二次 ConstrainedPolynomial，近壁 LowOrder，未启用高阶 ILW。classicalRK4，StateWENO5 特征重构，共享面 LaxFriedrichs，CENTRAL2。绕过原点的 +Y 轴右手 60 rpm，零平移，motionCFL=0.5。startTime=0，endTime=0.001 s，endStep=3，CFL=0.3，maxDeltaT=1e-8 s，输出初始与每一步。两组均三步停止于 3e-8 s，dt 均为 1e-8 s，步内 RK4 时间分数 0、½、½、1。

- stage 保持原始姿态，逐阶段更新，比较 ../impellerWall/result 下旧 Y 轴实现的四帧。
- step 对相同网格先按 y 平面截取 STL，用节点在参考系中的圆轨道与截线求交，找到原固体节点首次暴露角 0.001332925471100488 rad，预转 0.0013328312233208803 rad 后从静止空气起算。步末迁移，第一步在事件前，第二步跨界，第三步检查新节点进入推进。没有模拟预转期间的流动。初始姿态与几何更新时间均有变化，不用两组之差推断时间精度。

仓库根执行构建，以下在空的复现目录内运行，保留 setup.py、review.py 及相邻的原算例。原始与修订版可执行文件路径相同，修订构建日志 build/motionCheck.log。

```sh
mkdir stage
cp -R ../impellerWall/{models,fields,solvers,case.yaml,mesh} stage/
(cd stage && TMPDIR=$PWD ../../../../build/sonicSolver run . >run.log 2>&1)
TMPDIR=$PWD python3 setup.py
(cd step && TMPDIR=$PWD ../../../../build/sonicSolver run . >run.log 2>&1)
TMPDIR=$PWD python3 review.py >evidence.txt
```

初次两组运行记录保存在 initial/{stage,step}/{run.log,result/} 和 initial/evidence.txt。修改前初始帧相同，首步最大速度分量差 8.65664e-6 m/s，压力差 0.00219485 Pa。修改只在 Rodrigues 公式内先合并对角系数，避免对平行于坐标轴的分量分别乘再相加。状态、工作区、通量、阶段时刻、接口、依赖、MPI 均未改。复跑使用 stage、step 各自 run.log 和 result/。未生成独立 checkpoint。

## 复跑结论

stage 四帧密度、压力、能量和分类完全相同，速度分量最大绝对差 1.0843e-19 m/s，动量分量差不超过 1.085e-19。仅初始帧逐字节相同。首个观察到偏差的位置是首步输出，未保存内部子阶段逐项差分。该对照说明旋转算术的细小变化曾被后续计算放大，尚未隔离放大环节。

step 初始 43970 流体、679 Ghost、0 深层固体。2e-8 s 新增 4、覆盖 0，流体节点变为 43974。四点的密度和 4.89999999983、总能量密度和 1013251.09615 与迁移日志一致，完整分量和、范数和极值见 [evidence.txt](evidence.txt)。均为节点和，不是物理质量和能量。第二步最大速度由新点贡献，约 0.689529 m/s，与同位置刚体速度之差最大 9.81e-8 m/s。新点压力约 101324.99313 Pa。第三步内部检查数由 36800 增到 36804，新点压力约 101324.90033 Pa，速度约 0.68905 m/s。共同流体节点每步最大压力变化低于 0.132 Pa。没有观察到单步异常压力峰，不能据此推断长期稳定。

仅验证首次暴露与下一步参与推进。未触发覆盖、深层固体转流体、MPI、独立面通量逐面核对或完整旋转。step 仍是一阶几何时间更新，不具备严格守恒重映射。
