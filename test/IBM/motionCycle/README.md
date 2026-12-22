# 叶轮覆盖和连续跨界短程验收

仅运行现有 build/sonicSolver，无生产修改或重新构建。[逐帧数值](evidence.txt)记录流体节点极值、速度二范数、相邻帧共同流体节点的最大压力与速度变化、五分量节点和及迁移增量。[几何预测](angles.txt)每项是预计步数、VTS 从零开始的节点编号和事件前是否在固体内。预测与实际步号和全部 12 个变化节点相符。

## 共同设置

各组在本目录下独立保存输入、run.log 与 result/impellerWall_*.vts，无独立 checkpoint。来源 ../motionCheck/stage 和 step，原叶轮来自 test/createMesh/mesh/impellerWall.stl，坐标乘 0.001 转 m，37032 面，半径约 0.11372 m，y 为 [0.23870001,0.49970001] m。固定单块 x,z 各 ±0.154 m，y 为 [0.18,0.56] m，32×40×32 单元，33×41×33 节点，间距 (9.625,9.5,9.625) mm，halo 3，串行 1×1×1。

densityBase 以 ρ、ρU、ρE 推进连续性、动量、总能量。perfectGas γ=1.4、R=287.05、hConst、μ=1.7894×10⁻⁵ Pa s、Pr=0.72，DNS，无额外输运、MRF 或压力校正。静止空气 ρ=1.225 kg/m³、p=101325 Pa。Left、Right、sideWalls、frontBack 所有外面 ρ、U、p 均 Linear zeroGradient。三维绝热无滑移二次 ConstrainedPolynomial，近壁 LowOrder，未启用高阶 ILW。classicalRK4，StateWENO5 特征重构，共享面 LaxFriedrichs，CENTRAL2。绕过原点的 +Y 轴右手 60 rpm，零平移，motionCFL=0.5。startTime=0，endTime=0.001 s，CFL=0.3，输出初始与每一步。均按 endStep 停止，实际 dt 均等于 maxDeltaT。RK4 阶段时间分数 0、½、½、1。

## 各组差异和结果

- stage、step 完整复制同名旧输入，分别为原始姿态逐阶段更新和预转 0.0013328312233208803 rad 后冻结整步几何。各设 3 步、dt=1e-8 s，止于 3e-8 s。八帧均与 ../motionCheck 同名结果逐字节一致。step 第二步新暴露 4 点。
- cover 从 stage 改为步末更新，预转 0.0010013962529897389 rad，仍为 3 步、dt=1e-8 s，止于 3e-8 s。第二步覆盖 4 点，流体数 43974→43970，第三步 RK4 内部检查数 36804→36800，证实退出。共同节点最大逐步压差 0.1314 Pa。
- cycle 从 stage 改为步末更新，预转 0.992609077976164 rad，改为 16 步、dt=2e-6 s，止于 3.2e-5 s。用截面与节点圆轨道交点选择事件密集窗口，各组均从静止空气起算。步 2、6、7 分别新增 4、覆盖 3、覆盖 1。流体数 43982→43986→43983→43982，随后阶段内部检查数 36812→36816→36813→36812。相应事件步共同节点最大压差 15.58、7.62、8.36 Pa，首步 18.94 Pa。末帧压力 101282.59～101424.71 Pa，最大速度 0.28363 m/s。四组输出均有限，流体密度和压力为正。

cycle 迁移净密度节点和变化 −0.00250976，全程密度节点和变化 +0.277144。迁移净总能量密度节点和变化 −657.112，全程 +57654.788。覆盖前瞬时值来自求解器迁移日志，输出帧仅能独立核对分类和新增点。未做切割体积积分、壁面功和外边界通量平衡，不能当成质量或能量守恒误差。运动几何一阶，累计转角仅 0.000201 rad。未覆盖整圈、长时稳定、MPI、独立面通量核查或深层实体转流体。

## 复现

在干净的同级目录中保留 setup.py、review.py 及相邻原案例。使用 zsh。

```sh
export TMPDIR=$PWD
for c in stage step; do
  mkdir $c
  cp -R ../motionCheck/$c/{case.yaml,solvers,models,mesh,fields} $c/
  (cd $c && ../../../../build/sonicSolver run . >run.log 2>&1)
done
python3 setup.py >angles.txt
for c in cover cycle; do
  (cd $c && ../../../../build/sonicSolver run . >run.log 2>&1)
done
python3 review.py >evidence.txt
```
