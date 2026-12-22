# OpenFOAM 二维可压缩算例转换

三个目录是 SonicSolver 原生 IBM 测试输入。已生成网格，未进行求解、收敛或性能验收。目录名沿用原工况，跨音速算例是否出现局部超声速区或激波需要测量。

## 来源与几何

convert.py 读取 library/cases 下对应目录的 constant/polyMesh。解析 ASCII 和本次提供的二进制 faceCompactList，按 boundary 的 startFace 和 nFaces 取壁面。将单层侧面投影到 XY 后沿共享端点拼成闭环，统一为逆时针。profiles.json 保留各原始轮廓，单位 m。按相邻点直接连线，沿 z 挤出至 ±4Δx，耳切法封盖生成 mesh/geometry/profiles.stl。计算网格只取 z 从 0 到 Δx 的一层，前后 empty。没有拟合或平滑原始点，也没有迁移 OpenFOAM 体网格、边界层单元及场结果。

|目录及原始来源|壁面|新域 x × y，m|均匀单元|
|---|---|---|---|
|threeElementWing，亚音速三段翼外流场|wing，170、375、125 点|[-0.35,1.15] × [-0.45,0.45]|600×360×1|
|subsonicCascade，瞬态亚音速二维叶栅|BLADE，530 点，节距 0.0588 m|[-0.113840216,0.2452341273] × [-0.17,0.17]|450×426×1|
|transonicCascade，稳态跨音速二维叶栅|BLADE，436 点，节距 0.0403 m|[1.05931165,1.363004972] × [-0.102,0.086]|506×314×1|

三段翼原域为 [-10,20] × [-10,10] m，为控制均匀网格规模缩小远场，可能显著影响升阻力。两套叶栅取原叶型和 y 方向正负一个节距的副本，形成三叶有限列。未实现 cyclicAMI 或 nonConformalCyclic 的单通道周期性。边缘泄流、上下边界及来流影响均可能改变中间叶片的载荷。

## 输入配置

模板来自 test/IBM/cylinderFlowSSTGhost，网格面编号沿用 impellerWall。串行单块，密度主变量 rho、rhoU、rhoE，质量、动量、能量方程，配置 kOmegaSST。perfectGas，R=8314.46261815324/28.9，γ=Cp/(Cp−R)，ρ=p/(RT)。Ghost 采用 stationaryNoSlipAdiabatic、ConstrainedPolynomial、LowOrder 近壁通量，未配置高阶 ILW。OpenFOAM 壁函数不直接移植。流动采用 classicalRK4、特征 WENO5、LaxFriedrichs、CENTRAL2。均从 0 s 开始，CFL 0.2，输出初始帧和每十分之一配置时长，结果写各目录 result/。

|目录|初始 U (m/s)，z=0|p (Pa)，T (K)|k (m²/s²)，ω (1/s)|Cp (J/kg/K)，μ (Pa s)，Pr|maxDeltaT，endTime (s)|
|---|---|---|---|---|---|
|threeElementWing|(125,0)|101325，300|18.75，1000|1007，1.8e-5，0.75|1e-6，0.01|
|subsonicCascade|(90,159.35)|100000，288.15|4，5000|1005，1.82e-5，0.71|5e-8，0.0025|
|transonicCascade|(82,97)|100000，288.15|121，12240|1004，1.81200723e-5，0.75|2e-7，0.005|

三段翼左侧固定为初值，右侧零梯度，上下对称。原三段翼与跨音速叶栅使用 steadyState，此处选用有限时间显式推进，不能把终止时间视为稳态收敛。亚音速叶栅保留原终止时间，原固定步长作为上限。

两套叶栅左、下固定来流，上边零梯度，右边静压固定 100000 Pa，其余零梯度。原亚音速 waveTransmissive 和跨音速 fixedMean 没有等价迁移。固定来流按初始速度模长 V、原 inletDirection 单位向量及等熵关系换算。T=T₀−V²/(2Cp)，p=p₀(T/T₀)^(Cp/R)。此处理不随内部解调整入口速度。

- 亚音速总压 120000 Pa，总温 304.975 K，方向 (0.5,0.86605)。换算 U≈(91.503,158.492)，p≈98614.59 Pa，T≈288.312 K，k 和 ω 同初值。
- 跨音速总压 115000 Pa，总温 296.17 K，方向 (0.574648212,0.8184)。换算 U≈(72.989,103.950)，p≈104475.79 Pa，T≈288.136 K。入口 k=1.5(0.05V)²，ω 同初值。原 Sutherland 黏度按 288.15 K 冻结，Pr 取 0.75 为近似值。

## 重建

在 test/openfoam2D 执行。已有输入可直接重建网格。只有在三个目录均不存在、原始 OpenFOAM 数据和模板均可用时才需要先运行 python3 convert.py。脚本专用于这三套输入，物性与边界参数按原文件人工转录。当前工作区各目录保留 createMesh.log 和 mesh/mesh.sfm，生成物不纳入版本控制。

```sh
for d in threeElementWing subsonicCascade transonicCascade; do
  ../../build/sonicSolver createMesh "$d/mesh/generation.yaml" "$d/mesh/mesh.sfm" >"$d/createMesh.log" 2>&1 || exit 1
done
```

## 后续单通道算例

这里的三叶有限列作为独立输入保留。使用新平移拓扑的单通道输入见 [subsonicCascade](../periodic/subsonicCascade) 与 [transonicCascade](../periodic/transonicCascade)。两者保持本页的固定入口和出口近似，取消 Bottom、Top 物理边界。详见[三段翼回归与周期验收](../periodic/README.md)。

后续[单通道特征边界验收](../characteristic/README.md)使用原总温、总压和方向。亚音速算例改用给定入射特征的出口，跨音速算例使用逐点静压和 Sutherland 黏度。旧输入和结果保留作为独立对照。
