# 叶轮旋转短步与查询成本

> 以下为历史记录。当前 models/IBM.yaml 已迁移到 kinematics，保留 stage 更新、+Y 60 rpm。见[新版本复验](../motionCheck/README.md)。

## 输入与复现

从 test/IBM/cylinderFlowViscousGhost 派生，换成单块三维长方体、静止空气、六面零梯度、旋转叶轮和三步输出。仓库根执行构建，以下算例命令均在 test/IBM/impellerWall 内执行。原始 STL 为用户本地输入，复现需要保留该文件。

```sh
cmake --build build --target sonicSolver -j 8
cd test/IBM/impellerWall
export TMPDIR="$PWD"
python3 scale.py
../../../build/sonicSolver createMesh mesh/generation.yaml mesh/mesh.sfm
../../../build/sonicSolver run .
python3 review.py
```

scale.py 读取 ../../createMesh/mesh/impellerWall.stl，仅将顶点坐标乘 0.001，写到 mesh/geometry/impellerWall.stl。37032 个三角形，18518 个不同顶点，55548 条边均有两面相邻。米制包围盒 x 为 ±0.0974567，y 为 [0.23870001,0.49970001]，z 为 [−0.0974567,0.0974616]，绕 Y 最大半径约 0.113720 m。坐标原点不平移。

单进程 1×1×1，固定 Cartesian 块 x,z 各 [−0.154,0.154]，y 为 [0.18,0.56] m。32×40×32 单元，33×41×33 节点，间距 (9.625,9.5,9.625) mm，三层 halo。43974 流体节点，675 Ghost，0 深层固体节点。36804 个内部节点参与阶段状态检查。

三组共用 densityBase、连续性、动量、总能量方程，主变量 ρ、ρU、ρE。perfectGas γ=1.4，R=287.05 J/(kg K)，hConst，μ=1.7894×10⁻⁵ Pa s，Pr=0.72，DNS，无湍流输运、重力、MRF、压力校正或实际 HYPRE 迭代。初始 ρ=1.225 kg/m³，p=101325 Pa，U=0。Left、Right、sideWalls、frontBack 对三者均为 zeroGradient，Linear。classicalRK4，特征 StateWENO5、共享面 LaxFriedrichs，近壁 LowOrder，CENTRAL2 黏性与导热。绝热无滑移 Ghost 使用二次 ConstrainedPolynomial，未启用高阶 ILW。

## 旋转与范围

绕原点 +Y 右手 60 rpm，ω=2π rad/s。阶段时刻 t 用 θ=ωt。对每个节点用 Rᵀx 查询参考 STL 的 BVH，再将最近点和法向用 R 转回。相同阶段角复用几何。对供体速度减去 (ωz,0,−ωx)，施加齐次速度约束，Ghost 位置加回刚体速度，按压力重算总能量。ρ、p 各自法向导数取零是近似，未引入旋转壁面法向动量相容条件。阶段仍在惯性系内推进。节点跨界时直接停止，尚缺新流体节点保守赋值和离散计划同步更新。

三次均从 0 开始，endTime=0.001 s，endStep=3，CFL=0.3，maxDeltaT=10⁻⁸ s，初始和每步输出。实际均为三步，每步 10⁻⁸ s，RK4 时刻为每步起点加 (0,½,½,1)Δt。六次角度更新后 t=3×10⁻⁸ s，θ=1.88496×10⁻⁷ rad，叶尖位移约 21 nm。只检查起动响应与接线。此分辨率无法判定薄叶片解析质量、负载、长时稳定性或整周运动。

## 三次运行与性能判断

网格日志 mesh2.log。构建日志在仓库 build/impeller.log、impeller3.log、impeller4.log。各次使用上述同一命令，日志与输出分别保留在本地。

|运行|相对变化|初始分类 s|法向搜索 s|初始化总计 s|
|---|---|---:|---:|---:|
|run1.log，trial1/result|首次旋转实现，旧 stationaryNoSlipAdiabatic 标签加 rotationRPMY，无共享注册|0.207283|0.069141|0.422218|
|run2.log，trial2/result|改用 rotatingNoSlipAdiabatic，注册 α=12，日志显示两侧均为 12|0.171074|0.094016|0.419040|
|run3.log，result|去掉二次路径不用的法向候选搜索|0.125382|0|0.245772|

四帧 VTS 在三次之间逐字节相同。见 [流体统计](evidence.txt)，排除固体和 Ghost 的可视化占位值。末帧速度最大值 0.00077605 m/s，压力 [101324.936,101325.394] Pa，密度 [1.22499999846,1.22500396631] kg/m³。Σρ(zUx−xUz) 从零增至 0.01883，方向符合 +Y。统计量为节点和与离散二范数，未作体积积分。未验证全局守恒、跨分区面、GlobalDof 或高阶权重灵敏度。未生成独立 checkpoint。

暂不引入全局八叉树。结构网格邻点可直接按下标访问，三角面最近点和射线已有 BVH，旋转时也复用。最后一次加载与建树 0.099380 s，流体样本 0.014496 s。三次单次计时中分类也有波动，不能把总差值都归给搜索优化。拟合曲面查询 SF_surfaceQueries.cpp 的全扫描值得先处理，建议按曲面控制网凸包建立保守包围盒，原三角面盒可能漏掉曲面外凸部分。若将来出现大量非均匀散点半径查询，再对相同候选集比较八叉树与 BVH 的建树、更新、查询成本和内存。本轮未做树间基准。
