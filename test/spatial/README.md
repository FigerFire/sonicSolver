# 三维重构、Ghost 与 Fast Sweeping 联合验收

> 以下数值记录属于迁移前的 IBM 壁距实现。生成器已改用 [solver 壁距配置](../../docs/boundary-io.md#求解器共享壁距)，新版本仅构建，未复跑。

## 十项实现范围

1. SurfaceTopology 按共享边建立邻接，BoundaryRegions 以法向转角 30° 划分连续区域。生产配置要求平面误差为零才走共面路径。共面在区域层合并，保留原有限三角形裁剪边界。
2. 区域持有有向环、特征边和角点。公共边按端点编号统一方向，反向读取时反转控制点。不自动焊接近似重合顶点。
3. SF_primitiveFit 提供指定类型的平面、圆、已知轴方向圆柱、球的拟合和最大残差检查。完整与局部采样都可用。实测圆柱侧面、端圆和球恢复半径 1.8，开片平面残差为零。未自动从任意 STL 推断 CAD 类型或轴向，生产曲面仍按局部多项式重建。
4. BezierCurve 支持值、导数、反向、截取、弦长参数自然三次样条。检查端圆样本的逐段端点插值。样条插值没有承诺精确圆弧。
5. Coons 和带横向导数的 Hermite TFI 生成两块三角参数面。已有内核验证双线性与含内部项的曲面。一般 STL 用局部高度拟合和三角 Bernstein 控制网，未自动四边化。
6. 用仿射修正满足顶点插值，共享控制点约束边迹。法向跳角有上界检查，超过限制报错。保证位置连续，不保证跨边严格 C1 或更高阶连续。
7. 最近点由弦面误差界控制，线段按凸包剪枝和自适应细分求交，闭体用射线奇偶分类，开片保留两侧流体，局部展开按命中面求 SurfaceJet。新增协调后控制网的包围盒，仍逐片筛选。
8. 共锚点多面联合施加约束。长方体整机有 9 个棱边槽，未命中三面角点。三平面角点仅由独立内核覆盖。未求解真实尖角奇异解。
9. 三维 ViscousStencil 以固定曲面为几何依据。可选 fastSweeping 写入无符号壁距，默认 exact。算法与限制见下。
10. 五类整机的验收目标是静止保持及几何接线，单独对照每个节点的直接壁距。未测非均匀流空间收敛、气动力、移动物体、MPI、独立面通量或长期稳定性。

## 算法与修复

均匀正交网格上取每轴两侧最小邻距 a，求 Σ[max(d−a,0)/h]²=1。按 a 递增加入有效轴，以最小邻距平移后取二次方程较大根。固定近壁种子，其余从正无穷开始取更小更新。每轮八种方向，最大绝对更新量不超过 1e−10 m 时结束。独立检查非种子的离散方程残差不超过 1e−10，种子与直接查询一致，最大距离误差不超过本算例一格。距离参考为重构面，不是原 CAD。扫掠值可能偏大，因此不能据此判定读点和模板之间没有壁面。

first 组五个输入均运行。长方体和开片完成，三个曲面在初始帧后达到 40 层细分上限。对已知锚点出发的二次曲面，割线等于参数中点 Jacobian 乘参数增量。中点处两列分别在子三角形对应的三个列向量的凸包中。将两列叉积与射线点乘，九种搭配全严格同号时，投影 Jacobian 非奇异，该片无法再命中同一射线。只对已知起点所在片启用此证明，其余仍按原容差求交。second 组全部跑完，但单格体对角线宽的种子带使薄壁最大误差 1.028 格。final 组将种子带统一扩大至三倍最大轴向间距，覆盖 Central6 三层。两组十帧 VTS 逐字节相同。薄壁的 16 个断开面和翼型的 4 个断开面按两侧独立处理，不能套用封闭厚壁零断开的检查。

## 设置与结果

从 test/IBM/impellerWall 的注册和物性文件生成，替换为合成静止 STL、无运动、下列几何和新网格。均为单进程单块 1×1×1，[-7,7]³ m，14³ 单元、15³ 节点、间距 1 m、halo 3。以下局部几何均平移 (0.23,0.19,0.31) m。物体静止，无滑移绝热，ViscousCompatibility 阶数 1，几何次数 2，三圈采样，α=12，未启用 EulerILW。前四个闭体，最后为 sheet。densityBase 推进质量、动量、总能量，主变量 ρ、ρU、ρE。perfectGas γ=1.4、R=287.05，hConst，μ=1.7894e−5 Pa s，Pr=0.72，DNS，无源、无湍流输运或压力迭代。初始 U=0、ρ=1.225 kg/m³、p=101325 Pa。Left、Right、sideWalls、frontBack 覆盖六个外面，三场均 Linear zeroGradient。classicalRK4，StateWENO5 特征重构、共享面 LaxFriedrichs，CENTRAL6 黏性导热，近壁使用分侧支撑。startTime=0，endTime=0.001 s，endStep=1，CFL=0.3，maxDeltaT=1e−8 s，初始和每步输出。成功组实际一步到 1e−8 s，阶段时间为 0、5e−9、5e−9、1e−8 s。

|目录及局部形状|面片|区域|精确种子|分侧面模板|最大壁距误差 m|
|---|---:|---:|---:|---:|---:|
|box 长方体 4×3.4×3.8|16|6|726|1380|0.708|
|cylinder 半径 1.8，高 3.8，20 等分|200|3|610|1307|0.617|
|sphere 半径 1.8，八面体两轮细分|128|1|467|1099|0.602|
|wing 对称抛物线 y=±0.72(1−x²/9)，弦长 6，展长 3.8|200|4|597|1140|0.627|
|sheet 4×4，z=0 开片|2|1|442|552|0.727|

[整机数据](evidence.txt)含每帧流体节点和、范数和极值。五组压力和密度保持初值，最大速度低于 3.34e−19 m/s。两轮扫掠收敛，[独立距离数据](distances.txt)的最大离散残差低于 3.34e−15。误差只对应这一分辨率。

## 复现及证据

仓库根执行 cmake --build build --target sonicSolver -j 8，最终日志 build/sweepGeoFinal.log。旧内核用 sh test/brep1217/run.sh sweepFinal 和 sh test/joint1217/run.sh sweepFinal，见[几何配置](../brep1217/README.md)、[联合约束配置](../joint1217/README.md)和[本次输出](kernels.txt)。同输入此前使用 sweep 目录。无 CFD 时间推进，八组几何与 joint、surface 通过。各自 sweepFinal 下保留编译日志、哈希和每组 result/metrics.txt。

在 test/spatial 的干净副本执行以下命令，保留相邻 IBM 原模板。每个组的 first、second、final 下按形状分目录，含 createMesh.log、run.log、result/ 和配置。无单独 checkpoint。距离对照在独立进程重建同一 STL，链接生产数学库，逐点比较 3375 个节点，不读写流体状态。

```sh
export TMPDIR=$PWD
python3 cases.py final box sheet cylinder wing sphere
python3 review.py final >evidence.txt
clang++ -O2 -std=c++17 -I../../src distance.cpp ../../build/lib/methods/libSF_geometry.a -o distanceFinal
for c in box sheet cylinder wing sphere; do
  (cd final/$c && ../../distanceFinal $c >result/distance.txt 2>distance.log) || exit 1
done
```
