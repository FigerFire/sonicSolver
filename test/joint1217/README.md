# 2026-12-17　多壁面相容约束

## 实现

[入口 jointProjection](../../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.h)接收共锚点、共尺度的 SurfaceJet 和逐面温度条件。供体和目标是相对锚点除以尺度的全局坐标，三个速度槽按全局 xyz 排列。调用方负责真实同侧可见性。只适用于局部解可光滑展开的静止无滑移壁。

[投影实现](../../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.cpp)对每个面将全局坐标写成 X t₁+B(X,Z)n+Z t₂。全局单项式先在空间求梯度和 Hessian，再代入该面。逐面施加 U=0、∇p=μ(ΔU+∇div U/3) 及热条件。梯度按各自朝向流体的法向投影，指定温度时共用 T−Tw。不同定温值在公共点上不能同时成立。

[数学层](../../src/methods/math/discrete/SF_constrainedProjection.h)同步变换约束行及右端。两遍正交化后残差范数不超过原行的 1e−12 时检查右端，超过 1e−11 乘以 1 加绝对贡献和则拒绝。独立行交给原 QR 投影。若约束已唯一确定全部系数，直接返回特解和零供体权重。供体自由空间缺秩仍报错，无降阶。

属于边界离散。单壁接口保留，新增独立多面入口，复用原投影权重和求值。未改变 Field、阶段工作区、RK、通量或 MPI 归属与顺序。尚未将任意 STL 棱边的锚点选择、供体可见性和多面投影接进三维 Ghost。真实角点可能存在奇异解，本轮不推断整机阶数。

## 构建与验证

在 test/joint1217 执行 cmake --build ../../build --target sonicSolver -j 6，链接成功，见 build.log。随后 sh run.sh first，补充斜交、完全指定和重复供体后 sh run.sh final。[脚本](run.sh)用 clang++ -std=c++17 -O2 链接生产库。最终程序分别在 final/joint 和 final/surface 下，均为 check，日志 build.log、run.log，输出 result/metrics.txt。[记录与 SHA256](evidence.txt)。Xcode 文件事件流及缓存目录提示未影响编译。

均为独立串行数学内核，无 CFD 网格、EOS、外边界、时间步、对流、通量、MPI 或流场输出周期。局部无量纲，μ=0.12，阻抗 3。原单壁 final/surface 直接复跑[原程序](../ghost1216/surface.cpp)，沿用[三维平壁投影说明](../ghost1216/unified.md)中 1～5 阶、绝热、定温、正负梯度和温度加密设置，全部断言通过。

[新增程序](joint.cpp)在原点取 L=1，供体为各轴 0.1 至 0.5 步长 0.1 共 125 点，目标 (−0.07,−0.04,−0.05)。下表未写分量为零，默认 p=5。比较速度三分量、p、T 最大绝对误差，上限 1e−9。

|案例|条件及解析量|误差|
|---|---|---|
|single、edge、duplicate|一阶，w=xy，T=3+0.2x−0.1y，依次取 y=0、加 x=0、调序并重复 x 面。法向梯度分别 −0.1、0.2|1.57e−17 以内|
|oblique|一阶，x=0 与 x+y=0，w=x(x+y)，p=5+0.24z，温度同上，斜面梯度 0.1/√2|1.08e−16|
|prescribed|一阶，三坐标面定温 3，静止常值，温度系数完全受约束|0|
|corner|二阶，三坐标面定温 3，u=xyz，p=5+0.04yz，T=3+xyz|3.34e−18|
|curved|三阶，x=0 与 y=−0.1x²+0.003x⁴，定温 3。w=xy+0.1(x³−3xy²)，T=3+w。曲壁条件按四次截断成立|7.33e−18|

反例分别为 x 面同时指定 0.2 和 −0.1 梯度，x、y 面定温 3 和 4，双面只给一个供体，以及同一供体重复 125 次。均按预期拒绝，末项数值秩 4/10。
