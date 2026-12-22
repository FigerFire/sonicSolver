# 2026-12-13 STATE 和 HOW 两步验收

仅 final/ 下是最终二进制的结果。来源为 9f3b078 的 git archive 独立副本。现场工作区中原输入缺失，没有恢复到原路径。格式迁移和早期失败副本留在本目录的其他子目录。seed 是 CLI init 生成的参考模板，未用于验收。构建命令 cmake --build build --target sonicSolver -j 6。最终二进制 SHA256 见 final/binary.sha256。

## 命令与证据

在 test/acceptance1213 内执行，sh check.sh 对每例运行 ../../build/sonicSolver explain，sh run.sh 使用 SF_SCALAR_TRACE=1 SF_PLAN_TRACE=1 ../../build/sonicSolver steps 2。每例目录内有 explain.log、run.log 和 result/ 下的 0、1、2 步 VTS，反例仅有 explain.log。日志和结果留在本机。复验应复制输入到独立目录，避免覆盖本次结果。

```sh
sh check.sh final/*
sh run.sh final/{plain,ilw,plainWall,ilwWall,prio,reverse,dependency,sst} >final/summary.log
python3 verify.py >final/metrics.txt
```

所有正例均为单进程单块，无 IBM、无内部物体，无跨 rank 面。MPI 初始化出现 TCP listen 权限提示，但单进程运行返回 0。未验证分布式同步、长期稳定性、压力收敛阶、ILW 空间阶或真实湍流精度。

## 普通标量对照

基于 test/nativeEquationClosure/cases/pairRK4。改为格式 2、显式量纲及字段存储声明、Stage 调用、Push 物理步，活动方向仅 x。SFM 的 ghost 数从 1 改为 3，坐标不改。计算域 [0,1]×[0,0.25]×[0,0.25]，32×4×4 间隔、33×5×5 节点，x 间距 1/32。坐标按米、时间按秒、扩散系数按 m²/s 解释。前后上下均 empty。

主变量 dye、salt 无量纲，分别解 ddt(q)=D∂xx q，D 分别为 0.03、0.08。无 EOS、流动、对流、源项和湍流。Central2 + classicalRK4。dye 左半区 1，右半区 0，左右固定 1 和 0，时间导数均 0。salt 左半区 0.5，右半区 2，两端零梯度。配置 startTime=0、endTime=0.005、未指定 endStep、CFL=0.5、maxDeltaT=0.0005，初始和每步输出。实际两步至 0.001，dt=0.0005。每步相对阶段时刻 0、0.00025、0.00025、0.0005。

| final/ 子目录 | 唯一变动或对照目的 | 结果 |
|---|---|---|
| plain | 手写 HOW，普通 Linear | 基准，dye 再 salt |
| ilw | plain 两端改 ILW 5 | 运行成功，和 plain 输出相同 |
| plainWall | plain 初值改为 dye 全 0、salt 全 0.5，左端施加 1 | 第 2 步 dye 左侧首个内点 0.029799930129901394 |
| ilwWall | plainWall 两端改 ILW 5 | 同一内点及全场一致 |
| prio | 默认 contribution，同在 Commit 前，dye 10、salt 20 | 八个阶段均 salt 先 |
| reverse | 交换上述权重 | 八个阶段均 dye 先 |
| dependency | prio 新增无量纲 Stage LocalAffine，A=dye，B=A。声明 B 在前，B 100、A 30。无独立初边值 | 八个阶段均 A 先于 B |
| cycle | dependency 改为 A=B | Explain 拒绝，报 calcB、calcA 环，未推进 |
| overflow | prio 中 dye 优先级改为 32768 | Explain 拒绝越界，未推进 |

verify.py 逐点检查输出、阶段顺序及时间，并独立计算一维 Central2 + RK4。比较两个终点的 825 个节点，最大绝对差 3.47e-18。零梯度的 salt 在这两个短步中端点保持初值，独立参考也固定端点，仅适用于此窗口。定值壁面和二阶内点模板下，物理场相同不能证明 ghost 导数的精度。未直接测量 ghost 误差。

## final/sst

基于 test/loop/pressure/feedback。移除 damping 和原手写压力路径，以默认 PISO、fixedVolume SST 和 partitionedFixedEuler 替代。未注册的 how.yaml、which.yaml 不执行。关闭原常系数扩散选择，改用 μ_eff 偏应力。恒密度 1 kg/m³，μ=0.1 Pa·s，Pr=0.72，未解能量。U、p、k、ω，连续性约束，湍流回馈动量。物理域 [-0.5,0.5]²×[0,0.01] m，16×16×1 间隔，17×17×2 节点，3 层 ghost。初始 U=0、p=101325 Pa、k=0.001 m²/s²、ω=1 s⁻¹。左右 U 零梯度、p 固定 101325.05/101324.95 Pa、ρ 固定 1。上下 U 固定 0、p 和 ρ 零梯度。四侧 k 和 ω 固定初始值。前后所有字段 empty。

动量 primitiveUpwind1、算术面 Central2 应力、RhieChow、压力 FlexGMRES/BoomerAMG，相对容差 1e-10、绝对容差 1e-12。每步一次预测、两轮校正、无额外非正交校正。k、ω 使用校正体积通量 Upwind1 和算术面扩散固定时间迭代。startTime=0，endTime=10，endStep=2，CFL=0.5，maxDeltaT=1e-5，初始及每步输出。实际 2 步到 2e-5 s。

两步均先发布黏度和有效应力系数，再预测、校正，随后解 k、ω 并提交。最终 k 最小 0.000999998200001537，ω 最小 0.9999983440027315，p 范围 101324.95 至 101325.05，ρ 恒为 1。初始帧 TurbulentViscosity 为零，首次 HOW 闭合发生在第 1 步，不能将零帧用于验证闭合。第 1 步为 0.001，第 2 步范围 0.0009999999275716893 至 0.001。未与稳态解析解比较。

## 验收期间修改

修复独立 Explicit 贡献缺少物理提交点、Cell 片段缺少 ID、压力命名快照被当成物理场、固定体积 SST 重复绑定常量 rho、启动错误读取守恒速度梯度、湍流端口未发布活动方向。物理场和工作区所有权未转移。固定体积黏度首次刷新交给 HOW，原守恒启动路径保留。未修改 MPI COPY/SUM、时间系数或引入库依赖。
