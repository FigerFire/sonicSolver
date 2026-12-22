# 从第一行 C++ 读懂 SonicSolver

这本读本从一个问题开始。给定一个时间步，究竟哪一行代码改变了速度？如果只想了解算法，先读[数学手册](MATHEMATICS.md)。如果想跟着程序走，打开[调用流程图](DATA_FLOW.md)对照。下文代码均摘自链接中的生产文件，省略无关行，中文行尾注释为讲解所加。

<a id="第一课怎样读函数、对象和数组"></a>

## 第一课　怎样读函数、对象和数组

从[命令行入口](../src/app/cli/main.cpp)开始。

```cpp
int main(int argc, char* argv[])  // 系统启动程序时进入这里。argc 是参数数量，argv 是各个参数的文本。
{
    return SF::CLI::run(argc, argv); // 把参数交给命令行处理函数，并把退出状态交还操作系统。
}
```

`::` 表示到左边指定的范围里找右边的名字。这里的 `SF` 和 `CLI` 都是命名空间，作用类似给同名函数分组。`run` 是函数。看到括号才表示这次真的调用它。算例路径会传给[应用入口](../src/app/application/SF_application.cpp)，其中有下面一句。

```cpp
CaseConfig caseConfig = ModelLoader::read(request.casePath); // 读取请求中的路径，返回配置对象，存到局部变量 caseConfig。
```

`CaseConfig` 是类型，说明这一份数据能包含哪些内容。小写的 `caseConfig` 才是这一份数据。点号表示从对象中取成员，例如 `request.casePath` 取出请求里的路径。这里读入的是计算要求，还没有生成物理场。

在[程序准备阶段](../src/solver/algorithm/SF_singleFluidStepper.cpp)，步进对象拿到整套状态。类可以理解为一组数据与操作这些数据的函数的定义。对象是按这个定义创建的实例。下面这个类的中文职责是执行已经编好的单流体计划。

```cpp
SingleFluidStepper::SingleFluidStepper(System::Program program) : program_(program) {}
```

同名的函数叫构造函数，创建对象时执行。冒号后是成员初始化。`program_` 是步进对象保存的成员。传入的[求解程序结构体](../src/solver/system/SF_runtimeRequirements.h)里装的是引用，也就是已有方程、数值选择、计划和运行需求的别名。复制这份目录不会复制整片流场。末尾下划线只是本项目常用的命名习惯。

<a id="第二课为什么找不到 PIMPLE 直接调用 ILW 的那一行"></a>

## 第二课　为什么找不到 PIMPLE 直接调用 ILW 的那一行

本项目把一次耦合拆成有顺序的操作。应用准备时登记函数，运行时由执行器按计划调用。这个分工允许不同耦合流程使用同一个压力矩阵，也允许相同的边界过程在不同阶段运行。

```cpp
pressureOperators_->assemblePressure(); // 在预先登记的压力装配操作中，调用压力对象的成员函数。
```

这行位于[压力操作的登记处](../src/solver/algorithm/SF_flowOperations.cpp)。箭头表示通过指向对象的变量访问它的成员。代码外围的方括号和花括号组成一段可稍后执行的函数，称为 lambda。准备时保存它。真正执行要等到[计划执行器](../src/solver/run/SF_planExecutor.cpp)走到叶节点。

```cpp
operations.invoke(node.operation,execution,node.provider); // 按操作名和提供者，带着当前阶段信息调用已登记的函数。
```

`operations` 是操作表对象。`node` 是当前计划节点。`execution` 是当前执行位置，含阶段编号。这里没有选择新方程。要找“何时做”，查计划。要找“做了什么”，查该操作登记的函数。

<a id="第三课从一个给定温度读到外点"></a>

## 第三课　从一个给定温度读到外点

对常扩散率 \(D\)，令 \(g\) 为本阶段壁温，\(u_i\) 为距离 \(s\) 的内点值。定值条件下 \(u_g=2g-u_i+g's^2/D\)，定法向导数 \(b\) 时 \(u_g=u_i+2sb\)。[直接延拓类](../src/solver/boundary/reconstruction/ILW/SF_boundaryClosure.cpp)把不随阶段变化的部分提前算好。

```cpp
const double s=(k+1)*h; // 数组从 0 编号。第 0 项对应距壁 h 的第一层。
shift_[k]=dirichlet_ ? (s*derivative)*(s/diffusion) : 2.*(s*derivative); // 定值取 g′ s²/D，定导数取 2sb。
```

问号和冒号是条件选择。`dirichlet_` 是一个真假值，表示是否给定端点值。`derivative` 在两个分支分别指时间导数和外法向空间导数。`shift_` 是每个面的偏置数组。导数为零时构造函数直接保留全零偏置。下面是每次求值时真正算外点的一行。

```cpp
result[k]=(dirichlet_ ? trace+(trace-inward[k]) : inward[k])+shift_[k]; // trace 是壁值，inward[k] 是等距内点。
```

`result` 是函数返回的短数组。这里还没有写物理温度。[标量算法对象](../src/solver/algorithm/scalar/SF_scalarBinding.cpp)的 `nodalBoundary` 成员函数取得结果，在准备阶段时把它写入本阶段的数组。差分随后读它，最终发布时才改物理场。把偏置存在面上即可，既不用每点解小矩阵，也不用再存一份温度场。

<a id="第四课哪些量在压力外迭代中保持不变"></a>

## 第四课　哪些量在压力外迭代中保持不变

第 \(s\) 阶段的预测是 \(U^*=H_s-(\beta_s\Delta t/\rho)\nabla p\)。[速度方程执行对象](../src/solver/algorithm/scalar/SF_cellBinding.cpp)由方程绑定过程创建，为一次实际预测保存临时数组。先看 `assembleProjection`，它负责构造这个阶段的候选和当前压力项。

```cpp
if(!stageCandidateReady_) { // 感叹号表示取反。只有当前阶段还没有 H 时才进入。
    evaluate(*physical_);   // 星号表示取出指向的对象。用本阶段输入速度计算不含当前压梯度的右端。
```

在这个条件的内部，每个节点、每个速度分量执行

```cpp
candidate_[at]=explicitValue(time,nextStage_,state_.dt,old_[at],physical_->read(cell,c),rhs_[at],rates); // 按时间配方得到 H 的一个分量。
```

`at` 是该分量在一维存储中的位置。`old_` 保存步首值，`rhs_` 此时保存非压力加速度，`rates` 提供配方需要的导数，`candidate_` 保存候选速度。随后右端数组可重复利用。外迭代再来时只需更新压力贡献。

```cpp
const auto g=gradient.kernel(mesh_,p,cell,links()); // 取当前网格点压力梯度。此处 g 表示梯度，与重力无关。
for(int c=0;c<3;++c) rhs_[(size_t)c*total+cell]=gradient.weight/gradient.divisor*g[c]; // 三个分量分别保存 −∂c p/ρ。
```

`auto` 表示编译器根据右端确定变量类型。`const` 表示此处不能再改它。`links()` 给出穿壁时应从哪一侧取样。下一步由 `advance` 这个成员函数写预测速度。

```cpp
output->write(cell,c,fixedTimeCandidate(value,interval*rhs_[at])); // value 是 H，interval 是 βΔt，结果写到本次预测所选的目标。
```

预测结果可能先放在工作区。校正后的速度才用于本阶段最终发布。把候选和物理场分开，避免每轮外迭代都重复添加一次重力或对流。

### 压力矩阵的一行

对相邻的两个自由点 \(P,N\)，令正系数 \(a_f\) 表示面流量对压差的响应。一个面给本行增加 \(a_f(\delta p_P-\delta p_N)\)。全部面相加，右端是预测净流出的相反数。假设只有左右两个相邻点，响应分别为 2 和 3，净流出为 0.4，就得到 \(5\delta p_P-2\delta p_L-3\delta p_R=-0.4\)。

[压力装配函数](../src/solver/algorithm/pressure/SF_pressureOperators.cpp)中对应的语句如下。它们分布在同一个函数内，省略了循环、有效性检查和条件分支。

```cpp
const double coefficient=faceResponse_[faceIndex(axis,lower)]; // 从有向面数组读出 a_f。
diagonal+=coefficient;                     // 各面的 a_f 累加到本行对角元。
row.add(dof(neighbour),-coefficient);      // 邻点也是待求量时，把 −a_f 放入它的列。
row.add(row.row(),diagonal);               // 面循环完成后写本行对角元。
row.setRightHandSide(-net);                // net 是本点净流出。压力校正要抵消它。
```

`row` 是一行矩阵数据，`dof` 将邻点编号转换成线性系统中的未知量编号。封闭的浸入面跳过这条连接。定压开口的增量已知为零，保留对角贡献。全封闭系统还需要单独处理压力参考。求解器把增量存入压力工作区，然后才有下列两处写回。

```cpp
pressure_->write(cell,0,updated);     // 压力更新函数把 p+δp 写入标量场的第 0 个分量。
velocity_->write(cell,c,corrected);    // 速度校正函数写入 U*−(βΔt/ρ)∇δp 的第 c 个分量。
```

<a id="第五课物理壁压和虚拟样本存在哪里"></a>

## 第五课　物理壁压和虚拟样本存在哪里

在定压开口，给定 \(p_b\) 后还需求第一层外压。把[开口推导](pressure-opening-20261221.md)得到的两组权重记为 \(A_i,B_i\)，有 \(p_G=p_b+\sum_i[A_i(p_i-p_b)+B_i(V_i-V_0)]\)。\(V\) 是内法向速度，\(V_0\) 是第一个内点的值。

```cpp
result+=pressure_[i]*(donors[i].pressure-prescribed_) // 第 i 个压力差乘 A_i。
       +velocityToPressure_[i]*(donors[i].velocity-donors.front().velocity); // 速度差乘 B_i。
result+=prescribed_; // 这一行在循环外，只加一次 p_b。
```

[开口对象](../src/solver/boundary/reconstruction/ILW/SF_pressureOpening.cpp)保存权重并返回上式结果。[平面对象](../src/solver/boundary/SF_planeWall.cpp)知道哪一端是域外，负责真正落到网格上。

```cpp
q[normal_]-=inward_;          // 从端点沿内法向的反方向走一格。
p.write(id(f,q),0,pressure);  // 写该格的物理压力外层。端点仍是给定压力。
```

若换成薄板，两个读点可能隔板相望，同一个网格位置无法同时保存两侧所需的值。[曲面模板对象](../src/models/ibm/method/ghost/SF_viscousStencil.cpp)为每次跨壁读取分配样本位置。局部计算返回虚拟速度 \(U_G\) 和压力 \(p_G\) 后，机械边界这样保存它们。

```cpp
mechanical_.at(i)={velocity,w.pressure}; // i 是分侧样本编号。存全局速度和压力，真实流体节点保持原值。
```

有热方程时，状态模型还要将速度、绝对压力和温度变回守恒量。仍在同一个曲面模板对象中，目标指向该槽对应的守恒量缓冲。

```cpp
auto* q=state_.data()+i*field_.NVar(); // 每个槽占用 NVar 个数，q 指向第 i 个槽的第一个分量。
field_.stateModel()->conservativeFromVelocityPT(velocity,w.pressure,w.temperature,q,field_.NVar()); // 由当前状态模型写齐该槽。
```

### 壁面怎样接收重力

速度方程右端给的是加速度 \(g\)，壁面要和压力梯度比较，需要单位体积力 \(F=\rho\sum_j w_jg_j\)。[壁面绑定函数](../src/solver/system/SF_systemBuilder.cpp)从实际动量方程读取每项的权重。

```cpp
wall.forceDensity[c]+=cell.capacityValue*(term.coefficient*(*acceleration)[c]); // 密度乘带符号的加速度，累加到第 c 个方向。
```

`wall` 是这次边界使用的定律数据，`cell.capacityValue` 在这条速度方程里是常密度。`acceleration` 指向已确认的均匀加速度向量，先取出它，再取下标为 `c` 的分量。非均匀源没有这个常向量，绑定时会明确拒绝。这样边界无需知道力来自哪个模型。

用首个内点作参考，设 \(\delta_i=F\cdot(x_i-x_0)\)，\(Z=\mu/L\)。[局部投影函数](../src/solver/boundary/reconstruction/ILW/SF_wallPolynomial.cpp)先算 \((p_i-p_0-\delta_i)/Z\)，在目标点恢复 \(p_0+Zq_*+\delta_*\)。

```cpp
double delta=s.pressure-p0;                            // 取当前内点和参考点的压差。
if constexpr(lifted) delta-=projection.pressureHead[a]; // 扣除预存的静压差。a 是供体编号。
const double dp=delta/projection.impedance;             // 除以 Z，变成和速度一样的量纲。
```

省略中间的投影点积。`if constexpr` 表示编译时选择是否包含这一步。无静压修正的版本不需要读取静压差数组。

```cpp
double pressure=p0+projection.impedance*q[dim];       // 取投影得到的压力分量，乘回 Z，再加参考压力。
if constexpr(lifted) pressure+=projection.targetHead; // 恢复目标位置的静压差。
```

在二维计算中，若第三个方向没有网格变化，压力沿它的导数为零。该方向上的力改由展向速度曲率平衡，缩放后约束右端是 \(-L^2F_z/\mu\)。

```cpp
spanRhs[nv]=-length*length*force[2]/mu; // nv 个壁速约束之后的首个动量约束，写入常量项。
```

### 薄壁两侧的应力为什么不能合并

从真实读点 R 看向虚拟端点 G。沿坐标正方向的差分为 \(\sigma(U_G-U_R)/h\)，其中 \(\sigma=\pm1\) 将两种读取方向统一到正轴。切向导数取两端中心差分的平均，分母为 \(4h_t\)。[面梯度函数](../src/solver/discretization/SF_cellEquation.h)的两行分别对应这两个公式。

```cpp
const auto normal=(v-u)*(sign/spacing(mesh,axis,std::min(reader,target))); // v 为 G 处虚拟速度，u 为 R 处真实速度。
const auto tangent=((atReader(1)-atReader(-1))+(atTarget(1)-atTarget(-1)))*(.25/spacing(mesh,t,reader)); // 两端各取正负一个切向邻点，再求平均。
```

`atReader` 和 `atTarget` 是函数内部临时定义的两个取值函数。后者虽在虚拟端点附近取样，仍然按 R 所在侧判断可见性。由梯度构造牛顿应力 \(\tau\)，再算 \(\tau S_f\)。下面一行把这个力存入临时数组。

```cpp
traction[n][face]=stressFace(bound,axis,lower,sign); // n 是应力项编号，face 是连通面的编号或被截断后本侧的编号。
```

同一个连通面只算一次，两行方程取相反符号。薄板左右分别有自己的壁面和样本，因而要保存两个力。数组由本次动量右端求值持有，组装散度后即可释放。

<a id="第六课五阶加权无振荡重构怎样使用五个值"></a>

## 第六课　五阶加权无振荡重构怎样使用五个值

选用 WENO5 时，已经准备好的邻域值被送入[对流面计算](../src/solver/discretization/convection/SF_div.h)。最底层的[五点标量函数](../src/methods/numerics/convection/SF_WENO5.cpp)只看五个数 \(v_0,\dots,v_4\)。三个三点模板各给出一个候选值 \(p_j\)。光滑度指标 \(b_j\) 越大，该模板在间断附近的权重越小。权重为 \(a_j=d_j/(10^{-6}+b_j)^2\)，最后返回 \(\sum a_j p_j/\sum a_j\)。

```cpp
double p0 = ( 2.0*v[0] - 7.0*v[1] + 11.0*v[2]) / 6.0; // 最左三个数给出第一个候选。
double p1 = (-1.0*v[1] + 5.0*v[2] +  2.0*v[3]) / 6.0; // 向右平移一格取第二个候选。
double p2 = ( 2.0*v[2] + 5.0*v[3] -  1.0*v[4]) / 6.0; // 再向右一格取第三个候选。
const double d0 = 0.1, d1 = 0.6, d2 = 0.3; // 光滑区的理想权重。
```

算完三个光滑度指标后，以下摘出第一项和最终组合。

```cpp
double a0 = d0 / std::pow(eps + b0, 2); // pow 表示乘方。其余两项各用对应指标。
return (a0 * p0 + a1 * p1 + a2 * p2) / sumA; // sumA 是三项权重之和，返回一个重构值。
```

这个数还要由上层组成面状态或通量，再由相邻面通量差形成残差。五点函数没有网格对象、时钟或压力矩阵。它也没有权力在缺点时临时切换壁面算法。这就是“离散方法调用最小计算单元”在源码里的一个例子。
