#pragma once

/// @file SF_wallPolynomial.h
/// @brief 二维和三维定值速度面的局部相容投影，独立于守恒量存储顺序。

#include "core/config/types/SF_boundaryReconstruction.h"
#include "methods/math/geometry/SF_surfaceSeries.h"
#include <array>
#include <optional>
#include <vector>

namespace SF::Math::Geometry { struct SurfaceJet; }
namespace SF::Boundary::ILW {

/// @brief 壁面固定正交标架的坐标，X 切向，Y 指向读模板的流体，均已除以 L。
struct WallPoint { double x=0., y=0.; };

/// @brief Y=B(X) 的普通幂级数系数，无阶乘。B(0)=B'(0)=0，B[2]=L κ/2。
using WallGraph = std::array<double,7>;

/// @brief 无热方程时的壁面输入和输出，速度 m/s，压力 Pa，允许表压。
struct WallMechanical {
    double tangent, normal, span, pressure;
};

/// @brief 含热方程的局部物理量，单位 m/s、Pa、K。切向、法向、展向基在锚点固定。
struct WallValues {
    double tangent, normal, span, pressure, temperature;
};

/// @brief 只存一个查询位置的投影行。行列与存储 Q 无关，供所有阶段复用。
struct WallProjection {
    std::array<std::vector<double>,4> momentumPressure;
    int dimension=2;
    double thermalOffset=0.,fixedTemperature=0.;
    std::vector<double> span, thermal;
    std::vector<double> pressureHead; ///< 各供体相对首点的静压增量 [Pa]，无活动方向体力时为空。
    double targetHead=0.,spanOffset=0.; ///< 目标静压增量 [Pa] 和二维展向体力产生的仿射速度 [m/s]。
    double impedance=0., constraintError=0., reproductionError=0., amplification=0.;

    /// @brief 按投影行的供体次序读取当前版本，返回给定目标的局部物理量。缺少供体或非有限结果抛错。
    WallMechanical evaluateMomentum(const std::vector<WallMechanical>& values) const;
    /// @brief 热力学闭合要求绝对压力和温度均为正，沿用同一组动量权重。
    WallValues evaluate(const std::vector<WallValues>& values) const;
};

/// @brief 构造无滑移、温度条件和壁面动量的联合硬约束，缺秩或非物理解抛错。
/// @param[in] order 空间二阶算子目标阶 1..5，使用总次数 order+1。
/// @param[in] length 壁面局部坐标的公共长度尺度 L，单位 m。
/// @param[in] mu 常动力黏度，单位 Pa s。
/// @param[in] impedance 固定的压差/速度缩放，单位 Pa s/m，取初始同侧声阻抗。
/// @param[in] graph 固定坐标系中壁面展开，至少给到 order+1 次。
/// @param[in] donors 可见的同侧流体点，顺序决定每次读入的样本顺序。
/// @param[in] target 实际模板点，可偏离锚点法线。
WallProjection wallProjection(int order,double length,double mu,double impedance,
        const WallGraph& graph,const std::vector<WallPoint>& donors,WallPoint target,
        FDM::WallTemperature thermal={},double coefficient=12.);

/// @brief 以编译后的应力和可选热定律求二维目标。机械状态以 μ/L 缩放压力差，不生成热权重。
/// @param[in] force 局部切向、内法向和展向的均匀体力密度 [Pa/m]，仅用于恒密度机械闭合。
WallProjection wallProjection(const FDM::ViscousWallRecipe& method,double length,double mu,double impedance,
        const WallGraph& graph,const std::vector<WallPoint>& donors,WallPoint target,std::array<double,3> force={});

/// @brief Y=B(X,Z)，X、Z 沿壁面切向，Y 指向读点。普通幂级数按 [X 次数][Z 次数] 排列。
using SurfaceGraph=Math::Geometry::Series;
using SpacePoint=std::array<double,3>;
/// @brief 规则平壁与曲面共用约束投影。局部 X、Z 沿切向，Y 指向流体，二维时 Z=0。
/// @param[in] dim 活动维数 2 或 3。长度、黏度和压差缩放的单位同 wallProjection。
/// @param[in] method 实际动量项和温度条件。无能量方程时不生成热约束或温度权重。
/// @param[in] impedance 守恒状态使用初始声阻抗，恒密度压力使用 μ/L，单位 Pa s/m。
/// @param[in] targets 壁面及所需外层的无量纲坐标，按发布次序排列。
/// @param[in] normalTransport 自对流左端权重乘密度与向内的定值法向速度，kg/(m² s)。
///          输入使用相对边界速度。有热方程时仅接受不穿透平壁。
/// @param[in] force 沿局部 X、Y、Z 的均匀体力密度 [Pa/m]。二维的第三项作用于展向速度。
/// @return 与目标一一对应的投影行，可在同构模板上复用。缺秩或尺度无效时拒绝绑定。
std::vector<WallProjection> planeProjection(int dim,const FDM::ViscousWallRecipe& method,
        double length,double mu,double impedance,const std::vector<SpacePoint>& donors,
        const std::vector<SpacePoint>& targets,double normalTransport,std::array<double,3> force={});

/// @brief 三维相容投影，尺度、阶数和供体契约同二维。供体和目标顺序均为 X,Y,Z。
WallProjection surfaceProjection(int order,double length,double mu,double impedance,
        const SurfaceGraph& graph,const std::vector<SpacePoint>& donors,SpacePoint target,
        FDM::WallTemperature thermal={},double coefficient=12.);

/// @brief 三维多个相交面共用同一配方和物理锚点。供体与目标均为全局笛卡尔相对坐标除以 L。
/// @param[in] force 全局笛卡尔均匀体力密度 [Pa/m]，不随各入射面的局部基重复旋转。
WallProjection jointProjection(const FDM::ViscousWallRecipe& method,double mu,double impedance,
        const std::vector<Math::Geometry::SurfaceJet>& walls,const std::vector<SpacePoint>& donors,SpacePoint target,
        std::array<double,3> force={});

/// @brief 多面共用一个物理锚点和尺度。各面的法向朝读点，几何与热条件按下标配对。
/// @param[in] donors 同侧可见供体，坐标为相对共同锚点的全局笛卡尔位移除以公共长度。
/// @param[in] target 与 donors 同一坐标约定。evaluate 的三个速度分量按全局 x,y,z 排列。
/// @return 可复用投影。拒绝冲突、几何阶数不足或供体缺秩。
WallProjection jointProjection(int order,double mu,double impedance,
        const std::vector<Math::Geometry::SurfaceJet>& walls,const std::vector<FDM::WallTemperature>& laws,
        const std::vector<SpacePoint>& donors,SpacePoint target,double coefficient=12.);

} // namespace SF::Boundary::ILW
