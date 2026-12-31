#pragma once
/// @file SF_volumeProjection.h
/// @brief 组合同一时间区间的几何相输运、界面闭合、动量预测和无散度约束。
#include "SF_methodObjects.h"
#include <optional>

namespace SF::FDM {struct ParticleInput;struct ImmiscibleInput;}

namespace SF::System {
/// 固定轮次内只重做动量预测和压力约束。下一轮输入版本由这两个方程的数值方法确定。
inline constexpr char projectionPressureLoop[]="projection.pressure";
/// @brief 在原 HOW 中追加一个有序物理区间。按已注册方程安排距离和点运动，保留控制层对时间配方和区间的所有权。
/// @param[in] phases 两相离散，包括面输运和黏性取值版本。只读，不更改物理方程或时间积分。
/// @param[in] pressureCorrectors 现有 Projection 配方的校正次数。大于 1 时只重复动量预测和压力约束。
/// @param[in] particles 空指针表示无点相。已选的局部松弛配方同时决定位置、速度与反力的数值绑定。
/// @param[in] transferPredictor 在预测单元动量上转换气体，然后以新占位组装总量面和压力响应。只在构造 HOW 时使用。
void appendVolumeProjection(ExecutionProgram&,std::vector<NumericalBinding>&,const RawEquationSystem&,
                            const FDM::ImmiscibleInput& phases,const FDM::ParticleInput* particles,int pressureCorrectors,bool transferPredictor);
/// @brief 在调用排序前，把实际相扫掠与动量对流的工作区版本接到同一份计划。
/// @param[in,out] program 修改相输运与动量调用的依赖和离散说明。无新时钟、全局步骤或物理发布。
/// @param[in] phases 面质量与给体版本来自同一份已选离散，截面读取实际面量，不允许二次累计。
void bindVolumeTransport(CompiledExecutionProgram& program,const FDM::ImmiscibleInput& phases);
/// @brief 从最终 WHAT/STATE 与已编译步骤核对物性、给定电磁量和实际求值，把热源读依赖绑定到两相数值输入。
/// @param[in,out] numerical 已有的数值选择。只在最终热源与预制不同时复制并更新只读两相参数。
/// @details 不修改用户原始输入或物理场。缺项、错误材料常量或没有实际消费者的热源在网格绑定前拒绝。
void compilePhaseProperties(const ExecutableEquationSystem&,CompiledNumericalSystem& numerical,const CompiledExecutionProgram&);
/// @brief 核对方程、物理目标和所选方法，返回实际数值操作和它依赖的通量版本。
/// @param[in] how 本次实际的有序叶节点。只读其顺序，不持有调用指针。决定转换所读的速度版本。
/// @return 本表未声明该方法时返回空。已声明但缺少方程或能力时直接报错。
std::optional<CompiledEquationCall> compileVolumeOperator(const ExecutableEquationSystem&,const EquationCall&,const NumericalBinding&,const std::vector<EquationCall*>& how);
}
namespace SF::SolverAlgorithm {
/// @brief 每次调用只安装自己的操作，共用当前网格的面工作区。
BoundEquation bindVolumeOperator(const EquationBindingInput&);
/// @brief 为实际编译的导体电流、自磁场或导热约束绑定一次操作。网格和必要面量由计划共享，线性行归本次求解。
BoundEquation bindConductorOperator(const EquationBindingInput&);
}
