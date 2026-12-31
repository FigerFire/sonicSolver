/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.06.07-----------*/

#pragma once

#include "core/config/types/SF_boundaryReconstruction.h"

/// @file SF_thermodynamicClosure.h
/// @brief 标量热力学边界适配：压力输入转化为守恒总能量闭合。

#include "SF_field.h"
#include "SF_idealGasDefaults.h"

#include <vector>
#include <set>

namespace SF {
namespace Boundary {

/// @brief 读取已经发布的密度分量之和 [kg/m³]。动量和能量尚未闭合时也可使用。
/// @return 正有限总密度。只读守恒数组，不访问可能属于上一轮的 EOS 缓存。
double densityAt(const Field& field,int i,int j,int k,const char* operation="Boundary");

/// @brief 从守恒量计算压力。
/// @param field 守恒量场。
/// @param i i索引。
/// @param j j索引。
/// @param k k索引。
/// @return 由当前守恒状态得到的压力。
double pressureAt(const Field& field, int i, int j, int k);

/// @brief 从守恒量计算温度。
/// @param field 守恒量场。
/// @param i i索引。
/// @param j j索引。
/// @param k k索引。
/// @return 理想气体温度。
double temperatureAt(const Field& field, int i, int j, int k);

/// @brief 用指定压力和当前密度/动量重建守恒总能量。
/// @param field 守恒量场。
/// @param i i索引。
/// @param j j索引。
/// @param k k索引。
/// @param pressure 边界压力。
void setEnergyFromPressure(Field& field, int i, int j, int k,
                           double pressure);

/// @brief 用指定温度和当前密度/动量重建守恒总能量。
/// @param field 守恒量场。
/// @param i i索引。
/// @param j j索引。
/// @param k k索引。
/// @param temperature 边界温度。
void setEnergyFromTemperature(Field& field, int i, int j, int k,
                              double temperature);

/// @brief 按压力边界条件闭合，并把结果回写到守恒总能量 E。
/// @param field 守恒量场。
/// @param pSettings IO读取的压力边界条件。
/// @param reconstruction 已解析的外边界选择。
/// @param[in] coupledEdges 由耦合端面提供能量的交棱节点，普通压力边界不写入。
void updateEnergyFromPressure(Field& field,
                              const std::vector<BCSetting<double>>& pSettings,
                              FDM::ExteriorReconstruction reconstruction = {},const std::set<int>& coupledEdges = {});

/// @brief 按温度/热流边界条件闭合，并把结果回写到守恒总能量 E。
/// @param field 守恒量场。
/// @param thermalSettings IO读取的温度/热流边界条件。
/// @param dynamicViscosity 常动力粘度。
/// @param prandtl Prandtl 数。
/// @param reconstruction 已解析的外边界选择。
/// @param[in] prescribedEdges 整态端面已闭合的交线索引。绝热和 empty 都不能重算这些端点的外层。
void updateEnergyFromThermalBoundary(
    Field& field,
    const std::vector<ThermalBCSetting>& thermalSettings,
    double dynamicViscosity,
    double prandtl,
    FDM::ExteriorReconstruction reconstruction = {}, const std::set<int>* prescribedEdges = nullptr);

} // namespace Boundary
} // namespace SF
