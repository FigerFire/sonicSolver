/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.06.07-----------*/

#pragma once

/// @file SF_ilwClosure.h
/// @brief IBM ghost-cell 的 ILW 几何前处理与高阶闭合接口。

#include "SF_field.h"
#include "SF_ibmConfig.h"
#include "SF_ilwStorage.h"
#include "models/ibm/topology/SF_ibmTopology.h"
#include "methods/numerics/structured/SF_structured.h"

namespace SF {
namespace IBM {
namespace GhostILW {

/// @brief IBM/ILW几何前处理统计。
struct PreprocessStats {
    int candidates = 0;
    int built = 0;
    int requestedOrder = 0;
    double planGeometrySeconds = 0.0;
    double planSampleSeconds = 0.0;
    double planSpacingSeconds = 0.0;
    double planProbeSeconds = 0.0;
    double planWallFitSeconds = 0.0;
    double planCurvatureSeconds = 0.0;
    double planHigherFitSeconds = 0.0;
};

/// @brief 在IBM setup阶段预计算ILW局部几何矩阵和导数提取权重。
///
/// 该函数只使用几何、单元拓扑和已缓存的样本索引，不读取流场状态；
/// 时间推进时ILW只需按预计算权重代入当前流场变量。
///
/// @param[in] config 本次 Ghost 几何预处理使用的重构与供体设置。
/// @param field 结构网格场，只读取IBM拓扑与单元分类。
/// @param storage IBM模块拥有的ILW样本与计划存储。
/// @param geometry IBM拓扑几何（ghost层、壁面/镜像点、法向、壁面速度）。
/// @param requestedMaxOrder 希望预计算的最高Taylor阶；ILW3/5/7/9对应2/4/6/8。
/// @param minimizeWallFitAmplification 是否在增长模板中选择权重放大最小的同阶壁面拟合。
/// @return 前处理统计信息。
PreprocessStats preprocessIBMGeometry(const Field& field,
                                      Storage& storage,
                                      const IBMGeometry& geometry,
                                      const IBMRuntimeConfig& config,
                                      int requestedMaxOrder,
                                      bool minimizeWallFitAmplification = false);

/// @brief 使用预计算计划和当前守恒邻域构造 Euler ILW ghost。
bool buildGhostStateForCell(const Field& field, const Storage& storage,
                            int i, int j, int k,
                            int requestedOrder, double gamma, double qGhost[5]);

} // namespace GhostILW
} // namespace IBM
} // namespace SF
