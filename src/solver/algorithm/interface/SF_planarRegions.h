#pragma once
/// @file SF_planarRegions.h
/// @brief 平面气区和扫掠收支按活动掩码及源格号建立同向四邻面图。
#include "SF_planarGrid.h"
#include "solver/algorithm/pressure/SF_cartesianRegions.h"

namespace SF::SolverAlgorithm {
/// @brief 在首个物理 xy 层排除内壁与非活动点，连通片标签沿用平面源网格的 x 快格号加一。
/// @details present 仅判断持有格。connected(c,t,axis,sign) 只接收活动邻点，须检查 t 也入图且关系对称。
///          借用的网格及判据数据须同一版本，已 COPY 一层。跨块标签仅在 propagate 共同收敛后可读。
struct PlanarRegions final : CartesianRegions {
    template<class Present,class Connected>
    PlanarRegions(const PlanarGrid& grid,Present present,Connected connected)
        :CartesianRegions(grid.mesh,grid.block,grid.runtime,grid.owned,0,
                          [&](int c){return grid.globalCell(c);},present,
                          [&](int c,int t,int axis,int sign){return grid.active(t) && connected(c,t,axis,sign);}) {}
};
} // namespace SF::SolverAlgorithm
