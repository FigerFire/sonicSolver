/// @file
/// @brief 按局部六面体顶点编号构造有向面、面键及块面归属。
///
/// @par 接口约定
/// 块面编号和边的参数方向均由顶点次序决定；相同顶点集合可用于查归属，但不能替代计算法向所需的有向次序。

#pragma once

#include "SF_meshGen.h"

#include <algorithm>
#include <map>

namespace SF::MeshGen {

using BlockFace = std::array<int, 4>;

/// @brief 六个 hex 面按外法向排序，前两个面是局部 0–3 和 4–7 截面。
inline constexpr std::array<BlockFace, 6> hexFaces{{
    {0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4},
    {1, 2, 6, 5}, {2, 3, 7, 6}, {3, 0, 4, 7}
}};

inline BlockFace blockFace(const MeshBlock& block, int side)
{
    const auto& local = hexFaces.at(side);
    return {block.verts[local[0]], block.verts[local[1]],
            block.verts[local[2]], block.verts[local[3]]};
}

/// @brief 共用同一组全局顶点的面拥有同一个身份，独立于绕序。
inline BlockFace faceKey(BlockFace face)
{
    std::sort(face.begin(), face.end());
    return face;
}

inline std::map<BlockFace, int> blockFaceOwners(const std::vector<MeshBlock>& blocks)
{
    std::map<BlockFace, int> owners;
    for (const auto& block : blocks)
        for (int side = 0; side < hexFaces.size(); ++side)
            ++owners[faceKey(blockFace(block, side))];
    return owners;
}

} // namespace SF::MeshGen
