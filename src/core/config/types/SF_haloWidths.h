#pragma once
/// @file SF_haloWidths.h
/// @brief 数值模板对相邻块轴向外层和同一源区内盒式邻域的独立需求。
#include <algorithm>

namespace SF::FDM {
/// @brief 层数均以网格点计，零表示该类模板没有请求。不同算子在组合时分别取最大值。
/// @details 面拓扑和六邻编号至少需要紧邻一层。盒式请求由域内真实持有者直接 COPY，
///          可跨越多个分块，不要求每一个邻块独自覆盖整个半径。
struct HaloWidths {
    int axial=0; ///< 普通轴向模板对相邻供给块的要求。
    int box=0;   ///< 按源区下标取所有域内样点，含面、棱、角。
    /// @return 输入网格和工作区必须提供的最小外层容量。
    int storage() const {return std::max(axial,box);}
    /// @return 同形界面逐层 donor 映射的深度，包含编号与面两侧的点。
    int direct() const {return std::max(axial,box>0?1:0);}
    /// @brief 累积一个实际消费方的要求，不改动物理场或触发通信。
    void include(HaloWidths other) {
        axial=std::max(axial,other.axial);
        box=std::max(box,other.box);
    }
};
}
