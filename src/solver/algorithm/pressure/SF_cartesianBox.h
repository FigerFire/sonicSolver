#pragma once
/// @file SF_cartesianBox.h
/// @brief 同向非周期三维张量网格的均匀格距、持有行与自然格号，供不同标量约束和输运共用。
#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace SF {
class Field;
namespace FDM { class IExecutionRuntime; }

namespace SolverAlgorithm {
/// @brief 固定网格的度量与持有关系快照。使用含外层的本地格号，三轴均沿物理坐标递增。
/// @details 保存值及索引，不拥有物理场或线性代数行。分区、坐标或持有者改变后须重新绑定。
struct CartesianBox {
    std::array<int,3> stride{}; ///< 本地含外层格号沿各正轴的一格增量。
    std::array<int,3> size{}; ///< 全域各轴真实格数，不重计分区共享点。
    std::array<int,3> offset{}; ///< 本块首个真实格心在全域的零起始整数下标。
    std::array<double,3> origin{}; ///< 全域三轴最低格心坐标 [m]，与低端面相隔半格。
    std::array<double,3> width{},area{}; ///< 各轴格距 [m]，垂直于该轴的面面积 [m²]。
    double h0=0.,volume=0.; ///< 最小格距 [m] 与单格体积 [m³]。
    std::int64_t count=0; ///< 全域规范活动格数。size 仍描述整个包围盒。
    std::vector<int> owned,local; ///< 规范持有格与全部真实格（含共享副本），均不含外层。
    /// @brief 按需保留的全域格号 I+size[0]*(J+size[1]*K)，x 最快。物理域外为 -1。
    /// @details 只保证真实格及持有格的六个面邻点已核验。棱角外层未必有编号，
    ///          判断其是否在域内须按 offset、size 和本地整数坐标，不能按 -1 推断。
    std::vector<std::int64_t> natural;
    std::vector<unsigned char> active; ///< 有 cellSet 时的唯一活动格判定，含三层棱角。无选区的独立标量约束不分配。
    std::optional<int> internalPatch; ///< 只有实际去掉体素时才有值，借用已注册的边界编号。
    /// @return 与活动格 c 相邻的单边面所属边界。side 取 ±1，物理箱面按轴两两排列，掩码面共用内部壁。
    /// @details c 是含 halo 的本地格号，调用者已确认其侧邻格不活动。只读坐标下标，不改变有向法向。
    int patch(const Field& mesh,int c,int axis,int side) const;
};

/// @brief 从唯一格心、负端面数与共享拓扑核验三维均匀直角格网，不改变输入场和物理时钟。
/// @param[in] mesh,block 每进程一个同向非周期块。使用全部真实格心 [m]，至少一层外区。
/// @param[in] runtime 所有进程同序进入。按持有者 COPY 整数两次，全域计数均按持有格计算。
/// @param[in] keepTopology 是否将核验用的自然格号交给调用方。为假时返回空的 natural。
/// @param[in] cellSet 可选的流体格集合名。指定时需要三层邻区，所有丢弃的格均须有明确的壁面归属。
/// @param[in] internalPatch 掩码内壁所用的已有边界序号。绑定时按规范格 COPY 活动标记，校验六面连通。
/// @return 可供方程工作区按值持有的几何与格号。每轴全域至少两个不同格心，允许三轴格距不同。
/// @throws std::runtime_error 格距、体积、坐标或六侧邻接关系不相容，或有分区缺少持有格。
CartesianBox cartesianBox(Field& mesh,int block,FDM::IExecutionRuntime& runtime,bool keepTopology,
                          const std::string& cellSet={},std::optional<int> internalPatch=std::nullopt);
} // namespace SolverAlgorithm
} // namespace SF
