#pragma once
/// @file SF_cellFace.h
/// @brief 单元方程共用的有向面连接及固定网格度量。方向从 lower 指向 upper。

#include "core/field/SF_field.h"

#include <array>
#include <cstddef>
#include <stdexcept>

namespace SF::Discretization {

/// @brief 遍历一条本地活动行负责生成的有向面，调用方须恰好遍历每条本地活动行一次。
/// @param[in] localRow 判断相邻点是否也在本地遍历范围内，通信 halo 不算本地行。
/// @param[in] visit 接收方向及较小逻辑坐标端点 (axis,i,j,k)。内部面由低端行访问，
/// 高端行只补没有本地低端行的负侧面。跨块再由几何上的规范持有者掩码去重。
/// @details 不读物理场、不发起通信。生成后由上层计划将共享面 COPY 到其余副本。
template<class LocalRow,class Visitor>
inline void forEachOwnedFaceAt(const Field& mesh,int i,int j,int k,
        const std::array<bool,3>& active,bool distributed,const LocalRow& localRow,const Visitor& visit) {
    for(int axis=0;axis<3;++axis) if(active[axis]) {
        const int x=i-(axis==0),y=j-(axis==1),z=k-(axis==2);
        if(x<0 || y<0 || z<0 || i+(axis==0)>=mesh.MX() ||
           j+(axis==1)>=mesh.MY() || k+(axis==2)>=mesh.MZ())
            throw std::runtime_error("Cell face stencil exceeds the allocated halo.");
        if(!localRow(x,y,z) && (!distributed || mesh.isCanonicalFaceOwner(axis,x,y,z)))
            visit(axis,x,y,z);
        if(!distributed || mesh.isCanonicalFaceOwner(axis,i,j,k)) visit(axis,i,j,k);
    }
}

/// @brief 在已筛选规范面的遍历中判断一侧有流体行的面是否属于本分区。
/// @param[in] lower 面低端索引，包含 halo。interior 是相邻的唯一活动单元。
/// @details 域内掩码面可能已有双端点的 GlobalFace，其通量由已有持有者发布。
/// 源网格外边界没有第二个全局端点，不在面通信表里。只有相邻行的 owner 消费该面，
/// 不允许切向共享行的每个副本重复计算、积分固壁载荷或开口通量。
inline bool ownsOneSidedFace(const Field& mesh,int axis,int lower,int interior) {
    int i,j,k;
    mesh.getIJK(lower,i,j,k);
    if(mesh.isSharedFace(axis,i,j,k))return mesh.isCanonicalFaceOwner(axis,i,j,k);
    mesh.getIJK(interior,i,j,k);
    return mesh.isGlobalDofOwner(i,j,k);
}

/// @brief 绑定时检查本块规范面的所有活动端点是否都是所选物理层中的真实格，含共享副本。
/// @param[in] faces 由 forEachOwnedFaceAt 从本地活动格生成的有向面，端点至多跨一格。
/// @param[in] active 按已同步的标签或行号辨认活动格，排除外边界及掩码中的非活动侧。
/// @param[in] offset 工作槽到网格格号的偏移。整块存储取零，单平面存储取首个真实 xy 层的起始格号。
/// @param[in] layers 从首个真实 xy 层开始的连续层数，平面传一，三维传本块 NZ。
/// @return 仅为本块判据。调用方须在所有分区取逻辑与后统一声明 COPY 范围。
template<class Faces,class Active>
inline bool physicalFaceEndpoints(const Field& mesh,const Faces& faces,const Active& active,int offset=0,int layers=1) {
    const int g=mesh.NG();
    for(const auto& face:faces)for(int c:{face.lower,face.upper})if(active(c)) {
        int i,j,k;
        mesh.getIJK(c+offset,i,j,k);
        if(i<g || i>=g+mesh.NX() || j<g || j>=g+mesh.NY() || k<g || k>=g+layers)return false;
    }
    return true;
}

/// @brief 已校验的结构面在含 halo 的三方向工作区中的位置。每个轴占用 count 个连续槽。
/// @param[in] lower 工作区中沿正向的低端格号。单平面工作区取 i+MX*j，全块取三维格号。
inline std::size_t cellFaceIndex(std::size_t count,int axis,int lower) {
    return std::size_t(axis)*count+lower;
}
/// @brief 三维全块存储使用原网格格数作分量跨度。
inline std::size_t cellFaceIndex(const Field& mesh,int axis,int lower) {
    return cellFaceIndex(mesh.TotalSize(),axis,lower);
}

/// @brief 每个本地生成通量的面一条记录，MPI 副本只在 COPY 后读取对应的数组槽。
/// @details boundary 为外边界端点，内部面为 -1。截断面不传递体积通量，两侧黏性样本仍独立。
struct CellFace {
    int lower, upper, boundary;
    unsigned char axis;
    bool prescribedVelocity, pressureOpen, blocked;
    /// @return 只有连通的内部面或定压开口才接收压差修正并需要两端的物理压力梯度。
    bool hasPressureResponse() const {return !blocked && (boundary<0 || pressureOpen);}
};

/// @brief 预测和校正反复使用的固定度量。压力工作区失效时不随数值解一同重建。
struct CellFaceGeometry {
    std::array<double,3> area; ///< 有向面积向量 [m²]。
    double magnitude;          ///< 面积 [m²]。
    double spacing;            ///< 两端间距 [m]，只供有压力响应的面读取。
};

} // namespace SF::Discretization
