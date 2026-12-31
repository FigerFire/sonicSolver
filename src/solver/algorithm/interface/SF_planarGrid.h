#pragma once
/// @file SF_planarGrid.h
/// @brief 预计算二维正交控制体的所有权、邻接和有向面，区分域外、固壁与并行副本。
#include "core/config/types/SF_immiscible.h"
#include "core/interfaces/SF_executionRuntime.h"
#include "solver/discretization/SF_cellFace.h"
#include <algorithm>
#include <array>
#include <cstdint>
#include <initializer_list>
#include <optional>
#include <vector>

namespace SF::SolverAlgorithm {
/// @brief 不拥有网格或通信器。每个活动单元代表一个单位跨距的矩形控制体。
class PlanarGrid {
public:
    using Patch=FDM::InterfacePatch;
    /// @brief 已 SUM 到规范单元的积分力。数值为两分量每单位跨距的力 [N/m]，尚未乘步长。
    struct CellForce {
        int cell;
        std::array<double,2> value;
        double resistance; ///< 该行接收的 Σ w k [kg/(m s)]，与力同次归并，供显式步长使用。
    };
    /// @brief 有限体积小球的规范面排液数据。由点相持有，体积分数和投影在同一物理区间内借用。
    struct Displacement {
        std::optional<int> faceSampleInterval; ///< 只读采样频率，不影响通量发布。
        bool sample(int step) const {return faceSampleInterval && (step==1 || step%*faceSampleInterval==0);}
        double maximum=0.; ///< 输入的局部占比上界，小于 1。
        double speedBound=0.; ///< 正常漂移任一格两向排出量和排入量除以面长及区间时长的共同上界 [m/s]。
        double supportSpeed=0.; ///< 可选局部界。全域点漂移速度 1 范数上界除以最小保留份额 [m/s]。
        std::vector<double> support; ///< 仅 localSupport 分配。步首 3×3 点体积除以本格面积，选步期间只读规范行。
        /// @return 给定规范行的分向占位上界和纯漂移有效排量速率上界 [m/s]。两者均只供选步。
        double maxOccupancy(int c) const {return support.empty()?maximum:std::min(maximum,support[c]);}
        double maxSweepSpeed(int c) const {return support.empty()?speedBound:std::min(speedBound,support[c]*supportSpeed);}
        std::vector<double> old,middle,next; ///< 格心占比，步首、第一向后和步末候选。各含一层邻区。
        std::vector<double> sweep,rate; ///< 有向点扫掠量 J [面积/h²] 和端点体积速度 j [m/s]，外面恒为零。
        std::vector<double> cellRate; ///< 仅 cellMoments。两列格心 Σ β_pc V_pd [m/s]，发布到一层后才插值到规范内面。
        std::vector<double> faceFraction; ///< 与 rate 同一时刻的无向面占位，按累计权重对位置的导数沉积。
        /// @return 冻结全步点通量率下，第 k 个等长子区间边界的占比。0 和 count 直接读取真实端点。
        /// @details 仅用于非分向载流体积分，点轨迹分解的 middle 不代表半时刻，不能在这里插入。
        double occupancy(int c,int k,int count) const {
            if(k==0)return old[c];
            if(k==count)return next[c];
            return k<=count-k?old[c]+(next[c]-old[c])*(double(k)/count):
                              next[c]+(old[c]-next[c])*(double(count-k)/count);
        }
        /// @return 该内面的剩余液体开度。cell 是与 rate 同版的格心占位，f 为有向面槽，l,r 是相邻格。
        double opening(const PlanarGrid& grid,const std::vector<double>& cell,int f,int l,int r) const {
            return faceFraction.empty()?1.-grid.atFace(l,r,f/grid.total,cell[l],cell[r]):1.-faceFraction[f];
        }
    };
    /// @brief lower、upper 是逻辑坐标递增方向上的两个平面工作槽。slot 为 axis*total+lower。
    /// @details exterior 为域外侧符号，内部面为 0。提交所有权查询前先换为物理格号。
    struct Face {
        int axis,lower,upper,slot,exterior;
        const Patch* patch;
        int interior() const {return exterior>0?lower:upper;}
        bool opening() const {return patch && patch->opening();}
    };
    /// @brief 绑定物理网格及活动点集。在创建任何变系数压力行之前验证几何并同步活动标签。
    PlanarGrid(Field&,int blockId,FDM::IExecutionRuntime&,const FDM::ImmiscibleInput&);
    Field& mesh;
    const int block;
    const int total; ///< 每个工作分量的槽数 MX×MY，含 xy halo。不含空向层，不用作三维物理场跨度。
    FDM::IExecutionRuntime& runtime;
    const FDM::ImmiscibleInput& model;
    const std::array<int,2> stride;
    const int fieldOffset; ///< 第一真实 xy 层在原物理数组中的起始格号，保持原网格全局编号及分区所有权。
    /// @return 含外层的本地横纵下标对应的工作槽。只接受当前块上的 i,j。
    int cell(int i,int j) const {return j*stride[1]+i;}
    /// @return 工作格 c 对应的第一真实层物理格号。用于原网格拓扑、登记场或自由度接口。
    int fieldCell(int c) const {return fieldOffset+c;}
    /// @return 物理发布时同一二维控制体对应的两个真实空向格号，均写入同一解。
    std::array<int,2> fieldCells(int c) const {return {fieldCell(c),fieldCell(c)+total};}
    double left=0.,bottom=0.; ///< 源区左下角单元中心坐标 [m]，所有分区相同。
    std::int64_t width=0; ///< 源区列数，全局编号按 x 最快递增。
    std::int64_t offsetX=0,offsetY=0; ///< 本块第一个物理格心在全域中的零起始列号、行号。
    /// @return 源网格零起始行主序格号，供瞬时连通图和规范内面排序。只接受域内格或其副本。
    std::int64_t globalCell(int c) const;
    const double h; ///< 最小轴向步长 h₀ [m]，用于窄带、参考面积和统一通量单位。
    bool rectilinear() const {return model.planarFaces.has_value();}
    /// @return 使用统一步长的方格绑定且每块整个物理平面均活动。各块在网格绑定时共同确定。
    bool fullSquarePlane() const {return fullSquarePlane_;}
    /// @return 本格沿轴 d 的格宽 [m]。真实格与三层域内副本可读，禁止查询域外虚格。
    double span(int c,int d) const {return widths_.empty()?h:widths_[d*total+c];}
    /// @return 实际控制体面积 [m²] 和该面积相对 h₀² 的比值。用于把共享面扫掠量换回格平均。
    double area(int c) const {return span(c,0)*span(c,1);}
    double weight(int c) const {return relativeArea_.empty()?1.:relativeArea_[c];}
    /// @return 压力与电势投影共用的行度量 (Δx/h₀,Δy/h₀)。网格绑定时在格宽 COPY 后
    ///         按 owned 的本地格号升序构造，直到重新绑定网格前只读。等距方格用空表。
    const std::vector<std::array<double,2>>& relativeWidths() const {return relativeWidths_;}
    /// @return 同一轴两个相邻活动格的中心距 [m]。取半格宽之和，不重复减去大坐标原点。
    double spacing(int c,int other,int d) const {return .5*(span(c,d)+span(other,d));}
    /// @return 相邻两格的线性插值在公共面上的值，left、right 为沿轴 d 从低到高的中心值。
    double atFace(int l,int r,int d,double leftValue,double rightValue) const {
        if(!rectilinear())return .5*(leftValue+rightValue);
        const double L=span(l,d),R=span(r,d);
        return (R*leftValue+L*rightValue)/(L+R);
    }
    std::vector<int> owned,local; ///< 第一平面全部规范行，以及包含共享点的全部物理行。
    std::vector<Face> faces; ///< 每一个物理面仅在规范持有者上出现。
    std::vector<double> x,y; ///< 活动单元中心 [m]。
    bool active(int c) const {return label_[c]!=0.;}
    /// @brief 已复制的物理外侧标记，含全部三层邻区。可直接查最外层，不再访问它的外邻格。
    bool exteriorSide(int c,int side) const {return (int(label_[c])&(2<<side))!=0;}
    /// @brief 只在活动单元使用。跨分区内面返回空指针。side 为 -x,+x,-y,+y。
    const Patch* boundary(int c,int side) const;
    /// @brief 从持有者向第一真实平面的单元工作数组复制共享点和指定的 xy 矩形邻区，包含角区。
    /// @param[in] depth 每侧外层数，0 使用整个通信计划。较深的原数组槽保持不动，不能当作本次副本。
    void copy(const char* name,std::vector<double>& data,int components=1,int depth=0) const;
    /// @brief 同一就绪点的单元数组。每个字段按分量连续存放，存储仍归算法工作区。
    struct CellField {
        const char* name;
        std::vector<double>& values;
        int components=1;
    };
    /// @brief 按本次字段顺序合并同一矩形邻域的 COPY。各进程的深度和层号须相同。单层数组按 total 分量跨度，完整物理场按 mesh.TotalSize()。
    /// @param[in] xyPlane 默认 0 只发布计算层。直接借用双层物理场时传 -1 同时发布两层。
    void copy(std::initializer_list<CellField> fields,int depth=0,int xyPlane=0) const {
        copyCells(fields,depth,xyPlane,false);
    }
    /// @brief 仅供读取本地活动格及规范面活动端点的计算使用。发布首个 xy 平面的共享副本。
    /// @details 若任一分区的规范面需读外层端点，各分区同时发布一层。调用者不可假设其他外层有效。
    void copyFaceCells(std::initializer_list<CellField> fields) const {
        copyCells(fields,faceCellsSharedOnly_?0:1,0,faceCellsSharedOnly_);
    }
    /// @brief 同一计算阶段就绪的面量。借用三个方向槽，传递时各自保留有向或无向语义。
    struct FaceField {
        const char* name;
        std::vector<double>& values;
        State::ExchangeKind kind=State::ExchangeKind::CanonicalFaceFlux;
    };
    /// @brief 批次只跨越同一就绪点。所有参与进程使用相同的字段顺序。
    /// @param[in] axis -1 发布第一真实平面的 x、y 两方向，0、1 仅发布其中已完成扫掠的方向。
    void copyFaces(std::initializer_list<FaceField>,int axis=-1) const;
    /// @brief 任何分区的输入不满足条件时，所有参与者在同一操作退出。
    void require(bool localValid,const char* reason) const;
private:
    bool faceCellsSharedOnly_=false; ///< 绑定时由全体的规范面及活动标签确定，随固定面表失效。
    void copyCells(std::initializer_list<CellField> fields,int depth,int xyPlane,bool sharedOnly) const;
    bool fullSquarePlane_=false;
    std::vector<double> widths_,relativeArea_; ///< 宽度只在绑定时 COPY 一次，面积比由同一对宽度就地导出。
    std::vector<std::array<double,2>> relativeWidths_; ///< 每个规范标量行一对相对格宽，不含共享副本。
    std::vector<double> label_; ///< 位 0 活动，位 1–4 是所属的物理外边界。
};
}
