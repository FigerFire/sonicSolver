#pragma once
/// @file SF_planeWall.h
/// @brief 固定平面上定值速度或定压开口的相容算法，借用守恒场或独立的速度、压力视图。

#include "core/config/SF_configTypes.h"
#include "core/interfaces/SF_scalarEquationData.h"
#include "core/system/SF_equationIR.h"
#include "core/state/SF_distributedField.h"
#include "reconstruction/ILW/SF_wallPolynomial.h"
#include "reconstruction/ILW/SF_pressureOpening.h"
#include <functional>
#include <set>

namespace SF::Boundary {

/// @brief 固定平面上共用模板的目标共享投影行。只保存几何及数值工作区，不保存物理状态。
class PlaneWall {
public:
    using Visibility=std::function<bool(int,int)>;

    /// @param[in] closure 编译后的单面定值速度 [m/s] 或表压 [Pa]、动量系数及局部操作顺序。
    /// 守恒热力学端口只接受法向分量为零的定值速度。
    /// @param[in] field 已初始化且已分类的网格。几何与物性在使用期内固定。
    /// @param[in] visible 可选的同侧可见性检查，绑定完成后不保留。
    /// @param[in] exterior 守恒状态的相邻面条件。独立压力端口传空。
    /// @param[in,out] edges 同一组边界已登记的交线，用于检测多壁相交。
    /// 守恒路径还据此排除普通逐场写入。独立压力端点以外的交线由横向条件写入。
    PlaneWall(const System::BoundaryClosureContract& closure,const Field& field,
              const Visibility& visible,const FDM::BoundaryConfig* exterior,std::set<int>& edges);
    /// @brief 当前阶段完整 Q 就绪后写壁面和外层，写回后作废热力学缓存。
    void apply(Field& field) const;
    /// @brief 将平面节点加入 p 的边界掩码，交棱沿用横向边界。检查 U 与编译的定值一致。
    /// @param[in] velocity 按网格集合展开的定值和零梯度速度条件。
    /// @param[in,out] pressureMask 从普通压力条件开始，增加本壁面负责的节点。
    /// @return 相容面编号 2*axis + upper。交线的普通零梯度不能沿这个面的法向取值。
    int bindPressure(const Field& field,const std::vector<FDM::CellBoundaryData>& velocity,
                     std::vector<unsigned char>& pressureMask) const;
    bool pressureOpening() const { return opening_.has_value(); }
    /// @brief 定压开口的速度由内点投影，普通零梯度不能再覆盖它。
    bool projectsVelocity(const std::string& patch) const { return opening_ && patch_==patch; }
    /// @brief 检查定压开口的两场和交线，取得第一层域外压力的独占写入权。
    /// @param[in,out] exterior 按字段线性索引标记本开口的域外压力，保留其它已绑定开口的标记。
    /// @return 物理面编号 2*axis + upper。横向速度的零梯度从已投影的端点向交线延拓。
    int bindOpening(const Field&,const FDM::ScalarEquationData& velocity,const FDM::ScalarEquationData& pressure,
                    std::vector<unsigned char>& exterior) const;
    /// @brief 定压开口先对当前视图内点施加法向相容，写入同一速度视图的物理端点，交线由横向条件写入。
    void applyVelocity(State::DistributedFieldView& velocity) const;
    /// @brief 只读当前物理或预测速度、内部表压。定值速度写 p 端点，定压开口写第一层域外 p。
    /// 此处不修改 δp、U 或面通量。
    void apply(const State::DistributedFieldView& velocity,State::DistributedFieldView& pressure) const;

private:
    using Index=std::array<int,3>;
    struct Window {
        std::vector<Index> offsets;
        std::vector<ILW::WallProjection> layers;
    };
    struct Node { Index point; Index edge; std::size_t window; };
    std::string patch_;
    FDM::ViscousWallRecipe method_;
    std::array<double,3> velocity_{}; ///< 已编译的全局速度定值，m/s。投影只取相对速度。
    std::optional<ILW::PressureOpening> opening_;
    int tangent_=0,normal_=1,span_=2,inward_=1;
    std::vector<Node> nodes_;
    std::vector<Window> windows_;

    template<class Value,class Read,class Write>
    void evaluate(const Field&,Read,Write) const;
    template<class Value,class Output,class Read,class Project,class Write>
    void evaluateOpening(const Field&,Read,Project,Write) const;
};
}
