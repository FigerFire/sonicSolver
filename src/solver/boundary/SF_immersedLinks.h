#pragma once
/// @file SF_immersedLinks.h
/// @brief 速度压力响应的轴向及切向读点与不可穿透网格面。离散算子只读已绑定的分侧样本。

#include "core/interfaces/SF_stencilBoundary.h"
#include "core/config/types/SF_termRecipe.h"
#include <algorithm>
#include <array>
#include <stdexcept>
#include <vector>

namespace SF { class Field; }

namespace SF::Boundary {

/// @brief 同一条相邻节点连线有一个通量标记，两个读点可以有不同的虚拟样本。
/// @details 槽号按有向面和读点所在侧索引，样本由浸入端口持有。
class ImmersedLinks {
    FDM::IStencilBoundary& boundary_;
    // bindSample 对可直接读取的邻点返回 -1。没有方程行的端点不参与面归属。
    static constexpr int noReader=-2;
    // 正常连线只保留标记。投影槽可被多个面复用，壁面牵引的索引须独立于样本槽号。
    struct WallSide {
        int center;
        std::array<std::array<int,2>,3> tangent;
    };
    std::vector<WallSide> walls_;
    // 以低索引节点和轴标识一条连线。第 0、1 列分别从低、高索引端读向对侧。
    std::vector<std::array<std::array<int,2>,3>> sides_;
    const std::vector<FDM::VelocityPressureSample>* samples_=nullptr;
    const FDM::VelocityPressureSample* projected(int slot) const {
        if(slot==noReader) throw std::logic_error("Missing immersed velocity stencil support");
        if(slot<0) return nullptr;
        if(!samples_) throw std::logic_error("Immersed U,p sample read before boundary publication");
        return &samples_->at(slot);
    }

public:
    /// @param[in] field 已按同一几何分类的串行网格。
    /// @param[in] cells 本次响应实际推进的流体内点，不含外边界和固体。
    /// @param[in] exterior 外边界节点掩码，物体不能截断外边界支撑。
    /// @param[in,out] boundary 借用的分侧端口。登记所有实际读取的支撑后冻结槽号。
    /// @param[in] mu 动量方程中实际的动力黏度，Pa s。
    /// @param[in] form 动量黏性项。偏应力面还需从同一侧取虚拟端点的切向邻居。
    /// @param[in] forceDensity 已由速度方程权重和密度换算的均匀体力，全局分量 [Pa/m]。
    ImmersedLinks(const Field& field,const std::vector<int>& cells,const std::vector<unsigned char>& exterior,
                  FDM::IStencilBoundary& boundary,double mu,FDM::ViscousForm form,std::array<double,3> forceDensity={});

    /// @brief 当前 U 和 p 的物理边界及 halo 均已就绪。更新样本引用，不写物理场。
    void publish(const State::DistributedFieldView& u,const State::DistributedFieldView& p) {
        samples_=nullptr;
        samples_=&boundary_.publishVelocityPressure(u,p);
    }

    /// @return 面值只由低端的方程行生成。低端没有方程行时由高端生成。
    /// @param[in] sign 从当前方程行到相邻点的轴向步长，取 +1 或 -1。两行仍各自装配带符号的残差。
    bool assemblesFace(int axis,int lower,int sign) const {
        return sign>0 || sides_.at(lower).at(axis)[0]==noReader;
    }

    /// @return 连线截交时两个方向均禁止体积通量和压力修正响应。lower 为轴向低端节点。
    bool blocked(int axis,int lower) const {
        const auto& pair=sides_.at(lower).at(axis);
        return pair[0]>=0 || pair[1]>=0;
    }

    /// @return 连通面返回 -1。封闭面返回从本行沿 sign 出发的壁侧编号，薄板的两侧互不覆盖。
    int wallSide(int axis,int lower,int sign) const {
        const auto& pair=sides_.at(lower).at(axis);
        const int index=pair[sign<0];
        if(index<0 && pair[sign>0]>=0)
            throw std::logic_error("No immersed sample bound for this side of a blocked link");
        return index<0 ? -1 : index;
    }
    std::size_t wallSideCount() const { return walls_.size(); }

    /// @return 空指针表示可直接读取真实节点，跨壁时只读当前 reader 一侧的样本。
    const FDM::VelocityPressureSample* sample(int axis,int reader,int target) const {
        const int side=wallSide(axis,std::min(reader,target),reader<target?1:-1);
        return side<0 ? nullptr : projected(walls_.at(side).center);
    }
    /// @brief 从真实读点看向虚拟端点沿切向 axis 偏移 sign 格的位置，sign 为 -1 或 +1。
    /// @return 可见时为空，调用方读取该位置的已准备物理值。未绑定切向支撑时报错。
    const FDM::VelocityPressureSample* tangentSample(int side,int axis,int sign) const {
        return projected(walls_.at(side).tangent.at(axis)[sign>0]);
    }
};
} // namespace SF::Boundary
