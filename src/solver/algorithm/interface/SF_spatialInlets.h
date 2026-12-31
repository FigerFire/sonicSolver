#pragma once
/// @file SF_spatialInlets.h
/// @brief 真实三维入口的纯相覆盖条件。切面反演、格心重测距与点查询共用同一侧号及气相迹。
#include "core/config/types/SF_immiscible.h"
#include "methods/math/geometry/SF_boxCut.h"
#include <optional>
#include <vector>

namespace SF::SolverAlgorithm {

/// @brief 体积工作区持有。patches 借用已核对 inletCoverage 的冻结面配置，side 只存网格拓扑。
/// @details 绑定时按全域坐标填写活动格及三层角邻区。空表表示未选 pureTrace，−1 表示本格无入口。
struct SpatialInlets {
    using Trace=Math::Geometry::BoxCut::PureTrace;
    const std::vector<FDM::InterfacePatch>& patches;
    std::vector<signed char> side;

    /// @return c 所在的规范入口侧号或 −1。分区界面不产生入口。
    int index(int c) const {return side.empty()?-1:side[c];}

    /// @return 给定的整张方形面纯相条件。side 的低位区分该轴的负、正面。
    std::optional<Trace> trace(int c) const {
        const int i=index(c);
        if(i<0)return std::nullopt;
        return Trace{i/2,i%2?1:-1,patches[i].gasFraction==1.};
    }

    /// @param[in] alpha 本次查询的格内气率，捕获试删时必须传入剩余气率。
    /// @return 只有格内为相反纯相时入口本身才是额外的界面。混合格已经由覆盖入口的切面表示。
    std::optional<Trace> jump(int c,double alpha) const {
        const auto face=trace(c);
        if(face && alpha==(face->gas?0.:1.))return face;
        return std::nullopt;
    }
};

} // namespace SF::SolverAlgorithm
