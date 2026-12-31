#pragma once

/// @file SF_stencilBoundary.h
/// @brief 供空间模板借用的分侧边界值。几何绑定与阶段读取分开，物理 Q 不被覆盖。

#include <array>
#include <vector>

namespace SF::State { struct DistributedFieldView; }

namespace SF::FDM {

/// @brief 某个读点侧的虚拟样本。速度为全局笛卡尔分量 m/s，压力为 Pa，允许表压。
struct VelocityPressureSample {
    std::array<double,3> velocity;
    double pressure;
};

class IStencilBoundary {
public:
    virtual ~IStencilBoundary() = default;
    /// @brief 静止几何下登记一次从真实流体点到模板点的读取。参数是 patch 平铺节点号。
    /// @return 可直读物理/halo 值时为 -1，跨壁时为当前侧专用的非负槽号。
    virtual int bindSample(int reader,int target)=0;
    /// @brief 所有活动算子的支撑已登记，冻结槽号并核对所选常动力黏度（Pa s）。
    /// @param[in] forceDensity 均匀体力密度，全局笛卡尔分量 [Pa/m]，有热方程时只能为零。
    virtual void finishBinding(double molecularViscosity,std::array<double,3> forceDensity={})=0;
    /// @return 本边界持有的当前阶段完整守恒态，长度等于 patch 的 NVar，至下次边界准备有效。
    virtual const double* sample(int slot) const=0;
    /// @return 几何上两点之间是否无截交。绑定外壁时核对可见性，不注册虚拟目标。
    virtual bool visible(int reader,int target) const=0;
    /// @brief 物理边界和 halo 就绪后，从同一网格的当前速度与压力发布所有分侧样本。
    /// @return 边界持有的槽表，内容至下一次发布有效。调用方冻结索引，离散计算只读表，不触发重构。
    virtual const std::vector<VelocityPressureSample>& publishVelocityPressure(
        const State::DistributedFieldView& velocity,const State::DistributedFieldView& pressure)=0;
};

} // namespace SF::FDM
