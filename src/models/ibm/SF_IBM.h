/// @file SF_IBM.h
/// @brief IBM 对 application/solver 暴露的薄 facade。
///
/// @par 接口约定
/// 仅绑定 Ghost 几何、边界重构和静止壁面 SST 数据。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

#include "SF_field.h"
#include "SF_ibmConfig.h"
#include "SF_immersedSystem.h"
#include "core/interfaces/SF_immersedTurbulenceBoundary.h"
#include "geoProcessing/SF_STLGeometry.h"
#include "method/ghost/SF_ghost.h"
#include "method/ghost/SF_viscousStencil.h"
#include <memory>
#include <functional>


#include <string>
#include <vector>

namespace SF::IBM {

/// @brief 统一 IBM 组合根；只负责生命周期和对外端口转发。
///
/// 方法选择只有一个权威来源：`IBMRuntimeConfig::method`。几何加载、方法装配、
/// capability 构造和启动日志分别位于 `common/`，避免 facade 再次膨胀。
class IB final : public FDM::IImmersedSystem, public FDM::IImmersedTurbulenceBoundary {
public:
    /// @brief 从冻结的运行配置装配 IBM。
    bool setup(Field& field,
               const std::string& caseDir,
               const std::vector<std::string>& stlFiles,
               const IBMRuntimeConfig& config);

    bool active() const { return active_; }
    bool usesGhostCells() const;
    /// @brief 在当前绑定的几何上检查两个不同物理流体节点间的可见性，不依赖节点分类或扫掠壁距。
    /// @param[in] reader,target 同一 patch 的平铺节点号，随几何变化需重新查询。
    bool visible(int reader,int target) const;
    /// @brief 仅在步末更新显式 step 几何，返回节点分类是否改变。
    bool commitGeometry(Field&,double time);
    /// @brief 位姿变化后在新几何上重新发布已请求的组合壁距。
    void onGeometryChange(std::function<void(Field&)> publish) { publishDistance_=std::move(publish); }
    /// @brief 空间算子借用本 patch 的分侧模板，存活到下次 setup。
    FDM::IStencilBoundary* stencilBoundary() { return stencil_.get(); }


    const FDM::ImmersedMethodSelection& methodSelection() const override;
    const FDM::ImmersedMethodCapabilities& capabilities() const override;
    const FDM::ImmersedAlgorithmDescriptor& algorithmDescriptor() const override;
    const std::vector<FDM::ImmersedFluidPort>& fluidPorts() const override;


    /// @brief 在指定物理时刻刷新 ghost 状态。
    /// @param field 待闭合的守恒场。
    /// @param time 当前 RK/时间推进 stage 的物理时刻，单位 s。
    /// @param dt 当前物理步长，单位 s；初始化阶段允许为 0。
    void applyGhostCells(Field& field, double time, double dt);
    void applySST(const Field& field,double laminarMu,std::vector<double>& k,
                  std::vector<double>& omega,std::vector<double>& muT) const override;

private:
    const Field* wallField_ = nullptr;
    bool active_ = false;
    GeoProcessing::STLGeometry geometry_;
    double geometryTime_=0.;
    std::function<void(Field&)> publishDistance_;
    GhostIBM::WeightBuilder ghostWeights_;
    std::unique_ptr<GhostIBM::ViscousStencil> stencil_;
    GhostIBM::GhostCellIBM ghostCell_;

    IBMRuntimeConfig config_;
    FDM::ImmersedMethodSelection selection_;
    FDM::ImmersedMethodCapabilities capabilities_;
    FDM::ImmersedAlgorithmDescriptor descriptor_;
    std::vector<FDM::ImmersedFluidPort> fluidPorts_;
};

} // namespace SF::IBM
