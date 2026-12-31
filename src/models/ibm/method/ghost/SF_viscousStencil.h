#pragma once

/// @file SF_viscousStencil.h
/// @brief 绑定可见流体供体并在每个阶段发布分侧 Ghost 状态。

#include "SF_wallSection.h"
#include "core/config/types/SF_boundaryReconstruction.h"
#include "core/interfaces/SF_stencilBoundary.h"

#include <map>
#include "methods/math/geometry/SF_boundaryRepresentation.h"

namespace SF { class Field; }
namespace SF::IBM::GeoProcessing { class STLGeometry; }

namespace SF::IBM::GhostIBM {

class ViscousStencil final : public FDM::IStencilBoundary {
public:
    /// @brief 建立二维截面或三维有限曲面并就地设置 field 的流体掩码与壁距。Q 在后续初始化。
    /// @param[in] method 编译后冻结的常黏度动量定律和可选热定律。
    /// @param[in] surface 双面薄板或闭合曲面，决定可见性和流体侧。
    /// @param[in] seedLayers 正整数表示为壁距传播保留的精确种子层数，零表示全域直接求距。
    ViscousStencil(Field& field,const GeoProcessing::STLGeometry& geometry,
                   const FDM::ViscousWallRecipe& method,FDM::GhostReconstruction::Surface surface,int seedLayers);
    /// @return 两个真实流体节点间的线段是否无截交。只查同一重构几何，不登记样本槽位。
    bool visible(int reader,int target) const override;
    int bindSample(int reader,int target) override;
    /// @brief 按实际黏度和全局均匀体力 [Pa/m] 冻结机械端口。含热端口仍等待首次同侧声阻抗。
    void finishBinding(double molecularViscosity,std::array<double,3> forceDensity={}) override;
    const double* sample(int slot) const override;
    /// @brief 物理边界及 halo 就绪后，从绑定场的当前 Q 读取供体，更新所有槽。无物理场写回。
    void publish();
    /// @brief 只读独立 U,p 内点，在对应的读点侧发布全局速度和表压。无 Q 或温度访问。
    const std::vector<FDM::VelocityPressureSample>& publishVelocityPressure(
        const State::DistributedFieldView& velocity,const State::DistributedFieldView& pressure) override;

private:
    struct Slot {
        WallFrame frame;
        int target;
        std::vector<int> donors;
        Boundary::ILW::WallProjection projection;
        std::vector<Math::Geometry::SurfaceJet> walls;
    };
    struct Donor {
        int cell;
        std::array<double,3> velocity{};
        double pressure=0.,temperature=0.,impedance=0.;
    };
    const Field& field_;
    FDM::ViscousWallRecipe method_;
    int span_, x_, y_;
    std::optional<WallSection> section_;
    bool swept_=false;
    std::optional<Math::Geometry::BoundaryRepresentation> surface_;
    std::vector<int> regions_;
    double tolerance_=0.;
    Math::Geometry::Point spatialPoint(int cell) const;
    int bindSpatial(int reader,int target);
    void addDonor(Slot& slot,int cell);
    std::array<int,3> size_;
    std::array<double,3> origin_{},spacing_{};
    std::map<std::pair<int,int>,int> lookup_;
    std::vector<int> donorIndex_;
    std::vector<Donor> donors_;
    std::vector<Slot> slots_;
    std::vector<double> state_;
    std::vector<FDM::VelocityPressureSample> mechanical_;
    bool bound_=false, ready_=false, pending_=false;
    double mu_=0.;
    WallPoint point(int cell) const;
    void readDonors();
    void buildProjections(std::array<double,3> forceDensity={});
    template<class Values,class Write> void evaluate(Write write) const;
    void selectDonors(Slot& slot,int reader,bool isolatedPlane);
};

} // namespace SF::IBM::GhostIBM
