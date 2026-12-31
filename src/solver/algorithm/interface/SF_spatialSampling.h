#pragma once
/// @file SF_spatialSampling.h
/// @brief 等宽三维格心点定位、插值及其转置权重，带符号距离的三线性与有限 PLIC 探针。

#include "core/config/types/SF_particles.h"
#include "methods/math/geometry/SF_pathDirection.h"
#include "solver/algorithm/pressure/SF_cartesianBox.h"
#include <array>
#include <cstdint>
#include <optional>
#include <vector>

namespace SF::SolverAlgorithm {

struct SpatialInlets;

/// @brief 借用固定等宽 CartesianBox 并持有规范块号列。无物理场、点状态或时钟所有权。
/// @details 只有绑定时请求三层含棱角 COPY。查询均不通信，调用方准备相应时刻的格心列。
class SpatialSampling {
public:
    using Vec=std::array<double,3>;
    using Index=std::array<int,3>;
    using Array=std::vector<double>;

    /// @brief 一个坐标在当前分区中的完整格心支撑。移动、换块或改变插值后必须重新定位。
    struct Stencil {
        int host=-1,owner=-1; ///< 本地含外层宿主槽与持有该格的块号，两者均从 0 开始。
        Index index{}; ///< 宿主的全域真实格下标，x 最快。
        Vec offset{}; ///< 相对宿主格心的偏移，以格宽为单位，范围 [-1/2,1/2)。

        /// @brief 读取一列已同步格心数据。offset 是分量的起始槽，非向量分量号。
        /// @throws std::invalid_argument 未定位、列长度不足或结果非有限。
        double sample(const Array& field,int offset=0) const;

        /// @return 已同步 8 或 27 点气率的凸组合，按实际权和归一。不修改速度取样和反力权重。
        /// @throws std::invalid_argument 未定位、格心列不完整或支撑违反分数取样契约。
        double sampleFraction(const Array& alpha) const;

        /// @return 已定位的 8 或 27 个气相体积分数均严格为零，含恰好零权的角点。调用前须 COPY 到模板覆盖范围。
        bool pureLiquid(const Array& alpha) const;

        /// @brief 按 x 最快的固定顺序将每个非零插值系数传给 visit(本地槽,权重)。
        /// @details 仅枚举，不写载荷或通信。跨块转置贡献由调用方按真实持有者 SUM。
        template<class Visit> void eachWeight(Visit&& visit) const {
            for(int k=0;k<width_;++k)for(int j=0;j<width_;++j)for(int i=0;i<width_;++i) {
                const double w=weights_[0][i]*weights_[1][j]*weights_[2][k];
                if(w!=0.)visit(first_+i+j*stride_[1]+k*stride_[2],w);
            }
        }
    private:
        friend class SpatialSampling;
        int span_=0,first_=0,width_=0; ///< 分量跨度、支撑首槽和每轴取点数。
        Index stride_{};
        unsigned knotAxes_=0; ///< 流体侧线性插值与格心重合的坐标轴，x、y、z 依次占低三位。
        std::array<Vec,3> weights_{}; ///< 三个一维因子，按轴再按该轴由低到高存储。
    };

    /// @brief 距离场的三线性插值与可选的真实点到分片界面的查询。两种距离单位均为 m，气侧为负。
    struct Probe {
        int phase=2; ///< 三线性场的相别，-1 气、0 界面、+1 液、2 截断且不能判侧。
        bool inBand=false,normalValid=false; ///< 分别表示点值支撑在带内，以及至少一个完整带内单元给出非零合成梯度。
        double distance=0.; ///< 含截断平台的插值，仅 inBand 时可作带内距离。
        Vec gradient{}; ///< 原插值盒的物理偏导。fluid 折点有完整带内支撑时取各有效盒的立体角均值。法向只在 normalValid 时可用。
        double boundary=0.; ///< 开启 cuts 时为带符号的有限界面距离，带外只给有符号 3h 平台。
        bool boundaryValid=false; ///< 开启查询且最近界面严格在 3h 内。
    };

    /// @brief 由所有分区同时建立。grid 须已通过三层全域等宽立方格核验且比本对象长寿。
    /// @param[in] interpolation 每轴三格的二次样条，或每轴两格的线性权与折点取迹规则。
    /// @param[in] inlets 借用同一三层邻区的真实入口侧号和已编译相迹，寿命同 grid。
    SpatialSampling(Field& mesh,int block,FDM::IExecutionRuntime& runtime,const CartesianBox& grid,
                    const SpatialInlets& inlets,FDM::ParticleInput::Interpolation interpolation);

    /// @brief 从全域坐标 x [m] 求半开宿主及完整 8 或 27 格模板。原块和接收块均可查询。
    /// @details 三维点相限完整盒。流体侧线性闭区间只在精确的最末格心取内侧两格，偏移仍按原宿主。
    /// @return 坐标不合法、物理支撑不全或超出本块已复制区域时无值。不能以空值替代有效点。
    std::optional<Stencil> locate(const Vec& x) const;

    /// @brief 在持有宿主的分区上只读同一端点的几何。即使运动用样条，距离探针仍用八格三线性。
    /// @param[in] phi 三维带符号格心距离 [m]，一层角邻区就绪，平台宽度为 3.5h。
    /// @param[in] alpha,normal,intercept 仅 cuts 为真时读取。气量、三列气相外法向和小相深度已 COPY 三层。
    /// @param[out] paths 启用有限界面法向时使用。调用者传本点独占的空容器，接收格宽单位的路径候选。
    /// @throws std::invalid_argument 宿主、列、距离或切面不合法。异常由外层同步处理。
    Probe probe(const Stencil& at,const Array& alpha,const Array& phi,const Array& normal,
                const Array& intercept,bool cuts,Math::Geometry::PathDirection<3>* paths=nullptr) const;

    /// @brief 含外层槽转持有块号、槽转全域自然号、自然号反查本区槽。无效或无副本均返回 -1。
    int owner(int cell) const;
    std::int64_t natural(int cell) const;
    int local(std::int64_t natural) const;

    /// @return 到气体并集有限边界的有符号距离，以 h 为单位，带外只报告 ±3。
    /// @param[in] at 唯一持有者的本地模板。alpha、normal、intercept 同代且已 COPY 三层。
    /// @details 可用于捕获试删后的剩余气区。只删除整组切面，不改剩余格的几何。
    ///          纯入口相跳按本次 alpha 判断。混合格使用实际有限切面，其他外边界不作为界面。
    /// @param[out] paths 可选的本点路径候选。直达有限面片的首段即垂足或最近边界点到查询点的位移。
    double boundaryDistance(const Stencil& at,const Array& alpha,const Array& normal,const Array& intercept,
                            Math::Geometry::PathDirection<3>* paths=nullptr) const;

private:
    const CartesianBox& grid_;
    const SpatialInlets& inlets_;
    const int block_,ghost_;
    const Index shape_;
    const FDM::ParticleInput::Interpolation interpolation_;
    Array owner_; ///< 持有块号加一，零专指本块未持有且未收到副本的槽。
    int slot(const Index& global) const;
};

} // namespace SF::SolverAlgorithm
