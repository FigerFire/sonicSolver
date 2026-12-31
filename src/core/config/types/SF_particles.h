#pragma once
/// @file SF_particles.h
/// @brief 离散点相的运动定律、初始样本与采样频率。输入冻结后不存活跃粒子或迁移副本。
#include <array>
#include <cstdint>
#include <cmath>
#include <optional>
#include <vector>

namespace SF::FDM {

/// @brief 稀相运动。无惯性时只推进位置；有限惯性采用球形颗粒的阻力与浸没重力。
struct ParticleInput {
    /// @brief 球形颗粒的材料与阻力闭合。聚并后计算阻力应传入团聚球的实际直径。
    struct Sphere {
        double diameter,density; ///< 初级球直径 [m]、材料密度 [kg/m³]。
        enum class Drag { Stokes,SchillerNaumann };
        Drag drag=Drag::Stokes;
        /// @return 无量纲阻力比 C_D Re/24，零滑差取连续极限。分段端点沿用用户 DBM 的定义。
        double resistance(double re) const {
            if(drag==Drag::Stokes || re<.1)return 1.;
            return re>1000.?re/24.*.44:1.+.15*std::pow(re,.687);
        }
    };
    bool finiteRe() const {return sphere && sphere->drag==Sphere::Drag::SchillerNaumann;}
    struct Seed {
        std::int64_t id;
        std::array<double,3> position; ///< 物理坐标 [m]。平面时输入仅 x,y。
        std::array<double,3> velocity{}; ///< 惯性粒子的初速 [m/s]。示踪点由流体速度决定。
    };
    std::optional<Sphere> sphere;
    /// @brief 线性插值在格心折点取正侧矩形，或取包含该点且所有角都在流体内的最高编号矩形。
    /// 折点两侧有相同的点值和转置。fluid 的距离梯度在带内完整单元上取等立体角平均。二次样条另有完整三点支撑。
    enum class Interpolation {TensorLinear,TensorLinearFluidKnots,QuadraticSpline};
    Interpolation interpolation=Interpolation::TensorLinear; ///< 载流体取样和反力的同一组权重。几何距离探针独立。
    bool quadratic() const {return interpolation==Interpolation::QuadraticSpline;}
    bool fluidKnots() const {return interpolation==Interpolation::TensorLinearFluidKnots;}
    /// @brief 步首显式、固定流速指数响应，或固定质量和位置的双向后向欧拉阻力交换。三者均以步首滑差确定阻力系数。
    enum class Response {OldSample,FrozenExponential,CoupledImplicit};
    Response response=Response::OldSample;
    /// @brief coupledImplicit 的位置积分取步首球速，或同一阻力子步终检后的球速。冻结指数仍按解析平均漂移。
    enum class DriftVelocity {StepStart,ImplicitEnd};
    DriftVelocity driftVelocity=DriftVelocity::StepStart;
    bool endDrift() const {return driftVelocity==DriftVelocity::ImplicitEnd;}
    /// @brief 耦合阻力子问题用质量内积的共轭梯度法，按真实方程的相对残差验收。
    double dragTolerance=1.e-11;
    int dragIterations=100;
    /// @brief 冻结双向纯阻力的质量内积谱界。默认要求每个模态不反号，可选只要求动能不增长。
    enum class DragBound {NonOscillatory,EnergyStable};
    DragBound dragBound=DragBound::NonOscillatory;
    /// @brief 冻结占位的纵向容积模态限步，与质量内积的纯阻力界独立取交。
    enum class ProjectionBound {None,Longitudinal};
    ProjectionBound projectionBound=ProjectionBound::None;
    /// @brief 显式要求背景液体的物质加速度与球的附加质量。零系数仍包含背景加速度。
    std::optional<double> addedMassCoefficient;
    /// 非空时回传反向阻力。二维是单位跨距的代表球数 [1/m]，三维是每条记录的代表球数 [1]。
    /// 输入键及符号量纲由相系统的空间维度核对，运行态仅保留一个值。
    std::optional<double> representativeCount;
    /// 选择两向排液时的最大可用球占比。未选择时按稀相处理，不扣除液相容积。
    std::optional<double> maximumFraction;
    /// 端点投影可只对占位插值，或让占位和点相体积速度同用累计导数或格心矩插值。整步扫量总由轨迹决定。
    enum class FaceOccupancy {CellInterpolation,CumulativeDerivative,CellMoments};
    FaceOccupancy faceOccupancy=FaceOccupancy::CellInterpolation;
    bool derivativeOpening() const {return faceOccupancy==FaceOccupancy::CumulativeDerivative;}
    bool cellMoments() const {return faceOccupancy==FaceOccupancy::CellMoments;}
    bool localDisplacementBound=false; ///< 按同一步首 3×3 占位界定扫量和可用体积。只用于无聚并重定位的规则漂移。
    /// @brief 在投影端点按时刻或按接受步号选择完整气区，保留格心体积求积和独立点相动量。
    struct GasTransfer {
        /// @brief 交回几何独立于捕获时序和点权重。圆盘或球按选定分组的总量与一阶矩建立，液体按联合支撑交换。
        enum class ReleaseReconstruction { Deposition, SupportDisk, SupportSphere };
        ReleaseReconstruction releaseReconstruction=ReleaseReconstruction::Deposition;
        bool byCapture=false; ///< 圆盘或球按捕获时的来源分组，每个初始点独立成组。
        bool captureByAperture=false; ///< 捕获以公共面的 PLIC 气侧正交集计组，排液可行性仍在整片正气量上核对。
        bool symmetricPairing=false; ///< 选择圆盘交回时，按方格八种等距次序的平均配额代替全组混合。
        bool supportDisk() const {return releaseReconstruction==ReleaseReconstruction::SupportDisk;}
        bool supportSphere() const {return releaseReconstruction==ReleaseReconstruction::SupportSphere;}
        std::optional<double> captureTime,releaseTime; ///< 物理秒。释放时交回整批气球。
        std::optional<int> captureIntervalSteps; ///< 每逢正整数倍数的物理步筛选。
        std::optional<double> capturePeriod; ///< 周期 [s]，始于第一个正整数倍。三种捕获时序只能选其一。
        int captureCells=0; ///< 独立支撑的最大正气量格数，零表示未配置捕获。
        /// @brief 等面积圆或等体积球的直径除以 h。捕获取上界，交回取下界，同时配置时要求严格迟滞。
        /// @details 捕获按四/六邻接完整解析气量。交回通常按正占位连通组，byCapture 时按每个来源的点记录体积。与阻力定律的球径相互独立。
        std::optional<double> captureMaxDiameterCells,releaseMinDiameterCells;
        std::optional<double> captureMaxFraction; ///< 每个正气量格生成等体积记录，沉积前按整组最大值筛选，等号可捕获。
        /// @brief 交回按当前两圈分向支撑。TwoSweepCapture 在捕获时另预留一次双方漂移。
        /// TransportStencil 在每个接受端点按实际相子段与点轨迹模板计算下一步可达范围。
        enum class LiquidGuard { None, SplitSweep, TwoSweepCapture, TransportStencil };
        LiquidGuard liquidGuard=LiquidGuard::None;
        bool separateSweeps() const {return liquidGuard!=LiquidGuard::None;}
        bool reserveSweep() const {return liquidGuard==LiquidGuard::TwoSweepCapture;}
        bool guardTransport() const {return liquidGuard==LiquidGuard::TransportStencil;}
        bool resolveAtWall=false; ///< 任一正占位格有固壁面即整组交回，捕获也要求新点支撑不含这类格。
        std::optional<double> releaseMinFraction; ///< 任一格点占位达到此值即整组交还。独立于不可越过的容量上限。
        std::optional<double> captureGapCells; ///< 拟生成球表面至捕获后剩余 PLIC 的间隙须严格大于此值，单位 h。
        std::optional<double> releaseGapCells; ///< 球表面到现有 PLIC 并集边界的外间隙上限，单位 h。只交回命中支撑。
    };
    std::optional<GasTransfer> gasTransfer; ///< 仅用于排液的气相材料。格心求积记录保留独立的代表体积。
    /// @brief 步末弦段判交，或用冻结线性阻力轨迹的首次入射限制所有方程的步长。
    enum class Detection {SweptChord,FrozenEntry};
    std::optional<Detection> binarySticking; ///< 等代表球数的完全黏结。聚并后每条记录的直径由所含初级球体积之和决定。
    std::optional<int> faceSampleInterval; ///< 首步及该间隔的倍数，在规范内面取排液、动量和压力投影样本。
    std::vector<Seed> initial;
    bool plicBoundary=false; ///< 附加报告点到气液 PLIC 并集边界的有符号距离，不替换运动方程的插值。
    std::optional<double> proximityNormal; ///< 附加报告 PLIC 最短路法向。数值为以 h 归一的路径分辨宽度，只判方向唯一性。
    int intervalSteps; ///< 输出初值和指定步号的已接受粒子。
};
}
