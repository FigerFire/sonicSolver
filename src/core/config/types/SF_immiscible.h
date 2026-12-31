#pragma once
/// @file SF_immiscible.h
/// @brief 两种不混溶流体的密度、黏度闭合、几何相分数初值与物理面数据。

#include "core/config/types/SF_pressureConfigTypes.h"
#include "methods/math/SF_phaseMixture.h"
#include <array>
#include <optional>
#include <variant>
#include <string>
#include <vector>

namespace SF::FDM {

/// @brief 物理面。速度单位 m/s，压力单位 Pa。角度以液相内部、度为单位。
struct InterfacePatch {
    /// 规范物理侧。连续两个条目为同轴负侧、正侧。二维只读取前四项，MPI 边界不在其中。
    inline static const std::array<std::string,6> sides{"left","right","bottom","top","front","back"};
    enum class Kind { NoSlip, Slip, Velocity, Pressure, TotalReducedPressure };
    Kind kind;
    enum class OpenVelocity { ZeroGradient, PressureInletOutlet };
    OpenVelocity openVelocity=OpenVelocity::ZeroGradient;
    /// @return 开口按静压或扣除静水项的总压定标，法向速度由压力投影求出。
    bool opening() const {return kind==Kind::Pressure || kind==Kind::TotalReducedPressure;}
    /// @return 步首面速度向外为正，回流时给定零切向入流，法向仍由压力约束。
    bool fixesTangent(double outward) const {return openVelocity==OpenVelocity::PressureInletOutlet && outward<0.;}
    /// @brief 外部反应器的纯气进料。产率 [kg/C] 已含电流效率，阴极对应正外向电流。
    struct FaradaicInlet {
        /// 一摩尔气体由 electrons 摩尔电子产生。量纲依次为 kg/mol、无量纲、无量纲、C/mol。
        struct Stoichiometry {double molarMass,electrons,currentEfficiency,faradayConstant;};
        /// 一阶释放。每面由相同给定面密度起步，后续按各自的电流推进。
        struct SurfaceStorage {double residenceTime,initialMassPerArea;}; ///< [s]， [kg/m²]。
        std::optional<SurfaceStorage> storage;
        std::variant<double,Stoichiometry> yield; ///< 实测 kg/C 或供 WHAT 展开法拉第关系的物性。
        bool cathodic;
        bool solved=false; ///< 定势时读取各面的实际电流，定流时使用给定外向密度。
    };
    bool solvedFeed() const {return faradaic && faradaic->solved;}
    bool storesGas() const {return faradaic && faradaic->storage.has_value();}
    /// @return 法速直接依赖同一端点的待求电流，需在投影前或投影中求电荷。
    bool currentFeedback() const {return solvedFeed() && !storesGas();}
    /// @return 需要逐面法速而非定流常速。暂存入口在电流给定时也可能随时间变化。
    bool variableFeed() const {return solvedFeed() || storesGas();}
    std::optional<FaradaicInlet> faradaic; ///< 只限定入口法向流量。无体积源和域内物种消耗。
    std::array<double,3> velocity{};
    double pressure=0;
    double gasFraction=0; ///< 入口或开口回流组成。正向排出时使用上游几何通量。
    double liquidAngle=90;
};

/// @brief 不混溶相的体积平衡输入。alpha 为气体体积分数，平面总量按单位跨距计算。
/// @details 解析时冻结。只引用一个注册网格点集，物理面按 -x,+x,-y,+y 及可选 -z,+z 成对排列。
/// 内部网格对齐固壁借用明确指定的静止壁面条件，不参与压力行装配。
struct ImmiscibleInput {
    /// @brief 解析气泡的几何初值 [m]。给定速度 [m/s] 时按两相质量初始化单流体动量。
    struct Circle { double x,y,radius; std::optional<std::array<double,2>> velocity; };
    /// 相的正则幂律。mu 为零剪切值。transitionRate 的单位为 s⁻¹，index 无量纲。
    struct RegularizedPowerLaw {double transitionRate,index;};
    struct Material {
        double rho,mu; ///< kg/m³、Pa·s
        std::optional<RegularizedPowerLaw> rheology;
        bool variable() const {return rheology && rheology->index!=1.;}
    };
    /// 同一格、同一剪切率下两相的动力黏度 [Pa·s]。按相分数配比，可复用到半格分层积分。
    struct PhaseViscosity {
        double liquid,gas;
        double mixture(double a) const {return Math::phaseBlend(1.,a,liquid,gas);}
    };
    Material liquid, gas;
    /// @brief 共享温度的显热模型。只含已核对的相物性和温度 [K]，温度状态由注册场独占。
    struct Thermal {
        /// @brief 液体、解析气体、可选排液点相的同一物性。α、β 均按整格体积计。
        struct Properties {
            double liquid,gas;
            std::optional<double> dispersed;
            double mixture(double a,double b) const {
                // 显热的载流项还需独立随 U 输运，点相热量在这里按实际占位并回总体积。
                return b==0.?Math::phaseBlend(1.,a,liquid,gas):Math::phaseBlend(1.,a,liquid,gas,b)+b*dispersed.value();
            }
        };
        Properties heatCapacity; ///< 定压比热 [J/(kg K)]。材料来自流体相时共用该相的物性。
        std::optional<Properties> conductivity; ///< 导热系数 [W/(m K)]。缺省无热扩散。
        bool jouleHeating=false; ///< 输入时向显热式贡献焦耳热，编译后由最终 WHAT 与扫掠的步首读依赖确定。
        double initial;
        /// 定温壁或定速入口的温度，以及定压开口的回流温度。绝热壁留空。
        std::array<std::optional<double>,6> boundary; ///< 轴序 −x,+x,−y,+y,−z,+z。空向配置只读前四侧。
    };
    std::optional<Thermal> thermal;
    double sigma; ///< N/m
    enum class SurfaceForce { CSF, DensityWeightedCSF };
    SurfaceForce surfaceForce=SurfaceForce::CSF;
    enum class CapillaryPressure { Full, FirstCircle };
    CapillaryPressure capillaryPressure=CapillaryPressure::Full; ///< 压力投影解全压或扣除已知毛细势的剩余机械压力。
    bool separatesPressure() const {return capillaryPressure==CapillaryPressure::FirstCircle;}
    /// @return 第一只初始圆按气泡为正、液滴为负的曲率 [1/m]。仅在已校验的 firstCircle 路径读取。
    double referenceBend() const {return (alpha0==0.?1.:-1.)/disks.at(0).radius;}
    enum class SurfaceTension { BalancedCSF,BalancedJump };
    SurfaceTension surfaceTension=SurfaceTension::BalancedCSF;
    /// @brief 与压力差共置的毛细势指示量。中心对称格内直线过格心时两侧面积相等。
    /// @param[in] a 真实气相面积分数。返回值仅供表面力和对应力矩约束，不能回填输运或物性。
    double capillaryIndicator(double a) const {
        if(surfaceTension==SurfaceTension::BalancedCSF)return a;
        return a>.5?1.:a<.5?0.:.5;
    }
    /// @return 两端气相面积分数对应的有向毛细势差。带权式积分 ∫ρ(H)/ρmean dH，纯相总跳跃仍为 1。
    double capillaryDifference(double aLower,double aUpper) const {
        const double lower=capillaryIndicator(aLower),upper=capillaryIndicator(aUpper);
        const double jump=upper-lower;
        if(surfaceForce==SurfaceForce::CSF)return jump;
        return jump*((density(lower)+density(upper))/(liquid.rho+gas.rho));
    }
    std::array<double,3> gravity{}; ///< m/s²
    std::vector<InterfacePatch> boundary=std::vector<InterfacePatch>(4);
    /// @return z 两端是否均有物理通量或墙面闭合。空向由三场共同声明，不能从薄网格猜测。
    bool spatial() const {return boundary.size()==6;}
    /// @return 只有直接定势产气需要同端点反馈。暂存模型由步首电流和旧面密度显式推进。
    bool hasCurrentFeedback() const {
        for(const auto& b:boundary)if(b.currentFeedback())return true;
        return false;
    }
    bool hasVariableFeed() const {
        for(const auto& b:boundary)if(b.variableFeed())return true;
        return false;
    }
    bool hasSurfaceStorage() const {
        for(const auto& b:boundary)if(b.storesGas())return true;
        return false;
    }
    std::string cellSet;
    /// @brief SFM 只有中心时按网格登记的全域有序 x、y 面坐标 [m] 恢复正交矩形。未登记时验证等距方格。
    std::optional<std::array<std::vector<double>,2>> planarFaces;
    std::optional<int> internalWall;
    enum class Transport { SplitPLIC,SplitVanLeer,UnsplitFCT,UnsplitPLIC };
    Transport transport=Transport::SplitPLIC; ///< 两向条带积分或共享供体库存的多维通量修正。
    bool unsplit() const {return transport==Transport::UnsplitFCT || transport==Transport::UnsplitPLIC;}
    /// @return 与算法预制和执行绑定核对的相输运方法名。
    const char* transportMethod() const {
        if(transport==Transport::UnsplitPLIC)return "UnsplitPLIC";
        return unsplit()?"UnsplitFCT":linearTransport()?"SplitVanLeer":"SplitPLIC";
    }
    enum class TangentialTransport { SingleVelocity, Circulation, PairedCirculation };
    TangentialTransport tangentialTransport=TangentialTransport::SingleVelocity; ///< 同向面扫掠，或按格心环量恢复混合格内的切向气液交换。
    enum class VelocityRecovery { FaceMean, InterfaceIntegral, EndpointIntegral };
    VelocityRecovery velocityRecovery=VelocityRecovery::FaceMean; ///< 面增速直接平均，或用同一切向交换恢复混合格内的折线积分。
    bool integrateInterface() const {return velocityRecovery!=VelocityRecovery::FaceMean;}
    bool endpointIntegral() const {return velocityRecovery==VelocityRecovery::EndpointIntegral;}
    bool tangentialExchange() const {return tangentialTransport!=TangentialTransport::SingleVelocity;}
    /// @return 是否把格内切向交换与其负转置毛细面力配对。配对关系指同一冻结几何上的未限幅算子。
    bool pairedExchange() const {return tangentialTransport==TangentialTransport::PairedCirculation;}
    int sweepSubcycles=1; ///< 冻结全步投影面速，将非分向相量输运等分为若干次局部积分。
    /// 同一规范面上的动量可直接守恒累加，或扣除接收格随质量运输的参考动量再求增量。
    enum class MomentumForm { Conservative, RelativeFlux };
    std::optional<MomentumForm> momentumForm;
    /// 保持历史离散。缺省在二维直接装配，在三维按接收格参考速度装配。
    bool relativeMomentum() const {
        return momentumForm?*momentumForm==MomentumForm::RelativeFlux:spatial();
    }
    enum class MomentumTime { StepStart, Subcycle, Projected };
    MomentumTime momentumTime=MomentumTime::StepStart; ///< 步首速度、同步子步，或用投影迭代速度消耗所选区间面质量。
    /// @return 对流是否与气量在同一段内更新。即使只有一段，也由扫掠向预测发布对流后速度。
    bool subcycleMomentum() const {return momentumTime==MomentumTime::Subcycle;}
    /// @return 是否在压力迭代中按整步净面质量重算给体速度。每轮的守恒动量都从步首重装。
    bool projectedConvection() const {return momentumTime==MomentumTime::Projected;}
    enum class FCTLimiter { DonorBudget, NetDonorBudget, LocalExtrema, MulesFCT };
    FCTLimiter fctLimiter=FCTLimiter::DonorBudget; ///< 共享给体库存，可将已兑现的减量分给增量面，或在局部极值内双侧分配。
    enum class FCTBudget { Grouped, FaceOutflow };
    FCTBudget fctBudget=FCTBudget::Grouped; ///< 双侧核准时，整组共用比例或只对增加旧库存开支的方向施加库存限制。
    bool faceOutflow() const {return fctBudget==FCTBudget::FaceOutflow;}
    enum class FCTReference { Upwind, LimitedDonor };
    FCTReference fctReference=FCTReference::Upwind; ///< 双侧限制的可行起点，原迎风份额或给体与所请求正向少数相出流的公共部分。
    enum class FCTPrelimit { None, PhaseSupport, SweptSupport };
    FCTPrelimit fctPrelimit=FCTPrelimit::None; ///< 规范面试算前，按两侧旧组分或少数相与法向扫掠条带的严格交叠确定可行方向。
    enum class FCTStencil { CellAndFaces,FaceNeighbours };
    FCTStencil fctStencil=FCTStencil::CellAndFaces; ///< 两种包络都包含真实低阶更新。后者限制孤立极值在修正步的恢复。
    bool netBudget() const {return fctLimiter==FCTLimiter::NetDonorBudget;}
    bool twoSidedLimiter() const {return fctLimiter==FCTLimiter::LocalExtrema || mulesFCT();}
    bool mulesFCT() const {return fctLimiter==FCTLimiter::MulesFCT;}
    int limiterPasses=3; ///< 每段的限制轮数。localExtrema 从基准增批，mulesFCT 从高阶递减试算后另做一次库存约束。
    enum class FCTReconstruction { LinearFace,VanLeerStrip,VanLeerFace,MovingPLIC };
    FCTReconstruction fctReconstruction=FCTReconstruction::LinearFace; ///< 非分向候选，面心插值、给体条带或面值、移动截线的时空浸没率。
    bool fractionSlope() const {
        return fctReconstruction==FCTReconstruction::VanLeerStrip || fctReconstruction==FCTReconstruction::VanLeerFace;
    }
    enum class VanLeerEvaluation { Slope, Endpoint };
    VanLeerEvaluation vanLeerEvaluation=VanLeerEvaluation::Slope; ///< 非分向线性剖面经斜率，或经少数相较小端值传到规范面。
    bool endpointProfile() const {return vanLeerEvaluation==VanLeerEvaluation::Endpoint;}
    enum class CompressionInterpolation { Advected, Linear };
    CompressionInterpolation compressionInterpolation=CompressionInterpolation::Advected; ///< 压缩项使用随流面值，或独立的面心线性插值。
    bool counterflow() const {return fractionSlope() && compressionInterpolation==CompressionInterpolation::Linear && compression>0.;}
    /// @return 两相可否反向流过同一面。速度外推须使用净质量给体；与压缩候选的构造方式分开。
    bool signedPhaseSweeps() const {return counterflow() || tangentialExchange();}
    double compression=1.; ///< 代数候选的无量纲压缩系数，取值 [0,1]。移动截线要求为零。
    std::optional<int> departureSampleInterval; ///< 非分向 PLIC。按步首混合格记录四面通量、旧截线和两个切分的保留量。
    std::optional<int> correctionSampleInterval; ///< 非分向修正。在首步及每隔指定步数记录二维四面或三维六面通量。
    bool sampleAllCorrections=false; ///< 仅改变显式观测域。为独立重放纯相邻区的距离预报，按需纳入全部活动格。
    bool linearTransport() const {return transport==Transport::SplitVanLeer;}
    enum class NormalFit { CellStencil,PairedCrossing,OpposingHeights,OpposingSlabs,SeparatedSlabs,JointGradient };
    NormalFit normalFit=NormalFit::CellStencil; ///< 格心模板、二维横穿面配对，或三维相向切面、三层体积差与一步预测距离的联合拟合。
    double normalHistory=0.; ///< 三维切面方向拟合中，保留量和真实流入合成方向的权重，属于 [0,1)。
    bool opposing() const {return normalFit==NormalFit::OpposingHeights || normalFit==NormalFit::OpposingSlabs || normalFit==NormalFit::SeparatedSlabs;}
    enum class VolumeFitShape { Plane,Osculating };
    VolumeFitShape volumeFitShape=VolumeFitShape::Plane; ///< 平面邻格气率残差或含局部等向二阶项的截距残差。
    int volumeFitPasses=0; ///< 非负切空间最小二乘轮数。普通格使用完整模板，separatedSlabs 用本侧模板。旧配对与解析交回的几何另有约束。
    enum class IntermediateNormal { Refit,FrozenCut,MappedCut,IsolatedCut };
    IntermediateNormal intermediateNormal=IntermediateNormal::Refit; ///< 首向后重拟合、冻结或映射存留截线，也可只对八邻同纯相的孤立存留截线映射。
    std::optional<int> splitSampleInterval; ///< 第一步及每隔指定步数记录中间混合格的实际截线与两向有向气量。
    enum class WallSweep { Uniform,LinearNoSlip };
    WallSweep wallSweep=WallSweep::Uniform; ///< 平均速度矩形，或沿给体无滑移壁按距壁线性变化的三角扫掠。
    enum class WallMomentum { Uniform,LinearNoSlip };
    WallMomentum wallMomentum=WallMomentum::Uniform; ///< 壁面切向动量的横向速度分布。线性时按距壁加权质量保持格平均。
    enum class WallTraction { CellMixture,LayeredShear,ContactMixture };
    WallTraction wallTraction=WallTraction::CellMixture; ///< 无滑移壁按本格或接触角迹混合黏度，分层剪切仅改变切向应力并按步首 PLIC 积分。
    std::optional<int> tractionSampleInterval; ///< 仅取混合格的规范无滑移面，采样所选混合时刻的系数及实际装配的壁面切应力。
    std::optional<int> wallSampleInterval; ///< 采样步间隔。仅输出平行于无滑移壁的分向扫掠和相量。
    enum class MomentumFlux { Upwind, SweptMinmod, BoundedMinmod, LinearUpwind };
    MomentumFlux momentumFlux=MomentumFlux::Upwind; ///< 常值、质量矩限制重构，或按给体中心梯度外推至面心。
    bool linearUpwind() const {return momentumFlux==MomentumFlux::LinearUpwind;}
    bool usesMassMoment() const {return momentumFlux==MomentumFlux::SweptMinmod || boundedMomentum();}
    bool boundedMomentum() const {return momentumFlux==MomentumFlux::BoundedMinmod;}
    enum class Stress { SymmetricCentral,LaplacianTranspose };
    Stress stress=Stress::SymmetricCentral; ///< 共面应变，或同分量法向扩散加步首格心转置偏应力的面插值。
    bool deferredTranspose() const {return stress==Stress::LaplacianTranspose;}
    enum class ViscosityTime { StepStart,Transported };
    ViscosityTime viscosityTime=ViscosityTime::StepStart; ///< 两相混合权取步首或本步输运后相分数。两相流变仍在步首求值。
    bool transportedViscosity() const {return viscosityTime==ViscosityTime::Transported;}
    enum class StressTime { StepStart,Projected };
    StressTime stressTime=StressTime::StepStart; ///< 普通单次应力，或在 HOW 的压力校正中用上一轮投影速度重装应力，冻结所选混合系数。
    bool projectedStress() const {return stressTime==StressTime::Projected;}
    enum class NormalViscosity { Harmonic,Linear };
    NormalViscosity normalViscosity=NormalViscosity::Harmonic; ///< 内面法向应力用半格阻力串联或按面位置线性插值。
    enum class InteriorShear { Harmonic,LayeredShear,Linear };
    InteriorShear interiorShear=InteriorShear::Harmonic; ///< 切向应力独立选用半格串联、按面位置线性插值或相邻 PLIC 分层的串联剪切阻力。
    std::optional<int> interiorShearSampleInterval; ///< 至少一端混合时采样步首截线、度量、两类黏度及真实装配的内面牵引。
    enum class FaceWeight { VelocityMean,FaceInertia };
    FaceWeight velocityTransfer=FaceWeight::VelocityMean; ///< 面预测的速度、惯性增量和上步速度。按几何距离或本次载流质量加权。
    FaceWeight stressTransfer=FaceWeight::VelocityMean; ///< 内面黏性增速取两格速度增量均值，或按本次两半格载流质量加权。
    std::optional<int> stressSampleInterval; ///< 采样两端载流密度不同的内面，记录本征流速映射到容积流速之前的预测量。
    enum class PressureResponse { DualMass, InterpolatedInverse, ViscousDiagonal, ViscousDualMass };
    PressureResponse pressureResponse=PressureResponse::DualMass; ///< 两半格总惯性，或距离插值的比容或动量逆对角系数。
    /// @return 面系数由两侧逆系数插值时，按物理半格分配面力，不能把同一面增速直接给两侧。
    bool inverseResponse() const {
        return pressureResponse==PressureResponse::InterpolatedInverse || pressureResponse==PressureResponse::ViscousDiagonal;
    }
    /// @return 面响应是否计入冻结黏性对角，与原始单元所接收的物理质量无关。
    bool viscousDiagonal() const {
        return pressureResponse==PressureResponse::ViscousDiagonal || pressureResponse==PressureResponse::ViscousDualMass;
    }
    std::optional<int> openingSampleInterval; ///< 压力开口初始面速，随后每隔若干步输出端点面速及刚结束区间的分相流量。
    std::optional<int> responseSampleInterval; ///< 对账界面长度和投影功，对密度或宽度不等的内面另取样响应及冲量。
    /// @return 正在推进的目标步号（从 1 起）是否需要步首几何、投影功和实际有向面记录。
    bool samplePressureResponse(int step) const {
        return responseSampleInterval && (step==1 || step%*responseSampleInterval==0);
    }
    /// @brief 面基速。瞬态预测按对流和黏性时间尺度或组装的动量对角衰减步首面速与格心插值的差。
    /// FluxLimitedTransient 还按该差占步首面通量的比例限制历史贡献，零流量不带入旧差。
    /// MismatchCourant 按无量纲位移 |面速差| Δt / 格心距作额外衰减，零流量仍保留连续的小步极限。
    enum class FacePredictor { Interpolated, RelaxedTransient, FluxLimitedTransient, MismatchCourant };
    FacePredictor facePredictor=FacePredictor::Interpolated;
    /// @brief 第一个物理区间的无压面预测。初始投影本身始终只解无散面速。
    enum class HistoryStart { CellPredictor,ProjectedFaces };
    /// 缺省以格心预测，使第一步能接收边界与初场不相容产生的压力冲量。
    /// projectedFaces 表示把初投影差作为已有面历史保留，适用于已配对的初态或复现历史结果。
    std::optional<HistoryStart> historyStart;
    /// @param[in] acceptedSteps 已提交物理区间数。压力重算和端子迭代不增加该计数。
    /// @return 当前区间是否在无压预测上叠加步首已投影载流面速与格心插值的差。
    bool usesFaceHistory(long long acceptedSteps) const {
        return facePredictor!=FacePredictor::Interpolated &&
               (acceptedSteps>0 || historyStart==HistoryStart::ProjectedFaces);
    }
    /// 历史面差的衰减率。可选本次压力预测已组装的动量对角，用中心到面的几何权插值时间项占比。
    enum class HistoryDecay { RateEstimate,MomentumDiagonal };
    HistoryDecay historyDecay=HistoryDecay::RateEstimate;
    enum class OpeningHistory { FollowFaces,CellPredictor };
    OpeningHistory openingHistory=OpeningHistory::FollowFaces; ///< 开口法向基速继承内面历史算法，或直接用相邻格无压预测。
    enum class InitialDistance { CutSurface, ExactCircle };
    InitialDistance initialDistance=InitialDistance::CutSurface; ///< 首帧按面积约束切面测距，或按给定圆的精确带符号距离 [m]。
    bool exactCircleDistance() const {return initialDistance==InitialDistance::ExactCircle;}
    enum class NormalUpdate { Refit, RelativeFit };
    NormalUpdate normalUpdate=NormalUpdate::Refit; ///< CLSVOF 端点取本次拟合，或把两次拟合的物理转角作用到步首切面。
    bool relativeFit() const {return normalUpdate==NormalUpdate::RelativeFit;}
    /// @return 是否须在 STATE 发布格内截线方向。跨步转角用到它，即使没有连通性输出。
    bool publishesCutNormal() const {return spatial() || components || resolvedParcels || relativeFit();}
    enum class DistancePath { Fluid, Euclidean };
    DistancePath distancePath=DistancePath::Fluid; ///< 三维默认沿活动域闭包测距，显式欧氏距离允许连线穿过固体。
    enum class DistanceSurface { PlicCuts, PhaseBoundary };
    DistanceSurface distanceSurface=DistanceSurface::PlicCuts; ///< 格内截线与整面跳跃，或气相并集在流体内的完整边界。
    enum class CurvatureFilter { Normalized, Symmetric };
    CurvatureFilter curvatureFilter=CurvatureFilter::Normalized; ///< 归一化掩码卷积，或只成对保留中心对称样本。
    enum class DistanceNormal { Unit, MeanResultant };
    DistanceNormal distanceNormal=DistanceNormal::Unit; ///< 距离曲率的内面法向。单位方向，或以同向内面的平均合向量长度调节幅值。
    enum class Curvature { DistanceDivergence, FractionDivergence, HeightDistance, TurnWeightedHeight };
    Curvature curvature=Curvature::DistanceDivergence; ///< 距离或负气量梯度的法向散度，也可将距离曲率与两向单值高度复合。
    bool usesHeight() const {return curvature==Curvature::HeightDistance || curvature==Curvature::TurnWeightedHeight;}
    enum class HeightBoundary { FullStencil,WettingTrace,OrthogonalWall };
    HeightBoundary heightBoundary=HeightBoundary::FullStencil; ///< 直壁按声明使用共同的润湿相迹或 90° 切向偶延拓。
    enum class HeightSpan { FullColumn,BoundedBranch,ShiftedBranch };
    HeightSpan heightSpan=HeightSpan::FullColumn; ///< 整列或共同纯相截面之间的单值支。空间可另选偏置九列覆盖剩余测度。
    enum class HeightBend { Central, ArcCorrected, IntegratedArc, SphereCorrected, IntegratedSphere, DiagonalSphere, WaveCorrected };
    HeightBend heightBend=HeightBend::Central; ///< 平面三列可选圆弧校正或积分反演。空间九列可选局部球面校正或反演，十三列可选小斜率波的频散修正。
    /// @brief 未投影、全端点、两相共有迹、按同相两侧迹的调和均值与算术均值之比加权。
    enum class CurvatureProjection { Cellwise, JoinedCuts, SharedTrace, MatchedTrace, CircularPockets, CircleResidual, TangentPatch, NormalizedPatch };
    CurvatureProjection curvatureProjection=CurvatureProjection::Cellwise; ///< 平面截线交换或等面积圆，空间按切面上的直接高度测度做一次投影。
    /// @brief 在既有曲率和壁面闭合之后沿 PLIC 面片做测度守恒平均，或仅作用于二次缺陷。
    enum class CurvatureAveraging { None, PatchAverage, PatchCorrected };
    CurvatureAveraging curvatureAveraging=CurvatureAveraging::None;
    bool averagesCurvature() const {return curvatureAveraging!=CurvatureAveraging::None;}
    bool correctsAverage() const {return curvatureAveraging==CurvatureAveraging::PatchCorrected;}
    bool circleResidual() const {return curvatureProjection==CurvatureProjection::CircleResidual;}
    bool circularPockets() const {return curvatureProjection==CurvatureProjection::CircularPockets;}
    bool normalizedPatch() const {return curvatureProjection==CurvatureProjection::NormalizedPatch;}
    bool tangentPatch() const {return curvatureProjection==CurvatureProjection::TangentPatch || normalizedPatch();}
    bool joinsCuts() const {return curvatureProjection!=CurvatureProjection::Cellwise && !circularPockets() && !circleResidual() && !tangentPatch();}
    enum class CurvatureTransfer { Arithmetic, CutLength, CutArea, VariationWeighted, FaceTrace, TraceVariation };
    CurvatureTransfer curvatureTransfer=CurvatureTransfer::Arithmetic; ///< 规范内面的曲率传递。均值、截长、邻域变差，或按共用 PLIC 面迹的有向增量、总变差积分。
    /// @return 面张力是否需要两侧已就绪的 PLIC 法向和本步相分数以构造共同相迹。
    bool usesCapillaryTrace() const {
        return curvatureTransfer==CurvatureTransfer::FaceTrace || curvatureTransfer==CurvatureTransfer::TraceVariation;
    }
    enum class CapillaryBalance { Local, ClosedSupport, Circulation, SubcellCirculation };
    CapillaryBalance capillaryBalance=CapillaryBalance::Local; ///< 逐面保留、约束封闭支撑的合力和力矩，或对完整格心回路的环量做反卷积。
    /// @return 是否通过完整格心回路处理毛细面压差，决定装配及临时列需求。
    bool usesCapillaryLoops() const {
        return capillaryBalance==CapillaryBalance::Circulation || capillaryBalance==CapillaryBalance::SubcellCirculation;
    }
    enum class InletNormal { Interior, PureTrace };
    InletNormal inletNormal=InletNormal::Interior; ///< 给定法速或电流产气的入口，在格内自由拟合或要求指定相覆盖整条边或整个面。
    /// @brief 壁面气相分数各自的读取点。两个梯度读负气量的 Gauss 面迹，斜率和牵引直接读壁值。
    /// @details 字符串预制只在配置期展开。Cell 对未参与的项不分配历史，牵引有独立的接触混合开关。
    enum class FractionWall { Cell,ContactGradient,ContactTrace,CarriedGradient };
    FractionWall compressionWall=FractionWall::Cell,curvatureWall=FractionWall::Cell;
    FractionWall slopeWall=FractionWall::Cell,tractionWall=FractionWall::Cell;
    /// @return 如有任一读者需要历史，各相量子段只更新一份法向湿润增量。压力校正只读同一终点。
    bool carriesGradient() const {
        return compressionWall==FractionWall::CarriedGradient || curvatureWall==FractionWall::CarriedGradient ||
               slopeWall==FractionWall::CarriedGradient || tractionWall==FractionWall::CarriedGradient;
    }
    /// @return 角点模长方程需要验证收缩性，与是否同时使用历史迹无关。
    bool usesContactGradient() const {
        return compressionWall==FractionWall::ContactGradient || curvatureWall==FractionWall::ContactGradient ||
               slopeWall==FractionWall::ContactTrace || tractionWall==FractionWall::ContactTrace;
    }
    bool sweptSupport() const {return fctPrelimit==FCTPrelimit::SweptSupport;}
    bool algebraicNormal() const {return transport==Transport::UnsplitFCT && fctReconstruction!=FCTReconstruction::MovingPLIC;}
    bool usesFractionGradient() const {return curvature==Curvature::FractionDivergence || algebraicNormal();}
    /// @return 已解析的实用壁迹，供方程贡献和 explain 使用。没有消费者的算子不列出。
    std::string fractionWallChoices() const {
        const auto name=[](FractionWall choice) {
            return choice==FractionWall::CarriedGradient?"carriedGradient":
                   choice==FractionWall::ContactGradient?"contactGradient":
                   choice==FractionWall::ContactTrace?"contactTrace":"cell";
        };
        std::string text;
        const auto add=[&](const char* key,FractionWall value) {
            if(!text.empty())text+=", ";
            text+=key;
            text+=name(value);
        };
        if(algebraicNormal())add("compression=",compressionWall);
        if(algebraicNormal() && fractionSlope())add("slope=",slopeWall);
        if(curvature==Curvature::FractionDivergence)add("curvature=",curvatureWall);
        if(wallTraction==WallTraction::ContactMixture)add("traction=",tractionWall);
        return text.empty()?"inactive":text;
    }
    enum class WallNormal { Face,ConstrainedPLIC };
    WallNormal wallNormal=WallNormal::Face; ///< 静态接触角施加到曲率面，或同时约束壁面截线。
    /// @brief 球与立方控制体的体积交集仅用于初始化。球心坐标和半径均为 m，不用于运行时测距或曲率。
    struct Sphere {std::array<double,3> centre;double radius;};
    std::vector<Sphere> spheres; ///< 气泡或液滴由背景相 alpha0 区分，要求截面支撑互不重叠。
    std::vector<Circle> disks; ///< 背景为液体时给出气泡，纯气背景时给出一只液滴。可显式选作曲率与压力离散的参考。
    /// @brief 液体在下、气体在上的解析单值初界面，全部长度以 m 计。只用于初始化气量。
    struct Cosine {
        double meanY,amplitude,wavelength,originX;
        struct Transverse {double wavelength,originZ;};
        std::optional<Transverse> zModulation; ///< 三维可再乘 z 向余弦。省略时每个 z 截面有相同初值。
    };
    std::optional<Cosine> cosine;
    /// @brief 已接受步的气区统计。可选闭区间只筛选采样，不截断时间步或改变场输出。
    struct ComponentOutput {
        int intervalSteps;
        std::optional<double> startTime,endTime; ///< 秒。未给定的一侧不限。
        bool sweptGas=false; ///< 对每个采样步单独核对步首、步末气区及非零气体条带。
        bool samples(int step,double time) const {
            return step%intervalSteps==0 && (!startTime || time>=*startTime) && (!endTime || time<=*endTime);
        }
    };
    std::optional<ComponentOutput> components;
    /// @brief Aperture 以面交叠识别物理气区，PositiveCells 仅描述正气量格的四邻接支撑。
    enum class GasConnectivity { Aperture,PositiveCells };
    /// @brief 共速分片气泡。只更换已解析气量的持有方式，完整保留 PLIC 界面和两相动量。
    struct ResolvedParcels {
        GasConnectivity connectivity=GasConnectivity::Aperture;
        int captureCells,releaseCells; ///< 正气量支撑格数上限。超过保持上限时交还给普通 VOF。
        double startTime=0.; ///< 由实际接受时刻选择半开区间 [startTime,endTime)，不生成时间事件。
        std::optional<double> endTime;
        bool active(double time) const {return time>=startTime && (!endTime || time<*endTime);}
    };
    std::optional<ResolvedParcels> resolvedParcels;
    /// @brief 有向内截面。位置和横向边界均为物理格面坐标 [m]，不得穿过壁面或裁切格面。
    struct FluxSection {
        std::string name;
        int axis; ///< 正向为 x、y 或 z，对应 0、1、2。
        double position;
        std::array<std::array<double,2>,2> span; ///< 略去法向后按 x、y、z 递增轴序。平面仅使用第一对。
    };
    std::vector<FluxSection> fluxSections; ///< 非空时按真实物理步输出截面的两相正反扫掠量和有向质量。
    double alpha0=0, pressure0=0;
    std::array<double,3> velocity0{};
    PressureReference gauge;
    LinearSolverConfig linear;
    double density(double a) const { return Math::phaseBlend(1.,a,liquid.rho,gas.rho); }
    /// @return 单位总控制体的载流体质量 [kg/m³]，a 是解析气相，b 是未解析球占比。排液只发生在纯液支撑。
    double carrierDensity(double a,double b) const {return Math::phaseBlend(1.,a,liquid.rho,gas.rho,b);}
    bool usesShearRate() const {return liquid.rheology || gas.rheology;}
    /// @return 牛顿相的常黏度或正则幂律的零剪切值，不能代替实际有剪切时的物性。
    PhaseViscosity referenceViscosity() const {return {liquid.mu,gas.mu};}
};
}
