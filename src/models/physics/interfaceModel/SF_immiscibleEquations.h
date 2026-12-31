#pragma once
/// @file SF_immiscibleEquations.h
/// @brief 不混溶两相的体积分数、物性、界面几何、守恒动量与散度约束。温度输运独立声明。
#include "core/config/types/SF_immiscible.h"
#include "core/system/SF_systemContribution.h"
#include "core/system/SF_how.h"
#include "SF_interfaceProperties.h"
#include "models/physics/gravity/SF_uniformGravity.h"

namespace SF::Physics::InterfaceModels::Immiscible {
using System::Equation;
using Expr=System::FormulaExpr;
using Math::Op;

/// @brief alpha 表示气体；距离由气体向液体递增，圆泡外法向散度为正。
inline Equation volume() {
    auto a=Expr::symbol("alpha",Math::signature(0,{}));
    auto u=Expr::symbol("U",Math::signature(1,{0,1,-1,0,0,0,0}));
    return {"volumeFraction",Expr::op(Op::Ddt,{a})+Expr::op(Op::Div,{a*u}),Expr::constantValue(0)};
}
/// @brief 随投影速度输运几何标量。体积分数方程仍是唯一质量来源。
inline Equation transportDistance() {
    const auto d=Expr::symbol("distance",Math::signature(0,{0,1,0,0,0,0,0}));
    const auto u=Expr::symbol("U",Math::signature(1,{0,1,-1,0,0,0,0}));
    return {"levelSetTransport",Expr::op(Op::Ddt,{d})+
        Expr::op(Op::Dot,{u,Expr::op(Op::Grad,{d})}),Expr::constantValue(0)};
}
inline Equation geometry() {
    const Math::OperatorRule distance{"signedDistanceToCut",[](const std::vector<Math::Signature>& args) {
        if(args.size()!=1)throw std::invalid_argument("Distance reconstruction needs one gas volume fraction");
        Math::requireCompatible(args[0],Math::signature(0,{}),"phase fraction");
        return Math::signature(0,{0,1,0,0,0,0,0});
    }};
    auto a=Expr::symbol("alpha",Math::signature(0,{}));
    return {"interfaceDistance",Expr::symbol("distance",Math::signature(0,{0,1,0,0,0,0,0})),Expr::op(distance,{a})};
}
/// @brief 不改变总气量的离散分配约束。以当前截面和旧持有状态决定有限面积泡占位。
/// @details 时间连通性另需已完成两向的实际气相条带，由编译计划声明其版本。
inline Equation parcelAllocation() {
    const auto scalar=Math::signature(0,{});
    const Math::OperatorRule allocate{"allocateResolvedGasFromOld",[](const std::vector<Math::Signature>& args) {
        const auto scalar=Math::signature(0,{});
        if(args.size()!=3)throw std::invalid_argument("Resolved gas allocation needs fraction, PLIC normal and prior occupancy");
        Math::requireCompatible(args[0],scalar,"total gas fraction");
        Math::requireCompatible(args[1],Math::signature(1,{}),"PLIC normal");
        Math::requireCompatible(args[2],scalar,"prior resolved parcel occupancy");
        return scalar;
    }};
    const auto fraction=Expr::symbol("alpha",scalar);
    const auto occupancy=Expr::symbol("parcelGas",scalar);
    return {"parcelAllocation",occupancy,Expr::op(allocate,{fraction,Expr::symbol("plicNormal",Math::signature(1,{})),
        occupancy})};
}
/// @brief 同一端点的普通气量等于输运总量减去已分配气量，三者都以整格体积为分母。
/// @details 分片操作在确定 parcelGas 后就地消去此式。下一步恢复 alpha 使用相反的读取方向，
///          无需为两个存储各解一次输运方程，也不能将二者再加到输运总量上。
inline Equation parcelComplement() {
    const auto scalar=Math::signature(0,{});
    return {"parcelComplement",Expr::symbol("eulerGas",scalar),
            Expr::symbol("alpha",scalar)-Expr::symbol("parcelGas",scalar)};
}
/// @brief 带符号曲率的连续定义及毛细系数。只在界面定义单位法向，正方向从气体指向液体。
/// @details 距离随外法向增大，气率随外法向减小。高度函数是同一散度的图面离散。
///          面梯度无量纲化、法向正则、接触角和投影由 WHICH 处理，不在纯相格直接除以零。
/// @param[in,out] c 接收曲率等式、实际几何支撑和物性常量，运行时由重建操作写唯一曲率场。
inline void capillarity(System::SystemContribution& c,const FDM::ImmiscibleInput& input) {
    const bool fraction=input.curvature==FDM::ImmiscibleInput::Curvature::FractionDivergence;
    const auto g=fraction?-Expr::op(Op::Grad,{Expr::symbol("alpha",Math::signature(0,{}))}):
        Expr::op(Op::Grad,{Expr::symbol("distance",Math::signature(0,{0,1,0,0,0,0,0}))});
    const auto normal=g/Expr::power(Expr::op(Op::Dot,{g,g}),.5);
    // 投影、平均和高度列还使用同代切面或柱积分。它们是模板输入，不改变连续曲率定义。
    std::vector<std::string> support;
    if(input.usesHeight() || input.averagesCurvature() || input.joinsCuts() || (input.circularPockets() && !fraction))
        support={fraction?"distance":"alpha"};
    if(input.usesHeight())support.emplace_back("heightWeight");
    InterfaceProperties::cellRelation(c,"interfaceCurvature","curvature",Expr::op(Op::Div,{normal}),support);
    InterfaceProperties::material(c,"sigma",Math::signature(0,{1,0,-2,0,0,0,0}),input.sigma);
    if(input.surfaceForce==FDM::ImmiscibleInput::SurfaceForce::DensityWeightedCSF)
        InterfaceProperties::material(c,"meanPhaseDensity",Math::signature(0,{1,-3,0,0,0,0,0}),
                                      .5*(input.liquid.rho+input.gas.rho));
}

inline Equation momentum(bool gravitationalForce,bool densityWeighted) {
    const auto m=Expr::symbol("rhoU",Math::signature(1,{1,-2,-1,0,0,0,0}));
    const auto u=Expr::symbol("U",Math::signature(1,{0,1,-1,0,0,0,0}));
    const auto p=Expr::symbol("p",Math::signature(0,{1,-1,-2,0,0,0,0}));
    const auto mu=Expr::symbol("mu",Math::signature(0,{1,-1,-1,0,0,0,0}));
    const auto a=Expr::symbol("alpha",Math::signature(0,{}));
    const auto sigma=Expr::symbol("sigma",Math::signature(0,{1,0,-2,0,0,0,0}));
    const auto k=Expr::symbol("curvature",Math::signature(0,{0,-1,0,0,0,0,0}));
    const auto transient=Expr::op(Op::Ddt,{m})+Expr::op(Op::Div,{Expr::op(Op::Outer,{m,u})});
    auto force=sigma*k*Expr::op(Op::Grad,{a});
    if(densityWeighted) {
        const auto massDensity=Math::signature(0,{1,-3,0,0,0,0,0});
        // 面跳跃积分的是沿相指示量的气液密度变化。DPM 排液不改变纯相间的毛细势差。
        const auto intrinsic=Math::phaseBlend(Expr::constantValue(1.),a,Expr::symbol("liquidDensity",massDensity),
                                              Expr::symbol("gasDensity",massDensity));
        force=(intrinsic/Expr::symbol("meanPhaseDensity",massDensity))*force;
    }
    auto rhs=-Expr::op(Op::Grad,{p})+Expr::op(Op::Div,{mu*Expr::op(Op::DevSymmGrad,{u})})+force;
    // 组合阶段由已有 gravity 模型追加源项，编译时以相同的力密度签名核验。
    if(gravitationalForce)rhs=rhs+Gravity::carrierSource();
    return {"momentum",transient,rhs,{},System::SourceBalance::CarrierMomentum};
}
/// @brief 面体积速度的散度为零。若点相有独立体积速度，以剩余容积乘流体速度，再加点通量。
inline Equation continuity(const std::optional<Expr>& pointFlux) {
    auto u=Expr::symbol("U",Math::signature(1,{0,1,-1,0,0,0,0}));
    if(pointFlux)u=(Expr::constantValue(1.)-Expr::symbol("particleFraction",Math::signature(0,{})))*u+*pointFlux;
    return {"continuity",Expr::op(Op::Div,{u}),Expr::constantValue(0)};
}

/// @brief 给定入口上的气相迹，按整条边或整张面归一化。只登记纯相覆盖条件，不增设流量。
/// @details 切格内由法向与体积反演给出实际迹。入口邻格仍为相反纯相时，界面就在入口本身。
/// @param[in,out] c 接收有向物理面的代数式和依赖。迹按需消元，没有第二份面场。
inline void inletCoverage(System::SystemContribution& c,const FDM::ImmiscibleInput& input) {
    using namespace System;
    if(input.inletNormal!=FDM::ImmiscibleInput::InletNormal::PureTrace)return;
    for(std::size_t i=0;i<input.boundary.size();++i) {
        const auto& patch=input.boundary[i];
        if(patch.kind!=FDM::InterfacePatch::Kind::Velocity)continue;
        const auto& side=FDM::InterfacePatch::sides.at(i);
        StateSymbol trace;
        trace.id=trace.name="gasTrace_"+side;
        trace.signature=Math::signature(0,{});
        trace.location=VariableLocation::EulerianFace;
        trace.ownership=OwnershipKind::CanonicalFace;
        trace.role=StateRole::Derived;
        trace.dependencies={"alpha","distance"};
        if(input.publishesCutNormal())trace.dependencies.push_back("plicNormal");
        trace.storageBinding=StorageBinding::SpecializedExecutor;
        trace.initializationRequired=trace.boundaryRequired=trace.restartEligible=
            trace.outputEligible=trace.runtimeStorageRequired=false;
        c.addEquation({"inletCoverage_"+side,trace.expression(),Expr::constantValue(patch.gasFraction)});
        c.addState(std::move(trace));
    }
}

/// @brief 声明方程及状态，不创建网格、时钟或求解循环。
inline System::SystemContribution equations(const FDM::ImmiscibleInput& input,bool advectDistance,
                                            const std::optional<Expr>& pointFlux) {
    using namespace System;
    SystemContribution c;
    c.recordContribution("model.immiscible",input.thermal?
        "incompressible gas and liquid with shared velocity and temperature, prescribed phase densities":
        "isothermal incompressible gas and liquid with shared velocity");
    if(input.spatial()) {
        c.recordContribution("grid.cartesianBox",input.internalWall?
            "uniform cubes with one face-connected fluid cellSet, inside faces inherit the declared noSlip patch, three-layer corner COPY":
            "six physical patches, one uniform Cartesian cube lattice, three-dimensional corner COPY");
        if(!input.spheres.empty())c.recordContribution(input.alpha0==1.?"initial.liquidSphere":"initial.gasSpheres",
            "cell-integrated spherical volume, no prescribed runtime centre, normal or curvature");
    }
    if(input.cosine)
        c.recordContribution("initial.cosine",input.cosine->zModulation?
            "cell-integrated alpha above meanY + amplitude*cos(kx*(x-originX))*cos(kz*(z-originZ)), liquid below":
            "cell-integrated alpha above meanY + amplitude*cos(2*pi*(x-originX)/wavelength), liquid below");
    if(!input.disks.empty() && input.disks.front().velocity)
        c.recordContribution("initial.bubbles","circle-cell areas, radial cut directions and mass-weighted initial momentum");
    else if(!input.disks.empty())
        c.recordContribution(input.alpha0==1.?"initial.liquidCircle":"initial.circle",input.alpha0==1.?"liquid disk area, gas outside":"gas disk area, liquid outside");
    for(const auto& s:input.fluxSections)
        c.recordContribution("output.fluxSections."+s.name,
            std::string("volumeFraction: sum accepted subintervals per canonical interior face along +")+"xyz"[s.axis]+
            ", split net gas and liquid by sign, sum signed carrier mass, "+
            (input.spatial()?"m^3 and kg":"m^2 and kg/m")+
            "; SUM at acceptance, verify complete face coverage at mesh binding");
    if(input.interiorShearSampleInterval)
        c.recordContribution("output.interiorShearSamples","internal mixed faces at step 1 and every "+
            std::to_string(*input.interiorShearSampleInterval)+" steps, viscosity-state PLIC pair, widths, gradients and assembled normal and shear stresses in Pa");
    if(input.spatial())for(const auto& b:input.boundary)if(b.opening()) {
        c.recordContribution("boundary.pressureOpening",
            "previous projected face sign sets backflow, half-cell response uses inside density, totalPressureRgh adds trace hydrostatic head and subtracts entering kinetic head, pressureInletOutletVelocity fixes both incoming tangents");
        break;
    }
    if(input.openingSampleInterval)
        c.recordContribution("output.openingFluxSamples","pressure openings at initialization and every "+
            std::to_string(*input.openingSampleInterval)+" accepted steps, projected outward speed and tangential branch at endpoint, integrated gas, liquid and mass over preceding interval");
    if(input.responseSampleInterval)
        c.recordContribution("output.pressureResponseSamples","face-to-cell kinetic work, and pressure response on unequal internal faces at step 1 and every "+
            std::to_string(*input.responseSampleInterval)+" steps, before endpoint phase transfer");
    if(input.stressSampleInterval)
        c.recordContribution("output.stressTransferSamples","viscous transfer on internal faces with unequal carrier densities or widths at step 1 and every "+
            std::to_string(*input.stressSampleInterval)+" steps, before volume velocity mapping");
    if(input.tractionSampleInterval)
        c.recordContribution("output.wallTractionSamples","mixed no-slip face at step 1 and every "+
            std::to_string(*input.tractionSampleInterval)+" steps, viscosity-state PLIC and assembled traction in Pa");
    if(input.unsplit()) {
        const bool sync=input.subcycleMomentum();
        c.recordContribution("numerics.sweepSubcycles",std::to_string(input.sweepSubcycles)+
            " equal phase sweeps at fixed projected face velocity, "+
            (input.projectedConvection()?"integrate signed masses, update the net mass donor velocity and stress on each pressure correction":
             sync?"convect momentum on each phase sweep before the force and pressure operations":
                  "convect step-start momentum from integrated face masses before the force and pressure operations"));
        if(input.linearUpwind())c.recordContribution("flux.momentum",input.spatial()?
            "internal net mass donor plus signed half a cell times its interval-start Gauss gradient (two velocity layers), prescribed inflow and configured outlet backflow":
            "cell-centred gradient from the advection interval start, deferred donor-to-face correction, prescribed inflow and zero extrapolation on pressure boundaries");
    }
    if(input.usesFractionGradient() || input.wallTraction==FDM::ImmiscibleInput::WallTraction::ContactMixture)
        c.recordContribution("boundary.fractionWall",input.fractionWallChoices());
    if(input.tangentialExchange())
        c.recordContribution("flux.tangentialTransport","equal and opposite phase sweeps from the accepted face circulation and PLIC normal, paired phase budgets before signed mass and heat transport");
    if(input.integrateInterface())
        c.recordContribution("gradient.velocityRecovery",input.endpointIntegral()?
            "piecewise linear cell mean, difference of complete end and beginning mixed-face moments, each at its own geometry and projected face velocity, opposite impulses":
            "piecewise linear cell mean from projected face increments and unlimited mixed-face circulation, conservative opposite impulses before publishing cell velocity");
    if(input.pairedExchange() && input.sigma>0.)
        c.recordContribution("gradient.tangentialExchange","negative transpose of the unlimited tangential phase flux applied to the oriented sigma times curvature difference, before face response");
    if(input.faceOutflow())
        c.recordContribution("flux.fctBudget","faceOutflow: COPY both envelope limits with the certified row loss and gain; intersect the two phase outflow constraints per canonical face");
    if(input.endpointProfile())
        c.recordContribution("flux.vanLeerEvaluation","COPY the smaller endpoint of the minority profile per donor axis, evaluate the other by the mean and integrate strips without subtracting nearly equal slopes");
    if(input.sweptSupport())
        c.recordContribution("flux.fctPrelimit","sweptSupport: reconstruct each phase subinterval, admit a minority request only from a PLIC intersecting the normal carrier strip of its supplying cell");
    if(input.fctPrelimit==FDM::ImmiscibleInput::FCTPrelimit::PhaseSupport)
        c.recordContribution("flux.fctPrelimit","interior face phaseSupport: intersect signed algebraic candidate with the old gas and liquid support on each side before trial budgets");
    if(input.counterflow())
        c.recordContribution("flux.compression","independent linear phase fractions, signed gas and liquid fluxes, separate outflow budgets and upwind donor by net mass sign");
    c.recordContribution("flux.momentumForm",input.relativeMomentum()?
        "relativeFlux: subtract receiver velocity times the same mass sweep, account for the discrete continuity impulse":
        "conservative: add the canonical face momenta to the old momentum before division by endpoint density");
    if(input.boundedMomentum())
        c.recordContribution("flux.momentum","common donor slope factor constrains outgoing and retained mass moments in both axes. COPY to canonical faces before forming momentum");
    if(input.departureSampleInterval)
        c.recordContribution("output.departureSamples","old mixed PLIC rows, both geometric remainders and four signed face sweeps at step 1 and every "+
            std::to_string(*input.departureSampleInterval)+" steps");
    if(input.transport==FDM::ImmiscibleInput::Transport::UnsplitFCT)
        c.recordContribution("flux.phaseBounds",input.twoSidedLimiter()?
            "old donor outflow cap and paired local gain/loss budgets on the two ends of each corrected face, "+
            std::to_string(input.limiterPasses)+(input.mulesFCT()?
                " descending anti-diffusive trials and one certified inventory pass, low-order state and ":
                " feasible passes per sweep, low-order state and ")+
            (input.fctStencil==FDM::ImmiscibleInput::FCTStencil::FaceNeighbours?"face neighbours and inflow":"cell, face neighbours and inflow")+
            (input.counterflow()?", actual outgoing positive parts at gas or liquid reversal":""):
            input.netBudget()?(input.spatial()?
                "share net minority inventory before incoming or opposed exchange, after committed outflow reductions. For subnormal donors round total once, minimize squared quota error in integer volume units, COPY six quotas before signed face assembly":
                "share each old donor minority inventory after all same-direction decreases, before incoming or opposed exchange"):
            input.spatial()?"share each old donor minority inventory over all six faces":
            "share each old donor minority inventory over the two outgoing directions");
    if(input.correctionSampleInterval)
        c.recordContribution("output.fluxCorrectionSamples",std::string(input.sampleAllCorrections?"all active cells, ":
            input.spatial()?"mixed, changed or point-swept rows, ":"mixed or two-sided correction rows, ")+(input.spatial()?
            "retained inventory, optional direction and six outward signed phase sweeps with requested minority fractions at step 1 and every ":
            "requested minority fractions and signed corrected sweeps on all four faces at step 1 and every ")+
            std::to_string(*input.correctionSampleInterval)+" steps");
    if(input.splitSampleInterval)
        c.recordContribution("output.splitNormalSamples","intermediate PLIC cuts, before and after wall/inlet constraints, and both signed gas sweeps at step 1 and every "+
            std::to_string(*input.splitSampleInterval)+" steps; canonical mixed cells only");
    if(input.wallSampleInterval)
        c.recordContribution("output.wallSweepSamples","directional wall donor and both signed sweeps every "+
            std::to_string(*input.wallSampleInterval)+" steps; canonical cell only");
    if(input.components) {
        const auto& s=*input.components;
        std::string detail="face-connected PLIC gas moments every "+std::to_string(s.intervalSteps)+" steps";
        if(s.startTime)detail+=", time >= "+std::to_string(*s.startTime)+" s";
        if(s.endTime)detail+=", time <= "+std::to_string(*s.endTime)+" s";
        if(s.sweptGas)detail+=", single-step swept gas budget by time-connected region, including any signed endpoint gas transfer";
        c.recordContribution("output.bubbleComponents",detail+", no volume removal");
    }
    auto add=[&](const char* id,Math::Signature units,StateRole role,
                 std::vector<std::string> dependencies={},bool needsInput=true) {
        StateSymbol s;
        s.id=s.name=s.storageKey=id;s.signature=units;s.role=role;
        s.shape=units.rank?ValueShape::Vector:ValueShape::Scalar;
        s.components=units.rank?3:1;
        s.storageBinding=StorageBinding::NamedDistributed;
        s.initializationRequired=s.boundaryRequired=needsInput && role!=StateRole::Derived;
        s.restartEligible=false;
        if(role==StateRole::Derived || !dependencies.empty()) {
            s.evaluation=StateEvaluation::Materialized;
            s.dependencies=std::move(dependencies);
        }
        c.addState(std::move(s));
    };
    if(input.resolvedParcels) {
        c.recordContribution("model.resolvedParcels","co-moving PLIC parcels retain all cut cells; reversible disjoint gas allocation");
        // alpha 仍是输运方程的总量。接受态按两个互斥份额保存，alpha 的物化值供整场输出。
        add("eulerGas",Math::signature(0,{}),StateRole::Algebraic,{},false);
        add("parcelGas",Math::signature(0,{}),StateRole::Algebraic,{},false);
        add("alpha",Math::signature(0,{}),StateRole::Transported,{"eulerGas","parcelGas"});
    } else add("alpha",Math::signature(0,{}),StateRole::Transported);
    add("U",Math::signature(1,{0,1,-1,0,0,0,0}),StateRole::Primary);
    add("p",Math::signature(0,{1,-1,-2,0,0,0,0}),StateRole::Algebraic);
    add("distance",Math::signature(0,{0,1,0,0,0,0,0}),advectDistance?StateRole::Transported:StateRole::Derived,{"alpha"},false);
    const bool height=input.usesHeight();
    const bool fraction=input.curvature==FDM::ImmiscibleInput::Curvature::FractionDivergence;
    if(height)add("heightWeight",Math::signature(0,{}),StateRole::Derived,{"alpha"});
    capillarity(c,input);
    if(input.spatial())
        add("plicArea",Math::signature(0,{0,2,0,0,0,0,0}),StateRole::Derived,{"alpha","distance"});
    if(input.publishesCutNormal())
        add("plicNormal",Math::signature(1,{}),StateRole::Derived,{"alpha","distance"});
    InterfaceProperties::carrier(c,input,pointFlux.has_value());
    inletCoverage(c,input);
    if(!input.spatial())
        c.recordContribution("interfaceDistance.initial",input.exactCircleDistance()?
            "oriented circle distance on the initial narrow band, negative inside gas":
            "initial distance to the selected volume-constrained cut surface");
    if(input.surfaceTension==FDM::ImmiscibleInput::SurfaceTension::BalancedJump)
        c.recordContribution("gradient.capillary","balancedJump uses H(alpha-1/2), H(0)=1/2, in the capillary potential difference on pressure faces only");
    if(input.capillaryBalance==FDM::ImmiscibleInput::CapillaryBalance::ClosedSupport && input.sigma>0.)
        c.recordContribution("gradient.capillaryBalance",input.spatial()?
            "remove net force and torque of each interior positive indicator group by a weighted projection of pressure jumps including paired loop moments":
            "remove net force and torque of each interior positive indicator group by a weighted projection of pressure jumps");
    if(input.usesCapillaryLoops())
        c.recordContribution("gradient.capillaryCirculation",
            input.capillaryBalance==FDM::ImmiscibleInput::CapillaryBalance::SubcellCirculation?
            "reconstruct subcell response with 4 alpha (1-alpha) weighted circulation of canonical capillary jumps on complete four-cell loops":
            "deconvolve the circulation of canonical capillary jumps on complete four-cell loops before pressure response");
    const bool weighted=input.surfaceForce==FDM::ImmiscibleInput::SurfaceForce::DensityWeightedCSF;
    c.addEquation(volume());
    if(advectDistance)c.addEquation(transportDistance());
    c.addEquation(geometry());c.addEquation(momentum(false,weighted));c.addEquation(continuity(pointFlux));
    using Projection=FDM::ImmiscibleInput::CurvatureProjection;
    const std::string contact=input.spatial()?
        "; wall divergence uses outward gas normal dot outward solid-boundary normal = cos(liquid angle)":"";
    std::string projection;
    if(input.separatesPressure())
        c.recordContribution("flux.capillaryPressure","firstCircle: solve p - sigma K0 (B(alpha)-B(background)), restore the physical reference and pressure after face correction");
    if(input.circleResidual())
        projection="; add the change in integrated curvature to the analytic bend on the original mixed support, require full initial height columns";
    else if(input.circularPockets())
        projection="; constant signed sqrt(pi/A) for closed four-connected minority pockets in <=3x3 cells with equivalent diameter <= min local width and only carrier-wet no-slip wall contact";
    else if(input.normalizedPatch())
        projection="; extend the uncovered fraction once by normalized positive height area on aligned PLIC cuts including self within 3h, three-layer COPY, require nonempty support on each mixed cut";
    else if(input.tangentPatch())
        projection="; extend the uncovered fraction once by area-weighted aligned height curvatures at PLIC centroids within 2h, two-layer COPY";
    else if(input.curvatureProjection==Projection::MatchedTrace)
        projection="; length-lumped PLIC endpoint exchange times product over phases of 4 tL tR / (tL + tR)^2 for matching trace lengths";
    else if(input.curvatureProjection==Projection::SharedTrace)
        projection="; length-lumped PLIC endpoint exchange times 4 * common gas fraction of face * common liquid fraction of face";
    else if(input.joinsCuts())
        projection="; project once to joined PLIC endpoints by lumped length weights and average back to each cut";
    if(input.averagesCurvature())
        projection+=input.correctsAverage()?
            "; after wall closure apply (2P-P^2) to mixed cuts with P the measure-adjoint patch average and one-layer COPY on each gather":
            "; after wall closure apply P to mixed cuts by measure-adjoint patch averaging, one-layer COPY on each gather";
    const std::string normalRule = input.distanceNormal==FDM::ImmiscibleInput::DistanceNormal::MeanResultant?
        "n_f = unit(grad(smoothed distance)) times length of paired 3x3 mean unit(grad(distance)) on internal faces":
        "n_f = unit(grad(smoothed distance)) on internal faces";
    if(height) {
        std::string rule=input.spatial()?
            (input.heightBend==FDM::ImmiscibleInput::HeightBend::WaveCorrected?
             "curvature = (1-w) div(n) + w kappa_H(alpha), full height weight required in mixed cells, 13 columns of 7 cells, h*kappa = central + (frac(H)-1/2)^2 L^2 H - L_u L_v H/4, positive transverse differences":
             input.heightBend==FDM::ImmiscibleInput::HeightBend::DiagonalSphere?
             "curvature = (1-w) div(n) + w kappa_H(alpha), graph Hessians of two seven-column sets in a 3x3x7 stencil":
             "curvature = (1-w) div(n) + w kappa_H(alpha), graph Hessian of nine height integrals in a 3x3x7 stencil"):
            input.curvature==FDM::ImmiscibleInput::Curvature::TurnWeightedHeight?
            "curvature = (1-w) div(n) + w kappa_H(alpha); 3x7 height support weighted by max(0,cos(turn))^4":
            "curvature = (1-w) div(n) + w kappa_H(alpha); w=heightWeight of complete monotone 3x7 columns";
        if(input.heightBend==FDM::ImmiscibleInput::HeightBend::DiagonalSphere)
            rule+="; two seven-column graphs with opposite diagonal endpoints, independent mixed derivatives and spherical moment solves, 8x8 Gauss per column, angular support from 60 to 75 degrees, reject failed positive-support solves";
        if(input.heightBend==FDM::ImmiscibleInput::HeightBend::IntegratedSphere)
            rule+="; match two slopes and the graph bend of nine column means on a local sphere, 8x8 Gauss per column, angular support from 60 to 75 degrees, reject failed positive-support solves";
        if(input.heightBend==FDM::ImmiscibleInput::HeightBend::SphereCorrected)
            rule+="; slope-dependent osculating sphere correction of the cubic cell-average and finite-difference bias";
        if(input.heightBend==FDM::ImmiscibleInput::HeightBend::ArcCorrected)
            rule+="; each dimensionless height bend K = K0 / sqrt(1 + 3/4 K0^2 (1+slope^2))";
        if(input.heightBend==FDM::ImmiscibleInput::HeightBend::IntegratedArc)
            rule+="; integrate slope s/sqrt(1-s^2) in three cell averages with s=p-h0*kappa*x";
        if(input.heightSpan!=FDM::ImmiscibleInput::HeightSpan::FullColumn)
            rule+="; integrate only a single branch through the centre between common pure face traces";
        if(input.heightSpan==FDM::ImmiscibleInput::HeightSpan::ShiftedBranch)
            rule+="; on mixed cells weight up to 24 shifted graphs by pair agreement in 2/(h*kappa) on the uncovered share";
        if(input.heightSpan==FDM::ImmiscibleInput::HeightSpan::BoundedBranch &&
           input.heightBend==FDM::ImmiscibleInput::HeightBend::IntegratedArc)
            rule+="; blend shifted arcs on uncovered cuts by pair agreement of signed radii in h0 units";
        if(input.heightBoundary==FDM::ImmiscibleInput::HeightBoundary::OrthogonalWall)
            rule+=input.spatial()?"; even transverse columns across one or both orthogonal 90 degree walls, full axial span":
                "; even extension at a straight wall tangent to the height direction with 90 degree contact";
        if(input.spatial() && input.heightBoundary==FDM::ImmiscibleInput::HeightBoundary::WettingTrace)
            rule+="; axial height columns may terminate at pure wall traces; at two-phase wall traces replace the fitted outward normal flux of the height share by cos(liquid angle) using the volume moments and residual Hessian";
        c.addClosure(normalRule+"; "+rule+projection+contact,{"interfaceCurvature"},{"alpha","distance"},{"heightWeight","curvature"});
    } else {
        const std::string rule=fraction?
            "g_f = -h0 interpolate(Gauss grad(alpha)); n_f = g_f/(mag(g_f)+1e-8); curvature = div(n)":
            normalRule+"; curvature = div(n); distance positive in liquid";
        if(input.averagesCurvature() || input.joinsCuts() || (input.circularPockets() && !fraction))c.addClosure(rule+projection+contact,{"interfaceCurvature"},{"alpha","distance"},{"curvature"});
        else c.addClosure(rule+projection+contact,{"interfaceCurvature"},{fraction?"alpha":"distance"},{"curvature"});
    }
    if(input.resolvedParcels) {
        c.addEquation(parcelAllocation());
        c.addEquation(parcelComplement());
    }
    if(input.spatial()) {
        c.recordContribution("interfaceDistance.path",input.distancePath==FDM::ImmiscibleInput::DistancePath::Fluid?
            "within 3.5h use shortest fluid path to cut polygons or pure phase jumps, around visible reentrant edges":
            "within 3.5h use straight distance to cut polygons or pure phase jumps across all solids");
        c.addClosure("area [m^2] of the cell-volume constrained plane inside the cube, zero on pure cells",
            {"interfaceDistance"},{"alpha","distance"},{"plicArea"});
    }
    if(input.publishesCutNormal()) {
        std::string rule=input.normalFit==FDM::ImmiscibleInput::NormalFit::JointGradient?
            "jointGradient: fit negative volume fraction differences along active axial rays of length three; jointly fit the one-layer positive distance slope when a predictor is supplied":
            input.normalFit==FDM::ImmiscibleInput::NormalFit::SeparatedSlabs?
            "separatedSlabs: two-layer one-sided integrals, full-base film constraint next to pure bulk, mutually least tilted pair with a pure trace, restrict fitted cut to the same side; cell gradient outside":
            input.normalFit==FDM::ImmiscibleInput::NormalFit::OpposingSlabs?
            "opposingSlabs: one-sided three-layer phase integrals with a saturated central end and bilateral pure PLIC traces, cell gradient elsewhere":
            input.normalFit==FDM::ImmiscibleInput::NormalFit::OpposingHeights?
            "opposingHeights: integrate five one-sided heights at each of two facing cuts with a common pure trace, cell gradient outside this set, outward from gas":
            "PLIC unit normal in cell coordinates points to liquid on mixed cells; pure cells have no cut";
        if(input.relativeFit())
            rule+="; rotate the accepted cell normal by the physical angle between old and predicted fits on surviving mixed cells, fit new cuts from the current predictor";
        if(input.normalHistory>0.)
            rule+="; include normalized retained direction and signed minority inflow in background plane fits, weight "+std::to_string(input.normalHistory);
        if(input.volumeFitPasses)
            rule+=input.volumeFitShape==FDM::ImmiscibleInput::VolumeFitShape::Osculating?
                "; fit local mixed cut offsets, eliminate one isotropic bending coefficient using second moments, reinvert the centre volume":
                "; minimize the weighted neighbour fraction error with fixed centre volume";
        if(input.spatial() && input.wallNormal==FDM::ImmiscibleInput::WallNormal::ConstrainedPLIC)
            rule+="; constrain normals at all two-phase wall traces of the initial cut simultaneously and invert the same volume again";
        c.addClosure(rule,{"interfaceDistance"},{"alpha","distance"},{"plicNormal"});
    }
    c.addConstraint({"C_VOLUME_CONTINUITY","solenoidal volume transport",pointFlux?
        "div((1-particleFraction) U + particleVolumeVelocity) = 0":"div(U) = 0","p",{},{"continuity"}});
    return c;
}
}
