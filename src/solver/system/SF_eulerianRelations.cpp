/// @file
/// @brief 为分相守恒和平衡压力定义可引用的数学关系。

#include "SF_eulerianRelations.h"
namespace SF::System {
namespace {
using E=FormulaExpr;
E s(const std::string& name) { return EulerianMathematics::symbol(name); }
E op(const std::string& name,std::vector<E> args) { return EulerianMathematics::op(name,std::move(args)); }
}
std::vector<Equation> eulerianPhaseRelations(const std::string& phase,bool reference) {
    const auto q=[&](const char* name) { return s(std::string(name)+"."+phase); };
    const std::string suffix="."+phase;
    const auto phaseMass=q("phaseMass"),alpha=q("alpha"),momentum=q("momentum"),enthalpy=q("enthalpy");
    // Reference-phase mass follows the volume-fraction closure.
    auto mass=reference
        ? Equation{"E_CONTINUITY"+suffix,phaseMass,q("rho")*s("referencePhaseRemainder")}
        : Equation{"E_CONTINUITY"+suffix,op("ddt",{phaseMass})+op("div",{q("phaseMassFlux")}),q("phaseMassSources")};
    const auto pressureForce=alpha*op("gradient",{s("p")});
    const auto pressureWork=alpha*q("materialPressureRate");
    const auto volumeFlux=q("volumeFaceFlux"),massFlux=q("massFaceFlux");
    const auto deltaP=s("deltaP");
    const auto fluxCorrection=q("facePressureResponse")*op("faceGradient",{deltaP});
    return {std::move(mass),
        {"momentum"+suffix,op("ddt",{momentum})+(op("div",{q("phaseMomentumFlux")})+pressureForce),
            op("diffusion",{q("effectivePhaseViscosity"),q("U")})+q("phaseMomentumSources"),{},SourceBalance::PhaseMomentum},
        {"E_ENTHALPY"+suffix,op("ddt",{enthalpy})+op("div",{q("phaseEnthalpyFlux")}),
            op("diffusion",{q("effectivePhaseConductivity"),q("h")})+(q("phaseEnthalpySources")+pressureWork),{},SourceBalance::PhaseEnthalpy},
        {"correctPhase"+suffix,momentum,
            phaseMass*(q("predictedVelocity")-(alpha/q("momentumDiagonal"))*op("gradient",{deltaP}))},
        {"correctPhaseFlux"+suffix,op("pairedFaceFlux",{volumeFlux,massFlux}),
            op("pairedFaceFlux",{volumeFlux-fluxCorrection,massFlux-q("faceDensity")*fluxCorrection})}
    };
}
std::vector<Equation> eulerianPressureRelations() {
    const auto p=s("p"),deltaP=s("deltaP");
    return {
        {"E_SHARED_PRESSURE",s("mixtureCompressibilityOverDt")*deltaP-op("diffusion",{s("sumFaceAlphaSquaredOverDiagonal"),deltaP}),
            (s("sumMassSourceOverDensity")-op("div",{s("mixtureVolumeFlux")}))-s("pressureHistory")},
        {"correctSharedP",p,p+s("pressureRelaxation")*deltaP}
    };
}
}
