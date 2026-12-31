/// @file
/// @brief 定义速度及守恒形式下的压力约束和通量发布数学关系。

#include "SF_pressureWhat.h"

#include <algorithm>

namespace SF::System {

const std::vector<Equation>& velocityPressureRelations() {
    using E=FormulaExpr;
    using namespace PressureMathematics;
    static const auto equations=[] {
        const auto u=symbol("U"),p=symbol("p"),deltaP=symbol("deltaP"),phi=symbol("phi");
        const auto response=symbol("faceResponse");
        const auto iterate=symbol("iterate"),lagged=symbol("laggedIterate");
        const Provenance correction{OriginKind::Generated,"pressureConstraint"};
        const Provenance iteration{OriginKind::Generated,"pressure coupling relations"};
        return std::vector<Equation>{
            {"predictFlux",phi,E::op(Math::Op::SurfaceFlux,{u},"face.volume"),correction},
            {"pSimple",-E::op(Math::Op::Div,{response*E::op(Math::Op::Grad,{deltaP})},"pressureLaplacian"),
                -op("faceVolumeDivergence",{symbol("correctedFlux")},"continuityDefect"),correction},
            {"correctP",p,p+deltaP,correction},
            {"correctU",u,u-symbol("rAU")*E::op(Math::Op::Grad,{deltaP},"correction.pressureGradient"),correction},
            {"correctFluxp",phi,phi-op("pressureFlux",{response,deltaP},"correction.faceFlux"),correction},
            {"relaxIterate",iterate,op("relax",{iterate,lagged}),iteration},
            {"restoreFlux",phi,op("consistentFlux",{u,p}),iteration},
            {"checkConvergence",symbol("converged"),op("residualConvergence",{iterate,lagged}),iteration}};
    }();
    return equations;
}

const std::vector<Equation>& conservativePressureRelations() {
    static const auto equations=[] {
        using Expr=FormulaExpr;
        const auto symbol=[](const char* id) { return PressureMathematics::symbol(id,true); };
        const Provenance origin{OriginKind::Generated,"conservative pressure correction"};
        // Corrector::assemble uses reaction + face-averaged inverse-density diffusion.
        const auto compliance=Expr::multiply(symbol("rho"),Expr::multiply(
            Expr::multiply(symbol("soundSpeed"),symbol("soundSpeed")),
            Expr::multiply(symbol("dt"),symbol("dt"))));
        return std::vector<Equation>{
            {"pSimple",Expr::subtract(Expr::divide(symbol("deltaP"),compliance),
                Expr::op(Math::Op::Div,{Expr::multiply(
                    PressureMathematics::op("faceAverage",{Expr::divide(Expr::constantValue(1.0),symbol("rho"))}),
                    Expr::op(Math::Op::Grad,{symbol("deltaP")}))})),
                Expr::negate(Expr::divide(Expr::op(Math::Op::Div,{symbol("U")}),symbol("dt"))),origin},
            {"correctU",symbol("rhoU"),Expr::subtract(symbol("rhoU"),
                Expr::multiply(Expr::multiply(symbol("momentumRelaxation"),symbol("dt")),
                    Expr::op(Math::Op::Grad,{symbol("deltaP")}))),origin},
            {"correctP",symbol("p"),Expr::add(symbol("p"),
                Expr::multiply(symbol("pressureRelaxation"),symbol("deltaP"))),origin},
            {"correctFluxp",symbol("fluxValidity"),
                PressureMathematics::op("invalidateDerivedFlux",{symbol("rhoU")}),origin},
            {"publishPressure",symbol("rhoE"),PressureMathematics::op("totalEnergyFromPressure",
                {symbol("rho"),symbol("rhoU"),symbol("p")}),origin},
            {"relaxIterate",symbol("iterate"),PressureMathematics::op("relax",
                {symbol("iterate"),symbol("laggedIterate")}),origin},
            {"restoreFlux",symbol("fluxValidity"),PressureMathematics::op("consistentFlux",
                {symbol("rhoU"),symbol("p")}),origin},
            {"checkConvergence",symbol("converged"),PressureMathematics::op("residualConvergence",
                {symbol("iterate"),symbol("laggedIterate")}),origin}};
    }();
    return equations;
}
void requirePressureRelation(const Equation& equation,std::string_view relation) {
    const auto& equations=velocityPressureRelations();
    const auto expected=std::find_if(equations.begin(),equations.end(),
        [&](const auto& entry){return entry.id==relation;});
    const auto matchesRules=[](const auto& self,const FormulaExpr& input,const FormulaExpr& declared)->bool {
        if(input.extensionRule()!=declared.extensionRule() || input.arguments().size()!=declared.arguments().size())
            return false;
        for(std::size_t i=0;i<input.arguments().size();++i)
            if(!self(self,input.arguments()[i],declared.arguments()[i]))return false;
        return true;
    };
    if(expected==equations.end() || canonicalFormula(equation)!=canonicalFormula(*expected)
        || !matchesRules(matchesRules,equation.lhs,expected->lhs)
        || !matchesRules(matchesRules,equation.rhs,expected->rhs))
        throw std::runtime_error("Unsupported fixed pressure relation: equation="+equation.id
            +" relation="+std::string(relation)+"; kernel cannot consume the changed AST");
}

} // namespace SF::System
