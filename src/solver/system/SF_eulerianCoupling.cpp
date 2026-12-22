/// @file
/// @brief 把分相耦合预制展开为有序的方程调用、循环和提交。

#include "SF_eulerianCoupling.h"
#include "core/system/SF_how.h"
#include <stdexcept>
#include <algorithm>
namespace SF::System {
void applyEulerianExecution(ExecutionProgram& program,std::vector<NumericalBinding>& bindings,
        const CouplingPresetRequest& request) {
    if (request.outerCorrectors<=0 || request.pressureCorrectors<=0 || request.nonOrthogonalCorrectors<0)
        throw std::runtime_error("Shared-pressure HOW requires valid corrector counts.");
    const Provenance origin=request.origin;
    const auto call=[&](const std::string& equation,Target target,const std::string& method) {
        const auto occurrence=equation+".call";
        bindings.push_back({equation,method,{},occurrence});
        return How::call({equation,std::move(target),occurrence},0,origin);
    };
    std::vector<ExecutionScope> mass,momentum,energy,closures,turbulence;
    for (auto node:program.root.children) {
        if (node.kind!=ExecutionKind::EquationCall)
            throw std::runtime_error("Unsupported Eulerian composition: non-equation default scope.");
        node.id=node.step.equation+".call";node.step.occurrence=node.id;node.order=0;
        const auto selected=std::find_if(bindings.begin(),bindings.end(),[&](const auto& b) {
            return b.equation==node.step.equation && b.occurrence.empty();
        });
        if (selected!=bindings.end() && selected->method=="EulerianTurbulenceClosure") closures.push_back(node);
        else if (selected!=bindings.end() && selected->method=="EulerianTurbulenceTransport") turbulence.push_back(node);
        else if (node.step.equation.rfind("E_CONTINUITY.",0)==0) mass.push_back(node);
        else if (node.step.equation.rfind("momentum.",0)==0) momentum.push_back(node);
        else if (node.step.equation.rfind("E_ENTHALPY.",0)==0) energy.push_back(node);
        else throw std::runtime_error("Unsupported Eulerian equation default: "+node.step.equation);
    }
    if (mass.size()<2 || mass.size()!=momentum.size() || mass.size()!=energy.size())
        throw std::runtime_error("Eulerian HOW requires complete phase transport groups.");
    const auto group=[&](const std::string& id,const std::vector<ExecutionScope>& members) {
        auto node=How::scope(ExecutionKind::Sequence,id,members,0,origin);
        std::vector<std::string> targets;
        for (const auto& member:members) targets.push_back(member.step.target.symbol);
        for (auto& binding:bindings)
            for (const auto& member:members)
                if (binding.equation==member.step.equation && (binding.occurrence.empty() || binding.occurrence==member.step.occurrence))
                    binding.inputs=targets;
        return node;
    };
    auto pressureSolve=call("E_SHARED_PRESSURE",{"deltaP",TargetKind::Correction},"EulerianSharedPressureCorrection");
    std::vector<ExecutionScope> corrections,fluxes;
    for (const auto& item:momentum) {
        const auto suffix=item.step.equation.substr(std::string("momentum").size());
        corrections.push_back(call("correctPhase"+suffix,item.step.target,"EulerianPhaseCorrection"));
        fluxes.push_back(call("correctPhaseFlux"+suffix,{"volumeFaceFlux"+suffix,TargetKind::Workspace},"EulerianPhaseFluxCorrection"));
    }
    corrections.push_back(call("correctSharedP",{"p"},"EulerianPhaseCorrection"));
    auto pass=How::loop("EE.nonOrthogonal",request.nonOrthogonalCorrectors+1,{
        std::move(pressureSolve),
        group("phase.correction",corrections),
        group("phase.fluxCorrection",fluxes)
    },0,origin);
    auto pressure=How::loop("EE.pressure",request.pressureCorrectors,{std::move(pass)},0,origin);
    auto outer=How::loop("EE.outer",request.outerCorrectors,{},0,origin);
    if (!closures.empty()) outer.children.push_back(group("phase.turbulence.closure",closures));
    outer.children.push_back(group("phase.continuity",mass));
    outer.children.push_back(group("phase.momentum",momentum));
    outer.children.push_back(std::move(pressure));
    outer.children.push_back(group("phase.enthalpy",energy));
    if (!turbulence.empty()) outer.children.push_back(group("phase.turbulence.transport",turbulence));
    program.root=How::scope(ExecutionKind::Push,"EE.step",{std::move(outer)},0,origin);
    program.recipeScopes=true;
}
}
