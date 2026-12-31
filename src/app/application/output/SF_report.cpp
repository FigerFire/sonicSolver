/// @file SF_report.cpp
/// @brief 生成 solver configuration、run control 与 timestep 的日志文本。
///
/// Data flow:
///   resolved configuration + scalar runtime values
///       -> formatted strings / broadcast messages
///       -> CLI and solver log
///
/// 本文件不写 VTK、不改变求解状态，也不参与 execution routing。

#include "app/application/output/SF_report.h"

#include "core/interfaces/SF_log.h"
#include "core/mesh/SF_dimension.h"
#include "SF_multiphase.h"
#include "solver/system/SF_numericalSystem.h"
#include <set>

#include <iomanip>
#include <iostream>
#include <sstream>

namespace SF::Application::Report {

std::string formatTimeValue(double value) {
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(6) << value;
    return oss.str();
}

std::string formatTimeStepStatus(double time, double dt) {
    return "time=" + formatTimeValue(time)
        + ", dt=" + formatTimeValue(dt);
}

void broadcastSolverConfig(
        const FDM::SolverConfig& config,
        const System::CompiledNumericalSystem& numerics,
        bool eulerianEulerian) {
    const auto& boundary=numerics.boundaryInputs();
    const auto recipes=[&](FDM::TermRole role) {
        std::set<std::string> active;
        for (const auto& op:numerics.operators)
            if (op.recipe && op.recipe->role()==role) active.emplace(FDM::toString(op.recipe->id()));
        std::string result;
        for (const auto& name:active) result+=(result.empty()?"":", ")+name;
        return result.empty() ? std::string("not selected") : result;
    };
    if (logFromThisProcess()) std::cout << std::endl;
    broadcast("Flow formulation   : ",
              std::string("equations + coupling preset")
                  + (eulerianEulerian ? " (Eulerian shared pressure)"
                                      : ""));
    // Coupling applicability and pressure bindings are printed by the resolved
    // system report; SolverConfig defaults are not a second execution authority.
    broadcast("CFL number       : ", numerics.dt.cfl);
    broadcast("Maximum deltaT   : ", numerics.dt.maxDeltaT);
    broadcast("Step alignment   : ", Time::toString(numerics.dt.stepAlignment));
    broadcast("Active directions : ", Math::activeDirectionText());
    broadcast("Formulation      : ", FDM::toString(config.numerics.formulation));
    broadcast("Time recipe       : ", FDM::toString(numerics.time.recipe.id()));
    if (eulerianEulerian) {
        broadcast("Phase convection   : ",
                  FDM::toString(numerics.phaseTransport.convection));
        broadcast("Phase source CFL   : ",
                  numerics.phaseTransport.sourceCfl);
        broadcast("Phase treatment    : ", "segregated implicit momentum and enthalpy solves at fixed physical old time");
    } else {
        broadcast("Convection recipe : ",recipes(FDM::TermRole::Convection));
        broadcast("Interface flux    : ",
                  FDM::toString(boundary.interfaceFlux));
    }
    if (const auto& ghost=boundary.ghostReconstruction;ghost.method!=FDM::GhostReconstruction::Method::None) {
        broadcast("IBM boundary reconstruction: ", FDM::toString(ghost.method));
        if (ghost.usesViscousCompatibility()) broadcast("IBM wall second derivative target order: ", ghost.order);
        else if (ghost.accuracy()) broadcast("IBM boundary accuracy: ", ghost.accuracy());
    }
    const auto& exterior=boundary.exteriorBoundary;
    broadcast(exterior.patchReconstruction.empty() ? "Exterior boundary reconstruction: "
        : "Exterior boundary default: ", FDM::toString(exterior.reconstruction.method));
    if (exterior.reconstruction.accuracy())
        broadcast("Exterior boundary accuracy: ", exterior.reconstruction.accuracy());
    for (const auto& [name,selection]:exterior.patchReconstruction) {
        std::ostringstream method;
        method<<name<<" "<<FDM::toString(selection.method);
        if (selection.order) method<<" order="<<selection.order;
        if (selection.usesViscousCompatibility()) method<<" (second derivative target), degree="<<selection.order+1;
        broadcast("Exterior boundary patch: ",method.str());
    }
    broadcast("Diffusion recipe  : ",recipes(FDM::TermRole::Diffusion));
    broadcast("Source terms      : ", FDM::toString(config.sources.enabled));
    if (config.turbulence.enabled) {
        broadcast("Turbulence family : ",
                  FDM::toString(config.turbulence.family));
        broadcast("Turbulence model  : ",
                  FDM::toString(config.turbulence.model));
    } else {
        broadcast("Turbulence model  : ", "Disabled");
    }
}

std::string formatRunControl(const CaseConfig& config) {
    const auto& time = config.time;
    std::ostringstream oss;
    oss << "startTime=" << formatTimeValue(time.startTime)
        << ", endTime=" << formatTimeValue(time.endTime)
        << ", endStep=" << time.endStep
        << ", output=" << (time.writeByStep ? "step" : "time")
        << ", saveBy=" << (time.writeByStep
                            ? std::to_string(time.writeIntervalSteps)
                            : formatTimeValue(time.writeIntervalTime))
        << ", writeInitial="
        << (config.writeInitial ? "true" : "false");
    return oss.str();
}

} // namespace SF::Application::Report
