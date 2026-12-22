/// @file SF_ibmSystemContribution.cpp
/// @brief 声明 Ghost 边界闭合，不拥有物理时间推进。
#include "SF_ibmSystemContribution.h"
#include "core/system/SF_how.h"

#include "SF_immersedSystem.h"
#include <utility>
#include "descriptor/SF_algorithmDescriptor.h"
#include "method/ghost/SF_wallContract.h"
#include "core/config/SF_config.h"

namespace SF::IBM::SystemContribution {
using namespace SF::System;
void contribute(System::SystemContribution& system,
                const FDM::SolverConfig& config) {
    if(config.ibm.method!=FDM::IBMMethod::Ghost)
        throw std::runtime_error("Unsupported IBM method: only Ghost boundary reconstruction is available.");
    auto immersed=Descriptor::ghostCell();
    immersed.wallClosure=config.ibm.wallClosure;
    immersed.wallTemperature=config.ibm.wallTemperature;
    Descriptor::validate(immersed);
    system.immersed=immersed;
    system.recordContribution("model.ibm."+immersed.id,"immersed-boundary contribution");
    GhostIBM::declareBoundary(system,immersed,config);
}
} // namespace SF::IBM::SystemContribution
