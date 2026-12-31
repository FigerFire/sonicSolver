#pragma once

/// @file SF_ibmSystemContribution.h
/// @brief Declare the Ghost wall closure in the resolved boundary system.

namespace SF::FDM { struct SolverConfig; }
#include "core/system/SF_systemContribution.h"

namespace SF::IBM::SystemContribution {

void contribute(
    System::SystemContribution& system,
    const FDM::SolverConfig& config);

} // namespace SF::IBM::SystemContribution
