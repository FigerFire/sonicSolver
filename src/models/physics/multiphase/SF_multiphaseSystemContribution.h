/// @file
/// @brief 向求解系统声明均质、混合及热平衡所需的场和方程。

#pragma once

#include "core/config/types/SF_boundaryReconstruction.h"
#include "SF_phaseProperties.h"
#include "core/system/SF_systemContribution.h"
namespace SF::Physics::Multiphase {
/// The physical model expands native mathematics and storage; no timestep ownership.
void contributeHomogeneous(System::SystemContribution& system,const MultiPhaseConfig& config);
void contributeThermal(System::SystemContribution&,const MultiPhaseConfig&,FDM::ExteriorReconstruction reconstruction);
void contributeMixture(System::SystemContribution& system,const MultiPhaseConfig& config);
}
