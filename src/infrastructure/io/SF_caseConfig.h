#pragma once

/// @file SF_caseConfig.h
/// @brief 完整 case 的强类型只读配置。

#include "core/config/SF_config.h"
#include "core/config/types/SF_immiscible.h"
#include "core/config/types/SF_particles.h"
#include "core/config/types/SF_electric.h"
#include "core/config/types/SF_axialMagnetics.h"
#include "core/config/SF_equationComposition.h"
#include "core/system/SF_solveProgram.h"
#include "core/system/SF_systemContribution.h"
#include "core/config/SF_runControl.h"
#include "SF_multiphase.h"
#include "SF_resultWriter.h"

#include <array>
#include <memory>
#include "core/model/SF_model.h"
#include <string>
#include <vector>

namespace SF {
struct MeshParameters;

/// @brief MPI 与网格分区配置。
struct CaseParallelConfig {
    bool enabled = false;
    int processCount = 1;
    bool automaticPartition = true;
    std::array<int, 3> partitionSplit{1, 1, 1};
    double haloTolerance = 1.0e-8;
};

/// @brief reader 完成解析后交给 application 的统一 case 值对象。
///
/// 原生 ModelDescription 或旧格式兼容适配器只负责构造本对象；solver、mesh 和
/// writer 均消费本值对象，不查询 parser 全局变量或 IO 对象内部状态。
struct CaseConfig {
    std::shared_ptr<const Model::Description> modelDescription;
    std::string caseDir;
    std::string caseName;
    std::string jobName;
    std::shared_ptr<const MeshParameters> meshParameters;
    std::vector<std::string> meshFiles;
    std::vector<std::string> ibmGeometryFiles;

    FDM::SolverConfig solver;
    /// User-facing equations/models/algorithms declaration.  The legacy
    /// solver config remains a compatibility input until all runtimes consume
    /// the compiled system directly.
    EquationCompositionConfig composition;
    std::optional<System::ExecutionProgram> authoredExecution;
    std::vector<System::NumericalBinding> authoredNumerics;
    /// @brief Native typed WHAT contributions; no runtime arrays or alternate IR.
    std::vector<System::SystemContribution> userContributions;
    Physics::Multiphase::MultiPhaseConfig multiPhase;
    bool multiPhaseEnabled = false;
    std::shared_ptr<const FDM::ImmiscibleInput> immiscible;
    /// 可选点相只读参数；每个宿主格上的活跃记录由粒子方程持有。
    std::shared_ptr<const FDM::ParticleInput> particles;
    std::shared_ptr<const FDM::ElectricInput> electric;
    std::shared_ptr<const FDM::AxialMagneticsInput> axialMagnetics;

    Time::RunControl time;
    CaseParallelConfig parallel;
    bool writeInitial = true;
    bool createMesh = false;

    ResultWriterConfig output;
};

} // namespace SF
