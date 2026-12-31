/// @file SF_environment.cpp
/// @brief execution environment 的构建与 runtime validation。

#include "SF_environment.h"
#include "infrastructure/mesh/interface/SF_periodicInterface.h"
#include "solver/boundary/SF_wallDistance.h"

#include "SF_boundaryGeometry.h"
#include "SF_mesh.h"
#include "app/application/output/SF_fields.h"
#include "SF_resultWriter.h"
#include "app/application/model/SF_runtimeConfig.h"
#include "app/application/SF_inspection.h"

#include "core/interfaces/SF_log.h"

#include <string>
#include <vector>


// CaseConfig + compiled inspection
//         ↓
// 创建 MPI / mesh / Field / IBM runtime
//         ↓
// 决定 execution domain
//         ↓
// 做 runtime-level validation
//         ↓
// 得到 ExecutionEnvironment

namespace SF::Application::Environment {
namespace {

/// @brief DomainBuilder：由 mesh topology + MPI 决定 storage 布局。
///
/// 数学 program 不参与。每个 rank 都会独立持有一份 partition metadata；
/// 路由选择必须先归约成一个全局决定，否则某些 rank 进入 single-field 的
/// collective、另一些 rank 提前走 multi-patch / 结束路径，会形成无法诊断的
/// MPI 死锁。
bool resolveSingleFieldLayout(const MultiBlockMesh& mesh,
                              Parallel::ParallelContext& parallel) {
    const bool localMultiFieldLayout =
        Output::needsMultiFieldMPI(mesh, parallel.size());
    return parallel.allRanksAgree(!localMultiFieldLayout);
}

} // namespace

bool build(ExecutionEnvironment& env,
           const CaseConfig& caseConfig,
           const CaseInspection& inspection,
           const System::RuntimeRequirements& requirements,
           int& argc, char**& argv,
           ResultWriter& writer) {
    const FDM::SolverConfig& solverConfig = caseConfig.solver;
    const MeshRuntimeConfig& meshConfig = inspection.mesh;
    const IBM::IBMRuntimeConfig& ibmConfig = inspection.ibm;
    const auto& boundary=inspection.system.numericalSystem.boundaryInputs();
    const auto* pressureInputs=System::requiredPressureInputs(System::programOf(inspection.system));

    // 串行线性求解也可能需要初始化 MPI。网格所有权仍由算例的分区声明决定。
    const auto& parallel = caseConfig.parallel;
    const bool needsMPI = parallel.enabled
        || System::requiresRuntimeService(requirements,"mpi.initialized");

    env.parallel = std::make_unique<Parallel::ParallelContext>(
        argc, argv, needsMPI);

    if (needsMPI && !env.parallel->available()) {
        SF::broadcast("Fatal: ", parallel.enabled
            ? "Distributed mesh execution requires a build linked with MPI."
            : "The selected linear backend requires MPI even for one serial rank.");
        return false;
    }

    // 未分区时，每个进程都会读入完整网格。多进程会重复持有同一批物理自由度。
    const int expectedRanks = parallel.enabled ? parallel.processCount : 1;
    const int actualRanks = env.parallel->size();
    if (actualRanks != expectedRanks) {
        if (env.parallel->isRoot()) {
            SF::broadcast("Fatal: ",
                "runtime MPI ranks=" + std::to_string(actualRanks)
                + ", expected=" + std::to_string(expectedRanks)
                + (parallel.enabled
                    ? " (parallel.enabled=true). Each configured mesh partition needs one rank."
                    : " (parallel.enabled=false). Multiple ranks would duplicate the full mesh and linear-system ownership."));
        }
        return false;
    }
    writer.setParallelCoordinator(&env.parallel->coordinator());
    env.writer = &writer;

    if (ibmConfig.enabled && ibmConfig.method!=FDM::IBMMethod::Ghost)
        throw std::runtime_error("Only Ghost IBM is supported.");
    env.ibmEnabled = ibmConfig.enabled;
    env.compositeIBM.configure(ibmConfig);

    if (parallel.enabled && env.parallel->active()) {
        MultiBlockMesh::CompositePreprocessor preprocessor;
        if (ibmConfig.enabled
            && ibmConfig.method == FDM::IBMMethod::Ghost) {
            preprocessor = [&](std::vector<RawMeshBlock>& zones) {
                return env.compositeIBM.preprocessSourceZones(
                    zones, caseConfig.caseDir,
                    caseConfig.ibmGeometryFiles);
            };
        }
        if (!Mesh::setupMultiBlockMesh(
                env.parallelMesh, caseConfig, meshConfig, preprocessor)) {
            return false;
        }
        if ((int)env.parallelMesh.partitionCount() != env.parallel->size()) {
            if (env.parallel->isRoot()) {
                SF::broadcast("Fatal: ",
                              "decompose produced "
                                  + std::to_string(env.parallelMesh.partitionCount())
                                  + " partitions for "
                                  + std::to_string(env.parallel->size())
                                  + " MPI ranks.");
            }
            return false;
        }

        writer.configurePieces(
            Output::buildMultiBlockVTKPieces(env.parallelMesh));

        // MultiPatch runner 当前是 Ghost boundary 的复合 patch 适配器。对于
        // variational forcing，单 source-zone 的每 rank 单 patch 直接进入统一
        // Field/ExecutionRuntime 路径，才能让 surface J/J^T/lambda 使用新
        // ConstraintGlobalDof ownership；多 patch forcing 仍明确拒绝而非伪装。
        const bool singleFieldLayout =
            resolveSingleFieldLayout(env.parallelMesh, *env.parallel);
        if (pressureInputs || inspection.system.numericalSystem.immiscible || inspection.system.numericalSystem.electric) {
            const int source=env.parallelMesh.blocks().front().sourceZoneId;
            const bool singleZone=std::all_of(env.parallelMesh.blocks().begin(),
                env.parallelMesh.blocks().end(),[&](const MeshBlockField& block) {
                    return block.sourceZoneId==source;
                });
            if (!singleZone || !singleFieldLayout)
                throw std::runtime_error("Unsupported scalar projection layout: requires one orthogonal source zone decomposed into one local patch per rank; physical multiblock and multiple local patches are not implemented.");
        }
        const bool useMultiFieldMPI =
            (ibmConfig.enabled && ibmConfig.method == FDM::IBMMethod::Ghost)
            || !singleFieldLayout;
        if (useMultiFieldMPI) {
            if(solverConfig.boundaries.wallDistance.requested)
                throw std::runtime_error("Shared wall distance requires one patch per rank and no distributed IBM");
            env.domain = DomainKind::DistributedMultiPatch;
            // executeMulti 自行完成 empty-dimensions 与 setupLocalPatches；
            // 此处不执行 single-field 的 IBM collective 检查。
            return true;
        }

        if ((int)env.parallelMesh.size() != env.parallel->size()) {
            if (env.parallel->isRoot()) {
                SF::broadcast("Fatal: ",
                              "MPI solve currently requires one mesh block per rank. blocks="
                                  + std::to_string(env.parallelMesh.size())
                                  + ", ranks="
                                  + std::to_string(env.parallel->size()));
            }
            return false;
        }

        env.localBlockId = env.parallel->rank();
        env.activeField =
            &env.parallelMesh.block((size_t)env.localBlockId).field;
        const bool canonicalInterfaceFlux =
            boundary.interfaceFlux
            == FDM::InterfaceFluxPolicy::SharedInterfaceFlux;
        env.parallel->configureSingle(
            &env.parallelMesh.haloExchangePlan(), env.localBlockId,
            &env.parallelMesh.blocks(), canonicalInterfaceFlux);
        // 保守量尚未由 FluidStateModel 从用户初值闭合。初始 halo 必须等
        // StateBundle 注册后由 ExecutionRuntime 的显式 ReadHalo contract
        // 触发；此处交换会把零初始化 payload 错当作 canonical 流场状态。
    } else {
        if (!Mesh::setupComplexMesh(env.field, caseConfig, meshConfig)) {
            return false;
        }
        env.activeField = &env.field;
        env.domain = DomainKind::Single;
    }

    // 边界空维度配置（single-field 路径；multi-patch 由 runner 自己配置）。
    // 先配置空维度，避免在 Field 内部构造无效索引。
    Boundary::Geometry::configureEmptyDimensions(
        *env.activeField,
        boundary.exteriorBoundary.density,
        boundary.exteriorBoundary.velocity,
        boundary.exteriorBoundary.pressure,
        boundary.exteriorBoundary.thermal,
        solverConfig.turbulence.scalars.kBoundary,
        solverConfig.turbulence.scalars.epsilonBoundary,
        solverConfig.turbulence.scalars.omegaBoundary);

    if(const auto& pair=boundary.exteriorBoundary.periodic) {
        if(solverConfig.numerics.formulation!=FDM::EquationFormulation::ConservativeFluxDifference ||
           (env.ibmEnabled && (ibmConfig.method!=FDM::IBMMethod::Ghost ||
             ibmConfig.boundaryReconstruction.motion.moving() ||
             ibmConfig.boundaryReconstruction.method!=FDM::GhostReconstruction::Method::ConstrainedPolynomial)))
            throw std::runtime_error("Periodic translation supports explicit conservative fluxes and stationary quadratic Ghost only");
        MeshCommunication::bindTranslation(*env.activeField,*pair);
        SF::broadcast("Periodic node copies: ",env.activeField->periodic.nodes.size());
    }

    // IBM 本地 setup；collective 校验在 validate() 统一处理。
    if (env.ibmEnabled) {
        SF::broadcast("IBM enabled: ", caseConfig.ibmGeometryFiles.size());
        env.localIBMSetupOk = env.ibm.setup(
            *env.activeField, caseConfig.caseDir,
            caseConfig.ibmGeometryFiles, ibmConfig);

    }

    const auto& distance=solverConfig.boundaries.wallDistance;
    if(distance.requested && (!env.ibmEnabled || env.localIBMSetupOk)) {
        std::vector<Field*> fields;
        if(parallel.enabled && env.parallel->active()) {
            // The mesh reader already materialises all partition geometries.
            // Reconstruct the global tensor grid before sweeping across interfaces.
            const auto zone=env.parallelMesh.blocks().front().sourceZoneId;
            for(auto& block:env.parallelMesh.blocks()) {
                if(block.sourceZoneId!=zone) throw std::runtime_error("Wall distance requires one source zone");
                fields.push_back(&block.field);
            }
        } else fields.push_back(env.activeField);
        if(distance.immersed && ibmConfig.boundaryReconstruction.motion.moving()) {
            Math::Geometry::SweepHistory history;
            SF::Boundary::publishWallDistance(fields,distance,&history);
            env.ibm.onGeometryChange([distance,history=std::move(history)](Field& f) mutable {
                SF::Boundary::publishWallDistance({&f},distance,&history);
            });
        } else SF::Boundary::publishWallDistance(fields,distance);
    }
    return true;
}

bool validate(ExecutionEnvironment& env) {
    // multi-patch runner 在 executeMulti 内部完成 setupLocalPatches 与错误
    // 处理，此处只校验 single-field 路径的 IBM distributed precondition。
    if (env.domain == DomainKind::DistributedMultiPatch) {
        return true;
    }
    if (!env.ibmEnabled) {
        return true;
    }

    // IBM geometry/method initialization is a distributed precondition.
    if (!env.parallel->allRanksAgree(env.localIBMSetupOk)) {
        if (env.parallel->isRoot()) {
            SF::broadcast("Fatal: ",
                          "IBM setup failed on at least one MPI rank.");
        }
        return false;
    }
    return true;
}

int buildMeshOnly(const CaseConfig& caseConfig,
                  int& argc, char**& argv,
                  ResultWriter& writer) {
    const auto& solver=caseConfig.solver;
    const auto& convection=solver.numerics.recipes.convection;
    const auto halo=FDM::requiredBoundaryHalo(solver.boundaries,
        solver.ibm.enabled?solver.ibm.boundaryReconstruction:FDM::GhostReconstruction{});
    const MeshRuntimeConfig meshConfig=Runtime::makeMeshRuntimeConfig(
        caseConfig,solver.boundaries,{std::max(halo,convection?convection->haloWidth():0),0});

    Parallel::ParallelContext parallel(argc, argv, false);
    writer.setParallelCoordinator(&parallel.coordinator());
    if (caseConfig.parallel.enabled && !parallel.available()) {
        SF::broadcast("Fatal: ", "This build was not linked with MPI.");
        return -1;
    }

    bool ok = true;
    if (!parallel.active() || parallel.isRoot()) {
        ok = Mesh::createMesh(caseConfig, meshConfig);
    }
    return parallel.allRanksAgree(ok) ? 0 : -1;
}

} // namespace SF::Application::Environment
