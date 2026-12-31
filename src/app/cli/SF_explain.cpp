/// @file SF_explain.cpp
/// @brief 集中维护 CLI 帮助、静态模型说明和编译结果的展示。

#include "SF_explain.h"

#include "app/application/SF_inspection.h"
#include "app/application/model/SF_configParser.h"
#include "core/interfaces/SF_log.h"

#include <array>
#include <iostream>
#include <stdexcept>

namespace {

struct ModelInfo {
    const char* name;
    const char* maturity;
    const char* strategy;
};

constexpr std::array<ModelInfo, 10> ibmModels{{
    {"ghostCell", "stable", "boundaryStencilClosure"},
    {"peskinOriginal", "experimental", "incrementalProjection"},
    {"dfmExplicitSelfPropelled", "experimental", "incrementalProjection"},
    {"dfmFractionalStepSelfPropelled", "experimental", "incrementalProjection"},
    {"dfmFractionalStepPrescribed", "validated", "incrementalProjection"},
    {"dfmImplicitPrescribed", "experimental", "monolithicKKT"},
    {"dfmImplicitSelfPropelled", "experimental", "monolithicKKT"},
    {"dfmAugmentedLagrangian", "experimental", "monolithicKKT"},
    {"velocityForcingFTS", "experimental", "incrementalProjection"},
    {"velocityForcingBP", "validated", "dissipativePenalty"},
}};

void printText(const std::string& text) {
    if (SF::logFromThisProcess()) std::cout << text << '\n';
}

const ModelInfo& findModel(const std::string& name) {
    const auto normalized = SF::FDM::normalizeToken(name);
    for (const auto& model : ibmModels) {
        if (SF::FDM::normalizeToken(model.name) == normalized) return model;
    }
    throw std::runtime_error("unknown model '" + name + "'; use sonicSolver models ibm");
}

void printMPIStatus(bool requested) {
    // 保留查询参数。组合能力诊断暂缓，静态资料只描述模型自身。
    if (requested) printText("  MPI compatibility reporting is paused.");
}

} // namespace

namespace SF::CLI::Explain {

void printHelp() {
    printText(R"HELP(sonicSolver - structured-grid FDM framework

Usage:
  sonicSolver [CASE]                       run CASE; default CASE is .
  sonicSolver run [CASE] [OPTIONS]         run with --steps N or --initial-output
  sonicSolver steps N [CASE]               limit the run to at most N steps
  sonicSolver initialOutput [CASE]         write the initial fields
  sonicSolver geometry FILE.stl [--included-angle DEG] [--degree N --tol LENGTH]
      [--rings N] [--plane-tol LENGTH] [--normal-jump DEG] [--nearest X Y Z]
      [--segment X Y Z X Y Z] [--classify X Y Z DX DY DZ]
      [--fit plane|circle|sphere REGION | --fit cylinder REGION AX AY AZ]
  sonicSolver createMesh GENERATION OUTPUT.sfm  generate mesh from a mesh declaration
  sonicSolver check [CASE]                 check that the case entry file exists
  sonicSolver doctor [CASE]                locate the case entry file
  sonicSolver explain [CASE]               show the compiled equations and plan
  sonicSolver models [ibm] [--with mpi]    list models
  sonicSolver why MODEL [--with mpi]       show model strategy
  sonicSolver explainModel MODEL           show a detailed model description
  sonicSolver recipes                      list case templates
  sonicSolver init [CASE] --recipe RECIPE   create a native case template
  sonicSolver postProcessing [CASE]        open the unique result PVD
  sonicSolver cleanResult [CASE]            remove CASE/result contents
  sonicSolver help                         show this help

Examples:
  sonicSolver check test/sodCase
  sonicSolver explain test/sodCase
  sonicSolver run test/sodCase
  mpirun -np 4 sonicSolver run test/IBM/IBMCase
)HELP");
}

void printModels(bool ibmOnly, bool withMPI) {
    printText(ibmOnly ? "IBM models" : "Available models");
    if (!ibmOnly) {
        printText("  Flow");
        printText("    densityBased                         stable");
        printText("    pressureBased                        validated");
    }
    printText("  IBM");
    for (const auto& model : ibmModels) {
        const std::string name = model.name;
        const std::size_t padding = name.size() < 34 ? 34 - name.size() : 1;
        printText("    " + name + std::string(padding, ' ') + model.maturity);
    }
    printMPIStatus(withMPI);
}

void printModel(const std::string& name, bool detailed, bool withMPI) {
    const auto& model = findModel(name);
    printText(model.name);
    printText("  Strategy: " + std::string(model.strategy));
    if (detailed) {
        const bool ghost = std::string(model.name) == "ghostCell";
        printText("  Reference: " + std::string(ghost
            ? "sharp-interface GhostCellIBM" : "Bhalla unified IBM formulation"));
        printText("  Unknowns: " + std::string(ghost
            ? "Eulerian conservative state" : "fluid state, multiplier, optional solid DOF"));
    }
    printMPIStatus(withMPI);
}

void printRecipes() {
    printText("compressibleSingleFluid  native executable template");
}

void printCaseFile(const std::filesystem::path& caseFile) {
    printText("CASE FILE FOUND: " + caseFile.string());
}

void printCase(const std::string& path) {
    const auto inspection = Application::inspectCase(path);
    printText(Application::describeCase(inspection));
    printText("\nCompiled plan: " + inspection.system.solvePlan.root.name);
}

void printError(const char* message) {
    std::cerr << "[SF] Fatal: " << message << std::endl;
}

} // namespace SF::CLI::Explain
