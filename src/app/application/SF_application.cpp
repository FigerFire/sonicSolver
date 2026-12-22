/// @file
/// @brief 调度算例验证、网格创建和求解运行的应用入口。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.07.30-----------*/

// Application::run
//  │
//  ├─ 1. ModelLoader::read
//  │      ↓
//  │    CaseConfig
//  │
//  ├─ 2. inspectCase
//  │      ↓
//  │    CaseInspection
//  │      └─ ResolvedSimulationSystem
//  │
//  ├─ 3. Environment::build
//  │      ↓
//  │    ExecutionEnvironment
//  │
//  └─ 4. Execution::execute
//         ↓
//       真正开始计算

#include "SF_application.h"
#include "SF_environment.h"
#include "app/application/execution/SF_execution.h"
#include "SF_resultWriter.h"
#include "app/application/model/SF_model.h"
#include "app/application/model/SF_output.h"
#include "app/application/SF_inspection.h"
#include "SF_systemPrinter.h"
#include "core/interfaces/SF_log.h"
#include "infrastructure/io/mesh/SF_meshParameters.h"
#include "infrastructure/mesh/createMesh/SF_meshGen.h"

#include <algorithm>
#include <exception>
#include <filesystem>
#include <stdexcept>
#include <optional>
#include <iostream>
#include <string>

namespace SF::Application {
namespace {

/// @brief Phase-1 fail-fast：只验证数学/算法 program 的可执行能力。
/// @return true 表示可进入环境构建；false 时已输出 Fatal 原因。
bool validateProgram(const System::ResolvedSimulationSystem& system) {
    if (system.runtime.report.status != System::RuntimeStatus::Runnable) {
        SF::broadcast(
            "Fatal execution capability: ",
            system.runtime.report.reason.empty()
                ? "resolved mathematical system has no supported execution path"
                : system.runtime.report.reason);
        return false;
    }
    return true;
}

} // namespace


/// @brief 独立网格生成
/// @param generation 
/// @param output 
/// @return 
int createMesh(const std::string& generation, const std::string& output) {
    namespace fs = std::filesystem; // 创建文件系统别名
    fs::path target(output);
    if (target.extension() != ".sfm")
        throw std::runtime_error("createMesh output must have a .sfm extension");
    MeshParameters parameters; // 创建网格参数对象
    MeshIO::readParameters(generation, parameters); // 读取网格参数
    if (!target.parent_path().empty()) fs::create_directories(target.parent_path());
    const auto base = target.replace_extension().string();
    std::vector<double> x, y, z; // 与数学中的向量不是完全相同的概念。它可以存放任意数量的同类型数据
    std::vector<int> sizes;
    MeshGen::generateStructuredMesh(parameters, x, y, z, sizes);// 读取到的网格参数交给网格生成函数，由它计算网格坐标及规模信息。
    if (!MeshGen::writeCombinedMesh(base, parameters, x, y, z, sizes, parameters.nGhost)
        // 网格写入 SFM 文件，并检查输出文件是否真实存在且不为空
        || !fs::is_regular_file(output) || fs::file_size(output) == 0)
        throw std::runtime_error("createMesh failed to write " + output);
    return 0;
}

// Application 层真正执行一个算例的主入口
int run(const RunRequest& request) {
    CaseConfig caseConfig = ModelLoader::read(request.casePath);// 读取算例配置文件，求解器从外部文件走向内部数据的起点。
    if (request.stepLimit > 0) {
        // 防止用户临时指定的计算步数超过算例本身已经设置的步数上限。
        caseConfig.time.endStep = caseConfig.time.endStep > 0
            ? std::min(request.stepLimit, caseConfig.time.endStep)
            : request.stepLimit;
    }

    ResultWriter resultWriter(caseConfig.output);//创建一个对象的同时传入构造参数

    int runtimeArgc = request.argc;
    char** runtimeArgv = request.argv;
    if (caseConfig.createMesh) {
        return Environment::buildMeshOnly(caseConfig, runtimeArgc, runtimeArgv,
                                          resultWriter);
    }

    // 编译 mathematical system：完全不依赖 MPI rank / partition / single-multi。
    // 编译失败（如方程/变换/能力组合不完整）属于 workflow 级兼容性问题，
    // 与旧实现一致：Fatal 后返回 -1，而不是把异常抛给 CLI。
    std::optional<CaseInspection> inspection;
    try {
        inspection.emplace(inspectCase(caseConfig));
    } catch (const std::exception& error) {
        SF::broadcast("Fatal workflow compatibility: ", error.what());
        return -1;
    }

    ModelLoader::configureOutput(resultWriter,caseConfig,&inspection->system.executableSystem.state);

    SF::broadcast("Compiled plan     : ",
                  inspection->system.solvePlan.root.name);
    SF::broadcast("", describeCase(*inspection));

    if (!validateProgram(inspection->system)) {
        return -1;
    }

    ExecutionEnvironment env;
    try {
        if (!Environment::build(env, caseConfig, *inspection,
                                inspection->system.runtime,
                                runtimeArgc, runtimeArgv,
                                resultWriter)) {
            return -1;
        }
        if (!Environment::validate(env)) {
            return -1;
        }

        return Execution::execute(inspection->system, inspection->system.solvePlan,
                                  caseConfig, env, request);
    } catch (const std::exception& error) {
        // Report before env unwinds: distributed fail-stop must not hide the cause.
        std::cerr << "Execution failure on rank "
                  << (env.parallel ? env.parallel->rank() : 0)
                  << ": " << error.what() << std::endl;
        throw;
    }
}

} // namespace SF::Application
