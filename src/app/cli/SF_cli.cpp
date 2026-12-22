/// @file SF_cli.cpp
/// @brief 解读命令行、检查调用参数并分发给应用或展示入口。

#include "SF_cli.h"
#include "SF_explain.h"
#include "SF_resultCommands.h"

#include "app/application/SF_application.h"
#include "app/application/model/SF_caseTemplate.h"

#include <filesystem>
#include <stdexcept>
#include <string>

namespace {

std::string pathArgument(const std::string& argument) {
    if (argument.empty()) throw std::runtime_error("CASE path cannot be empty");
    if (argument.front() == '-')
        throw std::runtime_error("Unknown option '" + argument + "'");
    return argument;
}

std::string optionalCase(int argc, char* argv[], int position) {
    if (argc > position + 1)
        throw std::runtime_error(std::string(argv[1]) + " accepts at most one CASE");
    return argc > position ? pathArgument(argv[position]) : ".";
}

// 只检查 native 入口文件是否存在。实际读取和编译由 application 负责。
std::filesystem::path requireCaseFile(const std::filesystem::path& path) {
    if (!std::filesystem::exists(path))
        throw std::runtime_error("CASE path does not exist: " + path.string());
    const auto directory = std::filesystem::is_directory(path) ? path : path.parent_path();
    const auto caseFile = directory / "case.yaml";
    if (!std::filesystem::is_regular_file(caseFile))
        throw std::runtime_error("Missing case file: " + caseFile.string());
    return caseFile;
}

int positiveSteps(const std::string& argument) {
    std::size_t consumed = 0;
    int steps = 0;
    try {
        steps = std::stoi(argument, &consumed);
    } catch (const std::logic_error&) {
        throw std::runtime_error("--steps requires a positive integer in range");
    }
    if (consumed != argument.size() || steps <= 0)
        throw std::runtime_error("--steps requires a positive integer");
    return steps;
}

SF::Application::RunRequest parseRun(int argc, char* argv[], int first) {
    SF::Application::RunRequest request;// 创建对象
    bool caseProvided = false;// 记录是否已经提供了 case 路径
    for (int i = first; i < argc; ++i) { // 第一个指令是sonicSlover，从第二个开始
        const std::string argument = argv[i];// 获取当前参数
        if (argument == "--initial-output" || argument == "--steps") { // 检查是否已经设置了运行控制选项
            if (request.initialOutputOnly || request.stepLimit > 0) // 如果已经设置了运行控制选项，则抛出异常
                throw std::runtime_error("run accepts only one run-control option"); // 运行控制选项只能设置一个
            if (argument == "--initial-output") { // 如果是 --initial-output，则设置 initialOutputOnly 为 true
                request.initialOutputOnly = true; 
            } else {
                if (i + 1 == argc) // 如果没有提供步数参数，则抛出异常
                    throw std::runtime_error("run --steps requires N [CASE]");
                request.stepLimit = positiveSteps(argv[++i]);
            }
        } else {
            if (caseProvided) // 如果已经提供了 case 路径，则抛出异常
                throw std::runtime_error("run accepts at most one CASE");
            request.casePath = pathArgument(argument); // 设置 case 路径
            caseProvided = true;
        }
    }
    return request;
}

int startCase(SF::Application::RunRequest request, int argc, char* argv[]) {
    requireCaseFile(request.casePath);// 检查函数
    // 运行环境直接借用原始 argv 初始化 MPI。
    request.argc = argc; // 设置 argc，借用指针
    request.argv = argv;
    return SF::Application::run(request);// 调用 SF::Application::run() 函数运行 case
}

void initCase(int argc, char* argv[]) {// 初始化 case
    std::string casePath = ".";
    std::string recipe;
    bool caseProvided = false;
    for (int i = 2; i < argc; ++i) {
        const std::string argument = argv[i];
        if (argument == "--recipe") {
            if (i + 1 == argc || !recipe.empty() || argv[i + 1][0] == '\0'
                || argv[i + 1][0] == '-')
                throw std::runtime_error("Usage: sonicSolver init [CASE] --recipe RECIPE");
            recipe = argv[++i];
        } else {
            if (caseProvided)
                throw std::runtime_error("init accepts at most one CASE");
            casePath = pathArgument(argument);
            caseProvided = true;
        }
    }
    if (recipe.empty())
        throw std::runtime_error("Usage: sonicSolver init [CASE] --recipe RECIPE");
    SF::Application::createNativeCase(casePath, recipe); // 调用 SF::Application::createNativeCase() 函数创建 case
}

void listModels(int argc, char* argv[]) { // 列出模型
    bool ibmOnly = false;
    bool withMPI = false;
    for (int i = 2; i < argc; ++i) {
        const std::string argument = argv[i];
        if (argument == "ibm" && !ibmOnly) {
            ibmOnly = true;
        } else if (argument == "--with" && !withMPI
                   && i + 1 < argc && std::string(argv[i + 1]) == "mpi") {
            withMPI = true;
            ++i;
        } else {
            throw std::runtime_error("Usage: sonicSolver models [ibm] [--with mpi]");
        }
    }
    SF::CLI::Explain::printModels(ibmOnly, withMPI);
}

} // namespace

int SF::CLI::run(int argc, char* argv[]) { // 解析命令行参数并执行相应操作
    try {
        // 有名命令优先匹配，余下的单个位置参数按算例路径处理。
        if (argc < 2) return startCase({}, argc, argv); // 如果没有提供命令，则默认运行当前目录下的 case
        const std::string command = argv[1];

        if (command == "geometry") return geometryCommand(argc,argv);
        if (command == "createMesh") {
            if (argc != 4) throw std::runtime_error("Usage: sonicSolver createMesh GENERATION OUTPUT.sfm");
            return Application::createMesh(pathArgument(argv[2]), pathArgument(argv[3]));
        }

        if (command == "run") return startCase(parseRun(argc, argv, 2), argc, argv);

        if (command == "steps" || command == "initialOutput") {
            const bool limited = command == "steps";
            if (limited && argc < 3)
                throw std::runtime_error("Usage: sonicSolver steps N [CASE]");
            Application::RunRequest request;
            request.casePath = optionalCase(argc, argv, limited ? 3 : 2);
            request.stepLimit = limited ? positiveSteps(argv[2]) : 0;
            request.initialOutputOnly = !limited;
            return startCase(request, argc, argv);
        }

        if (command == "check" || command == "doctor") {
            Explain::printCaseFile(requireCaseFile(optionalCase(argc, argv, 2)));
        } else if (command == "explain") {
            const auto path = optionalCase(argc, argv, 2);
            requireCaseFile(path);
            Explain::printCase(path);
        } else if (command == "models") {
            listModels(argc, argv);
        } else if (command == "why") {
            const bool withMPI = argc == 5 && std::string(argv[3]) == "--with"
                && std::string(argv[4]) == "mpi";
            if (argc != 3 && !withMPI)
                throw std::runtime_error("Usage: sonicSolver why MODEL [--with mpi]");
            Explain::printModel(argv[2], false, withMPI);
        } else if (command == "explainModel") {
            if (argc != 3) throw std::runtime_error("explainModel requires MODEL");
            Explain::printModel(argv[2], true, false);
        } else if (command == "recipes") {
            if (argc != 2) throw std::runtime_error("recipes accepts no arguments");
            Explain::printRecipes();
        } else if (command == "init") {
            initCase(argc, argv);
        } else if (command == "cleanResult") {
            return cleanResult(optionalCase(argc, argv, 2));
        } else if (command == "postProcessing") {
            return openPostProcessing(optionalCase(argc, argv, 2));
        } else if (command == "help") {
            if (argc != 2) throw std::runtime_error("help accepts no arguments");
            Explain::printHelp();
        } else if (!command.empty() && command.front() != '-' && std::filesystem::exists(command)) {
            Application::RunRequest request;
            request.casePath = optionalCase(argc, argv, 1);
            return startCase(request, argc, argv);
        } else { // 异常统一处理
            throw std::runtime_error("unknown command or CASE path '" + command
                                     + "'; use sonicSolver help");
        }
        return 0;
    } catch (const std::exception& error) {
        Explain::printError(error.what());
        return 1;
    }
}
