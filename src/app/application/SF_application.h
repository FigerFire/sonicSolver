#pragma once

/// @file SF_application.h
/// @brief case 加载、模块装配、运行与输出的应用入口。

#include <string>

namespace SF::Application {
/// @brief 仅使用已准备的网格声明生成网格，不读取求解设置。
int createMesh(const std::string& generation, const std::string& output);


/// @brief 已解析的命令行运行请求。
///
/// CLI 负责解析命令行并填充此结构；application 层不再感知原始 argv。
/// `argc` / `argv` 仅作为非拥有透传参数，供 MPI 初始化（MPI_Init）使用，
/// 其生命周期必须覆盖整个 run() 调用。
struct RunRequest {
    std::string casePath{"."};// 运行的 case 路径，默认当前目录。
    bool initialOutputOnly{false};// 仅输出初始状态，跳过求解器迭代。
    int stepLimit{0};// 迭代步数限制，0 表示不限制。等效int stepLimit = 0

    int argc{0};// 原始参数数量
    char** argv{nullptr};// 未绑定参数地址
};

/// @brief 运行一个由 native SonicFile case 驱动的任务。
///
/// 旧 OpenFOAM-like case 仍由 application compatibility adapter 读取；CLI
/// 的 `run`、默认 `sonicSolver CASE` 和 legacy flags 最终都进入此入口。
/// @return 进程兼容的退出码。
int run(const RunRequest& request);

} // namespace SF::Application
