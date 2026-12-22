/// @file SF_cli.h
/// @brief 命令行入口、参数解析与应用启动职责。

#pragma once

namespace SF::CLI {

/// @brief 独立检查 STL 和重构面，不进入 CFD 执行。
int geometryCommand(int argc,char* argv[]);

/// @brief 命令行前端调度入口。
///
/// 支持 `run`、`check`、`explain`、`doctor`、`models`、`why`、
/// `explainModel`、`recipes`、`init`、`cleanResult`、`postProcessing` 和 `help`；不带
/// case 参数时统一使用当前目录 `.`，另提供 `initialOutput` 和
/// `steps` 两个运行控制命令。
/// `check` 和 `doctor` 只检查 native 算例入口文件是否存在。
/// @param argc 命令行参数数量。
/// @param argv 命令行参数。
/// @return 命令退出码。
int run(int argc, char* argv[]);

} // namespace SF::CLI
