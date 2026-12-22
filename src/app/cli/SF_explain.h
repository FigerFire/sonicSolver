#pragma once

/// @file SF_explain.h
/// @brief CLI 的帮助、模型说明和算例报告输出。

#include <filesystem>
#include <string>

namespace SF::CLI::Explain {

/// @brief 打印命令用法。
void printHelp();

/// @brief 列出模型。withMPI 只影响说明文字。
void printModels(bool ibmOnly, bool withMPI);

/// @brief 打印已知模型的说明，模型名无效时抛出异常。
void printModel(const std::string& model, bool detailed, bool withMPI);

/// @brief 列出可创建的内置算例模板。
void printRecipes();

/// @brief 报告已经定位到的 native 算例入口文件。
void printCaseFile(const std::filesystem::path& caseFile);

/// @brief 展示 application 编译得到的算例描述。
void printCase(const std::string& path);

/// @brief 直接输出错误，使各进程的异常都可见。
void printError(const char* message);

} // namespace SF::CLI::Explain
