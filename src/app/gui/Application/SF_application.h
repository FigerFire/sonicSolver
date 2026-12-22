/// @file SF_application.h
/// @brief 创建和启动桌面 GUI 的应用对象与窗口。

#pragma once

namespace SF::GUI::Application {

/// @brief 启动 sonicGui 应用。
/// @param argc 命令行参数数量。
/// @param argv 命令行参数。
/// @return GUI 事件循环退出码。
int run(int argc, char* argv[]);

} // namespace SF::GUI::Application
