/// @file main.cpp
/// @brief 桌面应用的进程入口，将启动参数交给 GUI 应用。

#include "SF_application.h"

int main(int argc, char* argv[])
{
    return SF::GUI::Application::run(argc, argv);
}
