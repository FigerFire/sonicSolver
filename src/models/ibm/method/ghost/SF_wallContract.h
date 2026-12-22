/// @file SF_wallContract.h
/// @brief 为 Ghost 壁闭合声明机械或热力相容关系及样本发布方式。

#pragma once

namespace SF::FDM { struct ImmersedAlgorithmDescriptor; struct SolverConfig; }
namespace SF::System { class SystemContribution; }

namespace SF::IBM::GhostIBM {
/// @brief 声明闭合借用的守恒切片或速度和压力端口、几何支撑及数值要求。
/// 调用只向组装目标追加闭合契约；几何预处理与逐阶段写回另有入口。
void declareBoundary(System::SystemContribution&, const FDM::ImmersedAlgorithmDescriptor&,
                     const FDM::SolverConfig&);
}
