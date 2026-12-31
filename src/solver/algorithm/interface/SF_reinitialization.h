/// @file SF_reinitialization.h
/// @brief 在固定参考水平集下执行重初始化的伪时间阶段。
///
/// @par 接口约定
/// 伪时间阶段重初始化界面标量时需要固定参考量；伪时间迭代次数不应计入物理时钟。

/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

#include "SF_field.h"
#include "models/physics/interfaceModel/levelSet/SF_state.h"

#include <functional>

namespace SF::SolverAlgorithm {
using namespace Physics::Multiphase;

/// @brief Level Set 重初始化设置。
struct ReinitOptions {
    int pseudoSteps = 0;          ///< 伪时间步数, 必须大于0。
    double pseudoTimeStep = 0.0;  ///< 伪时间步长, 必须为正。
    int order = 0;                ///< 用户输入的 HJ-WENO 阶数, 仅支持3/5/7。
    double wenoEpsilon = 0.0;     ///< 用户输入的 WENO 非线性权重正则量。
    double wenoPower = 0.0;       ///< 用户输入的 WENO 非线性权重指数。
    double signSmoothingFactor = 0.0; ///< S(phi0) 平滑宽度相对最小网格尺度的倍率。
    std::function<void()> prepareStage; ///< 每个伪时间步的边界与halo同步。
};

/// @brief Sussman/Fatemi 风格 signed-distance 重初始化。
class Reinit {
public:
    /// @brief 求解 phi_tau + S(phi0)(|grad(phi)| - 1) = 0。
    /// @param field 参考网格。
    /// @param levelSet Level Set 场。
    /// @param options 重初始化设置。
    struct Workspace {
        std::vector<double> reference;
        double signWidth=0.0;
    };
    static void begin(const Field& field,const LevelSetField& levelSet,
                      const ReinitOptions& options,Workspace& workspace);
    static void stage(const Field& field,LevelSetField& levelSet,
                      const ReinitOptions& options,const Workspace& workspace);
    static void advance(const Field& field,
                        LevelSetField& levelSet,
                        const ReinitOptions& options);
};

} // namespace SF::SolverAlgorithm
