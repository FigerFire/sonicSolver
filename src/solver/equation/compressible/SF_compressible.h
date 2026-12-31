#pragma once

/// @file SF_compressible.h
/// @brief 可压缩守恒方程定义及其离散绑定入口。

#include "core/interfaces/SF_termKernel.h"
#include "core/interfaces/SF_observer.h"
#include "SF_configTypes.h"


namespace SF {
class Field;
class FluxField;
class Residual;
namespace Flux { struct FacePlan; class ConvexEulerStage; }
namespace FDM {
struct SolverConfig;
class ITransportModel;
}
namespace Physics::FluidStateModel { class Model; }
namespace Equation::Compressible {

/// @brief 一次空间项装配所需的非拥有上下文。
struct AssemblyContext {
    const FDM::TermRecipe* convection = nullptr;
    const FDM::TermRecipe* diffusion = nullptr;
    const std::vector<SF::System::ConservativeSourceKernel>* sources = nullptr;
    double timeStep = 0.0;
    const Flux::FacePlan* facePlan = nullptr;
    double dynamicViscosity = 0.0;
    double prandtl = 0.72;
    double idealGasGamma = 1.4;
    double idealGasConstant = 287.05;
    const FDM::ITransportModel* transport = nullptr;
    const Physics::FluidStateModel::Model* thermodynamics = nullptr;
    const Flux::ConvexEulerStage* positivity = nullptr; ///< 仅借用本次 Euler 空间求值的正性分裂权。
    FDM::SmoothFlux smoothFlux=FDM::SmoothFlux::ReconstructedStates;
    std::vector<FDM::FaceSelectionCount>* selection=nullptr; ///< 可选观测，借用当前块的选面计数缓冲。
};

/// @brief 可压缩质量、动量和能量方程组。
class System {
public:
    /// @brief 清空旧残差，开始当前 stage 的方程装配。
    void begin(FluxField& fluxField, Residual& residual) const;
    /// @brief 离散所有对流通量项。
    void convection(Field& field, FluxField& fluxField, Residual& residual,
                    const AssemblyContext& context) const;
    /// @brief 在本次阶段的对流候选上扣除扩散通量，同时累加独立体源项。
    /// @param[in,out] fluxField 规范持有者的总面通量，调用方在所有区完成后 COPY。
    /// @param[in,out] residual 方向槽、壁面项和体源项。同步只替换方向槽，源项留待全局残差 SUM。
    void diffusionAndSources(Field& field, FluxField& fluxField, Residual& residual,
                             const AssemblyContext& context) const;
    /// @brief 单场便捷入口：依次执行 begin、convection、diffusion/source。
    void assemble(Field& field, FluxField& fluxField, Residual& residual,
                  const AssemblyContext& context) const;

};

} // namespace SF::Equation::Compressible
} // namespace SF
