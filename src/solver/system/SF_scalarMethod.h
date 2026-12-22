/// @file SF_scalarMethod.h
/// @brief 把普通标量方程的算子位置及资源需求编译为不可变的 RHS 契约。

#pragma once
#include "SF_methodObjects.h"
#include "solver/discretization/SF_formulaOperator.h"
namespace SF::System {
/// Immutable AST lowering output. No physical storage or temporal coefficients.
struct CompiledScalarEquation {
    std::string target;
    /// @brief 每个空间 occurrence 独立绑定；空集合表示局部反应。
    struct Diffusion {std::string occurrence,input; double coefficient=0; int components=1; std::string coefficientState;};
    std::vector<Diffusion> diffusions;
    std::vector<std::size_t> velocitySlots;
    /// @brief 完整 RHS 可化为常系数自扩散或一维对流扩散时的边界相容输入。
    struct NormalEquation { std::string velocity; double diffusivity=0.; };
    std::optional<NormalEquation> normalEquation;
    int components=1;
    bool conservativeTransport=false;
    /// @brief 显式 HOW Step 的一次 ForwardEuler 求值/发布；不拥有 clock。
    bool sequential=false;
    bool fixedTime=false;double relaxation=1.0;
    /// @brief 显式metric实现及原集合边界/bounds选项；非热模型身份。
    std::optional<FDM::ScalarBoundaryOptions> metric;
    std::string volumeFlux,fluxVelocity;
    bool sharedMassFlux=false;
    bool primitiveStorage=false;

    std::string diffusivityState;
    std::vector<std::string> sources;
    /// @brief 借用所选版本的输入，不要求每个读取对象都有演化方程。
    std::vector<StateUse> valueReads;
    /// @brief 真正读取相邻节点的操作数；局部代数输入没有此需求。
    std::vector<StateUse> stencilReads;
    /// @brief 显式选择节点系数的算术面值；不猜测不连续物性的平均规则。
    bool arithmeticFaces=false;
    enum class Stencil { Central2, Central6ILW, Central6Even };
    Stencil stencil=Stencil::Central2;
    /// @return 是否能从完整方程推出平面奇偶延拓。模板半径由本次调用的 requiredHaloWidth 提供。
    bool supportsDiffusionParity() const {
        return components==1 && !sequential && stencil!=Stencil::Central6Even
            && normalEquation && normalEquation->velocity.empty() && normalEquation->diffusivity>0.;
    }
    /// Half the interior spectral radius of the dimensionless centered Laplacian.
    double diffusionRate() const { return stencil==Stencil::Central2 ? 2. : 136./45.; }
    FormulaValueKernel rhs;
    std::string normalized;
    bool nonlinear=false;
    std::vector<std::string> lowering;
};
std::optional<CompiledEquationCall> compileScalarEquation(const ExecutableEquationSystem&,const EquationCall&,const NumericalBinding&);
}

namespace SF::SolverAlgorithm {
/// @brief 为所选方法接线一次已编译调用。
BoundEquation bindScalar(const EquationBindingInput&);
}
