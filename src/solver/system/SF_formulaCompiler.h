#pragma once

/// @file SF_formulaCompiler.h
/// @brief Typed structural extraction and numerical value-provider binding.
///
/// @par 接口约定
/// 绑定发生在公式中具体的算子位置。解析后返回实现或编译结果，调用者需提供该实现要求的操作数。

#include "core/system/SF_formula.h"
#include "core/system/SF_solveProgram.h"
#include "solver/discretization/SF_formulaOperator.h"
#include "SF_termProviderCatalog.h"

#include <functional>
#include <string>
#include <vector>

namespace SF::System {


/// @brief Immutable structural index over the authored AST, not another equation authority.
struct FormulaNode {
    const FormulaExpr* expression=nullptr;
    std::string path;
    unsigned targetDegree=0; // 0: independent; 1: affine candidate; 2: nonlinear/unknown.
};
struct FormulaStructure {
    std::vector<FormulaNode> nodes;
    std::vector<std::string> symbols;
    std::vector<Math::Op> operations;
    unsigned targetDegree=0;
};
FormulaStructure inspectFormula(const FormulaExpr& expression,std::string_view target={});
/// @brief Extract only a single positive additive ddt(target); no mass inversion or term reordering.
FormulaExpr explicitFormulaRhs(const Equation& equation,std::string_view target);

/// @brief A numerical provider compiles one mathematical operator occurrence.
/// Discretization mathematics lives here, never in FormulaCompiler.
struct FormulaOperatorProvider {
    std::string id;
    Math::Op mathematicalOperator=Math::Op::Diffusion;
    std::function<bool(const FormulaExpr&)> matches;
    std::function<FormulaValueKernel(const FormulaExpr&)> compileValue;
    std::function<FormulaLinearKernel(const FormulaExpr&,const std::string&)>
        compileLinear;
    std::string extensionName;
    Math::Signature (*extensionRule)(const std::vector<Math::Signature>&)=nullptr;
    /// @brief 两个实现兼容同一数学时，由方法给出默认项，显式 WHICH 仍可替换。
    bool defaultSelection=true;
};


class FormulaOperatorCatalog {
public:
    void add(FormulaOperatorProvider provider);
    const FormulaOperatorProvider& resolve(
        const Equation& formula,const FormulaExpr& expression,
        const FormulaOperatorBinding* selected=nullptr) const;
private:
    std::vector<FormulaOperatorProvider> providers_;
};

/// Shared structural value lowering; no legacy execution request or solve mode.
FormulaValueKernel compileFormulaValue(const Equation& equation,const FormulaExpr& expression,
    const FormulaOperatorCatalog& providers,std::vector<std::string>& used,
    const std::vector<std::string>& boundSymbols={},
    const StateRegistry* state=nullptr,std::vector<std::string>* trace=nullptr,
    const std::vector<FormulaOperatorBinding>& bindings={});

} // namespace SF::System

namespace SF::Discretization {
struct FormulaCartesianGrid;
// AST binding is compiler-side. Kernels and geometry stay in discretization.
System::FormulaOperatorProvider central2ScalarDiffusion(const System::StateRegistry&,const std::vector<std::string>& slots,bool arithmeticFaces=false);
System::FormulaOperatorProvider conservativeScalarCentral2(double D,int coefficientSlot=-1,bool primitive=false);
System::FormulaOperatorProvider central2FormulaDiffusion(FormulaCartesianGrid grid);
}
