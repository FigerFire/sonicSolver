#pragma once

/// @file SF_formulaOperator.h
/// @brief Numerical-provider contract for Equation AST operator occurrences.
///
/// @par 接口约定
/// 绑定发生在公式中具体的算子位置。解析后返回实现或编译结果，调用者需提供该实现要求的操作数。

#include "methods/math/SF_signature.h"
#include "solver/linearAlgebra/SF_globalDofSystem.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

namespace SF::System {

/// @brief Runtime views supplied by state realization without copying state.
struct FormulaValues {
    /// Compile-time symbol slots, bound once; no per-cell string lookup.
    std::vector<std::function<double(int,int)>> boundReads;
    std::function<double(std::size_t,int,int,int,int)> boundNeighbor;
    /// @brief 算术面系数邻域：通过原版本reader借用物理镜像节点，不创建系数ghost authority。
    std::function<double(std::size_t,int,int,int)> coefficientNeighbor;
    /// @brief 已发布、含 cofactor 的正方向体积通量；由真实 owner 借用。
    std::function<double(int,int)> volumeFlux;
    /// @brief 已选metric算子的真实几何与状态输入，不读取隐藏packed身份。
    std::function<double(std::size_t,int,int)> metricFaceVelocity;
    std::function<double(std::size_t,int,double)> metricDiffusion;
    std::function<int(int,int,int)> spatialNeighbor;
    std::function<double(int)> inverseVolume;
    /// Frozen orthogonal-stencil geometry/neighbor bindings supplied by a provider.
    std::function<double(int)> spacing;
    std::function<int(int,int,int)> neighborCell;
    int ownedCells = 0;
    int components = 1;
    std::function<double(const std::string&,int,int)> read;
    std::function<void(const std::string&,int,int,double)> write;
    std::function<LinearAlgebra::GlobalDofId(const std::string&,int,int)> dof;
    std::function<double(const std::string&,int,int,int,int)> boundaryValue;
};

/// @brief Affine contribution F(X)=sum(a_i X_i)+constant for one row.
struct FormulaLinearTerm {
    std::vector<LinearAlgebra::GlobalDofCoefficient> coefficients;
    double constant = 0.0;
    void add(LinearAlgebra::GlobalDofId column,double value) {
        if (!column.valid() || !std::isfinite(value))
            throw std::runtime_error("Equation linear contribution has invalid coefficient.");
        const auto found=std::find_if(coefficients.begin(),coefficients.end(),
            [&](const auto& item) { return item.column==column; });
        if (found==coefficients.end()) coefficients.push_back({column,value});
        else found->value+=value;
    }
};

using FormulaValueKernel =
    std::function<double(const FormulaValues&,int,int)>;
using FormulaLinearKernel =
    std::function<FormulaLinearTerm(const FormulaValues&,int,int)>;


} // namespace SF::System
