#pragma once

/// @file SF_transport.h
/// @brief Eulerian 守恒标量输运方程的统一矩阵装配接口。

#include "solver/linearAlgebra/SF_linearAlgebra.h"
#include "solver/linearAlgebra/SF_distributedRowMap.h"
#include "solver/discretization/eulerian/SF_eulerian.h"

#include <array>
#include <cstdint>

namespace SF::EulerianEulerian {

/// @brief 固定网格的单相输运算子，供动量三个分量、焓及湍流方程按顺序装配。
/// @details 自持矩阵与向量，不持有相状态。活动行和列在绑定时确定。每次换相或换方程必须重装系数。
class TransportMatrix {
public:
    /// @brief 按规范持有行建立固定列，重复邻列只保留一个累加位置。
    void bind(const Field& field,const LinearAlgebra::DistributedRowMap& rows);
    /// @brief 装配容量、迎风对流、中心扩散和可选的非负隐式汇。只读已同步的系数和面质量流量。
    /// @param[out] diagonal 非空时按网格下标写入持有行的未松弛对角，其他位置不变。
    void assemble(const Field& field,const ScalarField& capacity,const ScalarField& diffusivity,
                  const std::vector<double>& canonicalMassFlux,double timeStep,
                  bool axisymmetric,int radialCoordinate,ScalarField* diagonal=nullptr,
                  const ScalarField* implicitSink=nullptr);
    /// @brief 按本分量的旧守恒量、显式源、已知邻点值和初猜重写向量，不改矩阵系数。
    /// @return 只读借用本对象的系统，必须在下一次装配或写入右端前用完。
    const LinearAlgebra::SparseSystem& withRightHandSide(
        const ScalarField& unknown,const ScalarField& previousConserved,const ScalarField& explicitSource);

private:
    struct Row {
        int cell; ///< 本行未知量在物理场中的位置。
        std::array<std::int8_t,6> neighbour; ///< 逐轴先负后正。负槽表示已知邻点。
        std::int8_t diagonal;
    };
    struct KnownFace {
        std::size_t row;
        int neighbour;
        double diffusion,convection;
    };
    std::vector<Row> layout_;
    std::vector<KnownFace> known_;
    LinearAlgebra::SparseSystem matrix_;
    std::size_t size_=0;
    double timeStep_=0.; ///< 正值仅在本轮系数成功装配后可用。
};

} // namespace SF::EulerianEulerian
