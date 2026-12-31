#pragma once
/// @file SF_reproduciblePCG.h
/// @brief 以稳定实体列序和整数位段归约求解分布式正定标量系统。

#include "solver/linearAlgebra/SF_linearAlgebra.h"

namespace SF::LinearAlgebra {

/// @brief 规范行本地存储的 Jacobi 预条件共轭梯度会话。只交换跨区非零图上的向量值。
/// @details 同一矩阵图由各区的连续行段联合覆盖，列的算术顺序按原始 GlobalDof 标识，
///          不能用随分区改变的连续编号。每次矩阵刷新核验对称并重取对角。
///          解按补偿内积累加。递推残差达标时用声明精度的解重算残差，
///          未达标即从该残差重启 PCG，全部分段共用同一个迭代上限。
///          所有进程按同一顺序创建、求解和释放会话。串行不要求初始化 MPI。
class ReproduciblePCG {
public:
    explicit ReproduciblePCG(const FDM::LinearSolverConfig& config);
    ~ReproduciblePCG();
    /// @param[in] system 持有行、稳定 rowKeys、对称图与系数、右端和可选初猜。调用期间只读。
    /// @param[in] revision 本区矩阵代次，省略表示完整重建。图或编号变化时先调用 invalidateStructure。
    /// @param[in] mappingError 进入后端前的本地转换或校验异常。各区统一拒绝后才返回调用层。
    /// @return 原矩阵残差通过后的本地解，顺序与持有行一致。compensated 同时返回高低两部分，
    ///         roundedResidual 只诊断舍弃低位的影响。非正曲率或达到上限仍不收敛时报错。
    SolveResult solve(const SparseSystem& system,MatrixRevision revision,std::exception_ptr mappingError);
    /// @brief 使图、跨区边序及数值缓存失效，下次集体求解时统一重建。
    void invalidateStructure();
    const ReuseStatistics& statistics() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace SF::LinearAlgebra
