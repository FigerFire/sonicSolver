#pragma once
/// @file SF_sparseLDLT.h
/// @brief 按实体身份排序的 SPD 系统稀疏直接解会话。

#include "solver/linearAlgebra/SF_linearAlgebra.h"

namespace SF::LinearAlgebra {

/// @brief 整体分解由根进程持有。分块时先汇集图，各进程持有所分子域的分解，根进程持有分隔点分解。
/// @details schurPartitions 固定数学分块，进程数量仅改变任务分配。会话创建前须先确定串行或 MPI 环境，运行期间不改变通信域。
class SparseLDLTSession {
public:
    explicit SparseLDLTSession(FDM::LinearSolverConfig config);
    ~SparseLDLTSession();

    /// @param[in] system 含唯一 rowKeys、完整对称系数和本次右端的持有行。直接法无需初猜。
    /// @param[in] revision 本地系数代次，省略时重建图。结构改变前须调用 invalidateStructure。
    /// @param[in] mappingError 原始行转换异常，与本地输入校验一起传递给所有进程。
    /// @details 配置 refinementSteps>0 时，相应行的分解工作区按固定次数形成补偿残差、解修正方程并更新工作解。
    ///          每次都用原矩阵与本次分解，不计为 Krylov 迭代，最终验收后才分发解。
    ///          solutionPrecision 为 compensated 时，验收、分发和面压差均使用同一高低位对。
    ///          舍去低位的残差另行记录，不用于收敛判定。
    ///          整体分解按固定图的原行顺序传输右端和系数。等长且逐位相同的连续行可共享
    ///          一份系数，列身份和右端仍逐行独立。固定图上同属一个持有者的对称位置，在
    ///          本轮逐位相同时可只发较早的数值。解码后用全矩阵核对对称性及真残差。
    /// @return 本进程原持有行顺序上的解及全局真实相对残差。非正定或残差超限时集体报错。
    SolveResult solve(const SparseSystem& system, MatrixRevision revision, std::exception_ptr mappingError);
    /// @brief 使下次提交重建分布、稀疏图和符号分解。
    void invalidateStructure();
    const ReuseStatistics& statistics() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace SF::LinearAlgebra
