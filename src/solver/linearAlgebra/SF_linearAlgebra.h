#pragma once

/// @file SF_linearAlgebra.h
/// @brief 分布式稀疏线性系统与求解服务接口。
///
/// @par 接口约定
/// 区分求解器会话的结构、当前矩阵系数和每次右端项。重用后端对象时保持其使用的布局有效，结构变更须显式处理。

#include "SF_config.h"

#include <cstdint>
#include <exception>
#include <memory>
#include <optional>
#include <vector>

namespace SF::LinearAlgebra {

/// @brief 后端已编号的一行稀疏矩阵数据。
/// @details 仅允许由 DistributedLinearSystem 或 legacy 适配器构造；这里的
/// globalRow/columns 是 distributed backend row，不是 GlobalDofId。
struct SparseRow {
    std::int64_t globalRow = -1;
    std::vector<std::int64_t> columns;
    std::vector<double> values;
};

/// @brief 一个 MPI rank 拥有的连续行分布线性系统。
struct SparseSystem {
    std::int64_t firstRow = 0;
    std::int64_t lastRow = -1;
    std::int64_t globalSize = 0;
    std::vector<SparseRow> rows;
    std::vector<double> rhs;
    std::vector<double> initialGuess;
    /// @brief 方程块语义：0=其他，1=压力，2=速度，3=约束，4=固体。
    std::vector<int> blockRoles;
    /// @brief 固定行序直接解与原生 PCG 需要。按本地持有行给出稳定实体身份，独立于分区连续行号。
    std::vector<std::int64_t> rowKeys;
};

/// @brief 同一求解会话内，固定行、列及编号下的系数代次。无代次表示每次提交完整系统。
/// @details 改变任一系数须换代，不可将旧代次用于新数值。结构变化须先 invalidateStructure。
/// 右端和初猜始终取本次输入，不随矩阵复用。不同进程的局部代次无须相等。
using MatrixRevision = std::optional<unsigned long long>;

/// @brief 求解聚合结果。iterations 表示 Krylov 迭代次数，直接法为零。
struct SolveResult {
    int iterations = 0;
    double relativeResidual = 0.0;
    bool converged = false;
    std::vector<double> solution; ///< 本地行顺序的解。补偿求精时为规范化后的高位。
    std::vector<double> solutionLow; ///< 非空时必须与同一行高位相加使用。与 solution 共同表示验收的解。
    std::optional<double> roundedResidual; ///< 仅补偿模式记录丢弃低位后的原矩阵残差，尺度同 relativeResidual。
};

/// @brief 后端结构复用统计，用于确认重建、更新和求解的实际次数。
struct ReuseStatistics {
    std::int64_t structureRebuilds = 0;
    std::int64_t coefficientUpdates = 0;
    std::int64_t rhsUpdates = 0;
    std::int64_t preconditionerRefreshes = 0;
    std::int64_t solves = 0;
    /// Eigen 整体分解在根上累计各异地持有者的联合包。只计更新系数时的右端和系数，
    /// 不含根自己的段、变长计数、稀疏图、单发右端、解或消息头。标量为 double。
    std::int64_t equationPackets = 0, repeatedRowPackets = 0, symmetricPackets = 0;
    std::int64_t rawEquationScalars = 0, sentEquationScalars = 0;
};

class HypreSolverSession;
class SparseLDLTSession;
class ReproduciblePCG;

/// @return 本次构建是否包含实际的 Eigen 稀疏分解。串行求解无需 MPI。
bool sparseLDLTBackendLinked();

/// @brief 可跨时间步和 corrector 复用矩阵拓扑及所选后端的求解器对象。
class SolverSession {
public:
    explicit SolverSession(FDM::LinearSolverConfig config);
    ~SolverSession();
    SolverSession(SolverSession&&) noexcept;
    SolverSession& operator=(SolverSession&&) noexcept;
    SolverSession(const SolverSession&) = delete;
    SolverSession& operator=(const SolverSession&) = delete;

    /// @brief 验证本次输入，按配置做左行缩放并求解。会话持有缩放工作区，不改调用方数组。
    /// @param[in] revision 固定结构的系数代次，省略时重新读取全部列和系数。
    /// @param[in] mappingError 映射本地行失败时传入原异常。各后端均在使用本次系统前同步拒绝。
    SolveResult solve(const SparseSystem& system, MatrixRevision revision = {},
                      std::exception_ptr mappingError = {});
    /// @brief 固定次序直接解和原生 PCG 保留源行身份，HYPRE 使用分区连续编号。
    bool needsStableRowKeys() const { return direct_ || native_; }
    /// @brief 请求下一次 solve 重建矩阵结构及所选后端的预处理或分解。
    void invalidateStructure();
    const ReuseStatistics& statistics() const;

private:
    FDM::LinearSolverConfig config_;
    std::unique_ptr<HypreSolverSession> backend_;
    std::unique_ptr<SparseLDLTSession> direct_;
    std::unique_ptr<ReproduciblePCG> native_;
    MatrixRevision validatedRevision_;
    /// @brief 本地检查本次行、向量及可选左缩放。返回借用输入或本会话持有的缩放工作区。
    const SparseSystem& prepareIterative(const SparseSystem& system, MatrixRevision revision);
    SparseSystem scaled_; ///< 仅 rowMax 使用，保留缩放后的系数与可覆写的向量。
    std::vector<double> inverseRowMax_;
};

/// @brief 校验本地稀疏系统的维数、所有权和有限性。
void validate(const SparseSystem& system);

/// @brief 使用配置声明的后端求解分布式线性系统。
SolveResult solve(const SparseSystem& system,
                  const FDM::LinearSolverConfig& config);

} // namespace SF::LinearAlgebra
