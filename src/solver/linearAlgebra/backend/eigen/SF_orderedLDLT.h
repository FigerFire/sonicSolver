#pragma once
/// @file SF_orderedLDLT.h
/// @brief Eigen 稀疏对称消元的图缓存。整体矩阵、内部块与分隔点系统共用原有 AMD 编号和三角槽位。
#include <Eigen/SparseCholesky>
#include <algorithm>
#include <stdexcept>
#include <vector>

namespace SF::LinearAlgebra::LDLT {

/// @brief 在结构绑定时建立上三角 P A Pᵀ 的固定存储。原始矩阵仍由调用者持有并用于对称性与残差检查。
/// @details 每个消元域独占一个实例。原 CSC 格式按列内行号递增，至少含完整下三角，禁止重复条目。
/// 图、列顺序或维度变化时须重新 analyze。仅更新系数时 factorize；只改右端时直接 solve。
class OrderedLDLT {
public:
    using Index=Eigen::Index;
    using Matrix=Eigen::SparseMatrix<double,Eigen::ColMajor,Index>;
    using Permutation=Eigen::PermutationMatrix<Eigen::Dynamic,Eigen::Dynamic,Index>;
    using Factor=Eigen::SimplicialLDLT<Matrix,Eigen::Upper,Eigen::NaturalOrdering<Index>>;

    /// @brief 沿用原先对下三角做 AMD 的确切置换。上三角保持 Eigen 对称置换生成的列内顺序。
    /// @param[in] matrix 已压缩的非空原始 CSC。保存数值槽下标，不保存原数组指针。
    void analyze(const Matrix& matrix) {
        const Index n=matrix.rows();
        if(n<=0 || matrix.cols()!=n || !matrix.isCompressed())
            throw std::invalid_argument("Ordered LDLT requires a nonempty square compressed column matrix");
        {
            // 先释放求排序用的临时符号分析，再为固定上三角分配正式分解。两次都不做数值消元。
            Eigen::SimplicialLDLT<Matrix,Eigen::Lower,Eigen::AMDOrdering<Index>> ordering;
            ordering.analyzePattern(matrix);
            order_=ordering.permutationP();
            inverse_=ordering.permutationPinv();
        }
        if(order_.size()!=n || inverse_.size()!=n)
            throw std::runtime_error("Incomplete AMD ordering for sparse LDLT");
        upper_.resize(n,n);
        upper_.selfadjointView<Eigen::Upper>()=matrix.selfadjointView<Eigen::Lower>().twistedBy(order_);
        // 每个目标条目直接追溯原下三角中的地址。不可在置换后重排列内遍历顺序，
        // 否则数值消元对若干同一列条目的累加先后会变，可能改变对流界面轨迹。
        source_.resize(upper_.nonZeros());
        const auto* rows=matrix.innerIndexPtr();
        const auto* cols=matrix.outerIndexPtr();
        for(Index c=0;c<n;++c) {
            const Index j=inverse_.indices()[c];
            for(Index k=upper_.outerIndexPtr()[c];k<upper_.outerIndexPtr()[c+1];++k) {
                const Index i=inverse_.indices()[upper_.innerIndexPtr()[k]];
                const Index col=std::min(i,j),row=std::max(i,j);
                const auto* end=rows+cols[col+1];
                const auto* pos=std::lower_bound(rows+cols[col],end,row);
                if(pos==end || *pos!=row)
                    throw std::runtime_error("Ordered LDLT cannot locate a permuted lower-triangle coefficient");
                source_[k]=pos-rows;
            }
        }
        factor_.analyzePattern(upper_);
    }

    /// @brief 按原槽刷新上三角数值并重新分解。调用者仍负责检查成功状态和全部正主元。
    void factorize(const Matrix& matrix) {
        const double* from=matrix.valuePtr();
        double* to=upper_.valuePtr();
        for(std::size_t k=0;k<source_.size();++k)to[k]=from[source_[k]];
        factor_.factorize(upper_);
    }

    /// @brief 解 x=Pᵀ (P A Pᵀ)⁻¹ P b。仅重排线性系统向量，不改变物理行或数据交换计划。
    /// @param[in] rhs 已经按域内原编号排列的右端，允许与 answer 重叠。
    /// @param[out] answer 按域内原编号写回，调用者提供相同长度的连续向量。
    void solve(Eigen::Ref<const Eigen::VectorXd> rhs,Eigen::Ref<Eigen::VectorXd> answer) {
        orderedSolution_=factor_.solve(order_*rhs);
        answer.noalias()=inverse_*orderedSolution_;
    }

    /// @return 当前域的分解及原编号到消元编号的置换。Schur 内部块在两次三角回代之间处理分隔点耦合。
    const Factor& numeric() const {return factor_;}
    const Permutation& order() const {return order_;}
    const Permutation& inverse() const {return inverse_;}

private:
    Matrix upper_;
    std::vector<Index> source_;
    Permutation order_,inverse_;
    Eigen::VectorXd orderedSolution_;
    Factor factor_;
};
} // namespace SF::LinearAlgebra::LDLT
