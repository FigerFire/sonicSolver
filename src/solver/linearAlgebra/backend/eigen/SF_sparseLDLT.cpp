/// @file SF_sparseLDLT.cpp
/// @brief 按全局实体身份构造整体或分块 LDLᵀ 解，检查原稀疏系统和真实残差。

#include "SF_sparseLDLT.h"

#include <stdexcept>

#if defined(SF_WITH_SPARSE_LDLT)
#include "SF_orderedLDLT.h"
#include "methods/math/discrete/SF_compensatedDot.h"
#include "SF_ldltExchange.h"
#include "SF_schurLDLT.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <numeric>
#include <sstream>
#include <tuple>
#endif

namespace SF::LinearAlgebra {

#if defined(SF_WITH_SPARSE_LDLT)
namespace {

using namespace LDLT;

// 只有根进程填充本对象。rank 连续行号只是传输位置，不能直接用于决定消元次序。
struct ReferenceMatrix {
    using Index = Eigen::Index;
    using Matrix = OrderedLDLT::Matrix;
    Matrix matrix;
    OrderedLDLT factor;
    Eigen::VectorXd b, x, tail, defect, correction;
    std::vector<std::int64_t> keys, columns;
    std::vector<int> lengths, canonical, source, transpose, earlier;
    std::vector<double> values, rhs, solution, solutionLow, packets;

    void resize(const Distribution& dist) {
        const int n=dist.rows.size,nnz=dist.entries.size;
        keys.resize(n);
        lengths.resize(n);
        columns.resize(nnz);
        values.resize(nnz);
        rhs.resize(n);
        packets.resize(dist.joinEquations ? dist.equations.size : 0);
        earlier.clear();
        solution.resize(dist.joinPair ? dist.pairs.size : n);
        b.resize(n);
        x.resize(n);
    }

    // 固定图初次通过双侧结构核验后，将每个本区转置槽指回比它更早的本地槽。
    // 跨区和对角均为 -1。表中没有数值，每轮由持有者重新判断能否无损共用。
    void bindEarlier(const Distribution& dist) {
        earlier.resize(source.size());
        for(std::size_t j=0;j<source.size();++j)earlier[source[j]]=source[transpose[j]];
        for(int p=0;p<dist.ranks;++p) {
            const int start=dist.entries.offsets[p],end=start+dist.entries.counts[p];
            for(int j=start;j<end;++j) {
                const int other=earlier[j];
                earlier[j]=(other>=start && other<j)?other-start:-1;
            }
        }
    }

    // 每段先传全部右端。短包首项为零表示同区转置复用，正整数表示首组相同行的个数。
    // 行长和列号来自已经核对的独立图。相同系数永远不代表相同的列身份。
    void unpack(const Distribution& dist,ReuseStatistics& stats) {
        for(int p=0;p<dist.ranks;++p) {
            const int n=dist.rows.counts[p],rowsBegin=dist.rows.offsets[p];
            const int m=dist.entries.counts[p],limit=dist.equations.counts[p];
            const int count=dist.packetSizes[p];
            if(count<=n || count>limit)
                throw std::runtime_error("Invalid sparse equation packet length.");
            const double* block=packets.data()+dist.equations.offsets[p];
            std::copy_n(block,n,rhs.begin()+rowsBegin);
            auto first=values.begin()+dist.entries.offsets[p];
            const bool symmetric=count<limit && block[n]==0.;
            if(count==limit)std::copy_n(block+n,m,first);
            else if(symmetric) {
                if(earlier.empty())throw std::runtime_error("Symmetric coefficient packet needs a verified graph.");
                int from=n+1;
                for(int j=0;j<m;++j) {
                    const int match=earlier[dist.entries.offsets[p]+j];
                    if(match<0 && from==count)
                        throw std::runtime_error("Incomplete symmetric coefficient packet.");
                    first[j]=match<0?block[from++]:first[match];
                }
                if(from!=count)throw std::runtime_error("Excess symmetric coefficients in sparse packet.");
            } else {
                int row=0,from=n,to=0;
                while(row<n) {
                    if(from==count || !(block[from]>=1. && block[from]<=n-row && block[from]==std::floor(block[from])))
                        throw std::runtime_error("Invalid consecutive row count in sparse equation packet.");
                    const int repeat=static_cast<int>(block[from++]);
                    const int width=lengths[rowsBegin+row];
                    if(width<=0 || width>count-from || width>(m-to)/repeat)
                        throw std::runtime_error("Invalid row width in sparse equation packet.");
                    for(int i=0;i<repeat;++i,++row) {
                        if(lengths[rowsBegin+row]!=width)
                            throw std::runtime_error("Repeated sparse values do not match the fixed row lengths.");
                        std::copy_n(block+from,width,first+to);
                        to+=width;
                    }
                    from+=width;
                }
                if(from!=count || to!=m)
                    throw std::runtime_error("Incomplete coefficient coverage in sparse equation packet.");
            }
            if(p) {
                ++stats.equationPackets;
                if(symmetric)++stats.symmetricPackets;
                else if(count<limit)++stats.repeatedRowPackets;
                stats.rawEquationScalars+=limit;
                stats.sentEquationScalars+=count;
            }
        }
    }

    void buildGraph() {
        const int n = static_cast<int>(keys.size());
        std::vector<int> order(n);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int i, int j) { return keys[i] < keys[j]; });
        canonical.resize(n);
        for (int i = 0; i < n; ++i) {
            if (keys[order[i]] < 0 || (i > 0 && keys[order[i]] == keys[order[i-1]]))
                throw std::runtime_error("Missing or duplicate global row identity.");
            canonical[order[i]] = i;
        }
        struct Entry { int col, row, slot; };
        std::vector<Entry> graph;
        graph.reserve(columns.size());
        for (int row = 0, k = 0; row < n; ++row)
            for (int j = 0; j < lengths[row]; ++j, ++k)
                graph.push_back({canonical[columns[k]], canonical[row], k});
        std::sort(graph.begin(), graph.end(), [](const Entry& a, const Entry& b) {
            return std::tie(a.col,a.row) < std::tie(b.col,b.row);
        });
        source.resize(graph.size());
        transpose.resize(graph.size());
        matrix.resize(n,n);
        matrix.setZero();
        matrix.reserve(static_cast<Index>(graph.size()));
        std::size_t k = 0;
        for (int col = 0; col < n; ++col) {
            matrix.startVec(col);
            bool diagonal = false;
            while (k < graph.size() && graph[k].col == col) {
                const auto& e = graph[k];
                if (k && graph[k-1].col == col && graph[k-1].row == e.row)
                    throw std::runtime_error("Duplicate column within one sparse row.");
                diagonal |= e.row == col;
                source[k++] = e.slot;
                matrix.insertBack(e.row,col) = values[e.slot];
            }
            if (!diagonal) throw std::runtime_error("SPD factorization requires an explicit diagonal in each row.");
        }
        matrix.finalize();
        // 对称性按原始双边系数检查，不能把某一侧覆盖到另一侧再声称输入是对称的。
        const auto* inner = matrix.innerIndexPtr();
        const auto* outer = matrix.outerIndexPtr();
        for (std::size_t j = 0; j < graph.size(); ++j) {
            const auto& e = graph[j];
            const auto* end = inner + outer[e.row+1];
            const auto* pos = std::lower_bound(inner + outer[e.row], end, e.col);
            if (pos == end || *pos != e.col)
                throw std::runtime_error("SPD factorization requires a symmetric sparse graph.");
            transpose[j] = static_cast<int>(pos - inner);
        }
        factor.analyze(matrix);
    }

    void factorize() {
        double* a = matrix.valuePtr();
        for (std::size_t j = 0; j < source.size(); ++j) {
            a[j] = values[source[j]];
            if (a[j] != values[source[transpose[j]]])
                throw std::runtime_error("Asymmetric matrix coefficients in the SPD reference solver.");
        }
        factor.factorize(matrix);
        if (factor.numeric().info() != Eigen::Success)
            throw std::runtime_error("Sparse LDLT factorization failed. Check the scalar gauge and connected components.");
        const auto& d = factor.numeric().vectorD();
        if (!d.allFinite() || (d.array() <= 0.).any())
            throw std::runtime_error("Sparse LDLT found a nonpositive or nonfinite pivot. A positive definite matrix is required.");
    }

    // 原矩阵按位对称，遍历第 i 列即读取第 i 行。结果的符号与修正方程 A*dx=b-A*x 相同。
    double compensatedDefect(Index i, double* rounded=nullptr) const {
        Math::CompensatedDot row(b[i]);
        for (Matrix::InnerIterator entry(matrix,i); entry; ++entry)
            row.addProduct(-entry.value(),x[entry.row()]);
        if (rounded) *rounded=row.value();
        if (tail.size()) {
            for (Matrix::InnerIterator entry(matrix,i); entry; ++entry)
                row.addProduct(-entry.value(),tail[entry.row()]);
        }
        return row.value();
    }

    // 先分出主解与本轮修正相加时丢失的低位，再合并上轮低位并重新规格化。
    // x 和 tail 始终表示同一份解。直接相加再取差无法找回修正小于半个 ulp 的部分。
    void addCorrection() {
        if (!tail.size()) x+=correction;
        else for (Index i=0; i<x.size(); ++i) {
            const double sum=x[i]+correction[i];
            const double low=tail[i]+Math::twoSumError(x[i],correction[i],sum);
            x[i]=sum+low;
            tail[i]=Math::twoSumError(sum,low,x[i]);
        }
        if (!x.allFinite() || !tail.allFinite())
            throw std::runtime_error("Nonfinite refined sparse LDLT solution.");
    }

    void solve(const FDM::LinearSolverConfig& config, SolveResult& result, bool joinPair) {
        for (std::size_t i = 0; i < rhs.size(); ++i)b[canonical[i]]=rhs[i];
        factor.solve(b,x);
        if (factor.numeric().info() != Eigen::Success || !x.allFinite())
            throw std::runtime_error("Nonfinite or failed sparse LDLT solution.");
        const bool paired=config.solutionPrecision==FDM::SolutionPrecision::Compensated;
        if (paired) tail.setZero(x.size()); // 低位只在当前求解内有效，不能复用上个右端的低位。
        // 求精次数由线性算法给定。先完成整个回代，再统一验收，避免用残差大小暗中切换算法。
        for (int step=0; step<config.refinementSteps; ++step) {
            defect.resize(b.size());
            for (Index i=0; i<b.size(); ++i) defect[i]=compensatedDefect(i);
            if (!defect.allFinite())
                throw std::runtime_error("Nonfinite sparse LDLT refinement residual.");
            correction.resize(b.size());
            factor.solve(defect,correction);
            if (factor.numeric().info()!=Eigen::Success || !correction.allFinite())
                throw std::runtime_error("Sparse LDLT refinement solve failed or is nonfinite.");
            addCorrection();
        }
        // 验收将要分发的解。另算去掉低位的原系统残差，以量化写回精度的影响。
        long double residual = 0., rounded = 0., norm = 0.;
        for (Index i = 0; i < matrix.cols(); ++i) {
            long double r;
            if (paired) {
                double highOnly;
                r=compensatedDefect(i,&highOnly);
                rounded=std::hypot(rounded,static_cast<long double>(highOnly));
            } else if (config.refinementSteps>0) r=compensatedDefect(i);
            else {
                r = -static_cast<long double>(b[i]);
                for (Matrix::InnerIterator entry(matrix,i); entry; ++entry)
                    r += static_cast<long double>(entry.value()) * x[entry.row()];
            }
            residual = std::hypot(residual,r);
            norm = std::hypot(norm,static_cast<long double>(b[i]));
        }
        const long double limit = std::max(static_cast<long double>(config.absoluteTolerance),
                                           config.relativeTolerance * norm);
        if (!std::isfinite(residual) || !std::isfinite(limit) || residual > limit) {
            std::ostringstream error;
            error.precision(17);
            error << "True residual ||Ax-b||_2=" << residual << " exceeds limit " << limit << " for ||b||_2=" << norm;
            throw std::runtime_error(error.str());
        }
        if(joinPair) {
            for(std::size_t i=0;i<canonical.size();++i) {
                solution[2*i]=x[canonical[i]];
                solution[2*i+1]=tail[canonical[i]];
            }
        } else {
            for (std::size_t i = 0; i < solution.size(); ++i) solution[i] = x[canonical[i]];
            if(paired) {
                solutionLow.resize(solution.size());
                for(std::size_t i=0;i<solution.size();++i)solutionLow[i]=tail[canonical[i]];
            }
        }
        result.relativeResidual=static_cast<double>(norm == 0. ? residual : residual / norm);
        if (!std::isfinite(result.relativeResidual))
            throw std::runtime_error("Nonfinite relative residual of the distributed sparse solution.");
        if (paired) {
            result.roundedResidual=static_cast<double>(norm == 0. ? rounded : rounded / norm);
            if (!std::isfinite(*result.roundedResidual))
                throw std::runtime_error("Nonfinite residual of the high solution part.");
        }
    }
};

} // namespace

struct SparseLDLTSession::Impl {
    explicit Impl(const FDM::LinearSolverConfig& settings) : config(settings) {}
    FDM::LinearSolverConfig config;
    ReuseStatistics stats;
    MatrixRevision installed;
    Distribution dist;
    ReferenceMatrix root;
    std::unique_ptr<LDLT::SchurFactorization> split;
    std::vector<std::int64_t> rowIdentity;
    Partition local{};
    std::vector<int> lengths;
    std::vector<std::int64_t> columns;
    std::vector<double> values,localPair;
    std::vector<int> earlier; ///< 安装图后收到的本地系数配对。首轮和非联合包不引用先前图。
    std::size_t matches=0;

    // 同一批内按原持有行次序编码。逐位比较同时区分 ±0。短包与直传以长度区分，
    // 不跨代次预测，也不改变任一右端、列号或系数。仅换右端的求解根本不走此函数。
    void pack(const SparseSystem& system) {
        const std::size_t n=system.rows.size();
        const std::size_t limit=local[3]+(dist.joinEquations?n:0);
        values.resize(limit);
        if(dist.joinEquations) {
            std::copy_n(system.rhs.begin(),n,values.begin());
            std::size_t slot=n,start=0;
            // 两种无损编码取较短者，相同行包必须严格短于同区转置包。根本地段无需压缩。
            const auto bound=matches>1?limit-matches+1:limit;
            while(dist.rank!=0 && start<n) {
                const auto& row=system.rows[start].values;
                if(row.empty() || row.size()+1>=bound-slot)break;
                std::size_t end=start+1;
                while(end<n && system.rows[end].values.size()==row.size() &&
                      std::memcmp(system.rows[end].values.data(),row.data(),row.size()*sizeof(double))==0)
                    ++end;
                values[slot++]=static_cast<double>(end-start);
                std::copy(row.begin(),row.end(),values.begin()+slot);
                slot+=row.size();
                start=end;
            }
            if(start==n) {
                values.resize(slot);
                return;
            }
        }
        auto into=values.begin()+(dist.joinEquations?n:0);
        for(const auto& row:system.rows)into=std::copy(row.values.begin(),row.values.end(),into);
        if(matches<=1 || !dist.rank)return;
        // 必须先比较所有匹配对，再就地收缩。不相同的值仍走完整传输和根的对称性检查。
        double* raw=values.data()+n;
        for(std::size_t j=0;j<earlier.size();++j)
            if(earlier[j]>=0 && std::memcmp(raw+j,raw+earlier[j],sizeof(double))!=0)return;
        std::size_t saved=0;
        for(std::size_t j=0;j<earlier.size();++j)if(earlier[j]<0)raw[saved++]=raw[j];
        // 在收缩后空出的槽中腾出编码标记。没有配对的异地系数仍分别保留。
        std::move_backward(raw,raw+saved,raw+saved+1);
        raw[0]=0.;
        values.resize(n+saved+1);
    }

    void prepare(const SparseSystem& system, int update) {
        validate(system);
        if (system.globalSize > countLimit || system.rowKeys.size() != system.rows.size())
            throw std::runtime_error("Sparse LDLT requires one stable key per row and an int-sized system.");
        int nnz = 0;
        for (const auto& row : system.rows) {
            if (row.values.size() > static_cast<std::size_t>(countLimit - nnz))
                throw std::runtime_error("Local sparse entry count exceeds the MPI transfer limit.");
            nnz += static_cast<int>(row.values.size());
        }
        const Partition current{static_cast<int>(system.firstRow), static_cast<int>(system.rows.size()),
                                static_cast<int>(system.globalSize), nnz,
                                config.solutionPrecision==FDM::SolutionPrecision::Compensated ? 2 : 1,
                                config.schurPartitions,config.refinementSteps};
        if (update == Graph) {
            local = current;
            rowIdentity = system.rowKeys;
            if (config.schurPartitions>1) split=std::make_unique<LDLT::SchurFactorization>();
            if (dist.rank == 0) dist.partitions.resize(partitionWidth * static_cast<std::size_t>(dist.ranks));
            lengths.resize(local[1]);
            columns.resize(nnz);
        } else if (current != local || rowIdentity != system.rowKeys)
            throw std::runtime_error("Sparse distribution changed without invalidation.");
        if (update == RhsOnly) return;
        int slot = 0;
        for (int i = 0; i < local[1]; ++i) {
            const auto& row = system.rows[i];
            const int count = static_cast<int>(row.columns.size());
            if (update == Graph) {
                lengths[i] = count;
                std::copy(row.columns.begin(), row.columns.end(), columns.begin()+slot);
            } else if (lengths[i] != count || !std::equal(row.columns.begin(), row.columns.end(), columns.begin()+slot))
                throw std::runtime_error("Sparse columns changed without invalidation.");
            slot += count;
        }
        if(!split && update==Values)pack(system);
    }

    SolveResult solve(const SparseSystem& system, MatrixRevision revision, std::exception_ptr mappingError) {
        const int update = dist.globalUpdate(!revision || !installed ? Graph :
                                             (revision != installed ? Values : RhsOnly));
        installed.reset();
        SolveResult result;
        dist.coordinated([&] {
            if (mappingError) std::rethrow_exception(mappingError);
            prepare(system,update);
            result.solution.resize(system.rows.size());
            if (config.solutionPrecision==FDM::SolutionPrecision::Compensated) {
                result.solutionLow.resize(system.rows.size());
                result.roundedResidual.emplace();
            }
        });
        if (update == Graph) {
            dist.collectPartitions(local);
            dist.coordinated([&] {
                if (dist.rank != 0) return;
                dist.prepareLayout(local[2]);
                if (!split) {
                    dist.directLayout(result.roundedResidual.has_value());
                    root.resize(dist);
                } else {
                    root.keys.resize(dist.rows.size);
                    root.lengths.resize(dist.rows.size);
                    root.columns.resize(dist.entries.size);
                }
            });
            dist.gather(system.rowKeys,root.keys,dist.rows);
            dist.gather(lengths,root.lengths,dist.rows);
            dist.gather(columns,root.columns,dist.entries);
            if (split) {
                split->prepare(dist,config,system,root.keys,root.lengths,root.columns);
                // 分隔集和行路由已确定，任何数值更新都不再汇集原矩阵或全域右端。
                std::vector<std::int64_t>().swap(root.keys);
                std::vector<int>().swap(root.lengths);
                std::vector<std::int64_t>().swap(root.columns);
            } else {
                dist.shareDirectLayout();
                dist.coordinated([&] {
                    localPair.resize(dist.joinPair ? 2*local[1] : 0);
                    earlier.resize(dist.joinEquations?local[3]:0);
                    matches=0;
                    pack(system);
                });
            }
        }
        if (split) split->solve(dist,config,system,update!=RhsOnly,result);
        else {
            // 仅右端变化时直接收取 b，不读上次系数包里的旧右端。
            if (update != RhsOnly) {
                if(dist.joinEquations)dist.gatherEquations(values,root.packets);
                else dist.gather(values,root.values,dist.entries);
            }
            if (update == RhsOnly || !dist.joinEquations)
                dist.gather(system.rhs,root.rhs,dist.rows);
            dist.coordinated([&] {
                if (update != RhsOnly && dist.joinEquations)root.unpack(dist,stats);
                if (update == Graph) {
                    root.buildGraph();
                    if(dist.joinEquations)root.bindEarlier(dist);
                }
                if (update != RhsOnly) root.factorize();
                root.solve(config,result,dist.joinPair);
            },&result);
            if(update==Graph && dist.joinEquations) {
                dist.scatter(root.earlier,earlier,dist.entries);
                matches=std::count_if(earlier.begin(),earlier.end(),[](int j){return j>=0;});
            }
            dist.distribute(root.solution,root.solutionLow,localPair,result);
        }
        result.converged = true;
        installed = revision;
        if (update == Graph) ++stats.structureRebuilds;
        if (update != RhsOnly) ++stats.coefficientUpdates;
        ++stats.rhsUpdates;
        ++stats.solves;
        return result;
    }
};

bool sparseLDLTBackendLinked() { return true; }

SparseLDLTSession::SparseLDLTSession(FDM::LinearSolverConfig config)
    : impl_(std::make_unique<Impl>(config)) {}

SolveResult SparseLDLTSession::solve(const SparseSystem& system, MatrixRevision revision,
                                    std::exception_ptr mappingError) {
    return impl_->solve(system,revision,mappingError);
}

void SparseLDLTSession::invalidateStructure() { impl_->installed.reset(); }

#else
struct SparseLDLTSession::Impl { ReuseStatistics stats; };
bool sparseLDLTBackendLinked() { return false; }
SparseLDLTSession::SparseLDLTSession(FDM::LinearSolverConfig) {
    throw std::runtime_error("Eigen simplicialLDLT requires Eigen3::Eigen. Configure with Eigen3 available and rebuild.");
}
SolveResult SparseLDLTSession::solve(const SparseSystem&, MatrixRevision, std::exception_ptr) {
    throw std::runtime_error("Sparse LDLT is unavailable in this build.");
}
void SparseLDLTSession::invalidateStructure() {}
#endif

SparseLDLTSession::~SparseLDLTSession() = default;
const ReuseStatistics& SparseLDLTSession::statistics() const { return impl_->stats; }

} // namespace SF::LinearAlgebra
