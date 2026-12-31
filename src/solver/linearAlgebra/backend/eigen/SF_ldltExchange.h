#pragma once
/// @file SF_ldltExchange.h
/// @brief Eigen 后端内部的行布局、集体就绪判定和变长传输。单进程使用同一顺序。

#include "solver/linearAlgebra/SF_linearAlgebra.h"
#if defined(SF_SPARSE_LDLT_MPI)
#include <mpi.h>
#endif
#include <algorithm>
#include <array>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace SF::LinearAlgebra::LDLT {
constexpr int countLimit = std::numeric_limits<int>::max();
enum Update : int { RhsOnly, Values, Graph };

// 每个 rank 的首行、行数、全局行数、非零槽数、解分量数、固定分块数和求精次数。只在重建稀疏图时传输。
constexpr int partitionWidth=7;
using Partition = std::array<int,partitionWidth>;
struct Layout {
    std::vector<int> counts, offsets;
    int size = 0;

    void append(int count) {
        if (count < 0 || count > countLimit - size)
            throw std::runtime_error("Sparse transfer exceeds MPI count range.");
        offsets.push_back(size);
        counts.push_back(count);
        size += count;
    }
};

// SolverSession 的寿命落在实际运行环境之内。单进程不为直接法额外初始化 MPI。
struct Distribution {
    int rank = 0, ranks = 1;
    std::vector<int> partitions;
    Layout rows, entries;
    // 仅集中式直接解使用。两个总长各自核对 MPI int 计数，与物理解分量数无关。
    Layout equations, pairs;
    std::vector<int> packetSizes; ///< 根进程本轮联合包实际长度。每段上限和起点由 equations 固定。
    bool joinEquations=false,joinPair=false;

    Distribution() {
#if defined(SF_SPARSE_LDLT_MPI)
        int active = 0;
        MPI_Initialized(&active);
        if (active) {
            int finalized = 0;
            MPI_Finalized(&finalized);
            if (finalized) throw std::runtime_error("Cannot construct a sparse LDLT session after MPI_Finalize.");
            MPI_Comm_rank(MPI_COMM_WORLD, &rank);
            MPI_Comm_size(MPI_COMM_WORLD, &ranks);
        }
#endif
    }

    /// @brief 本地操作中不得进行集体通信。各区各自执行，提交前统一异常。
    /// @param[in,out] rootResult 非空表示仅根区执行分解和回代，并将其成功状态和实际残差一起广播。
    template<class Function>
    void coordinated(Function operation, SolveResult* rootResult=nullptr) const {
        int failed = ranks;
        std::array<char,768> message{};
        try {
            if (!rootResult || rank==0) operation();
        } catch (const std::exception& error) {
            failed = rank;
            std::snprintf(message.data(), message.size(), "%s", error.what());
        } catch (...) {
            failed = rank;
            std::snprintf(message.data(), message.size(), "Unknown sparse factorization error.");
        }
#if defined(SF_SPARSE_LDLT_MPI)
        if (ranks > 1) {
            if(rootResult) {
                // 残差读取前已经全域核对解精度。只有根执行了本段操作，因此失败源也只能是根。
                double outcome[]{failed==ranks?1.:0.,rootResult->relativeResidual,rootResult->roundedResidual.value_or(0.)};
                MPI_Bcast(outcome,rootResult->roundedResidual?3:2,MPI_DOUBLE,0,MPI_COMM_WORLD);
                if(outcome[0]==0.)failed=0;
                else {
                    rootResult->relativeResidual=outcome[1];
                    if(rootResult->roundedResidual)*rootResult->roundedResidual=outcome[2];
                }
            } else MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
            if (failed < ranks)
                MPI_Bcast(message.data(), static_cast<int>(message.size()), MPI_CHAR, failed, MPI_COMM_WORLD);
        }
#endif
        if (failed < ranks)
            throw std::runtime_error("Eigen simplicialLDLT on rank " + std::to_string(failed) + ": " + message.data());
    }

    int globalUpdate(int request) const {
#if defined(SF_SPARSE_LDLT_MPI)
        if (ranks > 1)
            MPI_Allreduce(MPI_IN_PLACE, &request, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
#endif
        return request;
    }

    void collectPartitions(const Partition& part) {
#if defined(SF_SPARSE_LDLT_MPI)
        if (ranks > 1) {
            MPI_Gather(part.data(), partitionWidth, MPI_INT, partitions.data(), partitionWidth, MPI_INT, 0, MPI_COMM_WORLD);
            return;
        }
#endif
        std::copy(part.begin(), part.end(), partitions.begin());
    }

    void prepareLayout(int globalSize) {
        rows = {};
        entries = {};
        for (std::size_t i = 0; i < partitions.size(); i += partitionWidth) {
            // 解精度决定广播和分发次数。核对布局时一起拒绝错配，不能让部分进程提前离开。
            if (!std::equal(partitions.begin()+i+4,partitions.begin()+i+partitionWidth,partitions.begin()+4))
                throw std::runtime_error("All sparse LDLT ranks must use the same solutionPrecision, schurPartitions and refinementSteps.");
            if (partitions[i] != rows.size || partitions[i+1]<=0 || partitions[i+2] != globalSize)
                throw std::runtime_error("Owners do not supply one contiguous, rank-ordered global row partition.");
            rows.append(partitions[i+1]);
            entries.append(partitions[i+3]);
        }
        if (rows.size != globalSize)
            throw std::runtime_error("Incomplete global row coverage. Distributed reference solves require active MPI.");
    }

    /// @brief 根进程在行覆盖检查之后建立变长包。行号保持原持有者的顺序。
    void directLayout(bool paired) {
        equations={};
        pairs={};
        joinEquations=ranks>1 && entries.size<=countLimit-rows.size;
        joinPair=ranks>1 && paired && rows.size<=countLimit/2;
        packetSizes.resize(joinEquations?ranks:0);
        for(int p=0;p<ranks;++p) {
            if(joinEquations)equations.append(rows.counts[p]+entries.counts[p]);
            if(joinPair)pairs.append(2*rows.counts[p]);
        }
    }

    /// @brief 图变动时广播一次传输形状。超过单包计数范围的两列仍逐列传输，所有元素完全保留。
    void shareDirectLayout() {
#if defined(SF_SPARSE_LDLT_MPI)
        if(ranks>1) {
            int flags[2]{int(joinEquations),int(joinPair)};
            MPI_Bcast(flags,2,MPI_INT,0,MPI_COMM_WORLD);
            joinEquations=flags[0]!=0;
            joinPair=flags[1]!=0;
        }
#endif
    }

    template<class T>
    void gather(const std::vector<T>& local, std::vector<T>& global, const Layout& layout) const {
#if defined(SF_SPARSE_LDLT_MPI)
        if (ranks > 1) {
            static_assert(std::is_same_v<T,int> || std::is_same_v<T,std::int64_t> || std::is_same_v<T,double>);
            const auto type = std::is_same_v<T,double> ? MPI_DOUBLE :
                (std::is_same_v<T,int> ? MPI_INT : MPI_INT64_T);
            MPI_Gatherv(local.data(), static_cast<int>(local.size()), type, global.data(),
                        layout.counts.data(), layout.offsets.data(), type, 0, MPI_COMM_WORLD);
            return;
        }
#else
        (void)layout;
#endif
        std::copy(local.begin(), local.end(), global.begin());
    }

    /// @brief 收取各持有者自描述的数值段。只在多进程且联合长度通过 int 范围检查时调用。
    /// @param[out] packets 根上按原始段容量分配的工作区。每段只有 packetSizes 给出的前缀有效。
    void gatherEquations(const std::vector<double>& local,std::vector<double>& packets) {
#if defined(SF_SPARSE_LDLT_MPI)
        const int length=static_cast<int>(local.size());
        MPI_Gather(&length,1,MPI_INT,packetSizes.data(),1,MPI_INT,0,MPI_COMM_WORLD);
        MPI_Gatherv(local.data(),length,MPI_DOUBLE,packets.data(),packetSizes.data(),
                    equations.offsets.data(),MPI_DOUBLE,0,MPI_COMM_WORLD);
#else
        (void)local;
        (void)packets;
        throw std::logic_error("A joined equation transfer requires an active MPI distribution.");
#endif
    }

    /// @brief 分配在协调准备期完成。无内部块的进程可接收空片段。
    template<class T>
    void scatter(const std::vector<T>& global,std::vector<T>& local,const Layout& layout) const {
        static_assert(std::is_same_v<T,double> || std::is_same_v<T,int>);
#if defined(SF_SPARSE_LDLT_MPI)
        if(ranks>1) {
            const auto type=std::is_same_v<T,int>?MPI_INT:MPI_DOUBLE;
            MPI_Scatterv(global.data(),layout.counts.data(),layout.offsets.data(),type,
                         local.data(),static_cast<int>(local.size()),type,0,MPI_COMM_WORLD);
            return;
        }
#else
        (void)layout;
#endif
        std::copy(global.begin(),global.end(),local.begin());
    }

    /// @brief 分发已经在根端通过原矩阵残差验收的数值。双列包在本地拆回求解结果的两列。
    /// @param[in] global 原持有者顺序。joinPair 时依次为每行的高低位，否则只含高位。
    /// @param[in,out] local 仅双列包使用，已在协调准备阶段分配两倍本地行数。
    void distribute(const std::vector<double>& global, const std::vector<double>& low,
                    std::vector<double>& local,SolveResult& result) const {
        if(joinPair) {
            scatter(global,local,pairs);
            for(std::size_t i=0;i<result.solution.size();++i) {
                result.solution[i]=local[2*i];
                result.solutionLow[i]=local[2*i+1];
            }
        } else {
            scatter(global,result.solution,rows);
            if(result.roundedResidual)scatter(low,result.solutionLow,rows);
        }
    }
};


} // namespace SF::LinearAlgebra::LDLT
