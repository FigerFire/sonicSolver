#pragma once
/// @file SF_schurLDLT.h
/// @brief Eigen 直接法后端私有的固定图分块。叶块持有内部稀疏因子，根只分解分隔点的 Schur 补。

#include "SF_ldltExchange.h"

namespace SF::LinearAlgebra::LDLT {

/// @brief 一次固定图的行路由、内部块和分隔点工作区，寿命由稀疏直接法会话管理。
class SchurFactorization {
public:
    SchurFactorization();
    ~SchurFactorization();
    /// @brief 所有进程同时进入。汇集好的全局图只在根进程读取，返回后可释放。
    /// @details 固定原行、分隔点和回传布局。合包计数以全体可表示为准，独立报文也须通过位移与范围检查。
    /// @param[in] system 规范持有者的本地行，用于建立到消元块的定长收发。不保存输入引用。
    /// @param[in] keys,lengths,columns 原行稳定身份、行长、按行串接的原列号。仅首次或失效后提交。
    void prepare(const Distribution& dist,const FDM::LinearSolverConfig& config,const SparseSystem& system,
                 const std::vector<std::int64_t>& keys,const std::vector<int>& lengths,
                 const std::vector<std::int64_t>& columns);
    /// @brief 只改变求解工作区。按固定块序形成 Schur 补、回代、按原行残差求精和验收。
    /// @details 刷新时矩阵和首轮凝聚右端同批，非末轮的原行探针和下轮凝聚右端同批。分隔点解回传后才能回代。
    /// @param[in] changed 内部或分隔系数改变。全体必须持有同一判断，未变时只转发右端。
    /// @param[out] result 原持有顺序的高低位解和真实相对残差。调用方已分配结果数组，失败时集体拒绝。
    void solve(const Distribution& dist,const FDM::LinearSolverConfig& config,const SparseSystem& system,
               bool changed,SolveResult& result);
private:
    struct Data;
    std::unique_ptr<Data> data_;
};
} // namespace SF::LinearAlgebra::LDLT
