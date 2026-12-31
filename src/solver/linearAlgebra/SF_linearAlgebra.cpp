/// @file SF_linearAlgebra.cpp
/// @brief 稀疏系统校验、结构复用会话与后端无关求解入口。

#include "solver/linearAlgebra/SF_linearAlgebra.h"

#include "solver/linearAlgebra/hypre/SF_hypre.h"
#include "backend/eigen/SF_sparseLDLT.h"
#include "backend/SF_reproduciblePCG.h"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace SF::LinearAlgebra {
namespace {

void validateInput(const SparseSystem& system, bool checkMatrix) {
    if (system.globalSize <= 0 || system.firstRow < 0
        || system.lastRow < system.firstRow
        || system.lastRow >= system.globalSize) {
        throw std::runtime_error(
            "Linear sparse system has invalid global/local row bounds.");
    }
    const auto localSize = system.lastRow - system.firstRow + 1;
    if (static_cast<std::int64_t>(system.rows.size()) != localSize
        || static_cast<std::int64_t>(system.rhs.size()) != localSize
        || (!system.initialGuess.empty()
            && static_cast<std::int64_t>(system.initialGuess.size())
                != localSize)) {
        throw std::runtime_error(
            "Linear sparse system local arrays do not match owned rows.");
    }
    for (std::int64_t local = 0; local < localSize; ++local) {
        const SparseRow& row = system.rows[static_cast<size_t>(local)];
        if (row.globalRow != system.firstRow + local
            || row.columns.empty()
            || row.columns.size() != row.values.size()
            || !std::isfinite(system.rhs[static_cast<size_t>(local)])
            || (!system.initialGuess.empty() && !std::isfinite(system.initialGuess[static_cast<size_t>(local)]))) {
            std::ostringstream message;
            message << "Linear sparse system contains an invalid local row: "
                    << "local=" << local << ", globalRow=" << row.globalRow
                    << ", expected=" << system.firstRow + local
                    << ", columns=" << row.columns.size()
                    << ", values=" << row.values.size()
                    << ", rhs="
                    << system.rhs[static_cast<size_t>(local)]
                    << ", guess=" << (system.initialGuess.empty()?0.:system.initialGuess[static_cast<size_t>(local)]) << ".";
            throw std::runtime_error(message.str());
        }
        if (!checkMatrix) continue;
        for (size_t n = 0; n < row.columns.size(); ++n) {
            if (row.columns[n] < 0 || row.columns[n] >= system.globalSize
                || !std::isfinite(row.values[n])) {
                throw std::runtime_error(
                    "Linear sparse system contains an invalid column/value.");
            }
        }
    }
}

} // namespace

void validate(const SparseSystem& system) {
    validateInput(system, true);
}

SolverSession::SolverSession(FDM::LinearSolverConfig config)
    : config_(std::move(config)) {
    FDM::validateLinearSolverConfig(config, "linear solver");
    if (config_.backend == FDM::LinearBackend::EigenSimplicialLDLT)
        direct_ = std::make_unique<SparseLDLTSession>(config_);
    else if (config_.backend == FDM::LinearBackend::Native)
        native_ = std::make_unique<ReproduciblePCG>(config_);
    else if (config_.backend == FDM::LinearBackend::Hypre)
        backend_ = std::make_unique<HypreSolverSession>(config_);
    else
        throw std::runtime_error("Unknown linear backend.");
}

SolverSession::~SolverSession() = default;
SolverSession::SolverSession(SolverSession&&) noexcept = default;
SolverSession& SolverSession::operator=(SolverSession&&) noexcept = default;

SolveResult SolverSession::solve(const SparseSystem& system, MatrixRevision revision,
                                 std::exception_ptr mappingError) {
    // 直接法在内部协调各 rank 的输入校验，避免任一进程单独退出重分发或汇集阶段。
    if (direct_) return direct_->solve(system, revision, mappingError);
    const SparseSystem* prepared = &system;
    if (!mappingError) {
        try {
            prepared = &prepareIterative(system,revision);
        } catch (...) {
            mappingError = std::current_exception();
        }
    }
    if (mappingError) validatedRevision_.reset();
    // 不捕获后端内部的通信异常。只有尚未进入后端的本地准备失败可以参加同一轮就绪判定。
    if (native_) return native_->solve(*prepared,revision,mappingError);
    return backend_->solve(*prepared,revision,mappingError);
}

const SparseSystem& SolverSession::prepareIterative(const SparseSystem& system, MatrixRevision revision) {
    const bool changed = !revision || revision != validatedRevision_;
    validateInput(system, changed);
    if (config_.equilibration == FDM::LinearEquilibration::None) {
        validatedRevision_ = revision;
        return system;
    }
    // 左行缩放必须用同一个 D 处理 A 和每次新到的 b。解变量和初猜不缩放。
    if (!revision || !validatedRevision_) {
        scaled_ = system;
        inverseRowMax_.resize(system.rows.size());
    } else {
        if (scaled_.firstRow != system.firstRow || scaled_.lastRow != system.lastRow
            || scaled_.globalSize != system.globalSize)
            throw std::runtime_error("rowMax matrix distribution changed without invalidation.");
        scaled_.initialGuess = system.initialGuess;
    }
    if (changed) {
        validatedRevision_.reset();
        for (size_t row = 0; row < scaled_.rows.size(); ++row) {
            const auto& values = system.rows[row].values;
            if (values.size() != scaled_.rows[row].values.size())
                throw std::runtime_error("rowMax matrix structure changed without invalidation.");
            double maximum = 0.0;
            for (double value : values) maximum = std::max(maximum, std::abs(value));
            if (maximum == 0.0)
                throw std::runtime_error("rowMax equilibration found an all-zero matrix row.");
            inverseRowMax_[row] = 1.0 / maximum;
            for (size_t col = 0; col < values.size(); ++col)
                scaled_.rows[row].values[col] = values[col] * inverseRowMax_[row];
        }
    }
    for (size_t row = 0; row < system.rhs.size(); ++row)
        scaled_.rhs[row] = system.rhs[row] * inverseRowMax_[row];
    validateInput(scaled_, changed);
    validatedRevision_ = revision;
    return scaled_;
}

void SolverSession::invalidateStructure() {
    if (direct_) { direct_->invalidateStructure(); return; }
    validatedRevision_.reset();
    if (native_) native_->invalidateStructure();
    else backend_->invalidateStructure();
}

const ReuseStatistics& SolverSession::statistics() const {
    if (direct_) return direct_->statistics();
    if (native_) return native_->statistics();
    return backend_->statistics();
}

SolveResult solve(const SparseSystem& system,
                  const FDM::LinearSolverConfig& config) {
    SolverSession session(config);
    return session.solve(system);
}

} // namespace SF::LinearAlgebra
