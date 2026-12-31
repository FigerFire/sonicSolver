/// @file SF_globalDofSystem.cpp
/// @brief 以 GlobalDofId 装配守恒残差和稀疏线性行。

#include "SF_globalDofSystem.h"

#include <cmath>
#include <stdexcept>
#include <string>

namespace SF::LinearAlgebra {

GlobalDofId GlobalDofId::make(
        GlobalDofSpace space, std::int64_t entity, int component) {
    constexpr std::int64_t entityLimit = (std::int64_t{1} << 56);
    const auto spaceValue = static_cast<std::int64_t>(space);
    if (spaceValue <= 0 || spaceValue > 15
        || entity < 0 || entity >= entityLimit
        || component < 0 || component > 7) {
        throw std::runtime_error(
            "GlobalDofId received an invalid space/entity/component.");
    }
    return GlobalDofId(
        (spaceValue << 59)
        | (static_cast<std::int64_t>(component) << 56)
        | entity);
}

std::size_t GlobalDofRow::add(GlobalDofId column, double value) {
    if (!row_.valid() || !column.valid() || !std::isfinite(value)) {
        throw std::runtime_error(
            "GlobalDof row received an invalid identity/coefficient.");
    }
    for (std::size_t index = 0; index < coefficients_.size(); ++index) {
        if (coefficients_[index].column == column) {
            accumulate(index, value);
            return index;
        }
    }
    coefficients_.push_back({column, value});
    return coefficients_.size() - 1;
}

void GlobalDofRow::clearValues() {
    for (auto& entry : coefficients_) entry.value = 0.0;
}

void GlobalDofRow::accumulate(std::size_t position, double value) {
    auto& entry = coefficients_.at(position);
    const double sum = entry.value + value;
    if (!std::isfinite(sum))
        throw std::runtime_error("GlobalDof row coefficient accumulation is non-finite.");
    entry.value = sum;
}

StaticDistributedNumbering::StaticDistributedNumbering(
        std::int64_t firstRow,
        std::int64_t lastRow,
        std::int64_t globalSize,
        const std::vector<std::pair<GlobalDofId, std::int64_t>>& entries)
    : firstRow_(firstRow), lastRow_(lastRow), globalSize_(globalSize) {
    if (globalSize_ <= 0 || firstRow_ < 0 || lastRow_ < firstRow_
        || lastRow_ >= globalSize_) {
        throw std::runtime_error(
            "Distributed numbering has invalid row bounds.");
    }
    for (const auto& entry : entries) {
        if (!entry.first.valid() || entry.second < 0
            || entry.second >= globalSize_) {
            throw std::runtime_error(
                "Distributed numbering contains an invalid mapping.");
        }
        const auto inserted = rows_.emplace(
            entry.first.value(), entry.second);
        if (!inserted.second && inserted.first->second != entry.second) {
            throw std::runtime_error(
                "One GlobalDof maps to multiple distributed rows.");
        }
    }
}

std::int64_t StaticDistributedNumbering::row(GlobalDofId dof) const {
    const auto found = rows_.find(dof.value());
    if (!dof.valid() || found == rows_.end()) {
        throw std::runtime_error(
            "Distributed numbering does not contain GlobalDof "
            + std::to_string(dof.value()) + ".");
    }
    return found->second;
}

DistributedLinearSystem::DistributedLinearSystem(
        FDM::LinearSolverConfig config,
        const IDistributedNumbering& numbering)
    : numbering_(numbering), session_(std::move(config)) {}

SolveResult DistributedLinearSystem::solve(
        const GlobalDofSystem& equations, MatrixRevision revision) {
    // 只有显式承诺固定图的调用才跨求解保留编号结果。动态装配仍按原寿命释放。
    SparseSystem transient;
    auto& backend = revision ? mapped_ : transient;
    std::exception_ptr mappingError;
    try {
        mapRows(equations,revision,backend);
    } catch (...) {
        // 一个进程的映射错误也要先进入本次后端的共同判定，避免其他进程单独进入通信。
        mappedRevision_.reset();
        mappingError = std::current_exception();
    }
    return session_.solve(backend,revision,mappingError);
}

void DistributedLinearSystem::mapRows(const GlobalDofSystem& equations,
                                      MatrixRevision revision,SparseSystem& backend) {
    const std::int64_t localSize =
        numbering_.lastRow() - numbering_.firstRow() + 1;
    if ((std::int64_t)equations.rows.size() != localSize) {
        throw std::runtime_error(
            "GlobalDof equation count does not match owned row range.");
    }
    const bool mapColumns = !revision || !mappedRevision_;
    const bool changeValues = mapColumns || revision != mappedRevision_;
    if (changeValues) mappedRevision_.reset();
    if (mapColumns) {
        mappedColumnKeys_.clear();
        backend.firstRow = numbering_.firstRow();
        backend.lastRow = numbering_.lastRow();
        backend.globalSize = numbering_.globalSize();
        backend.rows.resize(equations.rows.size());
        backend.rhs.resize(equations.rows.size());
        backend.initialGuess.resize(equations.rows.size());
        backend.blockRoles.resize(equations.rows.size());
        if (session_.needsStableRowKeys()) backend.rowKeys.resize(equations.rows.size());
    } else if (backend.firstRow != numbering_.firstRow() || backend.lastRow != numbering_.lastRow()
               || backend.globalSize != numbering_.globalSize()) {
        throw std::runtime_error("GlobalDof ownership changed without invalidation.");
    }
    std::size_t cursor=0;
    for (size_t local = 0; local < equations.rows.size(); ++local) {
        const GlobalDofRow& source = equations.rows[local];
        backend.rhs[local] = source.rightHandSide();
        backend.initialGuess[local] = source.initialGuess();
        auto& target = backend.rows[local];
        const auto& entries = source.coefficients();
        if (mapColumns) {
            target.globalRow = numbering_.row(source.row());
            if (target.globalRow != backend.firstRow + static_cast<std::int64_t>(local))
                throw std::runtime_error("GlobalDof rows are not ordered by the owned distributed row interval.");
            backend.blockRoles[local] = static_cast<int>(source.row().space());
            if (session_.needsStableRowKeys()) backend.rowKeys[local] = source.row().value();
            target.columns.resize(entries.size());
            target.values.resize(entries.size());
            for (size_t i = 0; i < entries.size(); ++i)
                target.columns[i] = numbering_.row(entries[i].column);
        } else if (target.values.size() != entries.size()) {
            throw std::runtime_error("GlobalDof row changed its fixed column count without invalidation.");
        }
        if (revision && session_.needsStableRowKeys()) {
            if (source.row().value()!=backend.rowKeys[local])
                throw std::runtime_error("GlobalDof row identity changed without invalidation.");
            for(const auto& entry:entries) {
                if(mapColumns)mappedColumnKeys_.push_back(entry.column.value());
                else if(mappedColumnKeys_[cursor++]!=entry.column.value())
                    throw std::runtime_error("GlobalDof column identity or ordering changed without invalidation.");
            }
        }
        if(changeValues)for (size_t i = 0; i < entries.size(); ++i) target.values[i] = entries[i].value;
    }
    mappedRevision_ = revision;
}

void DistributedLinearSystem::invalidateStructure() {
    mappedRevision_.reset();
    session_.invalidateStructure();
}

const ReuseStatistics& DistributedLinearSystem::statistics() const {
    return session_.statistics();
}

} // namespace SF::LinearAlgebra
