#pragma once

/// @file SF_serialBackend.h
/// @brief 单进程通信后端。
///
/// @par 接口约定
/// 归约、广播和 owner 复制是不同操作。跨 rank 调用必须就实体布局、根或归约种类达成一致；串行实现保留同一接口。

#include "SF_communicationBackend.h"
#include <stdexcept>

namespace SF::Parallel::Backend {

class SerialBackend final : public CommunicationBackend {
public:
    bool available() const override { return true; }
    bool active() const override { return false; }
    int rank() const override { return 0; }
    int size() const override { return 1; }

    bool allRanksAgree(bool localValue) const override { return localValue; }
    double allReduceMin(double localValue) const override { return localValue; }
    double allReduceMax(double localValue) const override { return localValue; }
    double allReduceSum(double localValue) const override { return localValue; }
    std::int64_t allReduceMin(std::int64_t localValue) const override { return localValue; }
    std::int64_t allReduceMax(std::int64_t localValue) const override { return localValue; }
    void allReduceSum(std::vector<double>&) const override {}
    void allReduceMax(std::vector<double>&) const override {}
    void globalIdentifierUnion(std::vector<std::int64_t>&) const override {}
    void routeEntities(const std::vector<int>& destinations, int components,
                       std::vector<std::int64_t>& ids, std::vector<double>& values) const override {
        if (!validRoute(destinations, components, ids, values))
            throw std::runtime_error("Invalid serial entity destination, ID or record layout.");
    }
    void copyCanonical(
        const std::vector<std::int64_t>&,
        std::vector<double>&,
        const std::vector<unsigned char>&) const override {}
    std::int64_t exclusiveScanSum(std::int64_t) const override { return 0; }
    std::int64_t allReduceSum(std::int64_t localValue) const override {
        return localValue;
    }
    void broadcast(std::vector<double>&, int) const override {}
    void barrier() const override {}
    void exchangeSlices(
        const std::vector<double>&,
        const std::vector<NeighbourSlice>&,
        int, int,
        std::vector<double>&) const override {}
    void exchangeSlices(
        const std::vector<std::int64_t>&,
        const std::vector<NeighbourSlice>&,
        int, int,
        std::vector<std::int64_t>&) const override {}
    void exchangeNeighbours(
        const std::vector<double>&,
        const std::vector<int>&,
        const std::vector<int>&,
        const std::vector<int>&,
        int,
        std::vector<double>&) const override {}
};

} // namespace SF::Parallel::Backend
