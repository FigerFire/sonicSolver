/// @file SF_mpiBackend.cpp
/// @brief MPI/HYPRE 的基础设施后端封装实现。

#include "SF_mpiBackend.h"

#include "core/interfaces/SF_log.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#if SF_USE_MPI
#include <mpi.h>
#endif

namespace SF::Parallel::Backend {

MPIBackend::MPIBackend(int& argc, char**& argv, bool requested)
    : requested_(requested) {
#if SF_USE_MPI
    available_ = true;
    if (!requested_) return;
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (!initialized) {
        MPI_Init(&argc, &argv);
        ownsMPI_ = true;
    }
    MPI_Comm_rank(MPI_COMM_WORLD, &rank_);
    MPI_Comm_size(MPI_COMM_WORLD, &size_);
    enabled_ = true;
    setLogOutputEnabled(rank_ == 0);
    SF::broadcast("MPI enabled: ", std::to_string(size_) + " rank(s)");
#else
    (void)argc;
    (void)argv;
    if (requested_) {
        SF::broadcast(
            "MPI warning: ", "MPI requested but this build has no MPI support.");
    }
#endif
}

MPIBackend::~MPIBackend() {
#if SF_USE_MPI
    // A peer may already be inside a halo/HYPRE collective. Unwinding into
    // MPI_Finalize would wait forever; unrecoverable exceptions fail-stop here.
    if (enabled_ && size_>1 && std::uncaught_exceptions()>0) {
        int finalized=0;
        MPI_Finalized(&finalized);
        if (!finalized) MPI_Abort(MPI_COMM_WORLD,1);
    }
    if (ownsMPI_) {
        int finalized = 0;
        MPI_Finalized(&finalized);
        if (!finalized) MPI_Finalize();
    }
#endif
}

bool MPIBackend::allRanksAgree(bool localValue) const {
#if SF_USE_MPI
    if (!enabled_) return localValue;
    int input = localValue ? 1 : 0;
    int output = 0;
    MPI_Allreduce(&input, &output, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    return output != 0;
#else
    return localValue;
#endif
}

double MPIBackend::allReduceMin(double localValue) const {
#if SF_USE_MPI
    if (!enabled_) return localValue;
    double output = localValue;
    MPI_Allreduce(&localValue, &output, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    return output;
#else
    return localValue;
#endif
}

double MPIBackend::allReduceMax(double localValue) const {
#if SF_USE_MPI
    if (!enabled_) return localValue;
    double output = localValue;
    MPI_Allreduce(&localValue, &output, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return output;
#else
    return localValue;
#endif
}

double MPIBackend::allReduceSum(double localValue) const {
#if SF_USE_MPI
    if (!enabled_) return localValue;
    double output = 0.0;
    MPI_Allreduce(&localValue, &output, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    return output;
#else
    return localValue;
#endif
}

std::int64_t MPIBackend::allReduceMin(std::int64_t localValue) const {
#if SF_USE_MPI
    if (!enabled_) return localValue;
    std::int64_t output = localValue;
    MPI_Allreduce(&localValue, &output, 1, MPI_INT64_T, MPI_MIN, MPI_COMM_WORLD);
    return output;
#else
    return localValue;
#endif
}

std::int64_t MPIBackend::allReduceMax(std::int64_t localValue) const {
#if SF_USE_MPI
    if (!enabled_) return localValue;
    std::int64_t output = localValue;
    MPI_Allreduce(&localValue, &output, 1, MPI_INT64_T, MPI_MAX, MPI_COMM_WORLD);
    return output;
#else
    return localValue;
#endif
}

void MPIBackend::allReduceMax(std::vector<double>& values) const {
#if SF_USE_MPI
    if (!enabled_ || values.empty()) return;
    if (values.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::runtime_error("Vector MAX exceeds MPI count range.");
    MPI_Allreduce(MPI_IN_PLACE,values.data(),static_cast<int>(values.size()),MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
#else
    (void)values;
#endif
}

void MPIBackend::allReduceSum(std::vector<double>& values) const {
#if SF_USE_MPI
    if (!enabled_ || values.empty()) return;
    if (values.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::runtime_error("Vector SUM exceeds MPI count range.");
    std::vector<double> result(values.size(), 0.0);
    MPI_Allreduce(values.data(), result.data(), static_cast<int>(values.size()),
                  MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    values.swap(result);
#else
    (void)values;
#endif
}

#if SF_USE_MPI
namespace {
/// @brief 先汇集各分区的记录长度，所有进程同时检查 MPI 的 int 计数及位移范围。
struct GatherLayout {
    std::vector<int> counts,displacements;
    int total=0;
    GatherLayout(std::size_t local,int ranks):counts(ranks),displacements(ranks) {
        const int limit=std::numeric_limits<int>::max();
        const int count=local>static_cast<std::size_t>(limit)?-1:static_cast<int>(local);
        MPI_Allgather(&count,1,MPI_INT,counts.data(),1,MPI_INT,MPI_COMM_WORLD);
        for(int r=0;r<ranks;++r) {
            if(counts[r]<0 || counts[r]>limit-total)
                throw std::runtime_error("Global entity payload exceeds MPI count range.");
            displacements[r]=total;
            total+=counts[r];
        }
    }
};
}
#endif

void MPIBackend::globalIdentifierUnion(std::vector<std::int64_t>& ids) const {
#if SF_USE_MPI
    if(!enabled_ || size_==1)return;
    const GatherLayout layout(ids.size(),size_);
    if(layout.total==0)return;
    std::vector<std::int64_t> all(layout.total);
    MPI_Allgatherv(ids.data(),layout.counts[rank_],MPI_INT64_T,all.data(),layout.counts.data(),
                   layout.displacements.data(),MPI_INT64_T,MPI_COMM_WORLD);
    // 同一连通实体可在多个分区有贡献。这里只对齐整数键，数值贡献随后独立 SUM。
    std::sort(all.begin(),all.end());
    all.erase(std::unique(all.begin(),all.end()),all.end());
    ids.swap(all);
#else
    (void)ids;
#endif
}

void MPIBackend::routeEntities(const std::vector<int>& destinations, int components,
                               std::vector<std::int64_t>& ids, std::vector<double>& values) const {
    bool valid = validRoute(destinations, components, ids, values);
#if SF_USE_MPI
    if (enabled_ && size_ > 1) {
        const int limit = std::numeric_limits<int>::max();
        valid = valid && values.size() <= static_cast<std::size_t>(limit);
        std::vector<int> sendCounts, receiveCounts;
        bool remote = false;
        if (valid) {
            try {
                sendCounts.assign(size_, 0);
                receiveCounts.resize(size_);
                for (int peer : destinations) {
                    ++sendCounts[peer];
                    remote = remote || peer != rank_;
                }
            } catch (const std::exception&) {
                valid = false;
            }
        }
        // 正负宽度同时取最大值，既能检测任一无效输入，也能检测空发送者的宽度不一致。
        const int width = valid ? components : 0;
        int decision[3]{width, -width, remote};
        MPI_Allreduce(MPI_IN_PLACE, decision, 3, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
        if (decision[0] <= 0 || decision[0] != -decision[1])
            throw std::runtime_error("Entity routing needs valid destinations, nonnegative IDs, matching positive widths and send counts within MPI range on every rank.");
        if (decision[2] == 0) return; // 包含全空和全部实体仍由本地持有两种情况。

        MPI_Alltoall(sendCounts.data(), 1, MPI_INT, receiveCounts.data(), 1, MPI_INT, MPI_COMM_WORLD);
        std::vector<int> sendOffsets, receiveOffsets;
        std::vector<std::int64_t> sendIds, receiveIds;
        std::vector<double> sendValues, receiveValues;
        try {
            sendOffsets.resize(size_);
            receiveOffsets.resize(size_);
            int sent = 0, received = 0;
            const int maxRecords = limit / components;
            for (int peer = 0; peer < size_; ++peer) {
                if (receiveCounts[peer] < 0 || receiveCounts[peer] > maxRecords - received) {
                    valid = false;
                    break;
                }
                sendOffsets[peer] = sent;
                receiveOffsets[peer] = received;
                sent += sendCounts[peer];
                received += receiveCounts[peer];
            }
            if (valid) {
                sendIds.resize(ids.size());
                sendValues.resize(values.size());
                receiveIds.resize(received);
                receiveValues.resize(received * components);
                auto next = sendOffsets;
                // 编号和双精度记录用相同的目的下标，保留每个发送进程内原有的记录次序。
                for (std::size_t i = 0; i < ids.size(); ++i) {
                    const int target = next[destinations[i]]++;
                    sendIds[target] = ids[i];
                    std::copy_n(values.data() + i * components, components,
                                sendValues.data() + target * components);
                }
            }
        } catch (const std::exception&) {
            valid = false;
        }
        if (!allRanksAgree(valid))
            throw std::runtime_error("Entity routing exceeds the MPI receive count or record buffer range on at least one rank.");

        MPI_Alltoallv(sendIds.data(), sendCounts.data(), sendOffsets.data(), MPI_INT64_T,
                      receiveIds.data(), receiveCounts.data(), receiveOffsets.data(), MPI_INT64_T, MPI_COMM_WORLD);
        // 两端的总分量数均已通过 int 范围检查。整数身份不转成浮点数。
        for (int peer = 0; peer < size_; ++peer) {
            sendCounts[peer] *= components;
            receiveCounts[peer] *= components;
            sendOffsets[peer] *= components;
            receiveOffsets[peer] *= components;
        }
        MPI_Alltoallv(sendValues.data(), sendCounts.data(), sendOffsets.data(), MPI_DOUBLE,
                      receiveValues.data(), receiveCounts.data(), receiveOffsets.data(), MPI_DOUBLE, MPI_COMM_WORLD);
        ids.swap(receiveIds);
        values.swap(receiveValues);
        return;
    }
#endif
    if (!valid) throw std::runtime_error("Invalid local entity destination, ID or record layout.");
}

void MPIBackend::copyCanonical(
        const std::vector<std::int64_t>& entityIds,
        std::vector<double>& values,
        const std::vector<unsigned char>& ownerMask) const {
#if SF_USE_MPI
    if (!enabled_) return;
    const bool matchingLengths = entityIds.size() == values.size()
        && entityIds.size() == ownerMask.size();
    int globallyValid = matchingLengths ? 1 : 0;
    MPI_Allreduce(
        MPI_IN_PLACE, &globallyValid, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if (globallyValid == 0) {
        throw std::runtime_error(
            "MPI canonical copy received mismatched id/value/owner lengths.");
    }
    std::unordered_set<std::int64_t> localIds;
    localIds.reserve(entityIds.size());
    std::vector<std::int64_t> sendIds;
    std::vector<double> sendValues;
    sendIds.reserve(entityIds.size() / static_cast<std::size_t>(size_) + 1);
    sendValues.reserve(sendIds.capacity());
    bool locallyValid = true;
    for (std::size_t n = 0; n < entityIds.size(); ++n) {
        const std::int64_t id = entityIds[n];
        const bool valid = id >= 0 && localIds.insert(id).second
            && std::isfinite(values[n]) && ownerMask[n] <= 1
            && (ownerMask[n] != 0 || values[n] == 0.0);
        locallyValid = locallyValid && valid;
    }
    globallyValid = locallyValid ? 1 : 0;
    MPI_Allreduce(
        MPI_IN_PLACE, &globallyValid, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if (globallyValid == 0) {
        throw std::runtime_error(
            "MPI canonical copy received invalid or duplicate owner data.");
    }
    for (std::size_t n = 0; n < entityIds.size(); ++n) {
        if (ownerMask[n] != 0) {
            sendIds.push_back(entityIds[n]);
            sendValues.push_back(values[n]);
        }
    }
    const GatherLayout layout(sendIds.size(),size_);
    const auto& counts=layout.counts;
    const auto& displacements=layout.displacements;
    const int localCount=counts[rank_], total=layout.total;
    std::vector<std::int64_t> allIds(static_cast<std::size_t>(total));
    std::vector<double> allValues(static_cast<std::size_t>(total));
    MPI_Allgatherv(sendIds.data(), localCount, MPI_INT64_T,
                   allIds.data(), counts.data(), displacements.data(),
                   MPI_INT64_T, MPI_COMM_WORLD);
    MPI_Allgatherv(sendValues.data(), localCount, MPI_DOUBLE,
                   allValues.data(), counts.data(), displacements.data(),
                   MPI_DOUBLE, MPI_COMM_WORLD);
    std::unordered_map<std::int64_t, double> received;
    received.reserve(allIds.size());
    for (std::size_t n = 0; n < allIds.size(); ++n) {
        const auto inserted = received.emplace(allIds[n], allValues[n]);
        if (!inserted.second) {
            throw std::runtime_error(
                "MPI canonical copy received duplicate owner entities.");
        }
    }
    bool complete = true;
    for (std::size_t n = 0; n < entityIds.size(); ++n) {
        const auto found = received.find(entityIds[n]);
        complete = complete && found != received.end()
            && std::isfinite(found->second);
    }
    globallyValid = complete ? 1 : 0;
    MPI_Allreduce(
        MPI_IN_PLACE, &globallyValid, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
    if (globallyValid == 0) {
        throw std::runtime_error("MPI canonical copy is missing an owner value.");
    }
    for (std::size_t n = 0; n < entityIds.size(); ++n) {
        values[n] = received.at(entityIds[n]);
    }
#else
    (void)entityIds;
    (void)values;
    (void)ownerMask;
#endif
}

std::int64_t MPIBackend::exclusiveScanSum(std::int64_t localValue) const {
#if SF_USE_MPI
    if (!enabled_) return 0;
    std::int64_t offset = 0;
    MPI_Exscan(
        &localValue, &offset, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    return rank_ == 0 ? 0 : offset;
#else
    (void)localValue;
    return 0;
#endif
}

std::int64_t MPIBackend::allReduceSum(std::int64_t localValue) const {
#if SF_USE_MPI
    if (!enabled_) return localValue;
    std::int64_t output = 0;
    MPI_Allreduce(
        &localValue, &output, 1, MPI_INT64_T, MPI_SUM, MPI_COMM_WORLD);
    return output;
#else
    return localValue;
#endif
}

void MPIBackend::broadcast(std::vector<double>& values, int root) const {
#if SF_USE_MPI
    if (!enabled_) return;
    MPI_Bcast(
        values.data(), static_cast<int>(values.size()), MPI_DOUBLE,
        root, MPI_COMM_WORLD);
#else
    (void)values;
    (void)root;
#endif
}

void MPIBackend::barrier() const {
#if SF_USE_MPI
    if (enabled_) MPI_Barrier(MPI_COMM_WORLD);
#endif
}

namespace {
template<class T>
void exchangeNeighbourSlices(
        const MPIBackend& backend,
        const std::vector<T>& send,
        const std::vector<NeighbourSlice>& slices,
        int components, int tag,
        std::vector<T>& received) {
#if SF_USE_MPI
    if (!backend.active()) return;
    static_assert(std::is_same_v<T,double> || std::is_same_v<T,std::int64_t>);
    const auto datatype = std::is_same_v<T,double> ? MPI_DOUBLE : MPI_INT64_T;
    const auto maxCount = static_cast<std::size_t>(std::numeric_limits<int>::max());
    if (components <= 0 || slices.size() > maxCount / 2 || &send == &received) {
        throw std::runtime_error("Invalid neighbour record layout.");
    }
    const auto width = static_cast<std::size_t>(components);
    std::size_t sent = 0, taken = 0;
    int previous = -1;
    // 在投递首个请求前完成边界核验，避免半途异常遗留引用调用方缓冲的请求。
    for (const auto& slice : slices) {
        if (slice.rank <= previous || slice.rank >= backend.size() || slice.rank == backend.rank()
            || slice.sendOffset != sent || slice.receiveOffset != taken
            || slice.sendCount > maxCount / width || slice.receiveCount > maxCount / width
            || slice.sendCount > send.size() / width - sent
            || slice.receiveCount > received.size() / width - taken) {
            throw std::runtime_error("Neighbour slice differs from its static buffer layout.");
        }
        previous = slice.rank;
        sent += slice.sendCount;
        taken += slice.receiveCount;
    }
    if (sent * width != send.size() || taken * width != received.size()) {
        throw std::runtime_error("Neighbour slices must cover both buffers exactly.");
    }
    std::vector<MPI_Request> requests;
    requests.reserve(2 * slices.size());
    for (const auto& slice : slices) {
        if (slice.receiveCount == 0) continue;
        requests.push_back(MPI_REQUEST_NULL);
        MPI_Irecv(received.data() + width * slice.receiveOffset,
                  static_cast<int>(width * slice.receiveCount), datatype,
                  slice.rank, tag, MPI_COMM_WORLD, &requests.back());
    }
    for (const auto& slice : slices) {
        if (slice.sendCount == 0) continue;
        requests.push_back(MPI_REQUEST_NULL);
        MPI_Isend(send.data() + width * slice.sendOffset,
                  static_cast<int>(width * slice.sendCount), datatype,
                  slice.rank, tag, MPI_COMM_WORLD, &requests.back());
    }
    if (!requests.empty()) {
        MPI_Waitall(static_cast<int>(requests.size()), requests.data(), MPI_STATUSES_IGNORE);
    }
#else
    (void)backend;
    (void)send;
    (void)slices;
    (void)components;
    (void)tag;
    (void)received;
#endif
}

} // namespace

void MPIBackend::exchangeSlices(
        const std::vector<double>& send,
        const std::vector<NeighbourSlice>& slices,
        int components, int tag,
        std::vector<double>& received) const {
    exchangeNeighbourSlices(*this, send, slices, components, tag, received);
}

void MPIBackend::exchangeSlices(
        const std::vector<std::int64_t>& send,
        const std::vector<NeighbourSlice>& slices,
        int components, int tag,
        std::vector<std::int64_t>& received) const {
    exchangeNeighbourSlices(*this, send, slices, components, tag, received);
}

void MPIBackend::exchangeNeighbours(
        const std::vector<double>& send,
        const std::vector<int>& counts,
        const std::vector<int>& displacements,
        const std::vector<int>& neighbours,
        int tag,
        std::vector<double>& received) const {
#if SF_USE_MPI
    if (!enabled_) return;
    if (rank_ < 0 || rank_ >= static_cast<int>(counts.size())
        || counts.size() != displacements.size()
        || counts[static_cast<size_t>(rank_)] != static_cast<int>(send.size())) {
        throw std::runtime_error(
            "Neighbour payload layout differs from the local static plan.");
    }
    std::vector<MPI_Request> requests;
    requests.reserve(neighbours.size() * 2);
    for (int neighbour : neighbours) {
        requests.push_back(MPI_REQUEST_NULL);
        MPI_Irecv(
            received.data() + displacements[static_cast<size_t>(neighbour)],
            counts[static_cast<size_t>(neighbour)], MPI_DOUBLE, neighbour, tag,
            MPI_COMM_WORLD, &requests.back());
    }
    for (int neighbour : neighbours) {
        requests.push_back(MPI_REQUEST_NULL);
        MPI_Isend(
            send.data(), static_cast<int>(send.size()), MPI_DOUBLE,
            neighbour, tag, MPI_COMM_WORLD, &requests.back());
    }
    if (!requests.empty()) {
        MPI_Waitall(
            static_cast<int>(requests.size()), requests.data(),
            MPI_STATUSES_IGNORE);
    }
#else
    (void)send;
    (void)counts;
    (void)displacements;
    (void)neighbours;
    (void)tag;
    (void)received;
#endif
}

} // namespace SF::Parallel::Backend
