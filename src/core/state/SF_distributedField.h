#pragma once

/// @file SF_distributedField.h
/// @brief 分布式状态的非拥有字段视图和统一交换语义。
///
/// @par 接口约定
/// 修改数组后需要通知其版本变化。同步标记记录交换状态，不能用标记本身替代数据传输。

#include "core/field/SF_field.h"
#include "SF_scalarField.h"
#include "SF_stateLayout.h"

#include <cstddef>
#include <functional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace SF::State {

/// @brief 字段在 patch 接口上的交换语义。
enum class ExchangeKind {
    State,              ///< 普通状态：填充 halo，并统一共享网格点。
    Identifier,         ///< 离散编号：只复制 donor，不进行数值平均。
    CanonicalFaceFlux,  ///< owner 产生的唯一面通量。
    CanonicalFaceCoefficient, ///< 面两端交换时不变的标量系数，复制时不乘方向符号。
    None,               ///< 本地派生量，不参与分布式交换。
    BoxState            ///< 单源同向 xyz 结构切分的单元工作数组。按请求深度 COPY 共享点及域内面、棱、角外层。
};

/// @brief 每个分量的连续存储区间。通信计划始终使用含 halo 的三维格号，布局仅在读写时换算。
struct WorkspaceLayout {
    int stride; ///< 每列元素数。全块为 MX*MY*MZ，单层仍含 x、y 两方向外层。
    int planeOffset = -1; ///< 单层首格的三维绝对编号。-1 标识全块，即使单层首格恰为 0 也可区分。

    /// @param[in] xyPlane 不含 halo 的真实层号，-1 表示整块。要求网格尺寸与 int 格号一致。
    explicit WorkspaceLayout(const Field& geometry, int xyPlane = -1) : stride(geometry.TotalSize()) {
        if (stride <= 0)
            throw std::runtime_error("Distributed workspace needs a non-empty grid.");
        if (xyPlane == -1) return;
        const int mx = geometry.MX(), my = geometry.MY(), mz = geometry.MZ(), g = geometry.NG();
        // 先用除法确认乘积在原格号范围内，再构造步距和首格，避免错误几何的有符号溢出。
        if (g < 0 || mx <= 0 || my <= 0 || mz <= 0 || g > (mx-1)/2 || g > (my-1)/2 || g > (mz-1)/2
            || xyPlane < 0 || xyPlane >= geometry.NZ() || mx > stride/my
            || stride % mz != 0 || mx*my != stride/mz)
            throw std::runtime_error("Single-plane workspace needs valid grid dimensions and a real xyPlane.");
        stride = mx*my;
        planeOffset = geometry.getIdx(0,0,g+xyPlane);
    }
    bool singlePlane() const { return planeOffset >= 0; }
    int firstCell() const { return singlePlane() ? planeOffset : 0; }
    bool contains(int cell) const { return cell >= firstCell() && cell - firstCell() < stride; }
};

/// @brief 借用按分量连续存放的工作数组。回调接收三维绝对格号，不发布版本或触发闭合。
struct WorkspaceAccess {
    std::vector<double>* values;
    WorkspaceLayout layout;

    /// @brief 整批传输前核对数组。不能把不同层或错误分量数解释为另一种布局。
    bool hasSize(int components) const {
        return values && components > 0 && layout.stride > 0
            && static_cast<std::size_t>(components) <= values->max_size()/layout.stride
            && values->size() == static_cast<std::size_t>(components)*layout.stride;
    }
    std::size_t slot(int cell, int component) const {
        if (!values || !layout.contains(cell) || component < 0
            || static_cast<std::size_t>(component) >= values->size()/layout.stride)
            throw std::out_of_range("Distributed workspace access outside its stored cells or components.");
        return static_cast<std::size_t>(component)*layout.stride + (cell-layout.firstCell());
    }
    double operator()(int cell, int component) const {
        return values->at(slot(cell,component));
    }
    void operator()(int cell, int component, double value) const {
        values->at(slot(cell,component)) = value;
    }
};

/// @brief 任意 cell/face 状态的非拥有、可读写分布式视图。
///
/// 数据的所有权始终留在 Field、ScalarField 或算法 workspace 中。并行层只消费
/// 此视图，不需要知道字段属于 Level Set、湍流还是某个多相模型。
struct DistributedFieldView {
    std::string name;
    int blockId = -1;
    Field* geometry = nullptr;
    FieldLocation location = FieldLocation::Cell;
    ExchangeKind exchange = ExchangeKind::State;
    int components = 1;
    // 过渡字段：表示存储可提供的最大 halo capacity，不是某个格式的需求。
    // 新算子的实际深度只写在 Execution::OperatorContract::ReadHalo 中。
    int haloDepth = 0;
    HaloSyncStage stages = HaloSyncStage::None;
    std::function<double(int, int)> read;
    std::function<void(int, int, double)> write;
    /// @brief 只检查可读性/发布，不运行刷新、数值计算或通信。
    std::function<void()> requireReadable;
    /// @brief 为此实际版本执行已选串行边界闭合；不计算物化关系，不代表 MPI halo。
    std::function<void(double)> prepareSpatial;
    /// @brief 数值 owner 提供该视图的写入/发布代次，不从物理字段代次猜测。
    std::function<unsigned long long()> revision;
    /// @brief 临时 BoxState 请求的各轴外层数。默认 0 沿用完整通信计划，正数须在计划与容量内。
    /// @details 整块按 xyz 扩展，指定真实平面时只扩展 xy，要求 z 不切分。各进程、同批次的请求须一致。
    ///          只声明此次传输范围，不改变存储容量或登记场的可读深度。
    int boxDepth = 0;
    /// @brief 临时规范面 COPY 的逻辑轴。-1 为全部，0/1/2 只发布该轴，其他槽位版本不变。
    /// @details 单轴只用于各分区面方向轴编号一致、每进程一块的网格。全体参与者按同序选择同一个轴。
    int faceAxis = -1;
    /// @brief 临时 COPY 的真实 xy 层号，不含外层。-1 沿用全层，非负数只写回该层的格或 x、y 面。
    /// @details 指定单层时 z 不切分且同向，各进程和同批字段须同层。整块 BoxState 允许同向 z 切分。
    ///          未选槽的旧值不属于本次发布。
    int xyPlane = -1;
    /// @brief 单元 BoxState 仅同步真实区域内的共享副本，包括多块交角，不写 halo。要求 boxDepth 为 0。
    /// @details 各进程及同批视图须一致。该请求不能登记为持久场，未选槽的旧值不属于本次发布。
    bool sharedOnly = false;

    /// @brief 仅当现有读写均为同一工作数组的直接访问器时，允许只写发生 COPY 的槽。
    /// @return 视图持有的访问器，借用至读写回调替换或视图销毁。自定义读写返回空指针。
    const WorkspaceAccess* workspaceAccess() const {
        const auto* from = read.target<WorkspaceAccess>();
        const auto* to = write.target<WorkspaceAccess>();
        const bool plane = (from && from->layout.singlePlane()) || (to && to->layout.singlePlane());
        if (!from || !to || from->values != to->values || from->layout.stride != to->layout.stride
            || from->layout.planeOffset != to->layout.planeOffset) {
            if (plane)
                throw std::runtime_error("Single-plane workspace '" + name + "' needs matching read and write storage.");
            return nullptr;
        }
        if (!geometry || !from->hasSize(components))
            throw std::runtime_error("Distributed workspace '" + name + "' changed its storage size.");
        // 全块数组也可以只发布指定层。只有单层布局才依赖此次请求的层号。
        const WorkspaceLayout required(*geometry, plane ? xyPlane : -1);
        if (from->layout.stride != required.stride || from->layout.planeOffset != required.planeOffset)
            throw std::runtime_error("Distributed workspace '" + name + "' changed its storage layout or xyPlane.");
        return from;
    }

    /// @brief 检查视图尺寸和访问器是否完整。
    void validate() const {
        if (name.empty() || !geometry || components <= 0
            || haloDepth < 0 || !read || !write) {
            throw std::runtime_error(
                "DistributedFieldView '" + name
                + "' has an incomplete storage contract.");
        }
        if (haloDepth > geometry->NG()) {
            throw std::runtime_error(
                "DistributedFieldView '" + name
                + "' requests halo depth larger than the allocated Field halo.");
        }
        if (sharedOnly && (location != FieldLocation::Cell || exchange != ExchangeKind::BoxState || boxDepth != 0))
            throw std::runtime_error("DistributedFieldView '" + name + "' needs a cell BoxState without halo layers for sharedOnly.");
        if (boxDepth < 0 || boxDepth > haloDepth || (boxDepth && exchange != ExchangeKind::BoxState))
            throw std::runtime_error("DistributedFieldView '" + name + "' has an invalid BoxState depth.");
        if (faceAxis < -1 || faceAxis > 2 ||
            (faceAxis >= 0 && (location != FieldLocation::Face || components != 3 ||
             (exchange != ExchangeKind::CanonicalFaceFlux && exchange != ExchangeKind::CanonicalFaceCoefficient))))
            throw std::runtime_error("DistributedFieldView '" + name + "' has an invalid canonical face axis.");
        if (xyPlane != -1) {
            const bool box = location == FieldLocation::Cell && exchange == ExchangeKind::BoxState;
            const bool face = location == FieldLocation::Face && components == 3 && faceAxis != 2 &&
                (exchange == ExchangeKind::CanonicalFaceFlux || exchange == ExchangeKind::CanonicalFaceCoefficient);
            if (xyPlane < 0 || xyPlane >= geometry->NZ() || (!box && !face))
                throw std::runtime_error("DistributedFieldView '" + name +
                    "' needs an interior xyPlane and a BoxState or in-plane canonical face COPY.");
        }
        // 清除 xyPlane 也不能把单层临时存储登记成全块，或借此进入普通状态协议。
        const auto* from = read.target<WorkspaceAccess>();
        const auto* to = write.target<WorkspaceAccess>();
        if ((from && from->layout.singlePlane()) || (to && to->layout.singlePlane())) workspaceAccess();
    }
};

/// @brief 为主守恒 Field 创建多分量视图。
inline DistributedFieldView conservativeView(
        std::string name, int blockId, Field& field,
        int haloDepth, HaloSyncStage stages) {
    DistributedFieldView view;
    view.name = std::move(name);
    view.blockId = blockId;
    view.geometry = &field;
    view.components = field.NVar();
    view.haloDepth = haloDepth;
    view.stages = stages;
    view.read = [&field](int cell, int component) {
        int i = 0, j = 0, k = 0;
        field.getIJK(cell, i, j, k);
        return field(i, j, k, component);
    };
    view.write = [&field](int cell, int component, double value) {
        int i = 0, j = 0, k = 0;
        field.getIJK(cell, i, j, k);
        field(i, j, k, component) = value;
    };
    return view;
}

/// @brief 注册主守恒存储，不在注册点写入任何格式相关 halo 深度或 stage。
inline DistributedFieldView conservativeView(
        std::string name, int blockId, Field& field) {
    return conservativeView(
        std::move(name), blockId, field,
        field.NG(), HaloSyncStage::None);
}

/// @brief 为 ScalarField 创建单分量视图。
inline DistributedFieldView scalarView(
        std::string name, int blockId, Field& geometry,
        ScalarField& field, int haloDepth, HaloSyncStage stages,
        ExchangeKind exchange = ExchangeKind::State) {
    if (!field.isCompatibleWith(geometry)) {
        throw std::runtime_error(
            "Distributed scalar '" + name + "' does not match its geometry.");
    }
    DistributedFieldView view;
    view.name = std::move(name);
    view.blockId = blockId;
    view.geometry = &geometry;
    view.exchange = exchange;
    view.haloDepth = haloDepth;
    view.stages = stages;
    view.read = [&field](int cell, int) { return field.values().at((size_t)cell); };
    view.write = [&field](int cell, int, double value) {
        field.values().at((size_t)cell) = value;
    };
    return view;
}

/// @brief 注册标量存储；halo capacity 来自网格，实际需求由 operator contract 给出。
inline DistributedFieldView scalarView(
        std::string name, int blockId, Field& geometry,
        ScalarField& field,
        ExchangeKind exchange = ExchangeKind::State) {
    return scalarView(
        std::move(name), blockId, geometry, field,
        geometry.NG(), HaloSyncStage::None, exchange);
}

namespace detail {
inline DistributedFieldView makeWorkspaceView(
        std::string name, int blockId, Field& geometry,
        std::vector<double>& values, int components,
        int haloDepth, HaloSyncStage stages,
        ExchangeKind exchange, FieldLocation location, int xyPlane) {
    const WorkspaceAccess access{&values, WorkspaceLayout(geometry, xyPlane)};
    if (!access.hasSize(components))
        throw std::runtime_error("Distributed workspace '" + name + "' has an invalid size.");
    DistributedFieldView view;
    view.name = std::move(name);
    view.blockId = blockId;
    view.geometry = &geometry;
    view.location = location;
    view.exchange = exchange;
    view.components = components;
    view.haloDepth = haloDepth;
    view.stages = stages;
    view.xyPlane = xyPlane;
    view.read = access;
    view.write = access;
    return view;
}
} // namespace detail

/// @brief 为按 component-major 存储的全块算法数组创建视图。可以选择只发布某层，数组仍覆盖全块。
inline DistributedFieldView workspaceView(
        std::string name, int blockId, Field& geometry,
        std::vector<double>& values, int components,
        int haloDepth, HaloSyncStage stages,
        ExchangeKind exchange = ExchangeKind::State,
        FieldLocation location = FieldLocation::Cell) {
    return detail::makeWorkspaceView(std::move(name),blockId,geometry,values,components,
                                     haloDepth,stages,exchange,location,-1);
}

/// @brief 注册算法工作区存储；只记录可用容量，不声明任何格式或同步 stage。
inline DistributedFieldView workspaceView(
        std::string name, int blockId, Field& geometry,
        std::vector<double>& values, int components,
        ExchangeKind exchange = ExchangeKind::State,
        FieldLocation location = FieldLocation::Cell) {
    return workspaceView(
        std::move(name), blockId, geometry, values, components,
        geometry.NG(), HaloSyncStage::None, exchange, location);
}

/// @brief 借用一个真实 xy 层的临时工作数组。只供本次 BoxState 或规范面 COPY，不得登记为持久场。
/// @param[in] geometry 原三维网格，通信期间保持不变。读写回调仍接收含 halo 的绝对格号。
/// @param[in,out] values 每分量 MX*MY 个元素，层内下标 i+MX*j。调用方持有，使用期间禁止改变尺寸。
/// @param[in] components 格心分量数为正。面数组保留三个方向槽，只发布 x、y 面或其中一个方向。
/// @param[in] xyPlane 不含 halo 的真实层号，默认 0 对应 k=NG。所有进程和同批字段须选择同一层。
/// @return 可修改 boxDepth、sharedOnly 或 faceAxis 的短期视图。选层与存储绑定，不能在视图上改层。
inline DistributedFieldView xyWorkspaceView(
        std::string name, int blockId, Field& geometry,
        std::vector<double>& values, int components,
        ExchangeKind exchange = ExchangeKind::BoxState,
        FieldLocation location = FieldLocation::Cell, int xyPlane = 0) {
    if (xyPlane < 0)
        throw std::runtime_error("Single-plane workspace '" + name + "' requires an interior xyPlane.");
    auto view = detail::makeWorkspaceView(std::move(name),blockId,geometry,values,components,
                                          geometry.NG(),HaloSyncStage::None,exchange,location,xyPlane);
    view.validate();
    return view;
}

/// @brief 把若干独立 ScalarField 组合为一个多分量 cell field。
inline DistributedFieldView scalarComponentsView(
        std::string name, int blockId, Field& geometry,
        std::vector<ScalarField*> components,
        int haloDepth, HaloSyncStage stages,
        ExchangeKind exchange = ExchangeKind::State) {
    if (components.empty()) {
        throw std::runtime_error(
            "Distributed component field '" + name + "' is empty.");
    }
    for (const auto* component : components) {
        if (!component || !component->isCompatibleWith(geometry)) {
            throw std::runtime_error(
                "Distributed component field '" + name
                + "' does not match its geometry.");
        }
    }
    DistributedFieldView view;
    view.name = std::move(name);
    view.blockId = blockId;
    view.geometry = &geometry;
    view.exchange = exchange;
    view.components = (int)components.size();
    view.haloDepth = haloDepth;
    view.stages = stages;
    view.read = [components](int cell, int component) {
        return components.at((size_t)component)->values().at((size_t)cell);
    };
    view.write = [components](int cell, int component, double value) {
        components.at((size_t)component)->values().at((size_t)cell) = value;
    };
    return view;
}

/// @brief 一个状态包拥有的全部分布式字段注册表。
class DistributedFieldRegistry {
public:
    /// @brief 登记持久视图。单次交换的深度、面方向和层号不能成为登记场的长期就绪契约。
    void add(DistributedFieldView view) {
        if (view.xyPlane != -1)
            throw std::runtime_error("Distributed field '" + view.name + "' cannot register a transient xyPlane.");
        if (view.faceAxis != -1)
            throw std::runtime_error("Distributed field '" + view.name + "' cannot register a transient faceAxis.");
        if (view.boxDepth != 0 || view.sharedOnly)
            throw std::runtime_error("Distributed field '" + view.name
                + "' cannot register a transient BoxState extent. Declare registered halo reads in the operator contract.");
        view.validate();
        for (const auto& item : fields_) {
            if (item.view.name == view.name
                && item.view.blockId == view.blockId) {
                throw std::runtime_error(
                    "Distributed field '" + view.name
                    + "' is already registered for block "
                    + std::to_string(view.blockId) + ".");
            }
        }
        fields_.push_back({std::move(view), 1, 0, 0});
    }

    void clear() { fields_.clear(); }
    bool empty() const { return fields_.empty(); }
    size_t size() const { return fields_.size(); }

    /// @brief 使指定字段或块的 owner 代次前进，从而失效旧的 halo 记录。
    void markModified(const std::string& name,int block=-1) {
        bool found = false;
        for (auto& item : fields_) {
            if (item.view.name == name && (block<0 || item.view.blockId==block)) {
                ++item.generation;
                item.availableDepth = 0;
                found = true;
            }
        }
        if (!found) {
            throw std::runtime_error(
                "Cannot mark unregistered distributed field '" + name + "'.");
        }
    }

    /// @brief 读取现有版本用于物化视图失效核验；不增加时钟或触发通信。
    const unsigned long long& generation(const std::string& name,int block) const {
        for (const auto& item:fields_) if (item.view.name==name && item.view.blockId==block)
            return item.generation;
        throw std::runtime_error("Missing revision backing for STATE view: "+name+" block="+std::to_string(block));
    }

    std::vector<DistributedFieldView*> select(
            const std::string& name, HaloSyncStage stage,
            int requiredDepth = 0) {
        std::vector<DistributedFieldView*> selected;
        for (auto& item : fields_) {
            if (item.view.name != name) continue;
            if (stage != HaloSyncStage::None
                && !contains(item.view.stages, stage)) continue;
            if (requiredDepth > item.view.haloDepth) {
                throw std::runtime_error(
                    "Distributed field '" + name
                    + "' cannot provide the requested halo depth "
                    + std::to_string(requiredDepth) + ".");
            }
            selected.push_back(&item.view);
        }
        return selected;
    }

    std::vector<std::string> names(HaloSyncStage stage) const {
        std::vector<std::string> result;
        for (const auto& item : fields_) {
            if (!contains(item.view.stages, stage)) continue;
            bool duplicate = false;
            for (const auto& name : result) duplicate |= name == item.view.name;
            if (!duplicate) result.push_back(item.view.name);
        }
        return result;
    }

    /// @brief 比较请求深度及已同步代次，返回邻域是否仍需交换。
    bool needsExchange(const std::string& name, int depth) const {
        bool found = false;
        for (const auto& item : fields_) {
            if (item.view.name != name) continue;
            found = true;
            if (item.synchronizedGeneration != item.generation
                || item.availableDepth < depth) return true;
        }
        if (!found) {
            throw std::runtime_error(
                "Requested halo for unregistered distributed field '"
                + name + "'.");
        }
        return false;
    }

    /// @brief 只读诊断：输出现有 generation、同步 generation 与可用深度，不推进版本。
    void writeDiagnosticVersions(std::ostream& output, const std::string& prefix) const {
        for (const auto& item : fields_)
            output << prefix << ',' << item.view.name << ',' << item.view.blockId << ','
                   << item.generation << ',' << item.synchronizedGeneration << ','
                   << item.availableDepth << '\n';
    }

    /// @brief 记录已完成交换的深度和代次。调用者必须先完成真实的数据交换。
    /// @param[in] stage 按阶段发布时只标记本次参与的块。显式读取同名全组时取 None。
    void markSynchronized(const std::string& name, int depth,HaloSyncStage stage=HaloSyncStage::None) {
        for (auto& item : fields_) {
            if (item.view.name != name || (stage!=HaloSyncStage::None && !contains(item.view.stages,stage))) continue;
            item.synchronizedGeneration = item.generation;
            if (depth > item.availableDepth) item.availableDepth = depth;
        }
    }

private:
    struct Entry {
        DistributedFieldView view;
        unsigned long long generation = 1;
        unsigned long long synchronizedGeneration = 0;
        int availableDepth = 0;
    };
    std::vector<Entry> fields_;
};

} // namespace SF::State
