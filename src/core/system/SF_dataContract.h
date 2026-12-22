/// @file
/// @brief 声明状态读取版本、写入影响、数值能力及调用位置约束。
///
/// @par 接口约定
/// 状态符号、读取版本和目标视图分别描述“读什么”和“读哪份”。声明依赖或绑定输入时不刷新数据，实际可读性由发布过程决定。

#pragma once
#include <cstdint>
#include <optional>
#include <string>
#include <vector>
namespace SF::System {
// A version is an algorithm input, not an instruction to refresh a value.
enum class StateVersion { Current, Stage, OldTime, Frozen, Lagged };
enum class StateEvaluation { Direct, Lazy, Materialized };
/// @brief 存储用途与时间版本正交；工作量、修正量不重新定义数学符号。
enum class TargetKind { Physical, Working, Correction, Workspace };
struct StateUse {
    std::string symbol;
    StateVersion version=StateVersion::Current;
    bool halo=false;
    std::string snapshot;
    bool perIteration=false;
    TargetKind kind=TargetKind::Physical;
    bool operator==(const StateUse& other) const {
        return symbol==other.symbol && version==other.version && kind==other.kind
            && halo==other.halo && snapshot==other.snapshot && perIteration==other.perIteration;
    }
};
struct StateEffect {
    std::string symbol;
    bool publish=false;
    bool halo=false;
    bool invalidatesLazy=true;
    /// @brief Current 消费需本次关系发布后输入仍有效。
    bool tracksInputs=false;
};
/// @brief 能力必须服务于同一方程、流体端口和边界；空绑定仅表示全局能力。
struct CapabilityBinding {
    std::string name;
    std::string equation;
    std::string fluidPort;
    std::string boundary;
};
struct CapabilityRequirement {
    std::string when;
    std::string required;
    std::string reason;
    std::string equation;
    std::string fluidPort;
    std::string boundary;
};
// Edges validate a recipe's chosen order. They never select a coupling algorithm.
struct PlacementRequirement {
    std::string scope;
    std::string occurrence;
    std::vector<std::string> after;
    std::vector<std::string> before;
    /// Tie-break only independent, ready contributions within this scope.
    std::optional<std::int16_t> priority;
};
inline const char* toString(StateVersion version) {
    switch(version) {
    case StateVersion::Current:return "current";
    case StateVersion::Stage:return "stage";
    case StateVersion::OldTime:return "old-time";
    case StateVersion::Frozen:return "frozen";
    case StateVersion::Lagged:return "lagged";
    }
    return "unknown";
}
}
