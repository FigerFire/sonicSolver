#pragma once

/// @file SF_termKernel.h
/// @brief 守恒源项及原始量加速度源项的编译结果。只提供方程贡献。

#include <functional>
#include <vector>
#include <string>
#include <utility>
#include <variant>
#include "core/state/SF_valueTypes.h"
#include "core/system/SF_dataContract.h"

namespace SF {
class Field;
class Residual;

namespace System {
/// @brief WHAT source(expr) 的冻结求值；绑定 STATE reader，不拥有更新或时间循环。
struct FieldSource {
    using Reader=std::function<double(int,int)>;
    std::vector<StateUse> inputs;
    std::vector<std::string> evaluation;
    std::function<Reader(std::vector<Reader>)> bind;
};
struct StageConservativeSource {
    using Reader=std::function<double(int,int)>;
    std::vector<std::string> reads;
    std::function<void(Field&,Residual&,const std::vector<Reader>&)> evaluate;
};
using ConservativeSourceKernel = std::function<void(Field&,Residual&)>;
using PrimitiveMomentumSource = std::function<Vector3(
    const Field&,int,int,int,const Vector3&)>;

/// @brief 动量方程中一个源项的加速度 [m/s²]。全域常量和逐点函数只保留其中一种。
/// @details 常量同时提供给边界动量平衡和内点求值。按点求值的源不推断为常量。
class CompiledAcceleration {
    std::variant<PrimitiveMomentumSource,Vector3> value_;
public:
    CompiledAcceleration()=default;
    CompiledAcceleration(PrimitiveMomentumSource kernel):value_(std::move(kernel)) {}
    explicit CompiledAcceleration(Vector3 uniform):value_(uniform) {}
    const Vector3* uniform() const { return std::get_if<Vector3>(&value_); }
    explicit operator bool() const {
        return uniform() || bool(std::get<PrimitiveMomentumSource>(value_));
    }
    /// @return 本次调用的源项核。一次绑定后，单元循环只按方程权重累加。
    PrimitiveMomentumSource bind() const {
        if(const auto* g=uniform())
            return [value=*g](const Field&,int,int,int,const Vector3&){return value;};
        return std::get<PrimitiveMomentumSource>(value_);
    }
};
}
} // namespace SF
