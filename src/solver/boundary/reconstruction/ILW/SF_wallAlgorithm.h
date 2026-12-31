#pragma once
/// @file SF_wallAlgorithm.h
/// @brief 黏性相容算法的一次局部求值。规则外壁和分侧 Ghost 使用同一配方与投影操作。

#include "SF_wallPolynomial.h"
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace SF::Boundary::ILW {

/// @brief 当前边界准备期间复用的取样与目标缓冲。各行只读已就绪的同侧供体。
/// @tparam Value 每个供体所需的量。定压开口的两个发布点分别只读速度或法向速度与表压。
/// @tparam Output 单个目标的物理量，默认与供体同型。
template<class Value,class Output=Value>
class WallEvaluation {
    static constexpr bool thermal=std::is_same_v<Value,WallValues>;
    std::vector<Value> samples_;
    std::vector<Output> outputs_;

public:
    explicit WallEvaluation(const FDM::ViscousWallRecipe& method) {
        if(method.thermal.has_value()!=thermal)
            throw std::logic_error("Viscous wall state port differs from the selected thermal law");
    }

    /// @brief 将同一组供体映射到一条外延线或一个分侧槽。行内全部目标成功后才发布。
    /// @param[in] donors 与投影权重一致的有序供体索引或偏移。
    /// @param[in] rows 连续的 count 条投影行，几何与物性由调用方在绑定时冻结。
    /// @param[in] read 从当前版本按索引读取壁面局部物理量。
    /// @param[in] write 按目标序号写回所属端口，不得修改后续行依赖的内点。
    template<class Donors,class Read,class Write>
    void apply(const Donors& donors,const WallProjection* rows,std::size_t count,
               Read read,Write write) {
        static_assert(thermal || std::is_same_v<Value,WallMechanical>);
        if(!rows) throw std::logic_error("Missing viscous wall projection");
        evaluate(donors,count,read,[&](std::size_t i,const auto& values) {
            if constexpr(thermal) return rows[i].evaluate(values);
            else return rows[i].evaluateMomentum(values);
        },write);
    }

    /// @brief 按配方收集一次有序供体，调用绑定的数学关系，再发布 count 个结果。
    /// @param[in] project 由离散方法提供的目标行求值，输入为行号和整组只读供体。
    template<class Donors,class Read,class Project,class Write>
    void evaluate(const Donors& donors,std::size_t count,Read read,Project project,Write write) {
        using Recipe=FDM::ViscousWallRecipe;
        if(!count || donors.empty()) throw std::logic_error("Empty viscous wall support");
        // 本地顺序由内置配方给出，跨字段与阶段的调用时机仍由外层计划决定。
        for(auto step:Recipe::steps) switch(step) {
        case Recipe::Step::ReadInterior:
            samples_.clear();
            for(const auto& index:donors) samples_.push_back(read(index));
            break;
        case Recipe::Step::ProjectWall:
            outputs_.clear();
            for(std::size_t i=0;i<count;++i) outputs_.push_back(project(i,std::as_const(samples_)));
            break;
        case Recipe::Step::WriteWall:
            for(std::size_t i=0;i<count;++i) write(i,outputs_.at(i));
            break;
        }
    }
};

} // namespace SF::Boundary::ILW
