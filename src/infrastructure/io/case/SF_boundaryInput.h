/// @file SF_boundaryInput.h
/// @brief 将 YAML 中的外边界和 Ghost 重构设置与有类型的选项互转。
///
/// @par 接口约定
/// 输入为普通 patch 或 IBM body 的配置块。解码后保留各自的重构方法及精度，二者的支持条件分别检查。

#pragma once

#include "core/config/types/SF_boundaryReconstruction.h"
#include "core/model/SF_model.h"

#include <cctype>
#include <map>
#include <stdexcept>
#include <string_view>
#include <type_traits>

namespace SF::CaseIO::BoundaryInput {

inline std::string methodToken(const Model::Parameters& block, const std::string& source, bool allowPatches=false, bool allowSurface=false) {
    if (!block.is_object() || !block.contains("method") || !block.at("method").is_string())
        throw std::runtime_error(source + ": expected a boundaryReconstruction mapping with a method string.");
    for (const auto& [key, item] : block.items())
        if (key != "method" && key != "order" && !(allowPatches && key=="patches")
            && !(allowSurface && (key=="surface" || key=="wallDistance")))
            throw std::runtime_error(source + ": unknown boundaryReconstruction key '" + key + "'.");

    std::string token;
    std::string_view input = block.at("method").get_ref<const std::string&>();
    while (!input.empty()) {
        const auto head = input.substr(0, 3);
        if (head == "–" || head == "—" || head == "‑" || head == "‐") {
            input.remove_prefix(3);
            continue;
        }
        const auto c = static_cast<unsigned char>(input.front());
        if (!std::isspace(c) && c != '-') token += static_cast<char>(std::tolower(c));
        input.remove_prefix(1);
    }
    return token;
}

inline int accuracy(const Model::Parameters& block, bool ordered, const std::string& source) {
    const auto order = block.find("order");
    if (!ordered) {
        if (order != block.end())
            throw std::runtime_error(source + ": " + block.at("method").dump() + " does not accept order.");
        return 0;
    }
    if (order == block.end() || !order->is_number_integer()
        || (*order != 3 && *order != 5 && *order != 7 && *order != 9))
        throw std::runtime_error(source + ": order must be an explicit integer 3, 5, 7 or 9; got "
            + (order == block.end() ? "<missing>" : order->dump()));
    return order->get<int>();
}

inline int viscousOrder(const Model::Parameters& block,const std::string& source) {
    const auto order=block.find("order");
    if(order==block.end() || !order->is_number_integer() || *order<1 || *order>5)
        throw std::runtime_error(source + ": ViscousCompatibility requires an explicit integer order in 1..5.");
    return order->get<int>();
}

inline FDM::ExteriorReconstruction exterior(const Model::Parameters* block, const std::string& source, bool allowPatches=true) {
    using Method = FDM::ExteriorReconstruction::Method;
    if (!block) return {};
    const auto name = methodToken(*block, source, allowPatches);
    if (name == "linear" || name == "linearreconstruction" || name == "default")
        return {Method::Linear, accuracy(*block, false, source)};
    if (name == "constrainedtaylor")
        return {Method::ConstrainedTaylor, accuracy(*block, true, source)};
    if (name == "ilw" || name == "inverselaxwendroff")
        return {Method::ILW, accuracy(*block, true, source)};
    if (name=="diffusionparity") {
        if(!allowPatches || block->contains("patches"))
            throw std::invalid_argument(source+": DiffusionParity applies to every active scalar face without patch overrides");
        return {Method::DiffusionParity,accuracy(*block,false,source)};
    }
    if (name=="viscouscompatibility") {
        if(allowPatches) throw std::invalid_argument(source+": select ViscousCompatibility on individual wall patches");
        return {Method::ViscousCompatibility,viscousOrder(*block,source),12.};
    }
    throw std::runtime_error(source + ": unsupported exterior method " + block->at("method").dump()
        + "; use Linear, ConstrainedTaylor, ILW, DiffusionParity or a ViscousCompatibility patch.");
}

inline std::map<std::string,FDM::ExteriorReconstruction> exteriorPatches(
        const Model::Parameters* block,const std::string& source) {
    std::map<std::string,FDM::ExteriorReconstruction> result;
    if (!block || !block->contains("patches")) return result;
    const auto& patches=block->at("patches");
    if (!patches.is_object()) throw std::runtime_error(source+"/patches must be a mapping.");
    for (const auto& [name,selection]:patches.items()) {
        if (name.empty()) throw std::runtime_error(source+" requires a nonempty patch name.");
        result.emplace(name,exterior(&selection,source+"/patches/"+name,false));
    }
    return result;
}

inline FDM::GhostReconstruction ghost(const Model::Parameters& block, const std::string& source) {
    using Method = FDM::GhostReconstruction::Method;
    const auto name = methodToken(block, source, false, true);
    if(block.contains("wallDistance")) throw std::runtime_error(source+": register solvers/wallDistance.yaml instead");
    if (name == "viscouscompatibility") {
        using Surface = FDM::GhostReconstruction::Surface;
        const auto surface = block.find("surface");
        if (surface!=block.end() && *surface!="closed" && *surface!="sheet")
            throw std::runtime_error(source + ": surface must be closed or sheet.");
        return {Method::ViscousCompatibility,viscousOrder(block,source),
            surface!=block.end() && *surface=="sheet" ? Surface::Sheet : Surface::Closed};
    }
    if (block.contains("surface"))
        throw std::runtime_error(source + ": surface is only available for ViscousCompatibility.");
    if (name == "constrainedpolynomial")
        return {Method::ConstrainedPolynomial, accuracy(block, false, source)};
    if (name == "slipreflection")
        return {Method::SlipReflection, accuracy(block, false, source)};
    if (name == "eulerilw" || name == "ilw")
        return {Method::EulerILW, accuracy(block, true, source)};
    throw std::runtime_error(source + ": unsupported Ghost method " + block.at("method").dump()
        + "; implemented methods are ConstrainedPolynomial, ViscousCompatibility, SlipReflection and EulerILW.");
}

[[noreturn]] inline void rejectOldExterior(const std::string& source) {
    throw std::runtime_error(source + ": move the retired solver ILW selection to "
        "solvers/numerics.yaml boundaryReconstruction (Linear if off, ILW with order if active).");
}

inline void rejectOldGhost(const Model::Parameters& ibm, const std::string& source) {
    if (ibm.contains("eulerILW"))
        throw std::runtime_error(source + ": move IBM.eulerILW.order to "
            "IBM.boundaryReconstruction: {method: EulerILW, order: ...}.");
    if (ibm.contains("reconstruction"))
        throw std::runtime_error(source + ": use IBM.boundaryReconstruction instead of IBM.reconstruction.");
}

template<class Parameters>
inline Parameters& ibmBody(Parameters& document, const std::string& source) {
    if (!document.is_object() || (document.contains("IBM") && !document.at("IBM").is_object()))
        throw std::runtime_error(source + ": expected an IBM configuration mapping.");
    if (!document.contains("IBM")) {
        rejectOldGhost(document, source);
        return document;
    }
    rejectOldGhost(document, source);
    for (const auto* key : {"boundaryReconstruction", "nearWallFlux", "nearWallFluxMethod"})
        if (document.contains(key))
            throw std::runtime_error(source + ": place " + key + " only inside IBM.");
    auto& body = document.at("IBM");
    rejectOldGhost(body, source);
    return body;
}

template<class Selection>
inline Model::Parameters encode(Selection selection) {
    Model::Parameters block = {{"method", FDM::toString(selection.method)}};
    if (selection.order) block["order"] = selection.order;
    if constexpr (std::is_same_v<Selection,FDM::GhostReconstruction>) {
        if (selection.usesViscousCompatibility())
            block["surface"] = selection.surface==Selection::Surface::Sheet ? "sheet" : "closed";
    }
    return block;
}

} // namespace SF::CaseIO::BoundaryInput
