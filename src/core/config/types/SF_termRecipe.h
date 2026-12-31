#pragma once
/// @file SF_termRecipe.h
/// @brief 数学 term 的空间离散职责与 built-in recipe contract。
///
/// @par 接口约定
/// 读取 recipe 的属性不会执行阶段或计算通量。时间阶段数与空间模板宽度分别随各自的方法传给编译层。

#include "core/config/types/SF_timeRecipe.h"

#include <array>
#include <iterator>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace SF::FDM {
/// @brief 无黏对流通量散度格式。
enum class ConvectionScheme { WENO3, WENO5, TENO5, WENO7, Upwind1, TENO6 };

/// @brief 控制方程离散形式。
enum class EquationFormulation {
    ConservativeFluxDifference,
    PrimitiveDifferential
};

/// @brief 界面左右状态的重构变量族。
enum class ReconstructionVariable {
    Characteristic,
    Conservative,
    Primitive
};

/// @brief 公共面的数值通量所有权策略。
enum class InterfaceFluxPolicy { SharedInterfaceFlux };

/// @brief 完整光滑模板上如何构造面通量。其余面始终使用已选的左右态通量。
enum class SmoothFlux { ReconstructedStates, Central6 };

/// @brief Euler 正性约束。仅在显式选择 convexFlux 时参与面状态和通量计算。
/// @details reserve 是相对于可行参考态的最小密度、内能密度比例，无量纲。
/// 它缩小允许的重构/反扩散线段，不替换守恒量的任何分量。
struct ConvexFluxLimiting {
    double reserve=1.e-3;
};

/// @brief 无黏面通量或通量分裂方法。
enum class FluxSplitter {
    StegerWarming,
    Rusanov,
    LaxFriedrichs,
    Roe,
    LaxWendroff,
    UpwindAdvection,
    HLLC
};

/// @brief 动量黏性项的数学形式。由实际公式确定，与中心差分阶数及场存储正交。
enum class ViscousForm { VectorLaplacian, DeviatoricStress };

/// @brief 黏性通量中心差分阶数。
enum class ViscousScheme { Central2, Central4, Central6 };
/// @brief 显式源项族。
enum class SourceKind { Gravity, MRF, WallHeat };

/// @brief 数学 term 的空间离散职责；不描述全局执行顺序。
enum class TermRole { Convection, Diffusion, Source };
enum class TemporalRole { ExplicitResidual };

/// @brief 已注册且具有 production provider 的 built-in term recipe。
enum class WaveSpeed { None, StencilMax, CharacteristicStencilMax };

enum class TermRecipeId {
    Weno3Steger, Weno3Rusanov, Weno3LaxFriedrichs, Weno3Roe,
    Weno3LaxWendroff,
    Weno5Steger, Weno5Rusanov, Weno5LaxFriedrichs, Weno5Roe,
    Weno5LaxWendroff,
    Teno5Steger, Teno5Rusanov, Teno5LaxFriedrichs, Teno5Roe,
    Teno5LaxWendroff,
    Weno7Steger, Weno7Rusanov, Weno7LaxFriedrichs, Weno7Roe,
    Weno7LaxWendroff,
    Central2Explicit, Central4Explicit,
    GravityExplicit, MRFExplicit, WallHeatExplicit,
    PrimitiveUpwind1, FdWeno5LaxFriedrichs, FdWeno5CharacteristicLF, FdWeno5Steger, Central6Explicit,
    Weno3HLLC, Weno5HLLC, Teno5HLLC, Weno7HLLC,
    Teno6Steger, Teno6Rusanov, Teno6LaxFriedrichs, Teno6Roe,
    Teno6LaxWendroff, Teno6HLLC
};

/// @brief 不可逐项修改的空间 term 数值 contract。
class TermRecipe {
public:
    constexpr TermRecipeId id() const { return id_; }
    constexpr TermRole role() const { return role_; }
    constexpr TemporalRole temporalRole() const { return temporalRole_; }
    constexpr ConvectionScheme convection() const { return convection_; }
    constexpr ReconstructionVariable reconstruction() const {
        return reconstruction_;
    }
    constexpr FluxSplitter flux() const { return flux_; }
    constexpr bool fdWeno() const {
        return id_==TermRecipeId::FdWeno5LaxFriedrichs
            || id_==TermRecipeId::FdWeno5CharacteristicLF || id_==TermRecipeId::FdWeno5Steger;
    }
    constexpr WaveSpeed waveSpeed() const {
        if (id_==TermRecipeId::FdWeno5LaxFriedrichs) return WaveSpeed::StencilMax;
        if (id_==TermRecipeId::FdWeno5CharacteristicLF) return WaveSpeed::CharacteristicStencilMax;
        return WaveSpeed::None;
    }
    constexpr ViscousScheme diffusion() const { return diffusion_; }
    constexpr SourceKind source() const { return source_; }
    constexpr int haloWidth() const { return haloWidth_; }

    /// @brief 把已选中心扩散配方绑定到守恒面应力与热流。其余标量或压力离散不借用此模板。
    /// @return 原配方的不可变副本。二、四阶在外端点再求中心导数，六阶直接读三层。
    TermRecipe conservativeFaceDiffusion() const {
        if(role_!=TermRole::Diffusion)
            throw std::invalid_argument("A conservative viscous face requires a diffusion recipe");
        auto result=*this;
        result.haloWidth_=diffusion_==ViscousScheme::Central2?2:3;
        return result;
    }

    static constexpr TermRecipe convectionRecipe(
            TermRecipeId id, ConvectionScheme convection,
            FluxSplitter flux, int haloWidth) {
        return {id,TermRole::Convection,TemporalRole::ExplicitResidual,
                convection,ReconstructionVariable::Characteristic,flux,
                ViscousScheme::Central2,SourceKind::Gravity,haloWidth};
    }
    static constexpr TermRecipe primitiveUpwindRecipe() {
        return {TermRecipeId::PrimitiveUpwind1,TermRole::Convection,
                TemporalRole::ExplicitResidual,ConvectionScheme::Upwind1,
                ReconstructionVariable::Primitive,FluxSplitter::UpwindAdvection,
                ViscousScheme::Central2,SourceKind::Gravity,1};
    }
    static constexpr TermRecipe diffusionRecipe(
            TermRecipeId id, ViscousScheme diffusion) {
        return {id,TermRole::Diffusion,TemporalRole::ExplicitResidual,
                ConvectionScheme::WENO5,
                ReconstructionVariable::Characteristic,
                FluxSplitter::StegerWarming,diffusion,
                SourceKind::Gravity,diffusion==ViscousScheme::Central6?3:0};
    }
    static constexpr TermRecipe sourceRecipe(
            TermRecipeId id, SourceKind source) {
        return {id,TermRole::Source,TemporalRole::ExplicitResidual,
                ConvectionScheme::WENO5,
                ReconstructionVariable::Characteristic,
                FluxSplitter::StegerWarming,ViscousScheme::Central2,
                source,0};
    }

private:
    constexpr TermRecipe(
            TermRecipeId id, TermRole role, TemporalRole temporalRole,
            ConvectionScheme convection,
            ReconstructionVariable reconstruction, FluxSplitter flux,
            ViscousScheme diffusion, SourceKind source, int haloWidth)
        : id_(id), role_(role), temporalRole_(temporalRole),
          convection_(convection), reconstruction_(reconstruction), flux_(flux),
          diffusion_(diffusion), source_(source), haloWidth_(haloWidth) {}

    TermRecipeId id_;
    TermRole role_;
    TemporalRole temporalRole_;
    ConvectionScheme convection_;
    ReconstructionVariable reconstruction_;
    FluxSplitter flux_;
    ViscousScheme diffusion_;
    SourceKind source_;
    int haloWidth_;
};

/// @brief 按空间项选定的离散配方。时间配方随独立的时间选择进入编译器。
struct NumericalRecipeSet {
    std::optional<TermRecipe> convection;
    std::optional<TermRecipe> diffusion;
};
/// @brief Convert a convective scheme to the canonical config/log token.
/// @param scheme Strongly typed scheme.
/// @return Stable string used in logs and dispatch bridges.
inline const char* toString(ConvectionScheme scheme) {
    switch (scheme) {
        case ConvectionScheme::WENO3: return "WENO3";
        case ConvectionScheme::WENO5: return "WENO5";
        case ConvectionScheme::TENO5: return "TENO5";
        case ConvectionScheme::TENO6: return "TENO6";
        case ConvectionScheme::WENO7: return "WENO7";
        case ConvectionScheme::Upwind1: return "upwind1";
    }
    return "WENO5";
}
/// @brief Convert formulation to the canonical config/log token.
inline const char* toString(EquationFormulation formulation) {
    switch (formulation) {
        case EquationFormulation::ConservativeFluxDifference:
            return "conservativeFluxDifference";
        case EquationFormulation::PrimitiveDifferential:
            return "primitiveDifferential";
    }
    return "conservativeFluxDifference";
}
/// @brief Convert reconstruction variable to the canonical config/log token.
inline const char* toString(ReconstructionVariable variable) {
    switch (variable) {
        case ReconstructionVariable::Characteristic: return "characteristic";
        case ReconstructionVariable::Conservative: return "conservative";
        case ReconstructionVariable::Primitive: return "primitive";
    }
    return "characteristic";
}
/// @brief Convert interface flux policy to the canonical config/log token.
inline const char* toString(InterfaceFluxPolicy policy) {
    switch (policy) {
        case InterfaceFluxPolicy::SharedInterfaceFlux:
            return "sharedInterfaceFlux";
    }
    return "sharedInterfaceFlux";
}
/// @brief Convert a flux method to the canonical config/log token.
/// @param splitter Strongly typed flux method.
/// @return Stable string used in logs and dispatch bridges.
inline const char* toString(FluxSplitter splitter) {
    switch (splitter) {
        case FluxSplitter::StegerWarming: return "StegerWarming";
        case FluxSplitter::Rusanov: return "Rusanov";
        case FluxSplitter::LaxFriedrichs: return "LaxFriedrichs";
        case FluxSplitter::Roe: return "Roe";
        case FluxSplitter::HLLC: return "HLLC";
        case FluxSplitter::LaxWendroff: return "LaxWendroff";
        case FluxSplitter::UpwindAdvection: return "UpwindAdvection";
    }
    return "unknown";
}
/// @brief 双状态对流配方的行列。整名解析和分项选择共用这两个集合。
inline constexpr ConvectionScheme stateReconstructions[] = {
    ConvectionScheme::WENO3, ConvectionScheme::WENO5,
    ConvectionScheme::TENO5, ConvectionScheme::WENO7, ConvectionScheme::TENO6};
inline constexpr FluxSplitter stateFluxes[] = {
    FluxSplitter::StegerWarming, FluxSplitter::Rusanov, FluxSplitter::LaxFriedrichs,
    FluxSplitter::Roe, FluxSplitter::LaxWendroff, FluxSplitter::HLLC};

/// @brief 逐特征分量重构单侧状态所需的标量点数。WENO3 现有核的两子模板合读四点。
inline constexpr int stateScalarWidth(ConvectionScheme scheme) {
    switch (scheme) {
        case ConvectionScheme::WENO3: return 4;
        case ConvectionScheme::WENO5:
        case ConvectionScheme::TENO5: return 5;
        case ConvectionScheme::TENO6: return 6;
        case ConvectionScheme::WENO7: return 7;
        case ConvectionScheme::Upwind1: break;
    }
    throw std::invalid_argument("No characteristic state stencil for this convection scheme.");
}

/// @brief 面两侧取样的并集关于半网格对称。奇数宽度的两个模板相差一个端点。
inline constexpr int stateHaloWidth(ConvectionScheme scheme) {
    return (stateScalarWidth(scheme)+1)/2;
}

inline TermRecipeId convectionRecipeId(
        ConvectionScheme scheme, FluxSplitter flux) {
    // 保持已发布配方的编号，避免增加一种通量后按旧行步长查到另一种重构。
    using Id = TermRecipeId;
    static constexpr std::array ids{
        std::array{Id::Weno3Steger, Id::Weno3Rusanov, Id::Weno3LaxFriedrichs,
                   Id::Weno3Roe, Id::Weno3LaxWendroff, Id::Weno3HLLC},
        std::array{Id::Weno5Steger, Id::Weno5Rusanov, Id::Weno5LaxFriedrichs,
                   Id::Weno5Roe, Id::Weno5LaxWendroff, Id::Weno5HLLC},
        std::array{Id::Teno5Steger, Id::Teno5Rusanov, Id::Teno5LaxFriedrichs,
                   Id::Teno5Roe, Id::Teno5LaxWendroff, Id::Teno5HLLC},
        std::array{Id::Weno7Steger, Id::Weno7Rusanov, Id::Weno7LaxFriedrichs,
                   Id::Weno7Roe, Id::Weno7LaxWendroff, Id::Weno7HLLC},
        std::array{Id::Teno6Steger, Id::Teno6Rusanov, Id::Teno6LaxFriedrichs,
                   Id::Teno6Roe, Id::Teno6LaxWendroff, Id::Teno6HLLC}
    };
    static_assert(std::size(ids) == std::size(stateReconstructions));
    static_assert(std::size(ids[0]) == std::size(stateFluxes));
    for (std::size_t i=0; i<std::size(stateReconstructions); ++i) {
        if (stateReconstructions[i]!=scheme) continue;
        for (std::size_t j=0; j<std::size(stateFluxes); ++j)
            if (stateFluxes[j]==flux) return ids[i][j];
    }
    throw std::invalid_argument("StateWENO requires a state reconstruction and a two-state flux.");
}
/// @brief Resolve an already parsed legacy convection pair to one built-in recipe.
inline TermRecipe builtInConvectionRecipe(
        ConvectionScheme scheme, FluxSplitter flux) {
    if (scheme == ConvectionScheme::Upwind1) {
        if (flux != FluxSplitter::UpwindAdvection) {
            throw std::invalid_argument(
                "Primitive upwind convection requires UpwindAdvection flux.");
        }
        return TermRecipe::primitiveUpwindRecipe();
    }
    if (flux == FluxSplitter::UpwindAdvection) {
        throw std::invalid_argument(
            "UpwindAdvection flux requires the primitive Upwind1 recipe.");
    }
    return TermRecipe::convectionRecipe(
        convectionRecipeId(scheme,flux),scheme,flux,stateHaloWidth(scheme));
}
inline TermRecipe builtInDiffusionRecipe(ViscousScheme scheme) {
    return TermRecipe::diffusionRecipe(
        scheme == ViscousScheme::Central2
            ? TermRecipeId::Central2Explicit
            : scheme==ViscousScheme::Central6 ? TermRecipeId::Central6Explicit : TermRecipeId::Central4Explicit,
        scheme);
}
inline TermRecipe builtInSourceRecipe(SourceKind source) {
    switch (source) {
        case SourceKind::Gravity:
            return TermRecipe::sourceRecipe(
                TermRecipeId::GravityExplicit,source);
        case SourceKind::MRF:
            return TermRecipe::sourceRecipe(TermRecipeId::MRFExplicit,source);
        case SourceKind::WallHeat:
            return TermRecipe::sourceRecipe(
                TermRecipeId::WallHeatExplicit,source);
    }
    throw std::invalid_argument("Unknown built-in source term recipe.");
}
inline const char* toString(TermRecipeId id) {
    static constexpr const char* names[] = {
        "weno3Steger", "weno3Rusanov", "weno3LaxFriedrichs", "weno3Roe",
        "weno3LaxWendroff",
        "weno5Steger", "weno5Rusanov", "weno5LaxFriedrichs", "weno5Roe",
        "weno5LaxWendroff",
        "teno5Steger", "teno5Rusanov", "teno5LaxFriedrichs", "teno5Roe",
        "teno5LaxWendroff",
        "weno7Steger", "weno7Rusanov", "weno7LaxFriedrichs", "weno7Roe",
        "weno7LaxWendroff",
        "central2Explicit", "central4Explicit",
        "gravityExplicit", "mrfExplicit", "wallHeatExplicit",
        "primitiveUpwind1", "fdWeno5LaxFriedrichs", "fdWeno5CharacteristicLF", "fdWeno5Steger", "central6Explicit",
        "weno3HLLC", "weno5HLLC", "teno5HLLC", "weno7HLLC",
        "teno6Steger", "teno6Rusanov", "teno6LaxFriedrichs",
        "teno6Roe", "teno6LaxWendroff", "teno6HLLC"
    };
    const auto index = static_cast<std::size_t>(id);
    if (index >= sizeof(names)/sizeof(names[0])) return "unknown";
    return names[index];
}
inline const char* toString(WaveSpeed speed) {
    switch (speed) {
        case WaveSpeed::StencilMax: return "stencilMax";
        case WaveSpeed::CharacteristicStencilMax: return "characteristicStencilMax";
        case WaveSpeed::None: return "none";
    }
    return "unknown";
}

inline TermRecipe fdWeno5Recipe(FluxSplitter split, WaveSpeed speed) {
    if (split==FluxSplitter::StegerWarming && speed==WaveSpeed::None)
        return TermRecipe::convectionRecipe(TermRecipeId::FdWeno5Steger,ConvectionScheme::WENO5,split,3);
    if (split==FluxSplitter::LaxFriedrichs && speed!=WaveSpeed::None) {
        const auto id=speed==WaveSpeed::StencilMax ? TermRecipeId::FdWeno5LaxFriedrichs
            : TermRecipeId::FdWeno5CharacteristicLF;
        return TermRecipe::convectionRecipe(id,ConvectionScheme::WENO5,split,3);
    }
    throw std::invalid_argument("FDWENO5 requires StegerWarming without waveSpeed, or LaxFriedrichs with an explicit waveSpeed.");
}

inline constexpr TermRecipeId fdWeno5Ids[] = {
    TermRecipeId::FdWeno5LaxFriedrichs, TermRecipeId::FdWeno5CharacteristicLF, TermRecipeId::FdWeno5Steger};

inline TermRecipe fdWeno5Recipe(TermRecipeId id) {
    for (const auto valid : fdWeno5Ids)
        if (valid==id)
            return TermRecipe::convectionRecipe(id,ConvectionScheme::WENO5,
                id==TermRecipeId::FdWeno5Steger ? FluxSplitter::StegerWarming : FluxSplitter::LaxFriedrichs,3);
    throw std::invalid_argument("Unknown FDWENO5 recipe.");
}
inline const char* toString(TermRole role) {
    switch (role) {
        case TermRole::Convection: return "convection";
        case TermRole::Diffusion: return "diffusion";
        case TermRole::Source: return "source";
    }
    return "unknown";
}
inline const char* toString(TemporalRole role) {
    if (role == TemporalRole::ExplicitResidual) return "ExplicitResidual";
    return "unknown";
}
/// @brief Convert a viscous scheme to the canonical config/log token.
/// @param scheme Strongly typed viscous scheme.
/// @return Stable string used in logs and dispatch bridges.
inline const char* toString(ViscousScheme scheme) {
    switch (scheme) {
        case ViscousScheme::Central2: return "CENTRAL2";
        case ViscousScheme::Central6: return "CENTRAL6";
        case ViscousScheme::Central4: return "CENTRAL4";
    }
    return "CENTRAL2";
}
/// @brief Convert source kinds to a compact source-list token.
/// @param kinds Ordered source kinds.
/// @return `"None"` when empty, otherwise names joined with `+`.
inline std::string toString(const std::vector<SourceKind>& kinds) {
    if (kinds.empty()) return "None";

    std::ostringstream out;
    for (size_t i = 0; i < kinds.size(); ++i) {
        if (i > 0) out << "+";
        switch (kinds[i]) {
            case SourceKind::Gravity: out << "Gravity"; break;
            case SourceKind::MRF: out << "MRF"; break;
            case SourceKind::WallHeat: out << "WallHeat"; break;
        }
    }
    return out.str();
}
} // namespace SF::FDM
