#pragma once
/// @file SF_faceHistory.h
/// @brief 面速插值差的局部历史权重。只读无量纲衰减率和有向面差，不依赖网格或时钟。
#include <cmath>

namespace SF::Math {

/// @return 保留旧面插值差的通量比例，零通量格不继承历史。两速度须同量纲。
inline double fluxHistoryShare(double face,double mismatch) {
    const double magnitude=std::abs(face),error=std::abs(mismatch);
    return error>=magnitude?0.:(magnitude-error)/magnitude;
}

/// @return 已有衰减份额 loss ∈ [0,1] 再叠加 e' = −|e|e/h 的解析衰减后，总共损失的份额。
/// @param[in] swept 非负无量纲位移 |e| Δt/h，取零时只有原衰减。
inline double historyLoss(double loss,double swept) {
    return (loss+swept)/(1.+swept);
}
} // namespace SF::Math
