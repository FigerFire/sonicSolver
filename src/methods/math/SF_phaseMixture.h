#pragma once
/// @file SF_phaseMixture.h
/// @brief 按总体积计的局部相加权和。登记公式时传符号，离散计算时传实数。
namespace SF::Math {

/// @param[in] one 与相分数同型的无量纲单位。a、b 分别是解析气和排液点相所占的体积比例。
/// @param[in] liquid,gas 两种材料的同量纲物性。由调用者保证有效的相分数，本核不裁剪或归一化。
/// @return 无排液时的载流体分量。用于本征黏度时，支撑上的液气比例由调用者给定。
template<class Value>
inline Value phaseBlend(const Value& one,const Value& a,const Value& liquid,const Value& gas) {
    return (one-a)*liquid+a*gas;
}

/// @return 已扣除排液占位的载流体贡献。先扣 α 再扣 β，与占位边界的浮点判据一致。
template<class Value>
inline Value phaseBlend(const Value& one,const Value& a,const Value& liquid,const Value& gas,const Value& b) {
    return (one-a-b)*liquid+a*gas;
}

/// @return 三种材料按总体积的贡献，点相物性 dispersed 只在确有该相时提供。
template<class Value>
inline Value phaseBlend(const Value& one,const Value& a,const Value& liquid,const Value& gas,
                        const Value& b,const Value& dispersed) {
    // 电导率的点相乘积先按材料精度存为分项，再与载流体相加。
    // 合为一次乘加会改变阻值、定势电流和随后求得的焦耳热。
    const Value point=b*dispersed;
    return phaseBlend(one,a,liquid,gas,b)+point;
}

} // namespace SF::Math
