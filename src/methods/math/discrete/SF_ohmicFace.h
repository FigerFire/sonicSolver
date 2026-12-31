#pragma once
/// @file SF_ohmicFace.h
/// @brief 消去正交面上的公共电势，由同一对规范面电流计算格心电流与损耗。
#include <algorithm>
#include <cmath>

namespace SF::Math {

/// @brief 正轴电流密度 J = predicted - response * (φ_R - φ_L) [A/m²]。
/// @details 电极已知的相对电势并入 predicted，该端不再列入未知电势差。
struct OhmicFace {
    double response;  ///< 电势差响应 [S/m²]，按单位面积计。
    double predicted; ///< 已知电流密度 [A/m²]。
};

/// @brief 相邻两格法向等宽 h [m]。左右电导率 [S/m] 严格为正，动生电场分量 [V/m] 均沿正轴。
inline OhmicFace equalOhmicFace(double left,double right,double h,double emfLeft,double emfRight) {
    const auto [lo,hi]=std::minmax(left,right);
    const double sigma=lo/(.5+.5*(lo/hi));
    return {sigma/h,sigma*(.5*emfLeft+.5*emfRight)};
}

/// @brief 以格心两侧各半格为积分单元，计算同一轴的电流均值和体焦耳热贡献。
/// @param[in] lo,hi 低、高面正轴电流密度 [A/m²]，来自同一轮规范面电荷投影。
/// @param[in] sigma 本格电导率 [S/m]。严格绝缘时两面必须断路，不能计算 0/0。
/// @param[out] mean 本轴格心电流密度 [A/m²]。
/// @param[in,out] heat 在已有轴的和上累加本轴的损耗 [W/m³]。
/// @return 电流和功率有限且满足绝缘条件。调用方在发布前统一拒绝失效结果。
inline bool ohmicPair(double lo,double hi,double sigma,double& mean,double& heat) {
    mean=.5*lo+.5*hi;
    if(sigma==0.)return lo==0. && hi==0.;
    if(!(sigma>0. && std::isfinite(sigma)))return false;
    heat+=.5*(lo/sigma)*lo+.5*(hi/sigma)*hi;
    return std::isfinite(mean) && std::isfinite(heat);
}

/// @brief 定电流端的相对电极电势 [V]。是半格与接触层串联关系的反解，不再施加额外的电势条件。
/// @param[in] cell 相对格心电势 [V]。sigma 为正电导率 [S/m]，h 为完整格宽 [m]。
/// @param[in] emf 正坐标方向的动生电场分量 [V/m]，exterior 为外法向符号 −1 或 +1。
/// @param[in] current 外向电流密度 [A/m²]，contact 为面比接触电阻 [Ω m²]。
inline double currentTerminalVoltage(double cell,double sigma,double h,double emf,int exterior,
                                     double current,double contact) {
    return std::fma(-contact,current,std::fma(.5*h,exterior*emf-current/sigma,cell));
}

/// @brief 电极至格心相距半个格宽 h/2 [m]，采用该格电导率和动生电场。
/// @param[in] exterior 低端电极取 -1，高端取 +1。
/// @param[in] potential 相对所选电势零点的外部电极端电势 [V]。
/// @param[in] contact 非负面比接触电阻 [Ω m²]。动生电压只作用于导电半格，接触层无运动。
inline OhmicFace electrodeOhmicFace(double sigma,double h,double emf,int exterior,double potential,double contact=0.) {
    if(contact>0.) {
        const double half=.5*h,fluid=half/sigma;
        // G = 1/(h/(2σ)+R)。按较大电阻归一，避免 σR 或两项比电阻之和溢出。
        const double response=contact<=fluid?sigma/(half+sigma*contact):(1./(1.+fluid/contact))/contact;
        return {response,response*std::fma(half,emf,-exterior*potential)};
    }
    const double response=2.*sigma/h;
    return {response,sigma*emf-exterior*response*potential};
}

} // namespace SF::Math
