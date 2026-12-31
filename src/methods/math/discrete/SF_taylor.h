/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.03.23-----------*/

#pragma once

/// @file SF_taylor.h
/// @brief 一维Taylor展开算子。
///
/// 该文件只负责数学展开，不包含任何IBM、边界条件或物理模型。
/// ILW模块把边界状态及其法向导数传入这里，再得到ghost侧外推值。

#include <stdexcept>
#include <string>
#include <array>
#include <vector>

namespace SF {
namespace Math {
namespace Taylor {

/// @brief 计算阶乘。
/// @param n 非负整数。
/// @return n!。
inline double factorial(int n) {
    double value = 1.0;
    for (int i = 2; i <= n; ++i) value *= (double)i;
    return value;
}

/// @brief 两种 Taylor 表都必须提供全部请求阶；位移的符号由边界调用者决定。
inline void requireOrder(int requestedOrder, int coefficientCount) {
    if (requestedOrder < 0 || requestedOrder >= coefficientCount)
        throw std::invalid_argument("Taylor requested order=" + std::to_string(requestedOrder)
            + ", available order=" + std::to_string(coefficientCount - 1));
}

/// @brief 顺序构造一维Taylor导数表。
///
/// `builder(order, built, derivative)` 会按 `order=0..requestedOrder`
/// 依次调用。`built` 保存已经构造好的低阶导数，因此高阶构造可以自然依赖
/// 0阶壁面状态或1阶边界方程结果。
///
/// @tparam NVAR 变量个数。
/// @tparam Builder 导数构造器类型。
/// @param requestedOrder 需要构造的最高Taylor阶。
/// @param builder 顺序导数构造器。
/// @param derivatives 输出导数表，`derivatives[m][v] = q_v^(m)(0)`。
/// @return 全部目标阶构造成功时返回true。
template <int NVAR, typename Builder>
inline bool buildDerivativeTable(
        int requestedOrder,
        Builder&& builder,
        std::vector<std::array<double, NVAR>>& derivatives) {
    derivatives.clear();
    if (requestedOrder < 0) return false;
    const int targetOrder = requestedOrder;
    derivatives.reserve((size_t)targetOrder + 1);

    for (int order = 0; order <= targetOrder; ++order) {
        std::array<double, NVAR> derivative{};
        if (!builder(order, derivatives, derivative)) return false;
        derivatives.push_back(derivative);
    }
    return true;
}

/// @brief 对N个变量做一维Taylor展开。
///
/// 展开形式:
/// `q(s) = q(0) + s q'(0) + s^2/2 q''(0) + ...`
///
/// @tparam NVAR 变量个数。
/// @param derivatives `derivatives[m][v]`表示第v个变量的m阶导数。
/// @param displacement 从展开点到目标点的有符号距离。
/// @param maxOrder 使用的最高导数阶数；缺少导数时拒绝外推。
/// @return 目标点处的外推值。
template <int NVAR>
inline std::array<double, NVAR>
evaluate1D(const std::vector<std::array<double, NVAR>>& derivatives,
           double displacement,
           int maxOrder) {
    std::array<double, NVAR> value{};
    requireOrder(maxOrder, (int)derivatives.size());

    double power = 1.0;
    for (int m = 0; m <= maxOrder; ++m) {
        const double coeff = power / factorial(m);
        for (int v = 0; v < NVAR; ++v) {
            value[v] += coeff * derivatives[m][v];
        }
        power *= displacement;
    }
    return value;
}

/// @brief 对已含阶乘分母的Taylor系数做一维展开。
///
/// `coefficients[m] = q^(m)(0)/m!`，因此展开只需累乘位移。
/// @tparam NCOEFF 系数数组长度。
/// @param coefficients Taylor系数。
/// @param displacement 从展开点到目标点的有符号距离。
/// @param maxOrder 使用的最高阶数。
/// @return 目标点外推值。
template <size_t NCOEFF>
inline double evaluateScaled1D(const std::array<double, NCOEFF>& coefficients,
                               double displacement,
                               int maxOrder) {
    requireOrder(maxOrder, (int)coefficients.size());

    double value = coefficients[0];
    double power = 1.0;
    for (int m = 1; m <= maxOrder; ++m) {
        power *= displacement;
        value += power * coefficients[(size_t)m];
    }
    return value;
}

} // namespace Taylor
} // namespace Math
} // namespace SF
