#pragma once
/// @file SF_compensatedDot.h
/// @brief 逐项计算带初值的补偿内积，保留乘法舍入和逐项加法的低位误差。

#include <cmath>

namespace SF::Math {

/// @brief TwoSum 的加法舍入误差。sum 必须是 a+b 的浮点结果，顺序不可重排。
/// @return 在舍入到最近值且无中间溢出时，实数 a+b 等于 sum 加返回值。
inline double twoSumError(double a,double b,double sum) {
    const double part=sum-a;
    return (a-(sum-part))+(b-part);
}

/// @brief 累积 initial + Σ aᵢbᵢ，用于相近量相减的短行残差。
/// @details 调用者决定遍历顺序并检查结果。要求 IEEE 舍入到最近值，不允许重排加法。
///          中间量溢出或下溢时不保证误差分解精确。补偿项本身按双精度累加。
class CompensatedDot {
public:
    explicit CompensatedDot(double initial) : sum_(initial) {}

    /// @brief 累加 a*b。FMA 保留乘积尾数，TwoSum 保留把乘积加入主和时舍入的尾数。
    void addProduct(double a,double b) {
        const double product=a*b;
        const double sum=sum_+product;
        const double lost=twoSumError(sum_,product,sum);
        error_+=std::fma(a,b,-product)+lost;
        sum_=sum;
    }

    /// @return 主和与补偿项之和，舍入至 double。重复读取不改变累加器。
    double value() const { return sum_+error_; }
    /// @return 与 value() 配对的低位。两者合计表示累积器的主和及补偿量，未恢复先前已丢失的误差。
    double remainder() const { return twoSumError(sum_,error_,value()); }

    /// @brief 两个短内积相除。调用者已验证有限且非零的分母。保留分子和分母的低位，作一次余量校正。
    /// @return 与直接分别舍入再相除相比，避免相同强度乘体积后再除总体积造成的系统性末位差。
    double dividedBy(const CompensatedDot& denominator) const {
        const double a=value(), b=denominator.value(), q=a/b;
        const double residual=std::fma(-q,b,a)+(remainder()-q*denominator.remainder());
        return q+residual/b;
    }

private:
    double sum_;
    double error_=0.;
};

} // namespace SF::Math
