#pragma once
/// @file SF_binary64Sum.h
/// @brief 将已舍入的 binary64 项拆成可精确分区归约的整数位段，合并后只作一次舍入。
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>

namespace SF::Math {

/// @brief 以 2^-1074 为单位的有符号累加器。数学核不作通信。
/// @details 一个本地累加器至多接收 2^32 项，至多 INT32_MAX 份编码逐分量 SUM。
///          每份有效位段的绝对值小于 2^21，总和小于 2^52，故任意二叉加法次序均精确。
///          非有限输入和项数越界随末列一起报告，所有参与者归约后才判错。
class Binary64Sum {
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8
                  && std::numeric_limits<double>::digits==53,"binary64 required");
    static constexpr int bits=21;
    static constexpr std::int64_t base=std::int64_t(1)<<bits;
    static constexpr int count=(2098+63+bits-1)/bits;
    using Digits=std::array<std::int64_t,count>;
    Digits local_{};
    std::uint64_t terms_=0;
    bool invalid_=false;

public:
    /// @brief 累加单个已经按 double 存储的项，保留其全部有效位，包括次正规数。
    void add(double value) {
        if(invalid_)return;
        if(++terms_>(std::uint64_t(1)<<32)) {invalid_=true;return;}
        std::uint64_t word;
        std::memcpy(&word,&value,sizeof(word));
        const int exponent=int((word>>52)&2047);
        if(exponent==2047) {invalid_=true;return;}
        const std::int64_t sign=(word>>63)?-1:1;
        const std::uint64_t hidden=std::uint64_t(1)<<52;
        std::uint64_t m=(word&(hidden-1))|(exponent?hidden:0);
        const int shift=exponent?exponent-1:0;
        int j=shift/bits;
        const int offset=shift%bits;
        // 无符号左移只取最低一段，高位仍从原始尾数 m 右移取出。
        local_[j++]+=sign*std::int64_t((m<<offset)&(base-1));
        for(m>>=bits-offset;m;m>>=bits)local_[j++]+=sign*std::int64_t(m&(base-1));
    }

    /// @param[out] data 覆写为有符号整数位段及错误列。调用方复用该工作区并按列求和。
    void encode(std::vector<double>& data) const {
        data.resize(count+1);
        std::int64_t carry=0;
        for(int i=0;i<count;++i) {
            const auto v=local_[i]+carry;
            data[i]=double(v%base);
            carry=v/base;
        }
        data[count]=double(invalid_ || carry!=0);
    }

    /// @param[in] data 同一组 encode 结果的逐列精确和，串行可直接读本区编码。
    /// @return 按就近、平局取偶舍入的总和。非有限输入、长度或容量错误、结果溢出时抛出异常。
    static double decode(const std::vector<double>& data) {
        if(data.size()!=count+1 || data[count]!=0.)
            throw std::runtime_error("Invalid binary64 sum input, term count or layout");
        Digits a;
        std::int64_t carry=0;
        int top=-1;
        for(int i=0;i<count;++i) {
            const auto v=std::int64_t(data[i])+carry;
            a[i]=v%base;
            carry=v/base;
            if(a[i])top=i;
        }
        if(carry)throw std::runtime_error("Binary64 sum exceeds accumulator range");
        if(top<0)return 0.;
        // 最高非零有符号段决定全和的符号。转为绝对值，再向高段借位。
        const std::int64_t sign=a[top]<0?-1:1;
        for(int i=0;i<=top;++i) {
            const auto v=sign*a[i]+carry;
            carry=v<0?-1:0;
            a[i]=v-carry*base;
        }
        while(top>0 && !a[top])--top;
        int high=top*bits;
        for(auto m=a[top];m>1;m>>=1)++high;
        const int shift=high>52?high-52:0;
        const int first=shift/bits;
        std::uint64_t significand=0;
        for(int i=top;i>=first;--i) {
            if(i==first && shift%bits) {
                significand=(significand<<(bits-shift%bits))|std::uint64_t(a[i]>>(shift%bits));
            } else significand=(significand<<bits)|std::uint64_t(a[i]);
        }
        if(shift) {
            const int j=(shift-1)/bits;
            const auto half=std::int64_t(1)<<((shift-1)%bits);
            bool sticky=(a[j]&(half-1))!=0;
            for(int i=0;i<j && !sticky;++i)sticky=a[i]!=0;
            if((a[j]&half) && (sticky || (significand&1)))++significand;
        }
        const double result=std::ldexp(double(significand),shift-1074);
        if(!std::isfinite(result))throw std::runtime_error("Binary64 sum is outside finite double range");
        return sign*result;
    }
};

} // namespace SF::Math
