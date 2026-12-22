#pragma once
/// @file SF_sutherland.h
/// @brief Sutherland 分子动力黏度。温度使用 K，返回 Pa s。
#include <cmath>
#include <stdexcept>
namespace SF {
struct SutherlandLaw {
    double As, Ts; // Pa s / sqrt(K), K
    double viscosity(double temperature) const {
        if(!(temperature>0.) || !std::isfinite(temperature))
            throw std::domain_error("Sutherland requires finite positive temperature");
        const double mu=As*std::sqrt(temperature)/(1.+Ts/temperature);
        if(!(mu>0.) || !std::isfinite(mu))
            throw std::domain_error("Invalid Sutherland dynamic viscosity");
        return mu;
    }
};
}
