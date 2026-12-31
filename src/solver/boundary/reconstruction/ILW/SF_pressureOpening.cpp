/// @file SF_pressureOpening.cpp
/// @brief 由连续性和法向动量的边界导数构造定压开口的单侧投影行。
#include "SF_pressureOpening.h"
#include "methods/math/discrete/SF_constrainedProjection.h"
#include "methods/math/discrete/SF_projectionScale.h"

#include <cmath>
#include <stdexcept>

namespace SF::Boundary::ILW {

PressureOpening::PressureOpening(const FDM::ViscousWallRecipe& method,double spacing,double mu,double prescribed)
    :prescribed_(prescribed) {
    using Math::Polynomial::constrainedProjection;
    using Math::Polynomial::Rows;
    using Row=std::vector<double>;
    if(method.thermal || method.order<1 || method.order>5 || !(spacing>0.) || !(mu>0.) ||
       !std::isfinite(spacing) || !std::isfinite(mu) || !std::isfinite(prescribed))
        throw std::invalid_argument("Invalid constant-density pressure opening or normal scale");

    // 在 Y=s/L 上使用普通幂级数。速度比压力多保留一次幂，三阶导数和二阶导数同阶。
    const int count=method.order+3;
    const double length=count*spacing;
    if(!std::isfinite(length) || !std::isfinite(mu/length) || mu/length<=0.)
        throw std::invalid_argument("Invalid viscous pressure scale at a pressure opening");
    const auto unit=[](int width,int k) { Row row(width);row[k]=1.;return row; };
    Rows samples(count,Row(count));
    Row scales(count);
    for(int i=0;i<count;++i) {
        const double y=double(i+1)/count;
        samples[i][0]=scales[i]=Math::Polynomial::projectionScale(method.coefficient,y*y);
        for(int j=1;j<count;++j) samples[i][j]=samples[i][j-1]*y;
    }
    const auto tangent=constrainedProjection(samples,{unit(count,1)},{unit(count,0)});
    // 对 div U=0 取法向导数，∂n U_t=0 使 ∂nn U_n=0。
    const auto normal=constrainedProjection(samples,{unit(count,1),unit(count,2)},
                                                    {unit(count,0),unit(count,3)});
    for(auto& row:samples) row.pop_back();
    Row target(count-1,1.);
    for(int j=1;j<count-1;++j) target[j]=-target[j-1]/count;
    // π=p-p_b。单位二次项的仿射响应乘 3μ/L 和 U_n 的三次项系数。
    // 对 ∂n U_n=0 作时间微分后，法向自对流项因 ∂nn U_n=0 消失。
    const auto pressure=constrainedProjection(samples,{unit(count-1,0),unit(count-1,2)},
                                                     {target},{0.,1.});
    const double coupling=3.*pressure.offset.front();
    double tangentialGain=0.,normalGain=0.,pressureGain=0.;
    for(int i=0;i<count;++i) {
        tangential_.push_back(scales[i]*tangent.weights[0][i]);
        normal_.push_back(scales[i]*normal.weights[0][i]);
        pressure_.push_back(scales[i]*pressure.weights[0][i]);
        const double scaled=scales[i]*coupling*normal.weights[1][i];
        velocityToPressure_.push_back((mu/length)*scaled);
        if(!std::isfinite(velocityToPressure_.back()))
            throw std::runtime_error("Nonfinite velocity-pressure coefficient at a pressure opening");
        tangentialGain+=std::abs(tangential_.back());
        normalGain+=std::abs(normal_.back());
        pressureGain+=std::abs(pressure_.back())+std::abs(scaled);
    }
    for(double gain:{tangentialGain,normalGain,pressureGain})
        if(!std::isfinite(gain) || gain>1.e6)
            throw std::runtime_error("ViscousCompatibility excessive scaled amplification at a pressure opening");
}

PressureOpening::Velocity PressureOpening::velocity(const std::vector<Velocity>& donors) const {
    if(donors.empty() || donors.size()!=normal_.size()) throw std::logic_error("Incomplete velocity line at a pressure opening");
    Velocity result{};
    for(int c=0;c<3;++c) {
        const auto& weights=c==1?normal_:tangential_;
        for(std::size_t i=0;i<donors.size();++i)
            result[c]+=weights[i]*(donors[i][c]-donors.front()[c]);
        result[c]+=donors.front()[c];
        if(!std::isfinite(result[c])) throw std::runtime_error("Nonfinite velocity at a pressure opening");
    }
    return result;
}

double PressureOpening::exteriorPressure(const std::vector<NormalState>& donors) const {
    if(donors.empty() || donors.size()!=pressure_.size()) throw std::logic_error("Incomplete pressure line at a pressure opening");
    double result=0.;
    for(std::size_t i=0;i<donors.size();++i)
        result+=pressure_[i]*(donors[i].pressure-prescribed_)
               +velocityToPressure_[i]*(donors[i].velocity-donors.front().velocity);
    result+=prescribed_;
    if(!std::isfinite(result)) throw std::runtime_error("Nonfinite pressure outside a pressure opening");
    return result;
}

} // namespace SF::Boundary::ILW
