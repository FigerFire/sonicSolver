/// @file SF_rigidMotion.h
/// @brief 恒平移与固定世界轴转动，参考几何对应 t=0。长度 m，时间 s。
#pragma once
#include "SF_vector.h"

namespace SF::Math {
struct RigidPose {
    Vector3 origin,center,axis,translation,omega;
    double cosine=1.,sine=0.;
    /// @brief Rodrigues 变换仅作用于方向，逆变换反转正弦项。
    Vector3 rotate(Vector3 x,bool inverse=false) const {
        // Combine diagonal coefficients before multiplying coordinates. For a
        // coordinate axis its invariant component then has exactly unit scale.
        const double d=1.-cosine;
        const auto skew=cross(axis,x)*(inverse?-sine:sine);
        Vector3 result;
        for (int i=0;i<3;++i) {
            const int j=(i+1)%3,k=(i+2)%3;
            result[i]=(cosine+d*axis[i]*axis[i])*x[i]+skew[i]
                +d*axis[i]*(axis[j]*x[j]+axis[k]*x[k]);
        }
        return result;
    }
    Vector3 reference(Vector3 x) const {return origin+rotate(x-center,true);}
    Vector3 world(Vector3 x) const {return center+rotate(x-origin);}
    Vector3 velocity(Vector3 x) const {return translation+cross(omega,x-center);}
    Vector3 acceleration(Vector3 x) const {return cross(omega,cross(omega,x-center));}
};

/// @brief 单位轴通过随平移运动的中心，角速度按右手方向，单位 rad/s。
struct RigidMotion {
    Vector3 origin{},axis{0,1,0},translation{};
    double rate=0.;
    bool moving() const {return rate!=0. || norm(translation)>0.;}
    RigidPose at(double t) const {
        return {origin,origin+translation*t,axis,translation,axis*rate,std::cos(rate*t),std::sin(rate*t)};
    }
};
}
