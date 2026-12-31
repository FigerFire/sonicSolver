#pragma once
/// @file SF_integratedSphere.h
/// @brief 由七列或九列体积反演三维局部球图的两项切向参数和有符号曲率，不读取网格、连通标签或初始球。
#include "SF_heightCurvature.h"
#include "methods/math/frame/SF_vector.h"
#include <limits>

namespace SF::Math::Geometry {

/// @brief 有接触线的局部单值曲面在三个轴上的一阶法向矩。轴顺序为横、横、高，距离单位为 h。
/// @details 每行依次为中心偏置、沿投影方向的法曲率与权重。给定坐标 x_i 时，前两项
///          M0+x_i M1 估计加权气相外法向分量。权重等于该轴投影到切平面后的长度平方。
///          若投影为零，不能通过此方向将表面法向一直外推到相交的壁面。
using HeightNormalMoments=std::array<std::array<double,3>,3>;

/// @brief 从指定三维柱图匹配气相平均列高的两项斜率和一个图面弯曲量。长度均以 h 归一。
/// @param[in] rows 同一代的七格柱，按 3×3 平面中的行优先顺序。对角柱图只传入参与的七列。
/// @param[out] faceMoments 非空且图面有正支撑、反演成功时写出从同一体积矩得到的法向矩。其他情形不读取该值。
/// @tparam Diagonal 0 表示九列，+1 或 −1 表示轴向十字与斜率为正或负的一对对角柱。
/// @return bend = hκ，气体在球内时为正。没有单调完整图或初估球在外角过陡时几何支撑为零。
///         正支撑内方程奇异、搜索失败或迭代耗尽返回非有限弯度，调用者应在同步前拒绝这次计算。
template<int Diagonal=0>
inline HeightCurvature integratedSphere(const std::array<std::array<double,7>,Diagonal?7:9>& rows,
                                          HeightNormalMoments* faceMoments=nullptr) {
    static_assert(Diagonal>=-1 && Diagonal<=1);
    const auto selected=[](int j) {
        return !Diagonal || (j%3-1)*(j/3-1)!=-Diagonal;
    };
    std::array<double,9> v;
    double margin;
    if constexpr(Diagonal==0) {
        if(!HeightCurvature::surfaceMeans(rows,v,margin))return {};
    } else {
        if(!HeightCurvature::monotone(rows,margin))return {};
        int k=0;
        for(int j=0;j<9;++j)if(selected(j)) {
            const auto& r=rows[k++];
            v[j]=((r[0]+r[6])+(r[1]+r[5]))+((r[2]+r[4])+r[3]);
        }
    }
    if(margin==0.)return {};
    // 正/负对角二差 = Huu + Hvv ± 2 Huv + O(h⁴)。两条对角线各自仍有二阶中心混合导数。
    const auto mixed=[](auto value,auto uu,auto ww) {
        if constexpr(Diagonal==0)return ((value(8)-value(6))-(value(2)-value(0)))*.25;
        else {
            constexpr int j=Diagonal>0?0:2;
            return ((value(j)-value(4))+(value(8-j)-value(4))-(uu+ww))*(.5*Diagonal);
        }
    };
    const double x=.5*(v[5]-v[3]),y=.5*(v[7]-v[1]);
    const double xx=(v[5]-v[4])+(v[3]-v[4]),yy=(v[7]-v[4])+(v[1]-v[4]);
    const double xy=mixed([&](int i){return v[i];},xx,yy);
    const double c2=1./(1.+x*x+y*y),c=std::sqrt(c2);
    // 斜率是观测量。在匹配前后固定图面 Hessian 的线性组合，不能用纯拉普拉斯代替。
    const double ax=(1.+y*y)*c2*c,ay=(1.+x*x)*c2*c,axy=-2.*x*y*c2*c;
    const double trace=ax*xx+ay*yy+axy*xy;
    Vector3 p{x*c,y*c,.5*trace};
    // 七列的入射角按其真实足迹评定。将球顶中心二差的首项 q0=q+(5/12)q³ 反演为初值。
    // 这只确定迭代起点和图面测度。最终 κ 仍须满足三个矩方程。
    if constexpr(Diagonal!=0)p.z/=std::sqrt(1.+(5./6.)*p.z*p.z);
    const auto extent=[&](Vector3 a) {
        if constexpr(Diagonal!=0) {
            double maximum=0.;
            for(int j=0;j<9;++j)if(selected(j)) {
                const double u=std::abs(a.x+(j%3-1)*a.z)+.5*std::abs(a.z);
                const double w=std::abs(a.y+(j/3-1)*a.z)+.5*std::abs(a.z);
                maximum=std::max(maximum,u*u+w*w);
            }
            return std::sqrt(maximum);
        }
        const double r=1.5*std::abs(a.z);
        return std::hypot(std::abs(a.x)+r,std::abs(a.y)+r);
    };
    // 外角初估倾角从 60° 到 75° 平滑退出。几何支撑只用已知数据，不能按迭代成败选图。
    constexpr double inner=.86602540378443864676,outer=.96592582628906828675;
    const double e=extent(p);
    if(e>=outer)return {};
    const double t=e<=inner?1.:(outer-e)/(outer-inner);
    const double tilt=std::min(1.,3.*c2);
    const double support=margin*tilt*tilt*t*t*(3.-2.*t);
    const auto failure=[&]() {
        return HeightCurvature{std::numeric_limits<double>::quiet_NaN(),support,c2*c2};
    };
    // 由相同投影球减去二差截断误差。球上 R=0，非球形的两项主曲率差由残余 Hessian 保留。
    const auto finish=[&](Vector3 a,double mean,double rxx,double rxy,double ryy) {
        if(faceMoments) {
            const double cos=std::sqrt(1.-(a.x*a.x+a.y*a.y));
            const double side=rows[rows.size()/2][0]==1.?1.:-1.;
            const double z=side*((v[4]-3.5)-mean);
            const double n[]={-a.x,-a.y,side*cos};
            for(int i=0;i<3;++i) {
                // t=e_i−n_i n；法曲率乘 |t|²，避免在法向平行坐标轴时除以零。
                const double u=double(i==0)-n[i]*n[0],w=double(i==1)-n[i]*n[1];
                const double m=n[(i+1)%3]*n[(i+1)%3]+n[(i+2)%3]*n[(i+2)%3];
                const double k=-m*a.z-cos*((u*rxx+2.*w*rxy)*u+w*w*ryy);
                (*faceMoments)[i]={m*n[i]-(i==2?k*z:0.),k,m};
            }
        }
        return HeightCurvature{-2.*a.z,support,c2*c2};
    };
    if(trace==0.)return faceMoments?finish(p,0.,xx,xy,yy):HeightCurvature{0.,support,c2*c2};

    // 球图斜率的法向分量 s=(p_x,p_y)+q(u,v)，q=−hκ/2。H 是相对原点的高度，
    // (c0+sqrt(1−|s|²)) H = 2 p·r + q |r|²，避免在曲率趋零时相减两个大半径。
    struct Sample {double h=0.;Vector3 derivative;};
    struct System {Vector3 residual;Vector3 dx,dy,dt;double mean=0.,rxx=0.,rxy=0.,ryy=0.;};
    const auto evaluate=[&](Vector3 a) {
        constexpr double nodes[]={-.48014492824876811584,-.39833323870681336980,-.26276620495816449291,-.09171732124782490247,
                                   .09171732124782490247,.26276620495816449291,.39833323870681336980,.48014492824876811584};
        constexpr double weights[]={.05061426814518812958,.11119051722668723527,.15685332293894364367,.18134189168918099148,
                                    .18134189168918099148,.15685332293894364367,.11119051722668723527,.05061426814518812958};
        const double c0=std::sqrt(1.-(a.x*a.x+a.y*a.y));
        std::array<Sample,9> mean{};
        for(int j=0;j<9;++j)if(selected(j)) {
            Sample& m=mean[j];
            for(int r=0;r<8;++r)for(int s=0;s<8;++s) {
                const double u=(j%3-1)+nodes[r],w=(j/3-1)+nodes[s];
                const double su=a.x+a.z*u,sw=a.y+a.z*w;
                const double cosine=std::sqrt(1.-(su*su+sw*sw));
                const double r2=u*u+w*w;
                const double H=(2.*(a.x*u+a.y*w)+a.z*r2)/(c0+cosine);
                const double mass=weights[r]*weights[s];
                m.h+=mass*H;
                // 对 2 c0 H − q H² = 2 p·r + q |r|² 隐式求导，q=0 时仍有限。
                const Vector3 gradient{u+a.x*(H/c0),w+a.y*(H/c0),.5*(r2+H*H)};
                m.derivative=m.derivative+(mass/cosine)*gradient;
            }
        }
        const auto moments=[&](auto field) {
            const auto u=(field(5)-field(3))*.5,w=(field(7)-field(1))*.5;
            const auto uu=(field(5)-field(4))+(field(3)-field(4));
            const auto ww=(field(7)-field(4))+(field(1)-field(4));
            const auto uw=mixed(field,uu,ww);
            return std::array<decltype(field(0)),3>{u,w,ax*uu+ay*ww+axy*uw};
        };
        const auto b=moments([&](int i){return mean[i].h;});
        const auto d=moments([&](int i){return mean[i].derivative;});
        System system{{b[0]-x,b[1]-y,b[2]-trace},d[0],d[1],d[2]};
        if(faceMoments) {
            const auto v0=[&](int i){return mean[i].h;};
            const double uu=(v0(5)-v0(4))+(v0(3)-v0(4));
            const double ww=(v0(7)-v0(4))+(v0(1)-v0(4));
            system.mean=v0(4);
            system.rxx=xx-uu;
            system.rxy=xy-mixed(v0,uu,ww);
            system.ryy=yy-ww;
        }
        return system;
    };
    const auto norm=[](const System& r) {
        return std::max({std::abs(r.residual.x),std::abs(r.residual.y),std::abs(r.residual.z)});
    };
    constexpr double eps=std::numeric_limits<double>::epsilon();
    const double tol=64.*eps*std::max({1.,std::abs(x),std::abs(y),std::abs(trace)});
    auto system=evaluate(p);
    for(int it=0;it<=12;++it) {
        const double error=norm(system);
        if(error<=tol)return finish(p,system.mean,system.rxx,system.rxy,system.ryy);
        const Vector3 d0=cross(system.dy,system.dt),d1=cross(system.dt,system.dx),d2=cross(system.dx,system.dy);
        const double det=dot(system.dx,d0);
        const double scale2=dot(system.dx,system.dx)*dot(system.dy,system.dy)*dot(system.dt,system.dt);
        if(!(std::abs(det)>64.*eps*std::sqrt(scale2)) || it==12)return failure();
        const auto& b=system.residual;
        const Vector3 delta=(b.x*d0+b.y*d1+b.z*d2)/det;
        bool accepted=false;
        for(double step=1.;step>=0x1p-24;step*=.5) {
            const Vector3 trial=p-step*delta;
            if(!(extent(trial)<1.))continue;
            const auto next=evaluate(trial);
            if(norm(next)<error) {
                p=trial;system=next;accepted=true;break;
            }
        }
        if(!accepted)return failure();
    }
    return failure();
}
} // namespace SF::Math::Geometry
