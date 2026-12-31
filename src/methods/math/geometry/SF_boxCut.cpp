/// @file SF_boxCut.cpp
/// @brief 小相角点系的切盒积分、有限截面直达及绕棱测距、球体与余弦曲面的分片积分。

#include "SF_boxCut.h"
#include "SF_planarCut.h"
#include "SF_volumeFit.h"
#include "SF_cosineSection.h"
#include "methods/math/discrete/SF_compensatedDot.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace SF::Math::Geometry {
namespace {
using Triple=std::array<double,3>;

bool finite(const Triple& v) {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}

// u_i=1/2+sign_i*x_i。从最靠近小相的盒角起量，切面方程成为 w·u=depth。
struct Frame {
    Triple w,sign;
    double scale;

    Frame(const Triple& n,bool complement) {
        scale=std::max({std::abs(n[0]),std::abs(n[1]),std::abs(n[2])});
        if (!finite(n) || !(scale>0.))
            throw std::invalid_argument("A box cut needs a finite nonzero normal");
        for (int i=0;i<3;++i) {
            sign[i]=(n[i]<0.)!=complement ? -1. : 1.;
            w[i]=std::abs(n[i])/scale;
            if (n[i]!=0. && w[i]==0.)
                throw std::overflow_error("Box cut normal component ratio underflow");
        }
    }

    explicit Frame(const BoxCut& cut) : Frame(cut.normal,cut.complement) {
        if (!(cut.depth>0. && cut.depth<=half()))
            throw std::invalid_argument("Invalid minor-side depth in box cut");
    }

    double half() const {
        CompensatedDot sum(w[0]);
        sum.addProduct(1.,w[1]);
        sum.addProduct(1.,w[2]);
        return .5*sum.value();
    }

    // 判侧与有限面垂足共用同一个角点系残差。正值指向大相，中心切面直接消去半格平移。
    double residual(double depth,const Triple& query,Triple& q) const {
        const bool centred=depth==half();
        CompensatedDot sum(centred ? 0. : -depth);
        for (int i=0;i<3;++i) {
            q[i]=.5+sign[i]*query[i];
            sum.addProduct(w[i],centred ? sign[i]*query[i] : q[i]);
        }
        return sum.value();
    }
};

// 对 0<=a<=b<=c，在短深度 t<=半支撑上求 P(aU+bV+cW<=t)。
// 展开容斥式后再求值，避免微小系数造成两个几乎相等的立方相减。
double fraction(Triple weights,double t) {
    std::sort(weights.begin(),weights.end());
    const double a=weights[0],b=weights[1],c=weights[2];
    if (b==0.) return t/c;
    const auto corner=[&](double z) { return (z/a)*(z/b)*(z/c)/6.; };
    if (t<=a) return corner(t);
    if (t<=b) {
        const double r=a/t;
        return (t/b)*(t/c)*(.5*(1.-r)+r*r/6.);
    }
    const double excess=t-b;
    double f=excess/c+.5*((b-a)/c);
    if (excess<a) f+=corner(a-excess);
    if (a>0. && t>c) f-=corner(t-c);
    return f;
}

// 最大权为 1，f<=1/2。比较体积前乘 2^128，让极小正 f 也能进入开方、开立方。
double invert(double a,double b,double f,double half) {
    if (b==0.) return f;
    const double r=a/b,target=0x1p128*f;
    const double fa=(0x1p128*a)*r/6.;
    if (target<=fa) return (a*std::cbrt((0x1p96*target)/fa))*0x1p-32;
    const double fb=(0x1p128*b)*(.5*(1.-r)+r*r/6.);
    if (target<=fb)
        return b*(.5*r+0x1p-64*std::sqrt((2.*target-.5*fa)/b));
    if (a==0. || (1.-b>=a && target>=0x1p127*(a+b))) return f+.5*(a+b);

    // 最后一段令 x=(t-b)/a，用 f/b 消去体积尺度。单调函数的导数至少为 r/2。
    const double k=1.-b<a ? (1.-b)/a : 1.;
    const double goal=f/b;
    double lo=0.,hi=.5*(1.+k),x=hi;
    for (int step=0;step<64;++step) {
        const double u=1.-x,v=x>k ? x-k : 0.;
        const double g=.5*(1.-r)+r*x+(r*r/6.)*(u*u*u-v*v*v);
        const double residual=g-goal;
        if (std::abs(residual)<=8.*std::numeric_limits<double>::epsilon()*goal)
            return step==0 && 1.-b<a ? half : std::fma(a,x,b);
        if (residual>0.) hi=x;
        else lo=x;
        const double trial=x-residual/(r*(1.-.5*r*(u*u+v*v)));
        x=trial>lo && trial<hi ? trial : .5*(lo+hi);
    }
    throw std::runtime_error("Monotone box volume inversion did not converge");
}

// 同时保留两个端点深度。由 1 减去接近 1 的覆盖率判断空相，会漏掉极薄的界面迹。
std::array<double,2> faceDepths(const Frame& frame,double depth,int axis,int side,double m) {
    const double fixed=side==frame.sign[axis] ? frame.w[axis] : 0.;
    const double a=frame.w[(axis+1)%3],b=frame.w[(axis+2)%3];
    // 正向移动时换元 t -> 1-t。两端独立求深度，保留面或时间端点附近的薄片。
    CompensatedDot lower(0.),upper(0.);
    if (depth==frame.half()) {
        // 中心面可直接消去固定轴的半格平移，避免微小切向系数被大系数舍去。
        const double signedAxis=frame.sign[axis]*side*frame.w[axis];
        lower.addProduct(-.5,signedAxis);
        upper.addProduct(.5,signedAxis);
        for (double w : {a,b}) {
            lower.addProduct(.5,w);
            upper.addProduct(.5,w);
        }
    } else {
        lower.addProduct(1.,depth);
        lower.addProduct(-1.,fixed);
        upper.addProduct(-1.,depth);
        upper.addProduct(1.,fixed);
        upper.addProduct(1.,a);
        upper.addProduct(1.,b);
    }
    if (m>0.) lower.addProduct(1.,m);
    else upper.addProduct(-1.,m);
    return {lower.value(),upper.value()};
}

// 公共面四角的气侧余量，正值在气内。按两个全局切向的低、高端编码角号。
// 中心切面统一取两倍余量，使极小的法向分量不用先乘半格。比例不影响同一棱的截点。
std::array<double,4> gasCorners(const BoxCut& cut,int axis,int side) {
    const Frame frame(cut);
    const bool centred=cut.depth==frame.half();
    std::array<double,4> gas;
    for(int k=0;k<4;++k) {
        CompensatedDot gap(centred?0.:cut.depth);
        for(int j=0;j<3;++j) {
            const int d=(axis+j)%3;
            const int cornerSide=j==0?side:((k&j)?1:-1);
            const double end=frame.sign[d]*cornerSide;
            if(centred)gap.addProduct(-end,frame.w[d]);
            else if(end>0.)gap.addProduct(-1.,frame.w[d]);
        }
        gas[k]=cut.complement?-gap.value():gap.value();
    }
    return gas;
}

// 比较四个严格正的 double 构成的两积。归一化后主积在 [1/4,1) 内，
// 指数只差一位时移到共同尺度，再比较舍入主积和 FMA 尾数，等号只代表相切。
bool largerProduct(double a,double b,double c,double d) {
    int ea,eb,ec,ed;
    a=std::frexp(a,&ea);
    b=std::frexp(b,&eb);
    c=std::frexp(c,&ec);
    d=std::frexp(d,&ed);
    const int shift=(ea+eb)-(ec+ed);
    if(shift>=2 || shift<=-2)return shift>0;
    a=std::ldexp(a,shift);
    const double ab=a*b,cd=c*d;
    if(ab!=cd)return ab>cd;
    return std::fma(a,b,-ab)>std::fma(c,d,-cd);
}

} // namespace

BoxCut BoxCut::fromFraction(const Triple& n,double alpha) {
    if (!(alpha>0. && alpha<1.))
        throw std::invalid_argument("A box cut needs a strictly mixed gas fraction");
    const bool reverse=alpha>.5;
    const Frame frame(n,reverse);
    Triple w=frame.w;
    std::sort(w.begin(),w.end());
    const double f=reverse ? 1.-alpha : alpha;
    const double h=frame.half();
    const double t=f==.5 ? h : invert(w[0],w[1],f,h);
    if (!(t>0. && t<=h))
        throw std::overflow_error("Box cut depth cannot represent the prescribed fraction");
    return {n,t,reverse};
}

Triple BoxCut::filmSlope(const Triple& slope,double alpha,PureTrace trace) {
    const int d=trace.axis;
    const double film=trace.gas?alpha:1.-alpha;
    if(d<0 || d>2 || (trace.side!=-1 && trace.side!=1) ||
       slope[d]!=(trace.gas?-trace.side:trace.side) || !(film>0. && film<=.5))
        throw std::invalid_argument("Film slope requires the minority phase on the signed face and a unit axial component");
    const int u=(d+1)%3,v=(d+2)%3;
    // 由公共面量起，满底薄层的厚度为 film + s_u x_u + s_v x_v。
    // 四角最薄处非负等价于 |s_u|+|s_v|<=2 film，且最大厚度也不超过 1。
    const double width=std::abs(slope[u])+std::abs(slope[v]);
    if(width==0.)return slope;
    const double upper=width<=2.*film?1.:2.*film/width;
    const auto at=[&](double scale) {
        auto n=slope;
        n[u]*=scale;
        n[v]*=scale;
        return n;
    };
    const auto accepted=[&](double scale) {
        auto unit=at(scale);
        const double norm=std::hypot(unit[0],unit[1],unit[2]);
        for(double& x:unit)x/=norm;
        return fromFraction(unit,alpha).preservesTrace(alpha,trace);
    };
    // 位于角点的极限平面经归一化与小侧反演后须仍满足迹约束。
    // 在解析可行区间内用同一判据确定可表示端点，不以角度容差换取穿膜。
    if(accepted(upper))return at(upper);
    double lo=0.,hi=upper;
    while(std::nextafter(lo,hi)<hi) {
        const double mid=lo+.5*(hi-lo);
        if(accepted(mid))lo=mid;
        else hi=mid;
    }
    return at(lo);
}

BoxCut BoxCut::coveringFace(const Triple& unit,double alpha,PureTrace trace) {
    const int d=trace.axis;
    const auto original=fromFraction(unit,alpha);
    if(original.preservesTrace(alpha,trace))return original;
    const int u=(d+1)%3,v=(d+2)%3;
    const double sign=trace.gas?-trace.side:trace.side;
    const double scale=std::max(std::abs(unit[u]),std::abs(unit[v]));
    Triple n{};
    n[d]=sign;
    if(scale==0.)return fromFraction(n,alpha);
    n[u]=unit[u]/scale;
    n[v]=unit[v]/scale;
    const auto plane=[&](Triple w) {
        const double magnitude=std::hypot(w[0],w[1],w[2]);
        for(double& x:w)x/=magnitude;
        return fromFraction(w,alpha);
    };
    if(trace.gas?alpha<=.5:alpha>=.5)
        return plane(filmSlope(n,alpha,trace));

    // 多数相覆盖整面时远侧可以截顶。厚度最薄角点刚好为零的体积为
    // ∫ min(1,(|n_u| x + |n_v| y)/w) dx dy，随轴向分量 w 严格递减。
    // 0 不可行，2 ≥ 切向绝对值之和，故 2 必可行。二分只改变倾角，保留横向方位。
    const auto at=[&](double axial) {
        n[d]=sign*axial;
        return plane(n);
    };
    double lo=0.,hi=2.;
    auto best=at(hi);
    if(!best.preservesTrace(alpha,trace))
        throw std::domain_error("Cannot represent the axial bracket of a pure box-face trace");
    while(std::nextafter(lo,hi)<hi) {
        const double mid=lo+.5*(hi-lo);
        if(mid==lo || mid==hi)break;
        const auto candidate=at(mid);
        if(candidate.preservesTrace(alpha,trace)) {
            hi=mid;
            best=candidate;
        } else lo=mid;
    }
    return best;
}

bool BoxCut::preservesTrace(double alpha,PureTrace trace) const {
    const int d=trace.axis;
    if(!pureFace(d,trace.side,trace.gas))return false;
    const double film=trace.gas?alpha:1.-alpha;
    if(film>.5)return true;
    // 公开气率和法向会被独立反演。直接按未缩放分量检查最薄角点，
    // 避免除以主分量后两个不同的切面在判侧前舍入成同一张面。
    CompensatedDot corner(-std::abs(normal[(d+1)%3]));
    corner.addProduct(-1.,std::abs(normal[(d+2)%3]));
    corner.addProduct(2.*film,(trace.gas?-trace.side:trace.side)*normal[d]);
    return corner.value()>=0.;
}

BoxCut BoxCut::fitVolume(const Triple& unit,const std::array<std::optional<double>,27>& gas,
                         int passes,bool osculating,const std::optional<PureTrace>& trace) {
    if(!gas[13] || passes<1)throw std::invalid_argument("Volume fit requires the centre fraction and positive passes");
    BoxCut plane=fromFraction(unit,*gas[13]),best=plane;
    double minimum=0.;
    for(int it=0;;++it) {
        const Frame frame(plane);
        double centre2=0.;
        const auto centre=plane.moments(osculating?&centre2:nullptr).centroid;
        VolumeTangent<3> fit(plane.normal);
        const double half=frame.half();
        int count=0;
        for(int k=0;k<27;++k) {
            if(k==13 || !gas[k])continue;
            ++count;
            const Triple delta{double(k%3-1),double(k/3%3-1),double(k/9-1)};
            if(osculating) {
                if(*gas[k]>0. && *gas[k]<1.) {
                    double square;
                    const auto m=fromFraction(plane.normal,*gas[k]).moments(&square);
                    fit.addOffset(centre,centre2,m.centroid,square,delta,*gas[k]);
                }
                continue; // 只有混合格包含由实际气量唯一确定的等体积截面。
            }
            // 在小相角点系中平移同一平面。用同一侧的小体积计算误差，避免 1 - (1 - ε)。
            CompensatedDot shift(plane.depth);
            double distance2=0.;
            for(int d=0;d<3;++d) {
                shift.addProduct(-frame.sign[d]*frame.w[d],delta[d]);
                distance2+=delta[d]*delta[d];
            }
            const double level=shift.value();
            const bool flip=level>half;
            const double depth=flip?2.*half-level:level;
            const bool liquid=plane.complement!=flip;
            double small=0.;
            Triple gradient{};
            if(depth>0.) {
                small=fraction(frame.w,depth);
                if(!(small>=0. && small<=1.))throw std::domain_error("Nonrepresentable extended plane volume");
                if(it<passes) {
                    const auto m=BoxCut{plane.normal,depth,liquid}.moments();
                    for(int d=0;d<3;++d)gradient[d]=m.area*(centre[d]-delta[d]-m.centroid[d]);
                }
            }
            fit.add(liquid?(1.-*gas[k])-small:small-*gas[k],gradient,1./distance2);
        }
        if(!count)throw std::domain_error("Volume fit requires at least one active neighbour");
        if(osculating)fit.eliminateBend();
        const double error=fit.error();
        const bool feasible=!trace || plane.preservesTrace(*gas[13],*trace);
        if(!it && !feasible)throw std::invalid_argument("Initial cut violates the prescribed pure face");
        if(feasible && (!it || error<minimum)) {best=plane;minimum=error;}
        if(it==passes || (feasible && error==0.))return best;
        plane=fromFraction(fit.trial(),*gas[13]);
    }
}

bool BoxCut::minorityInStrip(int axis,int side,double width) const {
    if(axis<0 || axis>2 || (side!=-1 && side!=1))
        throw std::invalid_argument("Invalid box strip axis or side");
    const Frame frame(*this);
    return intersectsMinorStrip(depth,side==frame.sign[axis]?frame.w[axis]:0.,width);
}

bool BoxCut::pureFace(int axis,int side,bool gas) const {
    if (axis<0 || axis>2 || (side!=-1 && side!=1))
        throw std::invalid_argument("Invalid box face axis or side");
    const auto [near,far]=faceDepths(Frame(*this),depth,axis,side,0.);
    return gas==complement ? near<=0. : far<=0.;
}

bool BoxCut::overlapsGas(const BoxCut& neighbor,int axis,int side) const {
    if(axis<0 || axis>2 || (side!=-1 && side!=1))
        throw std::invalid_argument("Invalid shared box face axis or side");
    const auto a=gasCorners(*this,axis,side);
    const auto b=gasCorners(neighbor,axis,-side);
    // 两个仿射余量在面内总有共同非减方向。任一共同严格内点沿此方向
    // 可达方形边界，故只需查四条棱。反之严格重叠的棱段必能向面内延伸。
    for(int i=0;i<4;++i)if(a[i]>0. && b[i]>0.)return true;
    for(int i=0;i<4;++i)if(a[i]>0.)for(int j:{i^1,i^2})if(b[j]>0.) {
        // 两侧气区从棱的相反两端出发。交点严格错开才有正长重叠。
        if(a[j]==0. || b[i]==0. || largerProduct(a[i],b[j],-a[j],-b[i]))return true;
    }
    return false;
}

double BoxCut::sweptFace(int axis,int side,double travel) const {
    if (axis<0 || axis>2 || (side!=-1 && side!=1) || !std::isfinite(travel))
        throw std::invalid_argument("Invalid box face axis, side or projected travel");
    const Frame frame(*this);
    const double m=(complement ? -travel : travel)/frame.scale;
    if (!std::isfinite(m) || (travel!=0. && m==0.))
        throw std::overflow_error("Box cut projected travel ratio is not representable");
    const auto [near,far]=faceDepths(frame,depth,axis,side,m);
    const double a=frame.w[(axis+1)%3],b=frame.w[(axis+2)%3];
    if (near<=0.) return complement ? 1. : 0.;
    if (far<=0.) return complement ? 0. : 1.;
    const double small=fraction({a,b,std::abs(m)},std::min(near,far));
    if (!(small>=0. && small<=1.))
        throw std::overflow_error("Box swept face fraction is not representable");
    return (near<=far)!=complement ? small : 1.-small;
}

BoxCut::Moments BoxCut::moments(double* meanSquare) const {
    const Frame frame(*this);
    std::array<int,3> order{0,1,2};
    std::sort(order.begin(),order.end(),[&](int i,int j){ return frame.w[i]<frame.w[j]; });
    const auto [i,j,k]=order;
    const double a=frame.w[i],b=frame.w[j];

    // 投影到垂直最大法向分量的平面，保留 depth-1<=a*u+b*v<=depth。
    // 以下 x,y 是投影质心相对格心的偏移。按形状直接积分，以免多片求和越过整面。
    double area,x=0.,y=0.;
    if (depth<=a) {
        const double u=depth/a,v=depth/b;
        area=.5*u*v;
        x=u/3.-.5;
        y=v/3.-.5;
    } else if (depth<=b) {
        // 顶边高度从 depth/b 线性降到 (depth-a)/b，含 a=0 的矩形。
        const double total=depth/b+(depth-a)/b,r=a/b;
        area=.5*total;
        x=-r/(6.*total);
        y=-.5*((b-depth)/b)-.25*r+r*r/(12.*total);
    } else if (depth-b<a) {
        // 整面减去低端和高端两个直角三角形的面积及关于格心的一阶矩。
        const double low=depth>1. ? depth-1. : 0.,high=a-(depth-b);
        const double u=low/a,v=low/b,p=high/a,q=high/b;
        const double left=.5*u*v,right=.5*p*q;
        area=1.-left-right;
        x=(left*(.5-u/3.)-right*(.5-p/3.))/area;
        y=(left*(.5-v/3.)-right*(.5-q/3.))/area;
    } else {
        area=1.;
    }
    if (!(area>0. && area<=1.))
        throw std::overflow_error("Projected box cut area is not representable");
    if(meanSquare) {
        // 等斜率投影的面积比例是常数。三角形顶点在三个坐标轴上的增量为 u,v,w，
        // 对每个增量都有 Eλ=1/3、Eλ²=1/6。被挖去的外三角在高度方向背离格心。
        const auto triangle=[](double u,double v,double w) {
            return .75-(u+v+w)/3.+(u*u+v*v+w*w)/6.;
        };
        if(depth<=a)*meanSquare=triangle(depth/a,depth/b,depth);
        else if(depth<=b) {
            // 对 u 的边缘密度一次，截线上 v 和高度各自均匀，乘二阶矩后两点 Gauss 恰好积分。
            const auto slice=[&](double u) {
                const double t=depth-a*u,v=t/b;
                return v*((u-.5)*(u-.5)+.5-.5*(v+t)+(v*v+t*t)/3.);
            };
            constexpr double q=.28867513459481288225;
            *meanSquare=.5*(slice(.5-q)+slice(.5+q))/area;
        } else {
            const double z=depth-frame.half();
            double integral=1./6.+z*z+(a*a+b*b)/12.;
            if(depth-b<a) {
                const double low=depth>1.?depth-1.:0.,high=a-(depth-b);
                const auto removed=[&](double t) {
                    const double u=t/a,v=t/b;
                    return .5*u*v*triangle(u,v,-t);
                };
                integral-=removed(low)+removed(high);
            }
            *meanSquare=integral/area;
        }
        if(!(*meanSquare>0. && std::isfinite(*meanSquare)))
            throw std::domain_error("Invalid box cut second moment");
    }
    Moments result;
    result.area=area*std::sqrt(1.+a*a+b*b);
    if (depth!=frame.half()) {
        CompensatedDot z(depth);
        z.addProduct(-.5,1.);
        z.addProduct(-.5,a);
        z.addProduct(-.5,b);
        z.addProduct(-a,x);
        z.addProduct(-b,y);
        result.centroid[i]=frame.sign[i]*x;
        result.centroid[j]=frame.sign[j]*y;
        result.centroid[k]=frame.sign[k]*z.value();
    }
    return result;
}

int BoxCut::side(const Triple& query) const {
    for (double x:query) if (!(x>=-.5 && x<=.5))
        throw std::invalid_argument("Box cut side needs coordinates inside the closed unit cell");
    Triple q;
    const double r=Frame(*this).residual(depth,query,q);
    if (r==0.) return 0;
    return (r<0.)!=complement ? -1 : 1;
}

namespace {

// 切面在一个盒面上的闭线段。第 i 坐标固定，另两坐标 x=t-r*y，0<=r<=1。
// 两个端点从各自的盒边求交，避免靠近小相顶点时用两个几乎相等的量相减。
struct Rim {
    int i,j,k;
    double edge,t,r,lo,hi,xlo,xhi;

    Triple point(double y) const {
        Triple p;
        p[i]=edge;
        if(y<=lo) {p[j]=xlo;p[k]=lo;}
        else if(y>=hi) {p[j]=xhi;p[k]=hi;}
        else {p[j]=std::fma(-r,y,t);p[k]=y;}
        return p;
    }

    double projection(const Triple& q) const {
        return (q[k]+r*(t-q[j]))/(1.+r*r);
    }
};

// 直达与绕棱共用同一组边界。固定轴到参考点的距离在两种度量下都是下界。
template<class Visit>
void visitRim(const Frame& frame,double depth,const Triple& q,const double& best,Visit visit) {
    const auto& w=frame.w;
    for(int i=0;i<3;++i) {
        int j=(i+1)%3,k=(i+2)%3;
        if(w[j]<w[k])std::swap(j,k);
        const double a=w[j],b=w[k];
        if(a==0.)continue;
        for(double edge:{0.,1.}) {
            if(std::abs(q[i]-edge)>=best)continue;
            const double s=depth-edge*w[i];
            if(s<0. || (s>a && s-a>b))continue;
            const double t=s/a,r=b/a;
            const double lo=s>a?(s-a)/b:0.,hi=s<b?s/b:1.;
            visit(Rim{i,j,k,edge,t,r,lo,hi,s>a?1.:t,s<b?0.:(s-b)/a});
        }
    }
}

// 延续原有法向残差和有限边投影的运算顺序。判遮挡时额外保留小相角点系的最近点。
double directDistance(const Frame& frame,double depth,const Triple& query,Triple* nearest) {
    const auto& w=frame.w;
    Triple q,foot;
    const double residual=frame.residual(depth,query,q);
    double norm2=0.;
    for(int i=0;i<3;++i)norm2+=w[i]*w[i];
    const double h=residual/norm2;
    bool inside=true;
    for(int i=0;i<3;++i) {
        foot[i]=std::fma(-h,w[i],q[i]);
        if(!(foot[i]>=0. && foot[i]<=1.))inside=false;
    }
    if(inside) {
        if(nearest)*nearest=foot;
        return std::abs(residual)/std::sqrt(norm2);
    }
    double best=std::numeric_limits<double>::infinity();
    visitRim(frame,depth,q,best,[&](const Rim& line) {
        const auto p=line.point(line.projection(q));
        const int i=line.i,j=line.j,k=line.k;
        const double distance=std::hypot(q[i]-p[i],q[j]-p[j],q[k]-p[k]);
        if(distance<best) {
            best=distance;
            if(nearest)*nearest=p;
        }
    });
    if(!std::isfinite(best))
        throw std::overflow_error("Distance to finite box cut is not representable");
    return best;
}

// 反射横截面，使实体位于开第一象限。棱与格面对齐，故目标整格须处在流体闭域内。
struct EdgeQuery {
    int u,v;
    double px,py;

    EdgeQuery(const Triple& q,const BoxCut::Edge& edge) {
        if(edge.axis<0 || edge.axis>2 || (edge.sx!=-1 && edge.sx!=1) || (edge.sy!=-1 && edge.sy!=1) ||
           !finite(q) || !std::isfinite(edge.x) || !std::isfinite(edge.y) ||
           std::abs(edge.x)<.5 || std::abs(edge.y)<.5 || (edge.sx*edge.x<.5 && edge.sy*edge.y<.5))
            throw std::invalid_argument("A box distance needs a valid axial edge and a fluid target cell");
        u=(edge.axis+1)%3;
        v=(edge.axis+2)%3;
        px=edge.sx*(q[u]-edge.x);
        py=edge.sy*(q[v]-edge.y);
        if(px>0. && py>0.)throw std::invalid_argument("Distance query lies inside the solid quadrant");
        if(!std::isfinite(px) || !std::isfinite(py))
            throw std::overflow_error("Relative box edge coordinates are not representable");
    }

    // 两点在不同支路时比较线段的两个过轴参数。恰好穿棱或贴壁属于可见。
    bool blocked(double x,double y) const {
        if(px>0. && y>0.)return py==0. || x==0. || largerProduct(px,y,-py,-x);
        if(py>0. && x>0.)return px==0. || y==0. || largerProduct(py,x,-px,-y);
        return false;
    }
};

// 将棱上的折点沿轴消去后，最小化 (radius+横向半径)^2 + 轴向差^2。
// 若切面的一条边平行于横截面，或横向半径沿边为仿射函数，驻点有闭式解。
double rimParameter(const Rim& line,const Triple& origin,int axis,double radius) {
    if(line.lo==line.hi)return line.lo;
    if(line.i==axis)return line.projection(origin);
    const double fixed=line.edge-origin[line.i];
    const int transverse=line.j==axis?line.k:line.j;
    const double slope=line.j==axis?1.:-line.r;
    if(fixed==0.) {
        // 凹棱沿网格线。另一个横坐标在整格闭区间上同号，端点可恰好为零。
        const double sign=origin[transverse]<=0.?1.:-1.;
        return (origin[line.k]+line.r*(line.t-origin[line.j])-radius*sign*slope)/(1.+line.r*line.r);
    }
    const auto derivative=[&](double y) {
        const auto p=line.point(y);
        const double delta=p[transverse]-origin[transverse];
        const double base=(p[line.k]-origin[line.k])-line.r*(p[line.j]-origin[line.j]);
        const double g=std::fma(radius*slope,delta/std::hypot(fixed,delta),base);
        if(!std::isfinite(g))throw std::overflow_error("Invalid derivative of a path around an axial edge");
        return g;
    };
    double lo=line.lo,hi=line.hi;
    if(derivative(lo)>=0.)return lo;
    if(derivative(hi)<=0.)return hi;
    // 半平方的导数严格递增。曲线参数每变一单位，端点最多移动 sqrt(2) 格。
    // 直接限制剩余区间长度，目标函数的舍入平台不参与收敛判据。
    while(hi-lo>std::numeric_limits<double>::epsilon()) {
        const double mid=.5*(lo+hi);
        if(!(lo<mid && mid<hi))
            throw std::overflow_error("Cannot resolve the remaining axial edge interval");
        if(derivative(mid)>0.)hi=mid;
        else lo=mid;
    }
    return .5*(lo+hi);
}

// origin 是凹棱与过查询点横截面的交点，以下均在小相角点系内求值。
double aroundCut(const Frame& frame,double depth,const Triple& anchor,int axis,double radius) {
    Triple origin;
    const double offset=-frame.residual(depth,anchor,origin);
    const int u=(axis+1)%3,v=(axis+2)%3;
    const auto& w=frame.w;
    const double m=std::hypot(w[u],w[v]),n=w[axis],norm2=m*m+n*n;
    // 无限平面的最优横向位移沿横向法向。若其最优长度为零，折点就在截面内。
    const double magnitude=std::abs(offset);
    const double numerator=std::fma(m,magnitude,-radius*n*n);
    Triple delta{};
    if(numerator>0.) {
        const double t=std::copysign(numerator/norm2,offset);
        delta[u]=t*(w[u]/m);
        delta[v]=t*(w[v]/m);
        delta[axis]=std::copysign((magnitude+radius*m)*n/norm2,offset);
    } else if(n>0.)delta[axis]=offset/n;
    bool inside=true;
    for(int d=0;d<3;++d) {
        const double x=origin[d]+delta[d];
        if(!(x>=0. && x<=1.))inside=false;
    }
    if(inside)return std::hypot(radius+std::hypot(delta[u],delta[v]),delta[axis]);

    // 严格凸目标的无限平面解在格外时，闭多边形最优点必在边界。
    double best=std::numeric_limits<double>::infinity();
    visitRim(frame,depth,origin,best,[&](const Rim& line) {
        const auto p=line.point(rimParameter(line,origin,axis,radius));
        const double r=std::hypot(p[u]-origin[u],p[v]-origin[v]);
        const double distance=std::hypot(radius+r,p[axis]-origin[axis]);
        if(!std::isfinite(distance))throw std::overflow_error("Invalid distance to a cut around an axial edge");
        best=std::min(best,distance);
    });
    return best;
}

double checkedSquare(double length) {
    const double squared=length*length;
    if(!std::isfinite(squared) || (squared==0. && length!=0.))
        throw std::overflow_error("Squared path length around an axial edge is not representable");
    return squared;
}

} // namespace

double BoxCut::distance(const Triple& query,Triple* first) const {
    if(!finite(query))throw std::invalid_argument("Box cut needs a finite query point");
    const Frame frame(*this);
    Triple foot;
    const double length=directDistance(frame,depth,query,first?&foot:nullptr);
    if(first)for(int d=0;d<3;++d)(*first)[d]=query[d]-frame.sign[d]*(foot[d]-.5);
    return length;
}

double BoxCut::squaredDistanceAroundEdge(const Triple& query,const Edge& edge) const {
    const EdgeQuery path(query,edge);
    const Frame frame(*this);
    Triple p;
    const double direct=directDistance(frame,depth,query,&p);
    const int u=path.u,v=path.v;
    const double x=frame.sign[u]*(p[u]-(.5+frame.sign[u]*edge.x));
    const double y=frame.sign[v]*(p[v]-(.5+frame.sign[v]*edge.y));
    if(!path.blocked(edge.sx*x,edge.sy*y))return checkedSquare(direct);
    Triple anchor=query;
    anchor[u]=edge.x;
    anchor[v]=edge.y;
    return checkedSquare(aroundCut(frame,depth,anchor,edge.axis,std::hypot(path.px,path.py)));
}

double BoxCut::positiveFaceSquaredDistanceAroundEdge(const Triple& query,int faceAxis,const Edge& edge) {
    if(faceAxis<0 || faceAxis>2)throw std::invalid_argument("Invalid positive box face axis");
    const EdgeQuery path(query,edge);
    // 方形的三坐标可独立投影。保留纯相跳变在重测距中原有的下界平方运算顺序。
    const auto foot=[&](int i,double x) {
        return i==faceAxis?.5:std::max(-.5,std::min(.5,x));
    };
    const int u=path.u,v=path.v;
    const double x=edge.sx*(foot(u,query[u])-edge.x),y=edge.sy*(foot(v,query[v])-edge.y);
    if(!path.blocked(x,y)) {
        double lower=0.,axial=0.;
        for(int d=0;d<3;++d) {
            const double h=std::max(0.,std::abs(query[d])-.5);
            lower+=h*h;
            if(d==faceAxis)axial=h;
        }
        const double normal=.5-query[faceAxis];
        const double squared=lower-axial*axial+normal*normal;
        if(!(squared>=0. && std::isfinite(squared)))
            throw std::overflow_error("Squared distance to positive box face is not representable");
        return squared;
    }
    // 绕行时横向点取方形上离棱最近处，轴向点仍为原查询坐标在该闭区间的投影。
    const double r=std::hypot(foot(u,edge.x)-edge.x,foot(v,edge.y)-edge.y);
    const double dz=foot(edge.axis,query[edge.axis])-query[edge.axis];
    return checkedSquare(std::hypot(std::hypot(path.px,path.py)+r,dz));
}

namespace {

using Partition=PlanarDetail::Partition;

// 一个象限内沿坐标轴的区间 [base,base+width]，cap 是平方半径在此轴的增量。
struct Interval {
    double base,width;
    Interval low() const { return {base,0.}; }
    double cap() const { return width*(2.*base+width); }
    // 从该轴低端起量，解 delta=t*(2*base+t)，保留薄片宽度。
    double length(double delta) const {
        return base==0. ? std::sqrt(delta) : delta/(std::sqrt(base*base+delta)+base);
    }
};

std::array<Interval,2> split(double offset) {
    if (offset>=.5) return {{{offset-.5,1.},{0.,0.}}};
    return {{{0.,.5-offset},{0.,.5+offset}}};
}

// 角点到球面的平方半径余量。相切附近保留平方的低位与累加舍入。
double sphereGap(double r,Interval x,Interval y,Interval z) {
    CompensatedDot gap(0.);
    gap.addProduct(r,r);
    for (auto v : {x,y,z}) {
        gap.addProduct(-v.base,v.base);
        if (v.width!=0.) {
            gap.addProduct(-2.*v.base,v.width);
            gap.addProduct(-v.width,v.width);
        }
    }
    return gap.value();
}

// 第一象限的圆段积分。t 为左下角朝内的平方余量，e 为右上角朝外的平方余量。
// 分别积分弦下和弦上，再加减弓形，不用整片面积减去大相来获得小相。
Partition section(Interval x,Interval y,double t,double e) {
    if (!(t>0. && e>0.))
        throw std::overflow_error("Partial sphere slice has unrepresentable corner gaps");
    const double a=x.cap(),b=y.cap();
    const double tx=t<e ? t-a : b-e,ty=t<e ? t-b : a-e;
    const double left=ty>0. ? x.length(ty) : 0.,right=tx>=0. ? x.width : x.length(t);
    const double top=ty>=0. ? y.width : y.length(t),bottom=tx>0. ? y.length(tx) : 0.;
    const double outside=tx<0. ? -tx/(2.*x.base+x.width+right) : 0.;
    const double topGap=ty<0. ? -ty/(2.*y.base+y.width+top) : 0.;
    const double bottomGap=tx>0. ? e/(2.*y.base+y.width+bottom) : y.width;
    // 弦的两端在 x² 或 y² 上的差值相同，可避开相近坐标的直接相减。
    const double delta=std::min({a,b,t,e});
    const double dx=delta/(2.*x.base+left+right),dy=delta/(2.*y.base+top+bottom);
    const double r2=x.base*x.base+y.base*y.base+t;
    const double theta=2.*std::asin(.5*std::hypot(dx,dy)/std::sqrt(r2));
    const double arc=.5*r2*PlanarDetail::arcExcess(theta);
    const Partition area{left*y.width+.5*dx*(top+bottom)+arc,
                         outside*y.width+.5*dx*(topGap+bottomGap)-arc};
    if (!(area.inside>=0. && area.outside>=0.))
        throw std::overflow_error("Invalid circular segment in sphere slice");
    return area;
}

struct Node { double x,weight; };
constexpr std::array<Node,4> gauss8{{
    {.183434642495649805,.362683783378361983},{.525532409916328986,.313706645877887287},
    {.796666477413626740,.222381034453374471},{.960289856497536232,.101228536290376259}}};
constexpr std::array<Node,8> gauss16{{
    {.095012509837637440,.189450610455068496},{.281603550779258913,.182603415044923589},
    {.458016777657227386,.169156519395002538},{.617876244402643748,.149595988816576732},
    {.755404408355003034,.124628971255533872},{.865631202387831744,.095158511682492785},
    {.944575023073232576,.062253523938647893},{.989400934991649933,.027152459411754095}}};

template<std::size_t N,class F>
Partition gauss(const std::array<Node,N>& nodes,const F& f,double begin,double end) {
    const double centre=.5*(begin+end),half=.5*(end-begin);
    Partition result{};
    for (const auto& node : nodes) {
        const auto l=f(centre-half*node.x),r=f(centre+half*node.x);
        result.inside+=node.weight*(l.inside+r.inside);
        result.outside+=node.weight*(l.outside+r.outside);
    }
    return {half*result.inside,half*result.outside};
}

template<class F>
Partition integrate(const F& f,double begin,double end,int level=0) {
    const auto coarse=gauss(gauss8,f,begin,end),fine=gauss(gauss16,f,begin,end);
    const double tolerance=64.*std::numeric_limits<double>::epsilon()*(end-begin);
    if (std::abs(coarse.inside-fine.inside)<=tolerance &&
        std::abs(coarse.outside-fine.outside)<=tolerance) return fine;
    if (level>=18) throw std::runtime_error("Cell volume slice quadrature did not converge at depth 18");
    const double middle=.5*(begin+end);
    const auto l=integrate(f,begin,middle,level+1),r=integrate(f,middle,end,level+1);
    return {l.inside+r.inside,l.outside+r.outside};
}

Partition octant(double radius,Interval x,Interval y,Interval z) {
    const double t0=sphereGap(radius,x.low(),y.low(),z.low());
    const double e1=-sphereGap(radius,x,y,z);
    const double area=x.width*y.width;
    if (t0<=0.) return {0.,area*z.width};
    if (e1<=0.) return {area*z.width,0.};

    // 先解析剥离底部全满和顶部全空的平行层，再在中间的圆段区间上积分。
    const double e0=-sphereGap(radius,x,y,z.low());
    const double t1=sphereGap(radius,x.low(),y.low(),z);
    const double first=e0<0. ? z.length(-e0) : 0.,last=t1<0. ? z.length(t0) : z.width;
    const double empty=t1<0. ? -t1/(2.*z.base+z.width+last) : 0.;
    const double span=std::min({t0,e1,x.cap()+y.cap(),z.cap()})/(2.*z.base+first+last);
    if (!(span>0. && std::isfinite(span)))
        throw std::overflow_error("Invalid active sphere slice interval");
    Partition result{area*first,area*empty};
    const Interval active{z.base+first,span};
    std::array<double,4> points{0.,span};
    int count=2;
    const auto splitAt=[&](double gap) {
        if (gap>0.) {
            const double p=active.length(gap);
            if (p>0. && p<span) points[count++]=p;
        }
    };
    splitAt(e0<0. ? y.cap() : sphereGap(radius,x,y.low(),z.low()));
    splitAt(e0<0. ? x.cap() : sphereGap(radius,x.low(),y,z.low()));
    std::sort(points.begin(),points.begin()+count);
    for (int i=1;i<count;++i) {
        const double lower=points[i-1],upper=points[i],width=upper-lower;
        if (width==0.) continue;
        // 每个接触事件之间令 z 随 s²(3-2s) 变化，缓和端点平方根。
        // 左右剩余厚度各自正向计算，避免用相近的高端 z 坐标相减。
        const auto slice=[&](double s) {
            const double a=lower+width*s*s*(3.-2.*s);
            const double b=(span-upper)+width*(1.-s)*(1.-s)*(1.+2.*s);
            const double t=(t1>0. ? t1 : 0.)+b*(2.*active.base+span+a);
            const double e=(e0>0. ? e0 : 0.)+a*(2.*active.base+a);
            const auto part=section(x,y,t,e);
            const double jacobian=6.*s*(1.-s);
            return Partition{jacobian*part.inside,jacobian*part.outside};
        };
        const auto part=integrate(slice,0.,1.);
        result.inside+=width*part.inside;
        result.outside+=width*part.outside;
    }
    return result;
}

} // namespace

double sphereCellFraction(const Triple& centre,double radius) {
    if (!finite(centre) || !(radius>0. && radius*radius>0.) || !std::isfinite(radius*radius))
        throw std::invalid_argument("Invalid sphere centre or radius in unit box");
    Triple c{std::abs(centre[0]),std::abs(centre[1]),std::abs(centre[2])};
    std::sort(c.begin(),c.end());
    if (c[2]-.5>=radius) return 0.;
    if (radius<=.5-c[2]) {
        constexpr double pi=3.14159265358979323846;
        const double volume=(4.*pi/3.)*radius*radius*radius;
        if (!(volume>0.)) throw std::overflow_error("Sphere volume underflow in unit box");
        return volume;
    }
    if (c[2]+.5==c[2]-.5)
        throw std::overflow_error("Unit box width is not representable in sphere coordinates");
    const auto xs=split(c[0]),ys=split(c[1]),zs=split(c[2]);
    if (sphereGap(radius,xs[0].low(),ys[0].low(),zs[0].low())<=0.) return 0.;
    if (sphereGap(radius,xs[c[0]<.5],ys[c[1]<.5],zs[c[2]<.5])>=0.) return 1.;
    Partition volume{};
    for (const auto x : xs) {
        if (x.width==0.) continue;
        for (const auto y : ys) {
            if (y.width==0.) continue;
            for (const auto z : zs) {
                if (z.width==0.) continue;
                const auto part=octant(radius,x,y,z);
                volume.inside+=part.inside;
                volume.outside+=part.outside;
            }
        }
    }
    if (!(volume.inside>0. && volume.outside>0.) ||
        !(std::abs(volume.inside+volume.outside-1.)<=512.*std::numeric_limits<double>::epsilon()))
        throw std::runtime_error("Sphere cell volume partition did not close");
    return volume.inside<=volume.outside ? volume.inside : 1.-volume.outside;
}

double cosineProductFraction(const Triple& low,const Triple& high,double mean,double amplitude,
                             double wavelengthX,double originX,double wavelengthZ,double originZ) {
    constexpr double turn=6.28318530717958647693;
    const double dx=high[0]-low[0],dy=high[1]-low[1],dz=high[2]-low[2];
    if(!finite(low) || !finite(high) || !(dx>0. && dy>0. && dz>0. && wavelengthX>0. && wavelengthZ>0.) ||
       !std::isfinite(mean) || !std::isfinite(amplitude) || !std::isfinite(wavelengthX) || !std::isfinite(wavelengthZ) ||
       !std::isfinite(originX) || !std::isfinite(originZ) ||
       (amplitude!=0. && (dx>.5*wavelengthX || dz>.5*wavelengthZ)))
        throw std::invalid_argument("cosine.zModulation requires a finite box and at least two cells per nonconstant wavelength");
    if(mean+std::abs(amplitude)<=low[1])return 1.;
    if(mean-std::abs(amplitude)>=high[1])return 0.;
    if(amplitude==0.)return (high[1]-mean)/dy;
    const double x0=std::remainder(low[0]-originX,wavelengthX)/wavelengthX;
    const double z0=std::remainder(low[2]-originZ,wavelengthZ)/wavelengthZ;
    const double x1=x0+dx/wavelengthX,z1=z0+dz/wavelengthZ;
    if(!(x1>x0 && z1>z0))throw std::runtime_error("Unrepresentable cosine phase interval");
    // xy 截面积的分段公式仅在水平边经过 x 端点或内部极值时改变。
    // 以周为单位隔离 z 根。z0∈[-1/2,1/2]，z1≤1。±1 两个极值可多切分，不遗漏相切。
    std::array<double,32> cuts{z0,z1};
    int count=2;
    const auto insert=[&](double z){if(z>z0 && z<z1)cuts[count++]=z;};
    for(double z:{-.25,0.,.25,.5,.75})insert(z);
    for(double u:{-1.,1.,std::cos(turn*x0),std::cos(turn*x1)}) {
        const double a=amplitude*u;
        if(a==0.)continue;
        for(double y:{low[1],high[1]}) {
            const double level=(y-mean)/a;
            if(std::abs(level)>1.)continue;
            const double r=std::acos(level)/turn;
            insert(-r);insert(r);insert(1.-r);
        }
    }
    std::sort(cuts.begin(),cuts.begin()+count);
    Partition part{};
    for(int k=1;k<count;++k) {
        const double lower=cuts[k-1],width=cuts[k]-lower;
        if(width==0.)continue; // 重合的分片端点不围成体积。
        const auto slice=[&](double s) {
            const double z=lower+width*s*s*(3.-2.*s);
            const double a=amplitude*std::cos(turn*z);
            // 反射 y 后独立求下方液量，不能用 1 减去近满的气量代替薄液层。
            const double gas=cosineUpperFraction(low[0],high[0],low[1],high[1],mean,a,wavelengthX,originX);
            const double liquid=cosineUpperFraction(low[0],high[0],-high[1],-low[1],-mean,-a,wavelengthX,originX);
            if(!(gas>=0. && gas<=1. && liquid>=0. && liquid<=1.))
                throw std::runtime_error("Invalid clipped cosine section in spatial initial fraction");
            const double jacobian=6.*s*(1.-s);
            return Partition{jacobian*gas,jacobian*liquid};
        };
        const auto pair=integrate(slice,0.,1.);
        const double relative=width/(z1-z0);
        part.inside+=relative*pair.inside;
        part.outside+=relative*pair.outside;
    }
    if(!(part.inside>=0. && part.outside>=0.) ||
       !(std::abs(part.inside+part.outside-1.)<=512.*std::numeric_limits<double>::epsilon()))
        throw std::runtime_error("Cosine surface cell volume partition did not close");
    return part.inside<=part.outside?part.inside:1.-part.outside;
}

} // namespace SF::Math::Geometry
