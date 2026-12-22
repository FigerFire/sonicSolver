#pragma once
/// @file SF_surfaceGraph.h
/// @brief 在固定正交标架内构造、换基和求交六次以内的局部高度多项式。
#include "SF_surfaceTopology.h"
#include "SF_surfaceSeries.h"
#include "../discrete/SF_segmentRoots.h"
#include "../discrete/SF_constrainedProjection.h"
#include <limits>

namespace SF::Math::Geometry {
inline Point unit(Point v) {
    double l=norm(v);
    if (!(l>0.) || !std::isfinite(l)) throw std::invalid_argument("Invalid surface direction");
    return v/l;
}
/// @brief 坐标原点为物理位置，切向 X、Z 和法向 Y 采用同一正长度尺度。
struct Frame {
    Point origin,x,y,z;
    double length;
    Frame(Point p,Point normal,Point tangent,double scale):origin(p),length(scale) {
        if (!(length>0.)||!std::isfinite(length)) throw std::invalid_argument("Invalid surface scale");
        y=unit(normal);
        z=unit(cross(tangent,y));
        x=unit(cross(y,z));
    }
    Point local(Point p) const {
        auto d=(p-origin)/length;
        return {dot(x,d),dot(y,d),dot(z,d)};
    }
    Point world(Point p) const { return origin+length*(p.x*x+p.y*y+p.z*z); }
};

/// @brief 锚点位于曲面，局部高度常数和一阶项为零，系数为普通幂级数。
struct SurfaceJet {
    Frame frame;
    Series graph;
    int degree;
    /// @return 与高度同号的切平面二阶导数 (xx,xz,zz)，单位为长度的倒数。
    std::array<double,3> curvature() const {
        if (degree<2) throw std::runtime_error("Need degree two for curvature");
        return {2*graph[2][0]/frame.length,graph[1][1]/frame.length,2*graph[0][2]/frame.length};
    }
};

inline void requireDegree(int m) {
    if (m<1||m>6) throw std::invalid_argument("Surface degree must be 1..6");
}

/// @brief 对隐式函数 F(X,Y,Z)=0 逐次消去 Y。residual 返回代入当前高度后的系数，fy 为锚点法向偏导。
template<class Residual>
inline SurfaceJet implicitJet(Frame frame,int m,double fy,Residual residual) {
    requireDegree(m);
    if (!std::isfinite(fy)||fy==0.) throw std::runtime_error("Singular tangent chart");
    Series b{};
    for (int d=2;d<=m;++d) {
        auto r=residual(b,d);
        for (int i=0;i<=d;++i) {
            b[i][d-i]=-r[i][d-i]/fy;
            if (!std::isfinite(b[i][d-i])) throw std::runtime_error("Non-finite surface jet");
        }
    }
    return {frame,b,m};
}

inline void accumulate(Series& dst,const Series& src,double factor,int degree) {
    for (int i=0;i<=degree;++i) for (int j=0;j<=degree-i;++j) dst[i][j]+=factor*src[i][j];
}

/// @brief 根据原始顶点拟合的局部高度图。仅在调用者选定的单值光滑区域内使用。
class HeightPatch {
    Frame frame_;
    int m_;
    Series c_{};
    static double power(double x,int n) {
        double p=1.;
        for (int i=0;i<n;++i) p*=x;
        return p;
    }
    double partial(double x,double z,int a,int b) const {
        double v=0.;
        const auto factor=[](int n,int k){return k==0 ? 1 : k==1 ? n : n*(n-1);};
        for (int i=a;i<=m_;++i) for (int j=b;j<=m_-i;++j)
            v+=c_[i][j]*factor(i,a)*factor(j,b)*power(x,i-a)*power(z,j-b);
        return v;
    }
public:
    /// @param[in] points 物理坐标样本。曲线只拟合 X，沿 Z 挤出。保留常数和线性项，不锁定初始切平面。
    HeightPatch(Frame frame,int degree,bool curve,const std::vector<Point>& points)
        :frame_(frame),m_(degree) {
        requireDegree(m_);
        const std::size_t needed=curve?m_+1:(m_+1)*(m_+2)/2;
        if (points.size()<needed)
            throw std::invalid_argument("Geometry degree "+std::to_string(degree)+" needs "+
                std::to_string(needed)+" independent samples, got "+std::to_string(points.size())+
                ". Refine the STL or explicitly request a lower degree.");
        Polynomial::Rows columns;
        std::vector<std::pair<int,int>> powers;
        for (int i=0;i<=m_;++i) for (int j=0;j<=(curve?0:m_-i);++j) powers.emplace_back(i,j);
        columns.resize(powers.size());
        std::vector<double> rhs;
        for (auto p:points) {
            auto q=frame.local(p);
            if (!std::isfinite(norm(q))) throw std::invalid_argument("Invalid fit sample");
            const double w=1./std::sqrt(1.+q.x*q.x+(curve?0.:q.z*q.z));
            for (std::size_t k=0;k<powers.size();++k) {
                auto [i,j]=powers[k];
                columns[k].push_back(w*power(q.x,i)*power(q.z,j));
            }
            rhs.push_back(w*q.y);
        }
        auto coefficients=Polynomial::leastSquaresColumns(std::move(columns),std::move(rhs),
            "Geometry height fit ("+std::to_string(points.size())+" samples, "+std::to_string(needed)+
            " coefficients; refine the STL, enlarge the neighborhood or explicitly lower the degree)");
        for (std::size_t k=0;k<powers.size();++k) {
            auto [i,j]=powers[k];
            c_[i][j]=coefficients[k];
        }
    }
    /// @brief 沿初始标架的 Y 方向投到拟合图，保留两个参数坐标。不是欧氏最近点。
    Point lift(Point p) const {
        auto q=frame_.local(p);
        return frame_.world({q.x,partial(q.x,q.z,0,0),q.z});
    }

    /// @brief 求平面采样点到局部光滑图的法向位移，返回物理坐标向量。
    /// @pre 点须落在局部可投影邻域内。距离 Hessian 失去正定性或迭代不收敛时报错。
    /// @note 只供曲面重构采样使用，全局最近点由有限曲面查询。
    Point normalOffset(Point p) const {
        const auto q=frame_.local(p);
        // 以位移为未知数，避免近共面时用两个几乎相等的坐标相减求残差。
        double u=0.,v=0.;
        for(int iteration=0;iteration<16;++iteration) {
            const double x=q.x+u,z=q.z+v,d=partial(x,z,0,0)-q.y;
            const double hx=partial(x,z,1,0),hz=partial(x,z,0,1);
            const double a=1.+hx*hx+d*partial(x,z,2,0),b=hx*hz+d*partial(x,z,1,1);
            const double c=1.+hz*hz+d*partial(x,z,0,2),det=a*c-b*b;
            if (!(a>0. && det>0.) || !std::isfinite(det))
                throw std::runtime_error("Ambiguous normal projection onto local height graph");
            const double rx=u+d*hx,rz=v+d*hz;
            // 顶点处 d 可能小于高度多项式的求值舍入误差。驻值残差应以
            // 局部坐标与位移的共同尺度衡量，不能只相对趋近于零的 d 判停。
            const double scale=std::max({std::abs(q.x),std::abs(q.y),std::abs(q.z),
                                         std::abs(u),std::abs(v),std::abs(d)});
            if (std::max(std::abs(rx),std::abs(rz))<=16.*std::numeric_limits<double>::epsilon()*scale)
                return frame_.length*(u*frame_.x+d*frame_.y+v*frame_.z);
            u-=(c*rx-b*rz)/det;
            v-=(a*rz-b*rx)/det;
        }
        throw std::runtime_error("Normal projection onto local height graph did not converge");
    }
    /// @brief 从命中三角形的拓扑邻域重建曲面；anchor 为初始命中位置，非强制插值约束。
    static HeightPatch fromMesh(const SurfaceTopology& mesh,int face,Point anchor,
                                double scale,int degree,int rings,double maxTurn) {
        const auto& v=mesh.vertices.at(face);
        auto u=mesh.points[v[1]]-mesh.points[v[0]];
        auto n=cross(u,mesh.points[v[2]]-mesh.points[v[0]]);
        return HeightPatch(Frame(anchor,n,u,scale),degree,false,mesh.neighborhood(face,rings,maxTurn));
    }
    /// @brief 在穿越线段上的已选交点重新定向。fraction 来自本曲面的 intersections。
    SurfaceJet atIntersection(Point reader,Point target,double fraction) const {
        if (!(fraction>=0. && fraction<=1.)) throw std::invalid_argument("Invalid hit fraction");
        auto q=frame_.local(reader+fraction*(target-reader));
        return jet(q.x,q.z,reader);
    }
    /// @brief 按局部无量纲切向参数定位，换到朝向 reader 的真实切平面，保留至拟合次数。
    SurfaceJet jet(double x,double z,Point reader) const {
        auto p=frame_.world({x,partial(x,z,0,0),z});
        double dx=partial(x,z,1,0),dz=partial(x,z,0,1);
        auto n=frame_.y-dx*frame_.x-dz*frame_.z;
        const double side=dot(reader-p,n);
        if (!std::isfinite(side)||side==0.) throw std::runtime_error("Ambiguous reader side");
        Frame f(p,side>0.?n:-1.*n,frame_.x+dx*frame_.y,frame_.length);
        return implicitJet(f,m_,dot(n,f.y),[&](const Series& b,int d) {
            const auto coordinate=[&](Point axis,double offset) {
                Series s{};
                s[0][0]=offset;
                s[1][0]=dot(axis,f.x);
                s[0][1]=dot(axis,f.z);
                accumulate(s,b,dot(axis,f.y),d);
                return s;
            };
            auto r=coordinate(frame_.y,0.);
            auto u=coordinate(frame_.x,x),v=coordinate(frame_.z,z);
            Series a{};
            a[0][0]=1.;
            for (int i=0;i<=m_;++i) {
                auto t=a;
                for (int j=0;j<=m_-i;++j) {
                    accumulate(r,t,-c_[i][j],d);
                    t=product(t,v,d);
                }
                a=product(a,u,d);
            }
            return r;
        });
    }
    /// @return 线段在局部高度图上的交点参数。调用者负责约束曲面片的有效域。
    Segment::Series intersections(Point a,Point b) const {
        const auto p=frame_.local(a),d=frame_.local(b)-p;
        Series u{},v{},q{},s{};
        u[0][0]=p.x; u[1][0]=d.x;
        v[0][0]=p.z; v[1][0]=d.z;
        q[0][0]=p.y; q[1][0]=d.y;
        s[0][0]=1.;
        for (int i=0;i<=m_;++i) {
            auto t=s;
            for (int j=0;j<=m_-i;++j) {
                accumulate(q,t,-c_[i][j],m_);
                t=product(t,v,m_);
            }
            s=product(s,u,m_);
        }
        Segment::Series poly;
        for (int i=0;i<=m_;++i) poly.push_back(q[i][0]);
        if (std::all_of(poly.begin(),poly.end(),[](double c){return c==0.;}))
            throw std::runtime_error("Line lies on surface");
        return Segment::roots(poly);
    }
};
} // namespace SF::Math::Geometry
