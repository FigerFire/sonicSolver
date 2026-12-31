/// @file SF_bezierPatch.cpp
/// @brief 曲线 de Casteljau、三角形插值与精确多项式限制、切向幂级数反演。
#include "SF_bezierPatch.h"

namespace SF::Math::Geometry {
namespace {
Point blend(Point a,Point b,double t) { return (1.-t)*a+t*b; }
double choose(int n,int k) {
    double x=1.;
    for (int i=1;i<=k;++i) x=x*(n+1-i)/i;
    return x;
}
double basis(int n,int i,int j,UV p) {
    return choose(n,i)*choose(n-i,j)*std::pow(p.u,i)*std::pow(p.v,j)*std::pow(1.-p.u-p.v,n-i-j);
}
void agree(Point a,Point b,double tol) {
    if (!(norm(a-b)<=tol) || !std::isfinite(tol)) throw std::invalid_argument("Incompatible boundary data");
}
}
Point BezierCurve::value(double t) const {
    if (controls.empty() || !(t>=0. && t<=1.)) throw std::invalid_argument("Invalid curve or parameter");
    auto q=controls;
    for (std::size_t n=q.size();n>1;--n)
        for (std::size_t i=1;i<n;++i) q[i-1]=blend(q[i-1],q[i],t);
    return q.front();
}
Point BezierCurve::derivative(double t) const {
    if (controls.size()<2) throw std::invalid_argument("Missing curve derivative data");
    BezierCurve d;
    for (std::size_t i=1;i<controls.size();++i)
        d.controls.push_back((controls.size()-1.)*(controls[i]-controls[i-1]));
    return d.value(t);
}
BezierCurve BezierCurve::reversed() const {
    auto c=*this;
    std::reverse(c.controls.begin(),c.controls.end());
    return c;
}
BezierCurve BezierCurve::restrictTo(double a,double b) const {
    if (controls.empty() || !(0.<=a && a<b && b<=1.)) throw std::invalid_argument("Invalid curve interval");
    BezierCurve result;
    for (std::size_t j=0;j<controls.size();++j) {
        auto q=controls;
        for (std::size_t k=1;k<q.size();++k)
            for (std::size_t i=0;i<q.size()-k;++i) q[i]=blend(q[i],q[i+1],k<=j?b:a);
        result.controls.push_back(q[0]);
    }
    return result;
}
std::vector<BezierCurve> BezierCurve::spline(const std::vector<Point>& p) {
    const auto n=p.size();
    if (n<2) throw std::invalid_argument("Spline needs at least two points");
    std::vector<double> h(n-1),upper(n);
    std::vector<Point> m(n);
    for (std::size_t i=0;i+1<n;++i) {
        h[i]=norm(p[i+1]-p[i]);
        if (!(h[i]>0.)||!std::isfinite(h[i])) throw std::invalid_argument("Invalid spline chord");
    }
    // 自然端点二阶导数为零。消元矩阵严格对角占优。
    for (std::size_t i=1;i+1<n;++i) {
        double a=h[i-1],b=h[i],pivot=2.*(a+b)-a*upper[i-1];
        upper[i]=b/pivot;
        m[i]=(6.*((p[i+1]-p[i])/b-(p[i]-p[i-1])/a)-a*m[i-1])/pivot;
    }
    for (std::size_t i=n-1;i>1;--i) m[i-1]=m[i-1]-upper[i-1]*m[i];
    std::vector<BezierCurve> result;
    for (std::size_t i=0;i+1<n;++i) {
        const double s=h[i]*h[i]/18.;
        result.push_back({{p[i],blend(p[i],p[i+1],1./3.)-s*(2.*m[i]+m[i+1]),
                          blend(p[i],p[i+1],2./3.)-s*(m[i]+2.*m[i+1]),p[i+1]}});
    }
    return result;
}

BezierPatch::BezierPatch(int n):n_(n) {
    if (n<1 || n>9) throw std::invalid_argument("Bernstein degree outside 1..9");
    net_.resize((n+1)*(n+2)/2);
}
std::size_t BezierPatch::index(int i,int j) const {
    if (i<0 || j<0 || i>n_ || j>n_-i) throw std::out_of_range("Triangle control index");
    return i*(2*n_+3-i)/2+j;
}
Point BezierPatch::value(UV p) const {
    Point result{};
    for (int i=0;i<=n_;++i) for (int j=0;j<=n_-i;++j)
        result=result+basis(n_,i,j,p)*at(i,j);
    return result;
}
std::array<Point,2> BezierPatch::tangents(UV p) const {
    std::array<Point,2> t{};
    for (int i=0;i<n_;++i) for (int j=0;j<n_-i;++j) {
        const double w=n_*basis(n_-1,i,j,p);
        t[0]=t[0]+w*(at(i+1,j)-at(i,j));
        t[1]=t[1]+w*(at(i,j+1)-at(i,j));
    }
    return t;
}
BezierCurve BezierPatch::edge(int side) const {
    if (side<0||side>2) throw std::out_of_range("Invalid triangle side");
    BezierCurve c;
    for (int k=0;k<=n_;++k) c.controls.push_back(side==0?at(k,0):side==1?at(n_-k,k):at(0,n_-k));
    return c;
}
namespace {
template<class Add>
void bernsteinProduct(const BezierCurve& a,const BezierCurve& b,Add add) {
    const int m=static_cast<int>(a.controls.size())-1,n=static_cast<int>(b.controls.size())-1;
    for (int i=0;i<=m;++i) for (int j=0;j<=n;++j)
        add(i+j,choose(m,i)*choose(n,j)/choose(m+n,i+j),a.controls[i],b.controls[j]);
}
}
BezierCurve BezierPatch::edgeNormals(int side,bool reverse) const {
    if (side<0||side>2) throw std::invalid_argument("Invalid edge normal index");
    BezierCurve u,v,result;
    for (int k=0;k<n_;++k) {
        const int i=side==0?k:side==1?n_-1-k:0;
        const int j=side==0?0:side==1?k:n_-1-k;
        u.controls.push_back(n_*(at(i+1,j)-at(i,j)));
        v.controls.push_back(n_*(at(i,j+1)-at(i,j)));
    }
    result.controls.resize(2*n_-1);
    bernsteinProduct(u,v,[&](int k,double w,Point a,Point b) {
        result.controls[k]=result.controls[k]+w*cross(a,b);
    });
    return reverse?result.reversed():result;
}
double normalJumpBound(const BezierCurve& left,const BezierCurve& right,double limit) {
    if (left.controls.empty() || right.controls.empty() || !(limit>=0. && limit<=std::acos(-1.)))
        throw std::invalid_argument("Invalid normal trace or tolerance");
    const auto count=left.controls.size()+right.controls.size()-1;
    BezierCurve dots,products;
    dots.controls.resize(count);
    products.controls.resize(count);
    bernsteinProduct(left,right,[&](int k,double w,Point a,Point b) {
        dots.controls[k].x+=w*dot(a,b);
        products.controls[k]=products.controls[k]+w*cross(a,b);
    });
    const auto bound=[&](auto&& self,const BezierCurve& d,const BezierCurve& c,int depth)->double {
        double lower=d.controls.front().x,upper=0.;
        bool positive=true;
        for (std::size_t k=0;k<count;++k) {
            double x=d.controls[k].x,y=norm(c.controls[k]);
            if (!std::isfinite(x)||!std::isfinite(y)) throw std::runtime_error("Non-finite normal product");
            lower=std::min(lower,x);
            positive&=x>0.;
            upper=std::max(upper,std::atan2(y,x));
        }
        // 点积为正时，(dot,cross) 的全部系数落在半角小于 π/2 的凸锥内。
        if (positive && upper<=limit) return upper;
        auto cm=c.value(.5);
        auto dm=d.value(.5).x;
        if ((dm==0. && norm(cm)==0.) || std::atan2(norm(cm),dm)>limit)
            throw std::runtime_error("Singular tangent or normal jump exceeds tolerance");
        if (!positive && norm(cm)>0.) {
            const auto dir=unit(cm);
            double minCross=norm(cm);
            for (auto v:c.controls) minCross=std::min(minCross,dot(dir,v));
            if (minCross>0. && std::atan2(minCross,lower)<=limit) return std::atan2(minCross,lower);
        }
        if (depth>=24) throw std::runtime_error("Unable to bound normal jump within tolerance");
        auto l=self(self,d.restrictTo(0.,.5),c.restrictTo(0.,.5),depth+1);
        auto r=self(self,d.restrictTo(.5,1.),c.restrictTo(.5,1.),depth+1);
        return std::max(l,r);
    };
    return bound(bound,dots,products,0);
}
void BezierPatch::setEdge(int side,const BezierCurve& c) {
    if (side<0 || side>2 || static_cast<int>(c.controls.size())!=n_+1)
        throw std::invalid_argument("Incompatible triangle edge");
    for (int k=0;k<=n_;++k) (side==0?at(k,0):side==1?at(n_-k,k):at(0,n_-k))=c.controls[k];
}
BezierPatch BezierPatch::triangle(const std::array<BezierCurve,3>& curves,double tol) {
    const int n=static_cast<int>(curves[0].controls.size())-1;
    BezierPatch patch(n);
    for (int s=0;s<3;++s) agree(curves[s].value(1.),curves[(s+1)%3].value(0.),tol);
    for (int i=1;i<n;++i) for (int j=1;j<n-i;++j)
        patch.at(i,j)=((n-i-j)*curves[0].controls[0]+i*curves[1].controls[0]+j*curves[2].controls[0])/n;
    for (int s=0;s<3;++s) patch.setEdge(s,curves[s]);
    return patch;
}
BezierPatch BezierPatch::interpolate(int n,const std::vector<Point>& samples) {
    BezierPatch result(n);
    auto count=result.net_.size();
    if (samples.size()!=count) throw std::invalid_argument("Wrong number of triangle interpolation samples");
    // 节点矩阵只取决于次数。每线程每个次数只以 QR 计算一次控制点权重。
    static thread_local std::array<Polynomial::Rows,10> weights;
    if (weights[n].empty()) {
        Polynomial::Rows columns(count),identity(count,std::vector<double>(count));
        for (int i=0;i<=n;++i) for (int j=0;j<=n-i;++j) {
            UV uv{double(i)/n,double(j)/n};
            identity[result.index(i,j)][result.index(i,j)]=1.;
            for (int a=0;a<=n;++a) for (int b=0;b<=n-a;++b)
                columns[result.index(a,b)].push_back(basis(n,a,b,uv));
        }
        weights[n]=Polynomial::leastSquaresMultiple(std::move(columns),std::move(identity),"Bernstein interpolation");
    }
    const auto origin=samples.front();
    for (std::size_t k=0;k<count;++k) {
        const auto d=samples[k]-origin;
        if (!std::isfinite(norm(d))) throw std::invalid_argument("Non-finite interpolation sample");
        for (std::size_t j=0;j<count;++j) result.net_[j]=result.net_[j]+weights[n][k][j]*d;
    }
    for (auto& point:result.net_) point=point+origin;
    return result;
}
BezierPatch BezierPatch::subpatch(UV a,UV b,UV c) const {
    BezierPatch out(n_);
    // 多仿射极化。每个控制点对 a、b、c 分别取 n-i-j、i、j 次。
    for (int i=0;i<=n_;++i) for (int j=0;j<=n_-i;++j) {
        auto q=*this;
        for (int r=0;r<n_;++r) {
            UV p=r<i?b:r<i+j?c:a;
            for (int k=0;k<n_-r;++k) for (int l=0;l<n_-r-k;++l)
                q.at(k,l)=(1.-p.u-p.v)*q.at(k,l)+p.u*q.at(k+1,l)+p.v*q.at(k,l+1);
        }
        out.at(i,j)=q.at(0,0);
    }
    return out;
}

SurfaceJet BezierPatch::jet(UV p,Point reader,double length,int degree) const {
    requireDegree(degree);
    auto origin=value(p);
    auto [du,dv]=tangents(p);
    auto n=unit(cross(du,dv));
    const double side=dot(n,reader-origin);
    if (!std::isfinite(side) || side==0.) throw std::runtime_error("Ambiguous reader at surface");
    Frame f(origin,side>0.?n:-1.*n,du,length);
    const double a=dot(du,f.x)/length,b=dot(dv,f.x)/length,c=dot(dv,f.z)/length;
    if (!(a>0.) || !(std::abs(c)>0.)) throw std::runtime_error("Singular patch parameterization");
    Series u{},v{},h{};
    u[0][0]=p.u; v[0][0]=p.v;
    u[1][0]=1./a; v[0][1]=1./c; u[0][1]=-b/(a*c);
    // 逐次反演 (u,v)→(X,Z)。在真实切平面内 Y 的一次项为零，本次参数修正只影响更高次高度。
    for (int d=2;d<=degree;++d) {
        Series w{};
        w[0][0]=1.;
        accumulate(w,u,-1.,d);
        accumulate(w,v,-1.,d);
        std::vector<Series> U(n_+1),V(n_+1),W(n_+1);
        U[0][0][0]=V[0][0][0]=W[0][0][0]=1.;
        for (int k=1;k<=n_;++k) {
            U[k]=product(U[k-1],u,d);
            V[k]=product(V[k-1],v,d);
            W[k]=product(W[k-1],w,d);
        }
        Series x{},y{},z{};
        for (int i=0;i<=n_;++i) for (int j=0;j<=n_-i;++j) {
            auto term=product(product(U[i],V[j],d),W[n_-i-j],d);
            auto q=(choose(n_,i)*choose(n_-i,j))*f.local(at(i,j));
            accumulate(x,term,q.x,d);
            accumulate(y,term,q.y,d);
            accumulate(z,term,q.z,d);
        }
        for (int i=0;i<=d;++i) {
            int j=d-i;
            v[i][j]=-z[i][j]/c;
            u[i][j]=-(x[i][j]+b*v[i][j])/a;
            h[i][j]=y[i][j];
            if (!std::isfinite(h[i][j])||!std::isfinite(u[i][j])||!std::isfinite(v[i][j]))
                throw std::runtime_error("Non-finite patch Taylor coefficients");
        }
    }
    return {f,h,degree};
}

namespace {
std::array<BezierPatch,2> transfinite(const BoundaryCurves& s,const BoundaryCurves* slopes,double tol) {
    const int count=slopes?4:2;
    const auto curve=[&](int direction,int k)->const BezierCurve& {
        return (k<2?s:*slopes)[2*direction+k%2];
    };
    int degree=0;
    for (int dir=0;dir<2;++dir) for (int i=0;i<count;++i) {
        auto size=curve(dir,i).controls.size();
        if (size<2 || size>7) throw std::invalid_argument("TFI needs degree 1..6 boundary curves");
        degree=std::max(degree,static_cast<int>(size)-1);
    }
    // 角点扣除项为两组基函数的乘积。即使各条边是直线，双三次 Hermite 也可能含 u³v³。
    degree=std::max(degree,count-1)+count-1;
    const auto basis1d=[&](double t) {
        if (!slopes) return std::array<double,4>{1.-t,t,0.,0.};
        return std::array<double,4>{(1.+2.*t)*(1.-t)*(1.-t),t*t*(3.-2.*t),t*(1.-t)*(1.-t),t*t*(t-1.)};
    };
    Point corner[4][4]{};
    for (int i=0;i<count;++i) for (int j=0;j<count;++j) {
        auto& row=curve(0,j);
        auto& col=curve(1,i);
        corner[i][j]=i<2?row.value(i):row.derivative(i-2);
        agree(corner[i][j],j<2?col.value(j):col.derivative(j-2),tol);
    }
    const auto piece=[&](bool second) {
        std::vector<Point> samples;
        for (int a=0;a<=degree;++a) for (int b=0;b<=degree-a;++b) {
            double u=double(second?degree-a:a)/degree,v=double(second?degree-b:b)/degree;
            auto hu=basis1d(u),hv=basis1d(v);
            Point q{};
            for (int i=0;i<count;++i) {
                q=q+hu[i]*curve(1,i).value(v)+hv[i]*curve(0,i).value(u);
                for (int j=0;j<count;++j) q=q-hu[i]*hv[j]*corner[i][j];
            }
            samples.push_back(q);
        }
        return BezierPatch::interpolate(degree,samples);
    };
    auto first=piece(false),second=piece(true);
    second.setEdge(1,first.edge(1).reversed());
    return {first,second};
}
}
std::array<BezierPatch,2> coons(const BoundaryCurves& sides,double tol) {
    return transfinite(sides,nullptr,tol);
}
std::array<BezierPatch,2> hermiteCoons(const BoundaryCurves& sides,const BoundaryCurves& d,double tol) {
    return transfinite(sides,&d,tol);
}
} // namespace SF::Math::Geometry
