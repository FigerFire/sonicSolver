/// @file SF_wallPolynomial.cpp
/// @brief 在固定局部基下对定值速度面的速度、动量和温度关系取切向 Taylor 系数。
#include "SF_wallPolynomial.h"
#include "methods/math/discrete/SF_projectionScale.h"
#include "methods/math/geometry/SF_surfaceGraph.h"
#include "methods/math/discrete/SF_repeatedProjection.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace SF::Boundary::ILW {
namespace {
using Math::Polynomial::Rows;
using Row=std::vector<double>;
using Power=std::array<int,3>;
using Series=SurfaceGraph;

using Math::Geometry::product;

double monomial(const SpacePoint& p,Power power) {
    double a=1.;
    for(int d=0;d<3;++d) for(int j=0;j<power[d];++j) a*=p[d];
    return a;
}

// Only the first two axes are active in 2D. Y always points into the reader's fluid.
std::vector<WallProjection> project(int dim,int order,double length,double mu,double impedance,
        const Series& graph,const std::vector<SpacePoint>& donors,const std::vector<SpacePoint>& targets,
        std::optional<FDM::WallTemperature> temperature,double coefficient,
        FDM::ViscousForm momentum=FDM::ViscousForm::DeviatoricStress,
        const std::vector<Math::Geometry::SurfaceJet>* walls=nullptr,
        const std::vector<FDM::WallTemperature>* laws=nullptr,double normalTransport=0.,
        std::array<double,3> force={}) {
    if ((dim!=2 && dim!=3) || order<1 || order>5 || !(length>0.) || !(mu>0.) || !(impedance>0.)
        || !std::isfinite(length) || !std::isfinite(mu) || !std::isfinite(impedance) || donors.empty())
        throw std::runtime_error("ViscousCompatibility: invalid order, donors or physical scale");
    if(!std::isfinite(normalTransport) || (normalTransport!=0. && (walls || temperature)))
        throw std::invalid_argument("Normal transport needs a constant-density prescribed velocity plane");
    for(double f:force) if(!std::isfinite(f) || (temperature && f!=0.))
        throw std::invalid_argument("The uniform pressure lift needs finite constant-density force data");
    const double transport=normalTransport/impedance,peclet=normalTransport*length/mu;
    if(!std::isfinite(transport) || !std::isfinite(peclet))
        throw std::invalid_argument("Nonfinite scaled normal advection at the velocity plane");
    using Law=FDM::WallTemperature::Law;
    const int m=order+1;
    std::vector<Power> basis;
    std::vector<std::pair<int,int>> tangents;
    for (int d=0;d<=m;++d) for(int k=0;k<=(dim==3?d:0);++k) {
        tangents.emplace_back(d-k,k);
        for(int j=0;j<=d-k;++j) basis.push_back({d-j-k,j,k});
    }
    const int n=static_cast<int>(basis.size());
    const auto count=[&](int degree){return dim==2?degree+1:(degree+1)*(degree+2)/2;};
    Rows coupled,heat,span;
    Row rhs,spanRhs;
    double reference=temperature && temperature->law==Law::FixedValue?temperature->value:0.;
    if (laws) for (auto law:*laws) if (law.law==Law::FixedValue) {
        if (reference>0. && law.value!=reference) throw std::runtime_error("Conflicting wall temperatures");
        reference=law.value;
    }
    const auto append=[&](const Series& graph,const std::optional<FDM::WallTemperature>& thermal,const Math::Geometry::Frame* frame) {
        if (graph[0][0]!=0. || graph[1][0]!=0. || graph[0][1]!=0.)
            throw std::runtime_error("Invalid tangent graph");
        const bool fixed=thermal && thermal->law==Law::FixedValue;
        if (thermal && (!std::isfinite(thermal->value) || (fixed && thermal->value<=0.)
            || (thermal->law==Law::Adiabatic && thermal->value!=0.)))
            throw std::runtime_error("Invalid prescribed wall temperature or gradient");
        const int nv=count(m),nd=count(m-2),nt=thermal?count(fixed?m:m-1):0;
        const auto base=coupled.size(),start=heat.size();
        coupled.resize(base+dim*(nv+nd),Row((dim+1)*n));
        heat.resize(start+nt,Row(n));
        if(dim==2) {
            span.assign(nv+nd,Row(n));
            if(force[2]!=0.) {
                // 二维没有展向压力梯度。常量只进入壁面动量的零次切向系数。
                spanRhs.assign(nv+nd,0.);
                spanRhs[nv]=-length*length*force[2]/mu;
                if(!std::isfinite(spanRhs[nv]))
                    throw std::runtime_error("Nonfinite scaled span force");
            }
        }
        Series coordinate[3]{};
        if (frame) {
            using Math::Geometry::Point;
            const Point axes[]={{1,0,0},{0,1,0},{0,0,1}};
            for(int d=0;d<3;++d) {
                coordinate[d][1][0]=dot(axes[d],frame->x);
                coordinate[d][0][1]=dot(axes[d],frame->z);
                Math::Geometry::accumulate(coordinate[d],graph,dot(axes[d],frame->y),m);
            }
        }
        Series slopeX{},slopeZ{};
        for(auto [i,j]:tangents) {
            if(i) slopeX[i-1][j]=i*graph[i][j];
            if(j) slopeZ[i][j-1]=j*graph[i][j];
        }
        if (walls) rhs.resize(start+nt);
        if (thermal && thermal->law==Law::FixedGradient) {
            // dT/dn=g -> T_Y-B_X T_X-B_Z T_Z = L g sqrt(1+|grad B|²).
            auto norm2=product(slopeX,slopeX,m);
            const auto z2=product(slopeZ,slopeZ,m);
            Series root{};
            root[0][0]=1.;
            for(int k=0;k<nt;++k) {
                const auto [i,j]=tangents[k];
                if(k) root[i][j]=.5*(norm2[i][j]+z2[i][j]-product(root,root,m)[i][j]);
                const double value=length*thermal->value*root[i][j];
                if (walls) rhs[start+k]=value; else rhs.push_back(value);
            }
        }
        const double ratio=mu/(length*impedance);
        for(int c=0;c<n;++c) {
            // Differentiate in the fixed ambient frame before restricting to the surface.
            const auto trace=[&](int first=-1,int second=-1) {
                auto p=basis[c];
                Series a{};
                double f=1.;
                for(int d:{first,second}) if(d>=0) {
                    if(!p[d]) return a;
                    f*=p[d]--;
                }
                if (frame) {
                    a[0][0]=f;
                    for(int d=0;d<3;++d) for(int l=0;l<p[d];++l) a=product(a,coordinate[d],m);
                    return a;
                }
                a[p[0]][p[2]]=f;
                for(int j=0;j<p[1];++j) a=product(a,graph,m);
                return a;
            };
            const auto value=trace();
            const Series grad[]={trace(0),trace(1),trace(2)};
            auto local=[&](Math::Geometry::Point axis) {
                Series result{};
                Math::Geometry::accumulate(result,grad[0],axis.x,m);
                Math::Geometry::accumulate(result,grad[1],axis.y,m);
                Math::Geometry::accumulate(result,grad[2],axis.z,m);
                return result;
            };
            auto normal=frame?local(frame->y):grad[1];
            const auto tx=product(slopeX,frame?local(frame->x):grad[0],m);
            const auto tz=product(slopeZ,frame?local(frame->z):grad[2],m);
            Series hess[3][3]{};
            for(int a=0;a<dim;++a) for(int b=0;b<dim;++b) hess[a][b]=trace(a,b);
            for(int k=0;k<nv;++k) {
                const auto [i,j]=tangents[k];
                for(int a=0;a<dim;++a) coupled[base+a*nv+k][a*n+c]=value[i][j];
                if(dim==2) span[k][c]=value[i][j];
                if(k<nt) heat[start+k][c]=fixed?value[i][j]:normal[i][j]-tx[i][j]-tz[i][j];
                if(k>=nd) continue;
                // Use only the viscous terms present in the compiled momentum balance.
                if(dim==2) {
                    span[nv+k][c]=hess[0][0][i][j]+hess[1][1][i][j];
                    if(normalTransport!=0.) span[nv+k][c]-=peclet*grad[1][i][j];
                }
                for(int a=0;a<dim;++a) {
                    auto& row=coupled[base+dim*nv+dim*k+a];
                    row[dim*n+c]=grad[a][i][j];
                    for(int b=0;b<dim;++b) {
                        if(momentum==FDM::ViscousForm::VectorLaplacian) {
                            if(a==b) {
                                double laplacian=0.;
                                for(int d=0;d<dim;++d) laplacian+=hess[d][d][i][j];
                                row[a*n+c]=-ratio*laplacian;
                            }
                        } else if(a!=b) row[b*n+c]=-ratio*hess[a][b][i][j]/3.;
                        else {
                            double stress=0.;
                            for(int d=0;d<dim;++d) stress+=(a==d?4.:3.)*hess[d][d][i][j]/3.;
                            row[a*n+c]=-ratio*stress;
                        }
                    }
                    // ∇p − μ L(U) + ρ a U_n ∂n U = 0。Y 轴指向流体，U_n 带符号。
                    if(normalTransport!=0.) row[a*n+c]+=transport*grad[1][i][j];
                }
            }
        }
    };
    if (walls) {
        for (std::size_t i=0;i<walls->size();++i) {
            const auto& wall=walls->at(i);
            if (wall.degree<m || wall.frame.length!=length ||
                !(norm(wall.frame.origin-walls->front().frame.origin)<=1.e-12*length))
                throw std::invalid_argument("Joint walls require sufficient degree, shared anchor and length");
            append(wall.graph,laws?std::optional<FDM::WallTemperature>{laws->at(i)}:temperature,&wall.frame);
        }
        Row homogeneous;
        Math::Polynomial::independentConstraints(coupled,homogeneous);
        if(temperature) Math::Polynomial::independentConstraints(heat,rhs);
    } else append(graph,temperature,nullptr);
    std::vector<WallProjection> results(targets.size());
    Rows values;
    for(const auto& target:targets) {
        auto& row=values.emplace_back(n);
        for(int c=0;c<n;++c) row[c]=monomial(target,basis[c]);
    }
    Row scale(donors.size());
    Rows samples(n,Row(donors.size()));
    for (std::size_t a=0;a<donors.size();++a) {
        const auto& p=donors[a];
        scale[a]=Math::Polynomial::projectionScale(coefficient,p[0]*p[0]+p[1]*p[1]+p[2]*p[2]);
        for (int c=0;c<n;++c) samples[c][a]=scale[a]*monomial(p,basis[c]);
    }
    const Math::Polynomial::RepeatedProjection design(std::move(samples),dim==3 && order>=3);
    const auto fit=[&](const Rows& constraints,int components,const auto& store,const Row& data=Row{}) {
        auto projection=design.projectMany(components,constraints,values,data);
        for(std::size_t l=0;l<results.size();++l) {
            auto& out=results[l];
            out.constraintError=std::max(out.constraintError,projection.constraintError);
            out.reproductionError=std::max(out.reproductionError,projection.reproductionError);
            for(int v=0;v<components;++v) {
                auto& row=projection.weights.at(l*components+v);
                double gain=0.;
                for(std::size_t a=0;a<row.size();++a) gain+=std::abs(row[a]*=scale[a/components]);
                if(!std::isfinite(gain) || gain>1.e6)
                    throw std::runtime_error("ViscousCompatibility excessive scaled amplification at target "+std::to_string(l));
                out.amplification=std::max(out.amplification,gain);
                store(out,v,std::move(row),projection.offset.at(l*components+v));
            }
        }
    };
    for(auto& out:results) {
        out.dimension=dim;
        out.impedance=impedance;
        out.fixedTemperature=reference; // Fit T - Tw so Dirichlet rows are homogeneous.
    }
    if(std::any_of(force.begin(),force.begin()+dim,[](double f){return f!=0.;})) {
        // 对 p - F·(x-x0) 投影，先减静压再除以 μ/L，不以两个大速度的相消恢复静止状态。
        const auto head=[&](const SpacePoint& point) {
            double value=0.;
            for(int d=0;d<dim;++d) value+=force[d]*(length*(point[d]-donors.front()[d]));
            if(!std::isfinite(value)) throw std::runtime_error("Nonfinite hydrostatic pressure difference");
            return value;
        };
        Row delta;
        delta.reserve(donors.size());
        for(const auto& p:donors) delta.push_back(head(p));
        for(std::size_t i=0;i<results.size();++i) {
            results[i].pressureHead=delta;
            results[i].targetHead=head(targets[i]);
        }
    }
    fit(coupled,dim+1,[](auto& out,int v,Row row,double){out.momentumPressure[v]=std::move(row);});
    if(dim==2) fit(span,1,[](auto& out,int,Row row,double offset){
        out.span=std::move(row);out.spanOffset=offset;
    },spanRhs);
    if(temperature) fit(heat,1,[](auto& out,int,Row row,double offset){
        out.thermal=std::move(row);out.thermalOffset=offset;
    },rhs);
    return results;
}
} // namespace

WallProjection wallProjection(int order,double length,double mu,double impedance,
        const WallGraph& graph,const std::vector<WallPoint>& donors,WallPoint target,
        FDM::WallTemperature thermal,double coefficient) {
    return wallProjection({order,coefficient,thermal},length,mu,impedance,graph,donors,target);
}

WallProjection wallProjection(const FDM::ViscousWallRecipe& method,double length,double mu,double impedance,
        const WallGraph& graph,const std::vector<WallPoint>& donors,WallPoint target,std::array<double,3> force) {
    Series surface{};
    for(std::size_t i=0;i<graph.size();++i) surface[i][0]=graph[i];
    std::vector<SpacePoint> points;
    for(auto p:donors) points.push_back({p.x,p.y,0.});
    auto rows=project(2,method.order,length,mu,impedance,surface,points,{{target.x,target.y,0.}},
                      method.thermal,method.coefficient,method.momentum,nullptr,nullptr,0.,force);
    return std::move(rows.front());
}

WallProjection surfaceProjection(int order,double length,double mu,double impedance,
        const SurfaceGraph& graph,const std::vector<SpacePoint>& donors,SpacePoint target,
        FDM::WallTemperature thermal,double coefficient) {
    auto rows=project(3,order,length,mu,impedance,graph,donors,{target},thermal,coefficient);
    return std::move(rows.front());
}

WallProjection jointProjection(const FDM::ViscousWallRecipe& method,double mu,double impedance,
        const std::vector<Math::Geometry::SurfaceJet>& walls,const std::vector<SpacePoint>& donors,SpacePoint target,
        std::array<double,3> force) {
    if(walls.empty()) throw std::invalid_argument("Missing immersed surface");
    auto rows=project(3,method.order,walls.front().frame.length,mu,impedance,walls.front().graph,donors,{target},
                      method.thermal,method.coefficient,method.momentum,&walls,nullptr,0.,force);
    return std::move(rows.front());
}

WallProjection jointProjection(int order,double mu,double impedance,
        const std::vector<Math::Geometry::SurfaceJet>& walls,const std::vector<FDM::WallTemperature>& laws,
        const std::vector<SpacePoint>& donors,SpacePoint target,double coefficient) {
    if (walls.empty() || walls.size()!=laws.size()) throw std::invalid_argument("Missing joint wall or law");
    auto rows=project(3,order,walls.front().frame.length,mu,impedance,walls.front().graph,donors,{target},
                      laws.front(),coefficient,FDM::ViscousForm::DeviatoricStress,&walls,&laws);
    return std::move(rows.front());
}

std::vector<WallProjection> planeProjection(int dim,const FDM::ViscousWallRecipe& method,
        double length,double mu,double impedance,const std::vector<SpacePoint>& donors,
        const std::vector<SpacePoint>& targets,double normalTransport,std::array<double,3> force) {
    return project(dim,method.order,length,mu,impedance,{},donors,targets,
                   method.thermal,method.coefficient,method.momentum,nullptr,nullptr,normalTransport,force);
}

namespace {
// 压力只以相对首个供体的差进入共同投影。表压与绝对压的合法范围由各自的消费者决定。
template<bool lifted,class Values>
WallMechanical mechanical(const WallProjection& projection,const std::vector<Values>& values) {
    const int dim=projection.dimension;
    const auto& weights=projection.momentumPressure;
    if (values.empty() || (dim!=2 && dim!=3) || weights[0].size()!=values.size()*(dim+1) ||
        (lifted && projection.pressureHead.size()!=values.size()))
        throw std::runtime_error("ViscousCompatibility needs the complete ordered donor list");
    const double p0=values.front().pressure;
    double q[4]{},spanValue=0.;
    for (std::size_t a=0;a<values.size();++a) {
        const auto& s=values[a];
        double delta=s.pressure-p0;
        if constexpr(lifted) delta-=projection.pressureHead[a];
        const double dp=delta/projection.impedance;
        for (int v=0;v<=dim;++v) {
            const auto& r=weights[v];
            const auto j=(dim+1)*a;
            double sum=r[j]*s.tangent+r[j+1]*s.normal;
            if(dim==3) sum+=r[j+2]*s.span;
            q[v]+=sum+r[j+dim]*dp;
        }
        if(dim==2) spanValue+=projection.span[a]*s.span;
    }
    if(dim==3) spanValue=q[2];
    else if(projection.spanOffset!=0.) spanValue+=projection.spanOffset;
    double pressure=p0+projection.impedance*q[dim];
    if constexpr(lifted) pressure+=projection.targetHead;
    if(!std::isfinite(q[0]) || !std::isfinite(q[1]) || !std::isfinite(spanValue) || !std::isfinite(pressure))
        throw std::runtime_error("ViscousCompatibility produced invalid velocity or non-finite pressure");
    return {q[0],q[1],spanValue,pressure};
}
} // namespace

WallMechanical WallProjection::evaluateMomentum(const std::vector<WallMechanical>& values) const {
    return pressureHead.empty()?mechanical<false>(*this,values):mechanical<true>(*this,values);
}

WallValues WallProjection::evaluate(const std::vector<WallValues>& values) const {
    if (values.empty() || values.size()!=thermal.size())
        throw std::runtime_error("ViscousCompatibility needs the complete ordered thermal donor list");
    const auto u=mechanical<false>(*this,values);
    const double t0=fixedTemperature>0.?fixedTemperature:values.front().temperature;
    double deltaT=thermalOffset;
    for (std::size_t a=0;a<values.size();++a) deltaT+=thermal[a]*(values[a].temperature-t0);
    const double temperature=t0+deltaT;
    if (!(u.pressure>0.) || !(temperature>0.) || !std::isfinite(temperature))
        throw std::runtime_error("ViscousCompatibility produced invalid velocity or non-positive/non-finite p,T");
    return {u.tangent,u.normal,u.span,u.pressure,temperature};
}

} // namespace SF::Boundary::ILW
