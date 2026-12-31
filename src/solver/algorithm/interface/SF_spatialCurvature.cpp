/// @file SF_spatialCurvature.cpp
/// @brief 立方格有限切面、局部重测距、曲率与高度列。
#include "SF_volumeSpace.h"
#include "SF_curvatureAverage.h"
#include "methods/math/geometry/SF_integratedSphere.h"
#include "methods/math/geometry/SF_contactGradient.h"
#include "methods/math/geometry/SF_jointGradient.h"
#include "methods/math/discrete/SF_compensatedDot.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <type_traits>

namespace SF::SolverAlgorithm {

SpatialVolume::Cut SpatialVolume::cut(int c,double a) const {
    return {{normal_[c],normal_[n_+c],normal_[2*n_+c]},intercept_[c],a>.5};
}

std::optional<SpatialVolume::Cut::PureTrace> SpatialVolume::opposingNormal(const Array& a,int c,Vec& gradient) const {
    const bool separated=model_.normalFit==Model::NormalFit::SeparatedSlabs;
    // 不用跨膜的格心梯度筛掉候选轴。检验单侧积分图本身的主方向，且两端都只能有这一对。
    const auto& s=grid_.stride;
    const auto partner=[&](int base,int d,Vec& first,double& tilt) {
        const int u=(d+1)%3,v=(d+2)%3;
        for(int sign:{-1,1}) {
            const int step=sign*s[d],t=base+step;
            if(!grid_.active[t] || !grid_.active[base-step] || !grid_.active[t+step] || !mixed(a[t]))continue;
            // 一侧若有两个候选面，只有跨面跳跃严格小于同侧内跳的面才能入选。
            const double left=a[base-step]-a[base],right=a[t+step]-a[t],jump=std::abs(a[base]-a[t]);
            if((left>0.)!=(right>0.) || std::abs(left)<=jump || std::abs(right)<=jump)continue;
            const bool bulkGas=left>0.;
            const double direction=bulkGas?1.:-1.;
            const auto half=[&](int cell,int e,Vec& n) {
                // 完整高度要求五列末层饱和。有限厚度积分只要求中心末层饱和，
                // 横差分以相同的三格厚度为积分域，不把偏置列的末端当成纯相。
                const bool slab=model_.normalFit==Model::NormalFit::OpposingSlabs;
                const auto bulk=[&](int j){return bulkGas?a[j]:1.-a[j];};
                const int inward=-e*s[d];
                double height[4];
                int i=0;
                for(int offset:{-s[u],s[u],-s[v],s[v],0}) {
                    const int start=cell+offset,last=start+2*inward;
                    if(!grid_.active[start] || !grid_.active[start+inward] || !grid_.active[last])return false;
                    if(separated) {
                        // 两格厚的单边体积给出切向斜率。只要求中柱内侧有同侧主体，
                        // 横柱即使已越过弯曲的泡顶也不把第三格补到积分中。
                        const double b1=bulk(start+inward);
                        if(!offset && !(b1>.5 || bulk(last)>.5))return false;
                        if(offset)height[i++]=bulk(start)+b1;
                        continue;
                    }
                    if((!slab || !offset) && a[last]!=(bulkGas?1.:0.))return false;
                    const double b0=bulk(start),b1=bulk(start+inward),b2=bulk(last);
                    if(b1<b0 || b2<b1)return false;
                    if(offset!=0)height[i++]=slab?(b0+b1)+b2:b0+b1;
                }
                n[d]=direction*e;
                n[u]=direction*.5*(height[0]-height[1]);
                n[v]=direction*.5*(height[2]-height[3]);
                if(std::abs(n[u])>=1. || std::abs(n[v])>=1.)return false;
                if(separated) {
                    // 两层平均后，主轴的片内差必须大于两个横向中心差。单泡切线附近
                    // 同一弯面也在相邻格形成局部极值，不能由轴向异号独自判为两张界面。
                    const double axial=bulk(cell+inward)-bulk(cell);
                    const double transverse=std::hypot(n[u],n[v]);
                    if(!(transverse<1. && transverse<2.*axial))return false;
                    // 紧邻满柱，且共同面处是少数相时，要求这层体积在整个共有面上有迹。
                    // 无此单侧支撑的普通格仍须用未经投影的切面通过下方判交。
                    if(bulk(cell)>.5 && bulk(cell+inward)==1.)
                        n=Cut::filmSlope(n,a[cell],{d,e,!bulkGas});
                }
                Vec unit=n;
                const double length=std::hypot(n[0],n[1],n[2]);
                for(double& x:unit)x/=length;
                const auto probe=Cut::fromFraction(unit,a[cell]);
                return separated?probe.preservesTrace(a[cell],{d,e,!bulkGas}):probe.pureFace(d,e,!bulkGas);
            };
            Vec second;
            if(half(base,sign,first) && half(t,-sign,second)) {
                if(separated) {
                    const auto square=[&](const Vec& n){return n[u]*n[u]+n[v]*n[v];};
                    tilt=square(first)+square(second);
                }
                return t;
            }
        }
        return -1;
    };
    int chosen=-1,opposite=-1;
    Vec choice{};
    // 同格多轴都可能出现极值。分侧方案只在双方都严格偏好同一面的条件下拆开；
    // 倾角以两端斜率平方和比较。两侧使用相同的加法，平局不按遍历顺序决定。
    double best=std::numeric_limits<double>::infinity();
    bool tie=false;
    for(int d=0;d<3;++d) {
        Vec candidate;
        double tilt=0.;
        const int t=partner(c,d,candidate,tilt);
        if(t<0)continue;
        if(tilt==best)tie=true;
        if(tilt>=best)continue;
        best=tilt;
        tie=false;
        chosen=d;
        opposite=t;
        choice=candidate;
    }
    if(chosen<0 || tie)return std::nullopt;
    // 同轴另一端从跳跃的严格不等式已经排除。只需查两条横轴，最大偏移仍在三层内。
    for(int d=0;d<3;++d)if(d!=chosen) {
        Vec other;
        double tilt=0.;
        if(partner(opposite,d,other,tilt)>=0 && tilt<=best)return std::nullopt;
    }
    gradient=choice;
    const int side=opposite>c?1:-1;
    return Cut::PureTrace{chosen,side,choice[chosen]*side<0.};
}

void SpatialVolume::fitPlanes(const Array& a,const Array* shift,const Array* spheres) {
    // 梯度只定方向。体积反演给出截距，预测距离本身不替换任何气量。
    const auto& s=grid_.stride;
    bool valid=true;
    std::ostringstream error;
    error<<std::setprecision(17)<<"3D interface requires a nonzero resolved normal and a representable finite cut";
    int current=-1;
    opposingCuts_=0;
    try {
        std::size_t row=0;
        for(int c:grid_.owned) {
            const Vec* prior=advectedDirection_.empty()?nullptr:&advectedDirection_[row++];
            current=c;
            if(!mixed(a[c])) {
                area_[c]=intercept_[c]=0.;
                for(int d=0;d<3;++d)normal_[d*n_+c]=0.;
                continue;
            }
            Vec gradient{};
            // 格心梯度和联合拟合读取同一个迎风预测。先对两格作差，不先构造各自舍入的 phi*。
            const auto slope=[&](int d) {
                const int l=grid_.active[c-s[d]]?c-s[d]:c,r=grid_.active[c+s[d]]?c+s[d]:c;
                Math::CompensatedDot diff(phi_[r]);
                diff.addProduct(-1.,phi_[l]);
                diff.addProduct(1.,(*shift)[r]);
                diff.addProduct(-1.,(*shift)[l]);
                return diff.value()/h_;
            };
            bool refine=model_.volumeFitPasses>0;
            std::optional<Cut::PureTrace> trace;
            if(spheres && (*spheres)[std::size_t(3)*n_+c]>0.) {
                refine=false;
                // 本次由等体积球重建的格使用解析径向；仍以实际切出体积反演 PLIC 截距。
                for(int d=0;d<3;++d)gradient[d]=(*spheres)[d*n_+c];
            } else if(model_.normalFit==Model::NormalFit::JointGradient) {
                Vec differences{};
                if(shift)for(int d=0;d<3;++d)differences[d]=slope(d);
                gradient=Math::Geometry::jointGradient(c,s,a.data(),grid_.active.data(),shift?&differences:nullptr,
                                                       prior,model_.normalHistory);
            } else if(model_.opposing() && (trace=opposingNormal(a,c,gradient))) {
                refine=refine && model_.normalFit==Model::NormalFit::SeparatedSlabs;
                ++opposingCuts_;
            } else for(int d=0;d<3;++d) {
                const int step=s[d];
                if(shift)gradient[d]=slope(d);
                else {
                    // 每个轴向差分在横截面以 [1,2,1]⊗[1,2,1] 加权。壁面两侧同一内侧迹对应 90°。
                    const int u=s[(d+1)%3],v=s[(d+2)%3];
                    double measure=0.;
                    for(int i=-1;i<=1;++i)for(int j=-1;j<=1;++j) {
                        const int t=c+(grid_.active[c+i*u]?i*u:0)+(grid_.active[c+j*v]?j*v:0);
                        // 内凹角可有两个真实面邻点而无对角点。只在有中心列的横截面定义加权平均。
                        if(!grid_.active[t])continue;
                        const int l=grid_.active[t-step]?t-step:t,r=grid_.active[t+step]?t+step:t;
                        const double weight=(i?1.:2.)*(j?1.:2.);
                        gradient[d]+=weight*(a[l]-a[r]);
                        measure+=weight;
                    }
                    if(measure!=16.)gradient[d]*=16./measure;
                }
                // 背景模板的体积差是 16 个横向权重乘跨度 2，预测距离差只有跨度 2。
                if(prior) {
                    const double w=model_.normalHistory;
                    gradient[d]=std::fma((shift?2.:32.)*w,(*prior)[d],(1.-w)*gradient[d]);
                }
            }
            const double norm=std::hypot(gradient[0],gradient[1],gradient[2]);
            if(!(norm>0. && std::isfinite(norm))) {
                error<<" gradient=("<<gradient[0]<<","<<gradient[1]<<","<<gradient[2]<<")";
                if(shift)error<<" centrePhi="<<phi_[c]<<" shift="<<(*shift)[c];
                for(int d=0;d<3;++d)for(int side:{-1,1}) {
                    const int t=c+side*s[d];
                    if(!grid_.active[t])continue;
                    error<<" [d="<<d<<" side="<<side<<" a="<<a[t];
                    if(shift)error<<" phi="<<phi_[t]<<" shift="<<(*shift)[t];
                    error<<"]";
                }
                valid=false;
                break;
            }
            for(double& x:gradient)x/=norm;
            Cut plane;
            if(refine) {
                std::array<std::optional<double>,27> support{};
                for(int k=-1;k<=1;++k)for(int j=-1;j<=1;++j)for(int i=-1;i<=1;++i) {
                    const int t=c+i*s[0]+j*s[1]+k*s[2];
                    if(trace && (trace->axis==0?i:trace->axis==1?j:k)==trace->side)continue;
                    if(grid_.active[t])support[13+i+3*j+9*k]=a[t];
                }
                plane=Cut::fitVolume(gradient,support,model_.volumeFitPasses,
                    model_.volumeFitShape==Model::VolumeFitShape::Osculating,trace);
                gradient=plane.normal;
            } else plane=Cut::fromFraction(gradient,a[c]);
            const auto inflow=inlets_.trace(c);
            if(inflow) {
                if(spheres && (*spheres)[std::size_t(3)*n_+c]>0.) {
                    if(!plane.preservesTrace(a[c],*inflow))
                        throw std::domain_error("Released spherical cut conflicts with the pure inlet trace");
                } else {
                    plane=Cut::coveringFace(gradient,a[c],*inflow);
                    gradient=plane.normal;
                }
            }
            if(model_.wallNormal==Model::WallNormal::ConstrainedPLIC) {
                std::array<int,3> sides{};
                Vec angles{};
                // 判交只读同一张原始平面。棱或顶点的零面积接触没有两相壁面迹。
                for(int d=0;d<3;++d)for(int e:{-1,1})if(!grid_.active[c+e*s[d]]) {
                    const auto& b=wall(c,d,e);
                    if((b.kind!=Kind::Slip && b.kind!=Kind::NoSlip) ||
                       plane.pureFace(d,e,true) || plane.pureFace(d,e,false))continue;
                    sides[d]=e;
                    angles[d]=b.liquidAngle;
                }
                const auto angleNormal=Math::Geometry::contactNormal(gradient,sides,angles);
                if(angleNormal!=gradient) {
                    if(spheres && (*spheres)[std::size_t(3)*n_+c]>0.) {
                        double difference=0.;
                        for(int d=0;d<3;++d)difference=std::max(difference,std::abs(gradient[d]-angleNormal[d]));
                        if(difference>32.*std::numeric_limits<double>::epsilon())
                            throw std::domain_error("Released spherical cut and wall angle prescribe different PLIC normals");
                    } else {
                        gradient=angleNormal;
                        plane=Cut::fromFraction(gradient,a[c]);
                    }
                }
            }
            if(inflow && !plane.preservesTrace(a[c],*inflow))
                throw std::domain_error("PLIC tilt or wall angle conflicts with the pure inlet trace");
            if(trace && model_.normalFit==Model::NormalFit::SeparatedSlabs &&
               !plane.preservesTrace(a[c],*trace))
                throw std::domain_error("Wall angle conflicts with the separated PLIC face");
            for(int d=0;d<3;++d)normal_[d*n_+c]=gradient[d];
            intercept_[c]=plane.depth;
            area_[c]=plane.moments().area*h_*h_;
            if(!(area_[c]>0. && std::isfinite(area_[c]))) {
                error<<" area="<<area_[c]<<" m^2";
                valid=false;
                break;
            }
        }
    } catch(const std::exception& e) {valid=false;error<<". "<<e.what();}
    if(!valid) {
        const auto i=index(current);
        error<<" at ("<<i[0]<<","<<i[1]<<","<<i[2]<<"), alpha="<<a[current]<<" predictor="<<(shift?"distance":"fraction");
    }
    require(valid,error.str().c_str());
    copy({{"space.planeNormal",normal_,3},{"space.planeDepth",intercept_}},3);
    copy({{"space.planeArea",area_}},1);
}

namespace {
std::optional<Math::Geometry::BoxCut::Edge> obstacle(
        const Math::Geometry::ChannelWindow& w,const std::array<int,3>& delta) {
    const int side=w.obstructingSide(delta);
    if(!side)return {};
    const double x=.5*w.wall-delta[w.arm],y=.5*(side<0?w.lo:w.hi)-delta[w.span];
    const int axis=3-w.arm-w.span;
    using Edge=Math::Geometry::BoxCut::Edge;
    return w.arm==(axis+1)%3?Edge{axis,w.sign,side,x,y}:Edge{axis,side,w.sign,y,x};
}
}

void SpatialVolume::bindDistanceWindows() {
    // 长度 < 3.5h 的整条路径都在 7³ 窗口内。裁去全空边层后，完整盒内两点的直线必可行。
    const auto& s=grid_.stride;
    distanceWindows_.resize(grid_.owned.size());
    constexpr auto none=std::numeric_limits<std::int64_t>::max();
    auto failure=none;
    const std::int64_t nx=grid_.size[0],ny=grid_.size[1];
    for(std::size_t row=0;row<grid_.owned.size();++row) {
        const int c=grid_.owned[row];
        const auto mask=Math::Geometry::ChannelWindow::identify<3>([&](int i,int j,int k) {
            return grid_.active[c+i*s[0]+j*s[1]+k*s[2]];
        });
        if(mask)distanceWindows_[row]=*mask;
        else {
            const auto x=index(c);
            failure=std::min(failure,x[0]+nx*(x[1]+ny*x[2]));
        }
    }
    // 活动行压缩后的编号无法还原实体缺格，用完整盒的坐标编号定位出错的模板中心。
    const auto first=runtime_.globalMinimum(failure);
    if(first!=none) {
        std::ostringstream error;
        error<<"3D interface.distancePath fluid requires a box or a single axis-extruded L or T in each active 7x7x7 distance stencil at ("
             <<first%nx<<","<<first/nx%ny<<","<<first/nx/ny<<")";
        throw std::runtime_error(error.str());
    }
}

void SpatialVolume::redistance(const Array& a,const Array* spheres) {
    // 一个格心到另一立方格的距离是到格内任意切面的严格下界。按下界递增访问，
    // 距离达到当前最小值就结束。第四层下界为 3.5h，截断带内不可能需要第四层外区。
    struct Sample {Index delta;double squared;};
    static const std::vector<Sample> neighbours=[] {
        std::vector<Sample> rows;
        for(int k=-3;k<=3;++k)for(int j=-3;j<=3;++j)for(int i=-3;i<=3;++i) {
            double lower=0.;
            for(int d:{i,j,k})if(d)lower+=(std::abs(d)-.5)*(std::abs(d)-.5);
            if(lower<band*band)rows.push_back({{i,j,k},lower});
        }
        std::stable_sort(rows.begin(),rows.end(),[](auto l,auto r){return l.squared<r.squared;});
        return rows;
    }();
    const auto& s=grid_.stride;
    // 窄带内若存在切面或跨整面的相跳，7³ 邻域内必同时存在气体和液体。沿三轴依次作位并，
    // 提前排除全纯相平台。这里只使用已经发布的相量，分区外边缘也只需要原来的三层。
    const int g=mesh_.NG();
    auto* along=phaseBits_.data();
    auto* across=along+n_;
    for(int k=g-3;k<g+mesh_.NZ()+3;++k)for(int j=g-3;j<g+mesh_.NY()+3;++j) {
        const int base=j*s[1]+k*s[2];
        for(int i=g;i<g+mesh_.NX();++i) {
            const int c=base+i;
            unsigned char bits=0;
            for(int t=c-3;t<=c+3;++t)if(grid_.active[t]) {
                bits|=unsigned(a[t]>0.) | (unsigned(a[t]<1.)<<1);
                if(const auto trace=inlets_.trace(t))bits|=trace->gas?1:2;
            }
            along[c]=bits;
        }
    }
    for(int k=g-3;k<g+mesh_.NZ()+3;++k)for(int j=g;j<g+mesh_.NY();++j) {
        const int base=j*s[1]+k*s[2];
        for(int i=g;i<g+mesh_.NX();++i) {
            const int c=base+i;
            unsigned char bits=0;
            for(int q=-3;q<=3;++q)bits|=along[c+q*s[1]];
            across[c]=bits;
        }
    }
    std::string message="3D interface could not compute finite distances to the cut polygons";
    bool valid=true;
    try {
        for(std::size_t row=0;row<grid_.owned.size();++row) {
            const int c=grid_.owned[row];
            const auto* window=distanceWindows_.empty()?nullptr:&distanceWindows_[row];
            unsigned char bits=0;
            for(int q=-3;q<=3;++q)bits|=across[c+q*s[2]];
            if(bits!=3) {
                phi_[c]=(a[c]>.5?-h_:h_)*band;
                continue;
            }
            double best=band*band;
            for(const auto& p:neighbours) {
                if(p.squared>=best)break;
                const auto& y=p.delta;
                const int t=c+y[0]*s[0]+y[1]*s[1]+y[2]*s[2];
                if(!grid_.active[t])continue;
                if(mixed(a[t])) {
                    if(spheres && (*spheres)[std::size_t(3)*n_+t]>0.) {
                        // t 与待求格 c 相差 y。球的任一混合格都给出到同一曲面的距离。
                        const auto& q=*spheres;
                        const double dist=std::hypot(q[t]-y[0],q[n_+t]-y[1],q[2*n_+t]-y[2])-
                                          q[std::size_t(3)*n_+t];
                        valid=valid && std::isfinite(dist);
                        best=std::min(best,dist*dist);
                        continue;
                    }
                    const Vec query{-double(y[0]),-double(y[1]),-double(y[2])};
                    const auto plane=cut(t,a[t]);
                    if(window)if(const auto edge=obstacle(*window,y)) {
                        best=std::min(best,plane.squaredDistanceAroundEdge(query,*edge));
                        continue;
                    }
                    const double dist=plane.distance(query);
                    if(!(dist>=0. && std::isfinite(dist)))valid=false;
                    best=std::min(best,dist*dist);
                } else {
                    // 相邻纯格或相反的纯入口迹在完整的方形面上产生相跳，不构造虚拟混合格。
                    const auto jump=[&](int d,int side) {
                        const double lower=y[d]?std::abs(y[d])-.5:0.;
                        const double normal=y[d]+side*.5;
                        const double direct=p.squared-lower*lower+normal*normal;
                        if(direct>=best)return;
                        if(window)if(auto edge=obstacle(*window,y)) {
                            Vec query{-double(y[0]),-double(y[1]),-double(y[2])};
                            // 负面查询采用 x_d→−x_d 等距坐标变换，实体开象限的方向与棱坐标一起变换。
                            if(side<0) {
                                query[d]=-query[d];
                                if(d==(edge->axis+1)%3) {edge->x=-edge->x;edge->sx=-edge->sx;}
                                if(d==(edge->axis+2)%3) {edge->y=-edge->y;edge->sy=-edge->sy;}
                            }
                            best=std::min(best,Cut::positiveFaceSquaredDistanceAroundEdge(query,d,*edge));
                            return;
                        }
                        best=direct;
                    };
                    if(const auto trace=inlets_.jump(t,a[t]))jump(trace->axis,trace->side);
                    for(int d=0;d<3;++d) {
                        if(y[d]==3)continue;
                        const int next=t+s[d];
                        if(grid_.active[next] && a[next]==1.-a[t])jump(d,1);
                    }
                }
            }
            bool gas=a[c]>.5;
            if(spheres && (*spheres)[std::size_t(3)*n_+c]>0.) {
                // 曲面穿过立方格时，占比过半与格心在气侧不等价。
                const auto& q=*spheres;
                gas=std::hypot(q[c],q[n_+c],q[2*n_+c])<q[std::size_t(3)*n_+c];
            }
            phi_[c]=(gas?-h_:h_)*std::sqrt(best);
        }
    } catch(const std::exception& e) {valid=false;message+=". ";message+=e.what();}
    require(valid,message.c_str());
    copy({{"space.signedDistance",phi_}},1);
}

void SpatialVolume::surfaceCurvature(const Array& a) {
    const auto& s=grid_.stride;
    const bool fraction=model_.curvature==Model::Curvature::FractionDivergence;
    // 供体预算已消费完。复用同一格心和面工作列，分别暂存无量纲平滑距离及单位法向的面分量。
    auto& smooth=motion_;
    auto& normalFace=target_;
    if(!fraction) {
        for(int c:grid_.owned) {
            double total=0.,weight=0.;
            for(int i=-1;i<=1;++i)for(int j=-1;j<=1;++j)for(int k=-1;k<=1;++k) {
                const int t=c+i*s[0]+j*s[1]+k*s[2];
                if(!grid_.active[t])continue;
                const double w=(i?1.:2.)*(j?1.:2.)*(k?1.:2.);
                total+=w*phi_[t];
                weight+=w;
            }
            smooth[c]=total/(weight*h_);
        }
        copy({{"space.smoothedDistance",smooth}},1);
    }
    // 历史和静态壁面迹只存在于持有格。内面所需的邻分区梯度由该分区计算后 COPY，
    // 不在另一侧以缺失的角点壁值重算。base_ 在此时还不是压力预测结果。
    const bool wet=fraction && model_.curvatureWall!=Trace::Cell;
    if(wet) {
        for(int c:grid_.owned) {
            const auto g=fractionGradient(a,c,model_.curvatureWall);
            for(int d=0;d<3;++d)base_[d*n_+c]=g[d];
        }
        copy({{"space.wettingGradient",base_,3}},1);
    }
    const auto slope=[&](int c,int d) {
        const int low=c-s[d],high=c+s[d];
        if(fraction)return wet?base_[d*n_+c]:fractionDifference(a,c,d,nullptr);
        if(!grid_.active[low])return smooth[high]-smooth[c];
        if(!grid_.active[high])return smooth[c]-smooth[low];
        return .5*(smooth[high]-smooth[low]);
    };
    for(const auto& face:projection_.faces()) {
        const int d=face.axis;
        if(face.exterior && (wall(face).kind==Kind::Slip || wall(face).kind==Kind::NoSlip)) {
            // 面数组取正坐标方向。曲率散度装配时还要乘一次外法向符号。
            const double degrees=wall(face).liquidAngle;
            normalFace[face.slot]=degrees==90.?0.:face.exterior*Math::Geometry::contactCosine(degrees);
            continue;
        }
        Vec g;
        for(int j=0;j<3;++j) {
            if(face.exterior)g[j]=slope(face.interior(),j);
            else if(j==d && !fraction)g[j]=smooth[face.upper]-smooth[face.lower];
            else g[j]=.5*(slope(face.lower,j)+slope(face.upper,j));
        }
        const double square=g[0]*g[0]+g[1]*g[1]+g[2]*g[2];
        normalFace[face.slot]=g[d]/(fraction?std::sqrt(square)+1.e-8:std::sqrt(square+1.e-16));
    }
    copyFaces({{"space.normalFace",normalFace,3}});
    // 面法向发布后平滑距离已无消费者。只有切面投影需要保留各格原始散度。
    const bool project=model_.tangentPatch();
    auto& divergence=motion_;
    using Height=Math::Geometry::HeightCurvature;
    const bool orthogonal=model_.heightBoundary==Model::HeightBoundary::OrthogonalWall;
    const bool wave=model_.heightBend==Model::HeightBend::WaveCorrected;
    const bool diagonal=model_.heightBend==Model::HeightBend::DiagonalSphere;
    const bool inverse=diagonal || model_.heightBend==Model::HeightBend::IntegratedSphere;
    bool solved=true,complete=true;
    using Moments=Math::Geometry::HeightNormalMoments;
    const bool wetting=model_.heightBoundary==Model::HeightBoundary::WettingTrace;
    Array traces(wetting?9*std::size_t(n_):0);
    const auto evaluate=[&](int c,int d,Moments* moments) {
        if(moments)*moments={};
        const int u=s[(d+1)%3],v=s[(d+2)%3];
        // 展开的是横向列的整格平均值。90° 壁处高度为偶函数，两个方向可独立反射。
        // orthogonalWall 轴向七格必须真实存在。只有 wettingTrace 允许轴向积分在纯相壁迹结束。
        // 开口、给定速度面和分块交界均不构造物理壁延拓。
        const auto transverse=[&](int t,const Index& ijk,int axis) {
            const int pos=ijk[axis],size=grid_.size[axis];
            if(pos>=0 && pos<size)return t;
            const auto& wall=model_.boundary[2*axis+(pos>=size)];
            if((wall.kind!=Kind::Slip && wall.kind!=Kind::NoSlip) || wall.liquidAngle!=90.)return t;
            const int shift=pos<0?-1-2*pos:2*(size-pos)-1;
            return t+shift*s[axis];
        };
        const auto graph=[&](auto orientation,auto extended) {
            constexpr int sign=decltype(orientation)::value;
            constexpr bool diamond=decltype(extended)::value;
            constexpr int count=diamond?13:sign?7:9;
            constexpr int reach=diamond?2:1;
            std::array<std::array<double,7>,count> rows;
            std::array<int,count> centres;
            int k=0;
            for(int j=-reach;j<=reach;++j)for(int i=-reach;i<=reach;++i) {
                if(diamond && std::abs(i)+std::abs(j)>2)continue;
                if(sign && i*j==-sign)continue;
                int t=c+i*u+j*v;
                if(orthogonal && !grid_.active[t]) {
                    const auto ijk=index(t);
                    t=transverse(t,ijk,(d+1)%3);
                    t=transverse(t,ijk,(d+2)%3);
                }
                centres[k]=t;
                bool full=grid_.active[t-3*s[d]] && grid_.active[t+3*s[d]];
                if(grid_.internalPatch)for(int w=-2;w<=2;++w)full=full && grid_.active[t+w*s[d]];
                if(full) {
                    for(int w=-3;w<=3;++w)rows[k][w+3]=a[t+w*s[d]];
                } else {
                    if(!wetting || !grid_.active[t])return Height{};
                    // 真实壁面为积分端点。端格可以是混合格，但其壁迹须由同一相完全覆盖。
                    // 截断以外的共同高度基准在差分中抵消，不能复制混合格均值到墙外。
                    rows[k][3]=a[t];
                    for(int side:{-1,1}) {
                        for(int w=1;w<=3;++w) {
                            const int next=t+side*w*s[d];
                            if(grid_.active[next]) {rows[k][3+side*w]=a[next];continue;}
                            const auto kind=wall(next-side*s[d],d,side).kind;
                            if(kind!=Kind::Slip && kind!=Kind::NoSlip)return Height{};
                            const int last=next-side*s[d];
                            double phase=a[last];
                            if(mixed(phase)) {
                                const auto plane=cut(last,phase);
                                if(plane.pureFace(d,side,true))phase=1.;
                                else if(plane.pureFace(d,side,false))phase=0.;
                                else return Height{};
                            }
                            for(;w<=3;++w)rows[k][3+side*w]=phase;
                        }
                    }
                }
                ++k;
            }
            if(model_.heightSpan!=Model::HeightSpan::FullColumn) {
                const auto full=[&](int t,int side,double phase) {
                    return mixed(a[t])?cut(t,a[t]).pureFace(d,side,phase==1.):a[t]==phase;
                };
                const auto both=[&](std::size_t row,int i,int side,double phase) {
                    // 每组对角柱各自验证共同端面，不能让不参与积分的角柱截断另一图。
                    const int t=centres[row]+(i-3)*s[d];
                    return grid_.active[t] && grid_.active[t+side*s[d]] &&
                           full(t,side,phase) && full(t+side*s[d],-side,phase);
                };
                if(!Height::boundedBranch(rows,both))return Height{};
            }
            if constexpr(diamond) {
                return Height::waveSurface(rows);
            } else {
                if constexpr(sign==0) {
                    if(!inverse)return Height::surface(rows,model_.heightBend==Model::HeightBend::SphereCorrected);
                }
                Moments fit;
                const auto result=Math::Geometry::integratedSphere<sign>(rows,moments?&fit:nullptr);
                solved=solved && std::isfinite(result.bend);
                if(moments && result.support>0. && std::isfinite(result.bend)) {
                    // 高度核的三轴依次为 u、v、d。两对角图共享轴向权重，残余 Hessian 各自计算。
                    const double amount=result.cosine4*result.support*(sign?.5:1.);
                    for(int i=0;i<3;++i)for(int j=0;j<3;++j)
                        (*moments)[(d+1+i)%3][j]+=amount*fit[i][j];
                }
                return result;
            }
        };
        if(wave)return graph(std::integral_constant<int,0>{},std::true_type{});
        if(!diagonal)return graph(std::integral_constant<int,0>{},std::false_type{});
        const auto left=graph(std::integral_constant<int,-1>{},std::false_type{});
        const auto right=graph(std::integral_constant<int,1>{},std::false_type{});
        const double mass=left.support+right.support;
        if(mass==0.)return Height{};
        // 两图共享中心五列，合成一个坐标方向的支撑。对角次序互换时权重不变。
        const double wl=left.support/mass,wr=right.support/mass;
        const double cover=std::max(left.support,right.support);
        return Height{wl*left.bend+wr*right.bend,cover,wl*left.cosine4+wr*right.cosine4};
    };
    // 轴向图只依赖 (中心格,方向) 和本次冻结的气量、切面。偏移图中心至多跨相邻一层 z。
    // 直接映射三层，标签必须完整匹配。持有格乱序时冲突只会导致重算，不改变选图、加权和错误判定。
    struct Sample {int centre=-1;Height value;};
    const std::size_t layers=inverse && model_.heightSpan==Model::HeightSpan::ShiftedBranch?
        3*std::size_t(s[2]):0;
    std::vector<Sample> saved(3*layers);
    std::vector<Moments> savedTraces(wetting?3*layers:0);
    const auto column=[&](int receiver,int c,int d) {
        const auto key=layers?d*layers+std::size_t(c)%layers:0;
        Moments current;
        auto* fit=wetting?(layers?&savedTraces[key]:&current):nullptr;
        Height value;
        if(!layers)value=evaluate(c,d,fit);
        else {
            auto& sample=saved[key];
            if(sample.centre!=c) {
                sample.value=evaluate(c,d,fit);
                sample.centre=c;
            }
            value=sample.value;
        }
        if(fit && value.support>0. && mixed(a[receiver])) {
            // 先把图心平移到接收格心。只合并矩，不能在轴向支撑尚未汇齐时取比值。
            const auto origin=index(c),target=index(receiver);
            for(int i=0;i<3;++i) {
                const auto& row=(*fit)[i];
                const auto j=std::size_t(3*i)*n_+receiver;
                traces[j]+=row[0]+row[1]*(target[i]-origin[i]);
                traces[j+n_]+=row[1];
                traces[j+2*n_]+=row[2];
            }
        }
        return value;
    };
    bool valid=true;
    for(int c:grid_.owned) {
        bool support=mixed(a[c]);
        for(int step:s)for(int t:{c-step,c+step})support=support || (grid_.active[t] && a[t]!=a[c]);
        kappa_[c]=0.;
        if(!height_.empty())height_[c]=0.;
        if(!support)continue;
        double div=0.;
        for(int d=0;d<3;++d)div+=normalFace[slot(c,d,1)]-normalFace[slot(c,d,-1)];
        kappa_[c]=div/h_;
        if(project)divergence[c]=kappa_[c];
        // 投影分子不能混入任何散度。将高度以外的份额留至第二遍统一加回。
        const double background=project && mixed(a[c])?0.:kappa_[c];
        if(!height_.empty()) {
            const std::array<Height,3> axes{column(c,c,0),column(c,c,1),column(c,c,2)};
            kappa_[c]=Height::combine(axes,background,h_,height_[c]);
            if(model_.heightSpan==Model::HeightSpan::ShiftedBranch && mixed(a[c]) && height_[c]<1.) {
                // 两个横向各移动一格，原混合格仍落在每张图的中层。
                // 九列与对角图外接 5×5×7，十三列外接 7×7×7。最远仍为第三层，不读取邻格曲率。
                std::array<Height,27> graphs{};
                int pos=0;
                for(int d=0;d<3;++d) {
                    const int u=s[(d+1)%3],v=s[(d+2)%3];
                    for(int j=-1;j<=1;++j)for(int i=-1;i<=1;++i)if(i || j)
                        graphs[pos++]=column(c,c+i*u+j*v,d);
                    graphs[24+d]=axes[d];
                }
                double part=0.;
                const double extended=Height::projected<24>(graphs,background,h_,part,2.);
                const double centre=height_[c];
                kappa_[c]=Height::combine(axes,extended,h_,height_[c]);
                height_[c]=centre+(1.-centre)*part;
            }
            if(wave && mixed(a[c]) && height_[c]!=1.)complete=false;
            valid=valid && height_[c]>=0. && height_[c]<=1.;
        }
        valid=valid && std::isfinite(kappa_[c]);
    }
    if(wave)require(complete,"3D waveCorrected requires full 13-column monotone height coverage at each mixed cell, including the two transverse layers near walls");
    require(solved && valid,inverse?
        "3D spherical height inversion requires a nonsingular converged moment solve on every supported height graph and finite total curvature":
        "3D surface normal divergence or height curvature is not representable");
    if(project)projectTangents(a,divergence,traces);
    if(wetting)applyWallFlux(a,traces);
    if(model_.averagesCurvature()) {
        const auto sample=[&](int c) {
            const auto plane=cut(c,a[c]);
            return Math::SurfaceSample<3>{plane.normal,plane.moments().centroid,{1.,1.,1.},area_[c]/(h_*h_)};
        };
        const auto publish=[&](const char* key,Array& value,Array* share) {
            if(share)copy({{key,value},{"volume.surfaceShare",*share}},1);
            else copy({{key,value}},1);
        };
        averageCurvature(grid_.stride,grid_.owned,a,kappa_,model_.correctsAverage(),
            [&](int c){return grid_.active[c]!=0;},sample,publish,
            [&](bool ok,const char* why){require(ok,why);});
    }
    if(height_.empty())copy({{"space.curvature",kappa_}},1);
    else copy({{"space.curvature",kappa_},{"space.heightWeight",height_}},1);
}

void SpatialVolume::applyWallFlux(const Array& a,const Array& traces) {
    bool valid=true;
    for(int c:grid_.owned)if(mixed(a[c]) && height_[c]>0.) {
        const auto plane=cut(c,a[c]);
        for(int d=0;d<3;++d)for(int e:{-1,1})if(!grid_.active[c+e*grid_.stride[d]]) {
            const auto& b=wall(c,d,e);
            if((b.kind!=Kind::Slip && b.kind!=Kind::NoSlip) ||
               plane.pureFace(d,e,true) || plane.pureFace(d,e,false))continue;
            const auto j=std::size_t(3*d)*n_+c;
            const double norm=traces[j+2*n_];
            if(!(norm>0. && std::isfinite(norm))) {valid=false;continue;}
            // 法向先在 e/2 处求值，再投影到物理外法向。未覆盖的散度项已含相同的规定角度。
            const double fitted=(e*traces[j]+.5*traces[j+n_])/norm;
            kappa_[c]+=(height_[c]/h_)*(Math::Geometry::contactCosine(b.liquidAngle)-fitted);
            valid=valid && std::isfinite(kappa_[c]);
        }
    }
    require(valid,"3D wettingTrace requires a finite height normal and positive projected tangent measure at each two-phase wall trace");
}

void SpatialVolume::projectTangents(const Array& a,const Array& divergence,Array& traces) {
    // 散度完成后面法向已经失效，复用其三列暂存 PLIC 形心（相对于格心，单位 h）。
    // 所有接收格只读投影前的分子和份额。禁止把本遍的新曲率继续传到第二个接收格。
    auto& centroid=target_;
    bool valid=true;
    try {
        for(int c:grid_.owned)if(mixed(a[c])) {
            const auto v=cut(c,a[c]).moments().centroid;
            for(int d=0;d<3;++d)centroid[d*n_+c]=v[d];
        }
    } catch(const std::exception&) {valid=false;}
    require(valid,"3D curvature projection needs a finite centroid on every mixed cut");
    const bool normalized=model_.normalizedPatch();
    const int depth=normalized?3:2;
    const double radius2=depth*depth;
    gapCuts_=partialCuts_=0;
    minPatchMeasure_=std::numeric_limits<double>::max();
    copy({{"space.heightNumerator",kappa_},{"space.heightShare",height_},{"space.patchArea",area_},
          {"space.patchCentroid",centroid,3}},depth);
    const auto& s=grid_.stride;
    Array numerator=kappa_,weight=height_;
    // 仅写近壁接收格。待所有持有者读完旧矩后才提交，避免重复投影产生遍历次序依赖。
    using Moments=Math::Geometry::HeightNormalMoments;
    std::vector<std::pair<int,Moments>> updated;
    int missing=-1;
    if(!traces.empty())copy({{"space.heightNormalMoments",traces,9}},depth);
    for(int c:grid_.owned)if(mixed(a[c]) && height_[c]<1.) {
        double support=0.,value=0.;
        bool nearWall=false;
        if(!traces.empty())for(int step:s)nearWall=nearWall || !grid_.active[c-step] || !grid_.active[c+step];
        Moments surface{};
        const auto gather=[&](int t,const int* shift,double measure) {
            for(int d=0;d<3;++d) {
                const auto j=std::size_t(3*d)*n_+t;
                surface[d][0]+=measure*(traces[j]-shift[d]*traces[j+n_]);
                surface[d][1]+=measure*traces[j+n_];
                surface[d][2]+=measure*traces[j+2*n_];
            }
        };
        if(nearWall && height_[c]>0.) {
            const int here[]={0,0,0};
            gather(c,here,area_[c]/(h_*h_));
        }
        if(normalized) {
            if(height_[c]==0.)++gapCuts_;else ++partialCuts_;
            // 本格已知的那部分也可在缺失份额上提供一个独立曲率值。其同向面积权重恰为 A/h²。
            const double area=area_[c]/(h_*h_);
            support=area*height_[c];
            value=area*kappa_[c];
        }
        for(int k=-depth;k<=depth;++k)for(int j=-depth;j<=depth;++j)for(int i=-depth;i<=depth;++i) {
            if(!(i || j || k))continue;
            const int t=c+i*s[0]+j*s[1]+k*s[2];
            if(!grid_.active[t] || !mixed(a[t]) || height_[t]==0.)continue;
            const int delta[]={i,j,k};
            double cosine=0.,distance2=0.,offset=0.;
            for(int d=0;d<3;++d) {
                const int l=d*n_+c,r=d*n_+t;
                const double x=delta[d]+(centroid[r]-centroid[l]);
                distance2+=x*x;
                cosine+=normal_[l]*normal_[r];
                offset+=.5*(normal_[l]+normal_[r])*x;
            }
            // 两同向法向的均值在共同球面上与形心弦正交。对向膜和法向错层面片不传曲率。
            if(cosine<=0. || distance2>=radius2 || std::abs(offset)>=.5)continue;
            const double tangent=1.-4.*offset*offset;
            const double measure=(area_[t]/(h_*h_))*(1.-distance2/radius2)*cosine*cosine*tangent*tangent;
            support+=measure*height_[t];
            value+=measure*kappa_[t];
            if(nearWall)gather(t,delta,measure);
        }
        if(nearWall)updated.emplace_back(c,surface);
        if(normalized) {
            // 对非空高度测度作常量再现。不能在 S=0 时假定曲率为 0 或改用距离散度。
            if(!(support>0. && std::isfinite(support))) {
                if(missing<0)missing=c;
                valid=false;
                continue;
            }
            minPatchMeasure_=std::min(minPatchMeasure_,support);
            numerator[c]=kappa_[c]+(1.-height_[c])*(value/support);
            weight[c]=1.;
            valid=valid && std::isfinite(numerator[c]);
            continue;
        }
        // 一格切面面积为完整覆盖尺度。覆盖函数在 0 处与值一起消失，在 1 处斜率连续。
        const double coverage=support>=1.?1.:support*(2.-support);
        const double ratio=support>=1.?1./support:2.-support;
        const double rest=1.-height_[c];
        numerator[c]=kappa_[c]+rest*(ratio*value+(1.-coverage)*divergence[c]);
        weight[c]=height_[c]+rest*coverage;
        valid=valid && std::isfinite(numerator[c]) && weight[c]>=0. && weight[c]<=1.;
    }
    std::string message=normalized?
        "normalizedPatch needs finite curvature and a positive aligned height area within 3h on every mixed cell":
        "tangentPatch requires finite height curvature and unit interval support";
    if(missing>=0) {
        const auto i=index(missing);
        std::ostringstream at;
        at<<". Missing support at ("<<i[0]<<","<<i[1]<<","<<i[2]<<"), alpha="<<a[missing]
          <<", normal=("<<normal_[missing]<<","<<normal_[n_+missing]<<","<<normal_[2*n_+missing]<<")";
        message+=at.str();
    }
    require(valid,message.c_str());
    for(const auto& row:updated)for(int i=0;i<3;++i)for(int j=0;j<3;++j)
        traces[std::size_t(3*i+j)*n_+row.first]=row.second[i][j];
    height_.swap(weight);
    kappa_.swap(numerator);
}

void SpatialVolume::reconstruct(const Array& a,const Array* shift,const Array* spheres) {
    fitPlanes(a,shift,spheres);
    redistance(a,spheres);
    surfaceCurvature(a);
}

} // namespace SF::SolverAlgorithm
