/// @file SF_geometricTransport.cpp
/// @brief 用有向气液条带守恒输运，重建面积约束截线和正向液相的二维有符号距离。
#include "SF_geometricTransport.h"
#include "SF_curvatureAverage.h"
#include "methods/math/geometry/SF_planarCut.h"
#include "methods/math/geometry/SF_volumeFit.h"
#include "methods/math/geometry/SF_linearStrip.h"
#include "methods/math/geometry/SF_integratedArc.h"
#include "methods/math/geometry/SF_cosineSection.h"
#include "methods/math/geometry/SF_contactGradient.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <optional>
#include <sstream>

namespace SF::SolverAlgorithm {
namespace {
using Math::Geometry::PlanarCut;
using Math::Geometry::Segment2;
using Array=GeometricTransport::Array;
using Kind=FDM::InterfacePatch::Kind;
constexpr double radius=GeometricTransport::distanceBand; // 距离以 h 为单位，只有窄带包含界面定位信息。
constexpr double pi=3.14159265358979323846;
bool cutCell(double f) {return f>0. && f<1.;}

using Math::Geometry::contactCosine;

/// @brief 只对完整支撑小于一格等效直径且没有半相等值线的小团，给出二维等面积圆的有向曲率。
/// @details a、活动掩码及格宽须有三层含角区的副本。只读支撑内的相量和紧邻支撑的判定层。
/// @return 空值表示不在此投影的定义域内。正值为气泡，负值为液滴，单位 m⁻¹。
std::optional<double> circularPocket(const PlanarGrid& grid,const Array& a,int c) {
    const bool gas=a[c]<.5;
    const auto fraction=[&](int t) {return gas?a[t]:1.-a[t];};
    if(!cutCell(a[c]) || a[c]==.5)return std::nullopt;

    // 分别从每个规范格考察它所在的四邻接支撑。包围盒不超过 3×3 时，从任意成员出发
    // 到其余成员最多两层，证明周界封闭再需一层。某方向跨第四格即整团不满足尺度条件。
    const int row=grid.stride[1];
    int xl=c%row,xr=xl,yb=c/row,yt=yb,count=1;
    std::array<int,9> cells{c};
    for(int i=0;i<count;++i)for(int side=0;side<4;++side) {
        const int axis=side/2;
        const int t=cells[i]+(side%2?1:-1)*grid.stride[axis];
        if(!grid.active(t)) {
            const auto& wall=*grid.boundary(cells[i],side);
            // 只接受外相完全润湿的静止壁。此极限内相与壁面接触的平衡弧长为零。
            if(wall.kind!=Kind::NoSlip || wall.liquidAngle!=(gas?0.:180.))return std::nullopt;
            continue;
        }
        const double z=fraction(t);
        if(z==0.)continue;
        if(z>=.5)return std::nullopt;
        if(std::find(cells.begin(),cells.begin()+count,t)!=cells.begin()+count)continue;
        xl=std::min(xl,t%row);xr=std::max(xr,t%row);
        yb=std::min(yb,t/row);yt=std::max(yt,t/row);
        if(xr-xl>2 || yt-yb>2)return std::nullopt;
        cells[count++]=t;
    }
    // 所有持有者都按先 y 后 x 的同一空间顺序求和。以 h₀² 计面积，先开方再相除，
    // 避免次正规相量在算 π/A 时溢出。尺度用该支撑最窄的实际边长。
    std::sort(cells.begin(),cells.begin()+count);
    double area=0.,width=std::numeric_limits<double>::infinity();
    for(int i=0;i<count;++i) {
        const int t=cells[i];
        area+=fraction(t)*grid.weight(t);
        width=std::min({width,grid.span(t,0),grid.span(t,1)});
    }
    const double scale=width/grid.h;
    if(area>(.25*pi*scale)*scale)return std::nullopt;
    return (gas?1.:-1.)*(std::sqrt(pi)/std::sqrt(area))/grid.h;
}

/// @brief 完整 3×3 模板中心为混合格，八个实际邻格是同一纯相。没有端点阈值或人工壁外样本。
/// @details 两个调用前提是首向中间相量已 COPY 一层（含角区），且 c 为规范持有的混合格。
bool isolatedCut(const PlanarGrid& grid,const Array& a,int c) {
    if(!grid.active(c-1))return false;
    const double far=a[c-1];
    if(far!=0. && far!=1.)return false;
    for(int j=-1;j<=1;++j)for(int i=-1;i<=1;++i)if(i || j) {
        const int t=c+i+j*grid.stride[1];
        if(!grid.active(t) || a[t]!=far)return false;
    }
    return true;
}

/// q 用统一参考面积 h₀² 归一。给体几何只认识它在本格中占的比例，不读取对面格宽。
double sweepArea(const PlanarGrid& grid,int c,int d,double scaledVelocity) {
    return grid.rectilinear()?scaledVelocity*(grid.span(c,1-d)/grid.h):scaledVelocity;
}

double stripFraction(const PlanarGrid& grid,int c,int d,double scaledVelocity) {
    return sweepArea(grid,c,d,scaledVelocity)/grid.weight(c);
}

/// 切向导数，沿格号递增。完整内点取中心差，物理边界用域内单边差。
/// value(c) 由调用者返回以格距为单位的当前距离，原始和光滑距离共用活动掩码。
template<class Value>
double tangentialSlope(const PlanarGrid& grid,int c,int stride,const Value& value) {
    const bool plus=grid.active(c+stride),minus=grid.active(c-stride);
    if(grid.rectilinear()) {
        const int d=stride==grid.stride[0]?0:1;
        if(!plus && !minus)return 0.;
        if(!minus)return (value(c+stride)-value(c))*grid.h/grid.spacing(c,c+stride,d);
        if(!plus)return (value(c)-value(c-stride))*grid.h/grid.spacing(c,c-stride,d);
        const double L=grid.spacing(c,c-stride,d),R=grid.spacing(c,c+stride,d);
        return (R*((value(c)-value(c-stride))/L)+L*((value(c+stride)-value(c))/R))*grid.h/(L+R);
    }
    return (value(plus?c+stride:c)-value(minus?c-stride:c))/(plus&&minus?2.:1.);
}

/// 一张内面的局部平均合向量长度。中心及正负成对的同轴内面共享 [1,2,1] 的张量积权。
/// 仅借用已就绪的两层原始距离和掩码。邻面梯度只作几何取样，不在这里发布面通量。
double directionLength(const PlanarGrid& grid,const Array& distance,int lower,int axis) {
    const int along=grid.stride[axis],tangent=grid.stride[1-axis],mx=grid.stride[1];
    const auto value=[&](int c){return distance[c]/grid.h;};
    const auto inside=[&](int l){return grid.active(l) && grid.active(l+along);};
    const auto unit=[&](int l) {
        const int r=l+along;
        const double x=value(r)-value(l);
        const double y=.5*(tangentialSlope(grid,l,tangent,value)+tangentialSlope(grid,r,tangent,value));
        const double length=std::sqrt(x*x+y*y+1.e-16);
        return std::array<double,2>{x/length,y/length};
    };
    auto mean=unit(lower);
    double weight=4.;
    for(auto& v:mean)v*=weight;
    // 只加入完整的对称对，避免缺角或墙旁的一阶矩偏移。中心是内面，分母至少为 4。
    const auto addPair=[&](int offset,double w) {
        if(!inside(lower+offset) || !inside(lower-offset))return;
        const auto plus=unit(lower+offset),minus=unit(lower-offset);
        for(int d=0;d<2;++d)mean[d]+=w*(plus[d]+minus[d]);
        weight+=2.*w;
    };
    addPair(1,2.);addPair(mx,2.);
    addPair(1+mx,1.);addPair(1-mx,1.);
    return std::hypot(mean[0]/weight,mean[1]/weight);
}

/// 在纯相入口按朝向给定相的单位斜率外推一步，带外仍为同一距离平台。
double inletDistance(double center,double gas,double h,double width) {
    const double sign=1.-2.*gas;
    return sign*std::min(radius*h,sign*center+width);
}

/// n·r<=b 在中心单位单元中的面积。反演时同样使用三角形/梯形分段。
double fraction(double nx,double ny,double b) {
    const double u=std::max(std::abs(nx),std::abs(ny)),v=std::min(std::abs(nx),std::abs(ny));
    const double d=.5*(u+v)-std::abs(b);
    const double small=d<=0.?0.:d<v?.5*(d/u)*(d/v):(d-.5*v)/u;
    return b<0.?small:1.-small;
}

/// 把物理法向变换为给体单位方格上归一化的半平面系数。只对非零方向调用。
std::array<double,2> referenceNormal(const PlanarGrid& grid,int c,double x,double y) {
    x*=grid.span(c,0)/grid.h;
    y*=grid.span(c,1)/grid.h;
    const double magnitude=std::hypot(x,y);
    return {x/magnitude,y/magnitude};
}

/// @brief 两格都是混合格，分别位于相反的多数相中，且切向两侧实测柱高跨过共面。
/// @details 判据只读已 COPY 的相量和宽度。两端同按低格到高格访问，法向外再看一格，切向各看一格。
/// 轴向外两格为纯相，切向邻格保留本行多数相，因此每格至多属于一对，无需按遍历顺序竞争。
std::optional<std::array<double,2>> pairedCrossing(const PlanarGrid& grid,const Array& a,int c) {
    for(int d=0;d<2;++d)for(int side:{-1,1}) {
        const int s=grid.stride[d],t=grid.stride[1-d];
        const int adjacent=c+side*s;
        if(!grid.active(adjacent) || !cutCell(a[adjacent]))continue;
        const int l=side>0?c:adjacent,r=l+s;
        const bool increasing=a[l]<.5 && a[r]>.5;
        if(!increasing && !(a[l]>.5 && a[r]<.5))continue;
        if(!grid.active(l-s) || !grid.active(r+s) ||
           a[l-s]!=(increasing?0.:1.) || a[r+s]!=(increasing?1.:0.))continue;
        // 张量积网格的同一排法向宽相同。所有高度先以 h₀ 为单位，保留极薄相的相对量级。
        const double L=grid.span(l,d)/grid.h,R=grid.span(r,d)/grid.h;
        const auto supported=[&](int k) {
            return grid.active(l+k) && grid.active(r+k) &&
                (increasing?(a[l+k]<.5 && a[r+k]>.5):(a[l+k]>.5 && a[r+k]<.5));
        };
        if(!supported(-t) || !supported(t))continue;
        const auto excess=[&](int k) {
            return increasing?L*a[l+k]-R*(1.-a[r+k]):R*a[r+k]-L*(1.-a[l+k]);
        };
        const double left=excess(-t),right=excess(t),middle=excess(0);
        if(!(std::min(left,right)<0. && std::max(left,right)>0. &&
             std::min(left,right)<=middle && middle<=std::max(left,right)))continue;
        const double rise=Math::Geometry::twoTriangleRise(
            L*(increasing?a[l]:1.-a[l]),R*(increasing?1.-a[r]:a[r]));
        if(rise>std::min(L,R))continue;
        // 气相位于负半平面。切向落差相同，两侧只按各自格宽将物理法向变换为单位格系数。
        const double slope=rise/(c==l?L:R),norm=std::hypot(1.,slope);
        std::array<double,2> n;
        n[d]=(increasing?-1.:1.)/norm;
        n[1-d]=(left>right?slope:-slope)/norm;
        return n;
    }
    return std::nullopt;
}

/// 在一个 3×3 体积分数模板上同时拟合行高、列高和中心梯度候选。
/// 对称孤立液滴也有显式定义的最小二乘取向。拟合时仅使用实际流体控制体。
std::array<double,2> fittedNormal(const PlanarGrid& grid,const Array& a,int c,const Array* predicted) {
    if(grid.model.normalFit==FDM::ImmiscibleInput::NormalFit::PairedCrossing) {
        if(auto n=pairedCrossing(grid,a,c))return *n;
    }
    // nx、ny 经格宽缩放后才是单位方格上的截线系数。候选方向、距离梯度及其混合均在物理平面计算。
    const bool rectangular=grid.rectilinear();
    double length[2][3]{{1.,1.,1.},{1.,1.,1.}},spacing[2][2]{{1.,1.},{1.,1.}};
    if(rectangular)for(int d=0;d<2;++d) {
        for(int k=-1;k<=1;++k) {
            const int t=c+k*grid.stride[d];
            length[d][k+1]=grid.span(grid.active(t)?t:c,d)/grid.h;
        }
        for(int i=0;i<2;++i)spacing[d][i]=.5*(length[d][i]+length[d][i+1]);
    }
    double column[3]{},row[3]{},gx=0.,gy=0.;
    int ids[9],dx[9],dy[9],n=0;
    for(int j=-1;j<=1;++j)for(int i=-1;i<=1;++i) {
        const int t=c+i+j*grid.stride[1];
        const bool interior=grid.active(t);
        // 体积模板在固壁上的常值延拓仅用于构造候选方向，物理接触角由面法向给定。
        const int ix=c+i,iy=c+j*grid.stride[1];
        // 内凹角缺少对角样本时，两条正交延拓等权，避免偏爱 x 支路。
        const double v=interior?a[t]:grid.active(ix) && grid.active(iy)?
            .5*(a[ix]+a[iy]):grid.active(ix)?a[ix]:grid.active(iy)?a[iy]:a[c];
        column[i+1]+=length[1][j+1]*v;row[j+1]+=length[0][i+1]*v;
        gx-=i*(j==0?2.:1.)*v;gy-=j*(i==0?2.:1.)*v;
        if(interior && (i || j)) {ids[n]=t;dx[n]=i;dy[n]=j;++n;}
    }
    const double sx=spacing[0][0]+spacing[0][1],sy=spacing[1][0]+spacing[1][1];
    // 梯度只用作候选方向及所有对齐权重的公共尺度。尾相梯度非零时，后面的
    // (scale/(scale+error))² 可再耗掉约 200 个二进制指数，令全部权重下溢。
    // 给极小梯度的两个分量同时腾出指数空间，保留零梯度平局和原始体积分数。
    const double amplitude=std::max(std::abs(gx),std::abs(gy));
    if(amplitude>0. && amplitude<0x1p-768) {gx*=0x1p768;gy*=0x1p768;}
    if(rectangular) {gx*=2./sx;gy*=2./sy;}
    // 连续的反误差加权使镜像模板贡献镜像法向。单独择优在极值点会从一侧斜率跳到另一侧。
    // 权重尺度来自模板自身的最小平方误差。平面可精确表示时，不混入固定偏差。
    struct Direction {double x,y,error;};
    std::array<Direction,18> directions;
    int count=0;
    double best=std::numeric_limits<double>::infinity(),sumX=0.,sumY=0.;
    const auto slope=[&](int axis) {
        const int s=grid.stride[axis];
        const auto sample=[&](int sign) {
            const auto* patch=grid.boundary(c,2*axis+(sign>0));
            if(!patch)return (*predicted)[c+sign*s];
            // 距离的外法向导数取液侧接触角的余弦，流入流出边界沿法向常值延拓。
            if(patch->kind==Kind::NoSlip || patch->kind==Kind::Slip)
                return (*predicted)[c]+grid.span(c,axis)*contactCosine(patch->liquidAngle);
            if(patch->kind==Kind::Velocity && grid.model.inletNormal==FDM::ImmiscibleInput::InletNormal::PureTrace)
                return inletDistance((*predicted)[c],patch->gasFraction,grid.h,grid.span(c,axis));
            return (*predicted)[c];
        };
        if(rectangular) {
            const double L=spacing[axis][0],R=spacing[axis][1],center=(*predicted)[c];
            return (R*((center-sample(-1))/L)+L*((sample(1)-center)/R))/((L+R)*grid.h);
        }
        return .5*(sample(1)-sample(-1))/grid.h;
    };
    const double px=predicted?slope(0):0.,py=predicted?slope(1):0.;
    const bool select=gx==0. && gy==0.;
    std::array<double,2> minimizer{};
    const auto candidate=[&](double x,double y) {
        const double mag=std::hypot(x,y);
        if(mag==0.)return; // 零向量不属于单位圆候选集合，轴向候选总在集合中。
        x/=mag;y/=mag;
        const double u=x*length[0][1],v=y*length[1][1];
        const double b=PlanarCut(u,v,a[c]).offset();
        // 将中心格的同一物理平面变换到各邻格。offset() 按单位法向返回，先恢复 h₀ 坐标。
        const double plane=rectangular?b*std::hypot(u,v):b;
        const auto residual=[&](int k) {
            const int t=ids[k];
            if(!rectangular)
                return fraction(x,y,select?b-(x*dx[k]+y*dy[k]):b-x*dx[k]-y*dy[k])-a[t];
            const double U=x*(grid.span(t,0)/grid.h),V=y*(grid.span(t,1)/grid.h);
            const double offset=.5*(dx[k]*(u+U)+dy[k]*(v+V));
            return fraction(U,V,plane-offset)-a[t];
        };
        double error=0.;
        if(select) {
            // 零梯度时按候选顺序取首个最小值。若模板镜像或旋转对称，逐项累加
            // 会把数学平局变成 1 ulp 的胜负，令孤立小相突然扫向另一面。
            // 先求法向投影，再把中心相反的两点配对，同类方向相加。
            // 方格的对称操作只交换同一次加法的两端，不改变求和树。
            std::array<double,9> square{};
            for(int k=0;k<n;++k) {
                const double r=residual(k);
                square[4+dx[k]+3*dy[k]]=r*r;
            }
            const double corners=(square[0]+square[8])+(square[2]+square[6]);
            const double axes=(square[1]+square[7])+(square[3]+square[5]);
            error=corners+axes;
            if(predicted) {
                const std::array<double,2> difference{(x-px)*(x-px),(y-py)*(y-py)};
                error+=difference[0]+difference[1];
            }
        } else {
            for(int k=0;k<n;++k) {
                const double r=residual(k);
                error+=r*r;
            }
            if(predicted)error+=(x-px)*(x-px)+(y-py)*(y-py);
        }
        directions[count++]={x,y,error};
        if(error<best) {minimizer={x,y};best=error;}
    };
    candidate(gx,gy);
    if(predicted)candidate(px,py);
    for(double sign:{1.,-1.}) {
        candidate((column[0]-column[2])/sx,sign);
        candidate(sign,(row[0]-row[2])/sy);
        for(int k=0;k<2;++k) {
            candidate((column[k]-column[k+1])/spacing[0][k],sign);
            candidate(sign,(row[k]-row[k+1])/spacing[1][k]);
        }
        candidate(sign,0.);candidate(0.,sign);
    }
    // 零梯度并不保证各向同性。含距离项的实际目标仍决定此分支的极小值。
    const auto finish=[&](std::array<double,2> direction) {
        if(grid.model.volumeFitPasses) {
            // 对角邻格也取自身的真实格宽。固壁外的延拓只参与构造种子，不产生拟合观测。
            std::array<Math::Geometry::FitRectangle,8> cells;
            const std::array<double,2> width{length[0][1],length[1][1]};
            for(int k=0;k<n;++k) {
                const int t=ids[k];
                const double u=grid.span(t,0)/grid.h,v=grid.span(t,1)/grid.h;
                cells[k]={{.5*dx[k]*(u+width[0]),.5*dy[k]*(v+width[1])},{u,v},a[t]};
            }
            direction=Math::Geometry::fitAreaNormal(direction,width,a[c],cells,n,grid.model.volumeFitPasses,
                grid.model.volumeFitShape==FDM::ImmiscibleInput::VolumeFitShape::Osculating);
        }
        return rectangular?referenceNormal(grid,c,direction[0],direction[1]):direction;
    };
    if(select)return finish(minimizer);
    constexpr double eps=std::numeric_limits<double>::epsilon();
    const double scale=best+64.*eps*eps;
    for(int i=0;i<count;++i) {
        const auto& t=directions[i];
        const double alignment=std::max(0.,t.x*gx+t.y*gy);
        const double ratio=scale/(scale+t.error);
        const double weight=alignment*ratio*ratio;
        sumX+=weight*t.x;sumY+=weight*t.y;
    }
    if(rectangular && !grid.model.volumeFitPasses)return referenceNormal(grid,c,sumX,sumY);
    const double norm=std::hypot(sumX,sumY);
    return finish({sumX/norm,sumY/norm});
}

/// 对流向坐标 ξ 的有向质量矩。把流出带缩放成单位方格，复用其较小相面积反演一阶矩。
/// 条带中心在 side*(1-width)/2，局部无量纲一阶矩回到给体时需乘面积比和长度比各一次。
double centeredMoment(const FDM::ImmiscibleInput& model,int axis,double q,double gas,double liquid,
                      double mass,double a,double nx,double ny) {
    if(q==0.)return 0.;
    const double width=std::abs(q),side=std::copysign(1.,q);
    const double middle=.5*(side-q);
    if(!cutCell(a))return mass*middle;
    const auto along=[&](Math::Geometry::Point2 p){return axis==0?p.x:p.y;};
    const double jump=model.gas.rho-model.liquid.rho;
    const double center=jump*along(PlanarCut(nx,ny,a).firstMoment())/model.density(a);
    // 归一化后的条带只用小侧，避免以几乎充满的分数反求窄角。
    const bool smallGas=std::abs(gas)<=std::abs(liquid);
    const double sign=smallGas?1.:-1.;
    const double small=std::abs(smallGas?gas:liquid)/width;
    const PlanarCut slab(sign*nx*(axis==0?width:1.),sign*ny*(axis==1?width:1.),small);
    return mass*(middle-center)+side*sign*jump*width*width*along(slab.firstMoment());
}

/// 有向带内的动量系数。以 w=距壁距离/h 加权，令整个给体的质量平均速度仍为原格心速度。
/// 截面内的切向速度为 w/H [U + s (x-X)]。H=∫ρw/∫ρ，X=∫ρwx/∫ρw，x 从格心量起。
std::pair<double,double> wallWeights(const FDM::ImmiscibleInput& model,int axis,int wall,double q,
                                     double mass,double a,double nx,double ny,bool triangular,
                                     const PlanarCut::StripIntegral& small) {
    const int side=q>0.?1:-1;
    const double width=std::abs(q);
    // 完整扫掠区域内 w、wx 的面积平均，适用于任一纯相，亦作混合格的小相修正基准。
    const double w=triangular?2./3.:.5;
    const double wx=side*(triangular?1./3.-.5*width:.25*(1.-width));
    if(!cutCell(a))return {mass*(2.*w),mass*(2.*wx)};
    const int phase=a<=.5?1:-1;
    const double contrast=phase*(model.gas.rho-model.liquid.rho);
    const double minority=phase==1?a:1.-a;
    const PlanarCut cut(phase*nx,phase*ny,minority);
    const auto cell=cut.rectangleSweep(axis,1,wall,1.);
    const auto strip=triangular?small:cut.rectangleSweep(axis,side,wall,width);
    const double rho=model.density(a);
    const double total=.5*rho+contrast*(cell.distance-.5*minority);
    const double H=total/rho;
    const double X=contrast*cell.product/total;
    // mass 已由规范气量和液量生成。即使矩形面通量按解析条带求得，常量项也使用这同一个质量。
    const double weighted=mass*w+side*contrast*(strip.distance-w*strip.area);
    const double product=mass*wx+side*contrast*(strip.product-wx*strip.area);
    return {weighted/H,(product-X*weighted)/H};
}

/// 保留区的局部面积。直接积分可避免用两个接近的面积相减制造负小数。
double retained(double nx,double ny,double f,int axis,double left,double right) {
    if(f==0. || (left==0. && right==0.))return f;
    if(f==1.)return 1.-left-right;
    const PlanarCut cut(nx,ny,f);
    if(left==0.)return cut.sweptArea(axis,-1,1.-right);
    if(right==0.)return cut.sweptArea(axis,1,1.-left);
    return axis==0?cut.area(-.5+left,.5-right,-.5,.5):cut.area(-.5,.5,-.5+left,.5-right);
}
} // namespace

// 窗口可同时包含 T 口两端。半格编号只确定角点所在的两张面，绕行长度必须用真实格宽。
GeometricTransport::MaskCorner GeometricTransport::metricCorner(int c,const Window& w,int side) const {
    const auto position=[&](int axis,int halfIndex) {
        if(!grid_.rectilinear())return .5*halfIndex;
        // 半格下标为奇数。格心编号 i 的左、右格面分别对应偏移 0、1。
        const auto id=grid_.globalCell(c);
        const auto face=(axis?id/grid_.width:id%grid_.width)+(halfIndex+1)/2;
        return ((*grid_.model.planarFaces)[axis][face]-(axis?grid_.y[c]:grid_.x[c]))/grid_.h;
    };
    const double u=position(w.arm,w.wall),v=position(w.span,side<0?w.lo:w.hi);
    return w.arm==0?MaskCorner{w.sign,side,u,v}:MaskCorner{side,w.sign,v,u};
}

GeometricTransport::GeometricTransport(const PlanarGrid& grid)
    :intermediate(grid.model.unsplit()?0:grid.total),alpha(grid.total),massFlux(3*grid.total),
     distance(grid.total),curvature(grid.total),grid_(grid),normal_(2*grid.total),
     gas_(3*grid.total),liquid_(3*grid.total),normalFace_(3*grid.total),
     distanceWork_(grid.total) {
    if(grid.model.usesFractionGradient())fractionGradient_.resize(2*grid.total);
    if(grid_.model.linearTransport())fractionSlope_.resize(grid_.total);
    if(grid_.model.transport==FDM::ImmiscibleInput::Transport::UnsplitPLIC)
        departure_.emplace().out.resize(4*grid_.total);
    if(grid_.model.transport==FDM::ImmiscibleInput::Transport::UnsplitFCT) {
        if(grid.model.fractionSlope())
            fractionSlope_.resize(2*grid.total);
        auto& work=correction_.emplace();
        if(grid.model.fctReconstruction==FDM::ImmiscibleInput::FCTReconstruction::MovingPLIC)
            work.motion.resize(grid_.total);
        work.swept.resize(3*grid_.total);
        work.target.resize(3*grid_.total);
        const bool local=grid.model.twoSidedLimiter();
        work.factor.resize((local?2:1)*grid_.total);
        if(local)work.accepted.resize(3*grid_.total);
        if(grid.model.faceOutflow())work.freeLimits.resize(2*grid_.total);
        if(grid.model.tangentialExchange()) {
            work.circulation.resize(grid_.total);
            work.shares.resize(2*grid_.total);
        }
        if(grid.model.mulesFCT())work.budgets.resize(grid.owned.size());
    }
    if(grid_.model.usesMassMoment())
        massMoment.resize(3*grid_.total);
    if(grid_.model.sweepSubcycles>1) {
        auto& sum=integral_.emplace();
        sum.previous.resize(grid_.total);
        sum.liquidCount.resize(grid_.total);
        sum.gas.resize(2*grid_.total);
        sum.liquid.resize(2*grid_.total);
        sum.mass.resize(2*grid_.total);
        if(!massMoment.empty())sum.moment.resize(2*grid_.total);
    }
    if(grid_.model.usesHeight())
        heightWeight.resize(grid_.total);
    if(grid_.model.wallMomentum==FDM::ImmiscibleInput::WallMomentum::LinearNoSlip) {
        shearMass.resize(3*grid_.total);
        if(!massMoment.empty())shearMoment.resize(3*grid_.total);
    }
    if(grid_.model.wallSweep==FDM::ImmiscibleInput::WallSweep::LinearNoSlip ||
       !shearMass.empty() || grid_.model.wallSampleInterval) {
        // 两个方向的供体都由已发布的活动与边界标签判别。包括面持有者会读取的一层异地给体。
        tangentWall_.resize(2*grid_.total);
        bool valid=true;
        const auto classify=[&](int c,int axis) {
            int sign=0;
            for(int side=0;side<2;++side) {
                const auto* b=grid_.boundary(c,2*(1-axis)+side);
                if(!b || b->kind!=Kind::NoSlip)continue;
                if(sign)valid=false;
                sign=side?1:-1;
            }
            tangentWall_[axis*grid_.total+c]=static_cast<signed char>(sign);
        };
        for(int c:grid_.owned)for(int d=0;d<2;++d)classify(c,d);
        for(const auto& f:grid_.faces) {
            if(grid_.active(f.lower))classify(f.lower,f.axis);
            if(grid_.active(f.upper))classify(f.upper,f.axis);
        }
        grid_.require(valid,"Wall strip sweep or sampling needs at most one transverse no-slip wall per donor");
    }
    if(grid_.model.internalWall) {
        const int nx=grid_.mesh.NX(),g=grid_.mesh.NG();
        distanceWindows_.resize(std::size_t(nx)*grid_.mesh.NY());
        constexpr auto none=std::numeric_limits<std::int64_t>::max();
        auto failure=none;
        for(int c:grid_.local) {
            int i,j,k;
            grid_.mesh.getIJK(grid_.fieldCell(c),i,j,k);
            const auto mask=Window::identify<2>([&](int x,int y,int) {
                return grid_.active(c+x+y*grid_.stride[1]);
            });
            if(mask)distanceWindows_[(j-g)*nx+i-g]=*mask;
            else failure=std::min(failure,grid_.globalCell(c));
        }
        // 共享格可以同时检出同一处失败。只归约最小全局格号，各块都能报告具体位置。
        const auto first=grid_.runtime.distributed()?grid_.runtime.globalMinimum(failure):failure;
        if(first!=none) {
            std::ostringstream error;
            error<<"Planar fluid distance needs a rectangle, L or T in each active 7x7 distance stencil at ("
                 <<first%grid_.width<<","<<first/grid_.width<<")";
            throw std::runtime_error(error.str());
        }
    }
    if(grid_.model.inletNormal==FDM::ImmiscibleInput::InletNormal::PureTrace) {
        // 测距还要查询位于邻区的真实入口。只读已交换的外侧标签，不把掩码内壁当作外侧。
        inletSide_.assign(grid_.total,-1);
        bool supported=true;
        const int g=grid_.mesh.NG();
        for(int j=g-3;j<g+grid_.mesh.NY()+3;++j)for(int i=g-3;i<g+grid_.mesh.NX()+3;++i) {
            const int c=grid_.cell(i,j);
            if(!grid_.active(c))continue;
            for(int side=0;side<4;++side)if(grid_.exteriorSide(c,side) && grid_.model.boundary[side].kind==Kind::Velocity) {
                if(inletSide_[c]>=0)supported=false;
                inletSide_[c]=static_cast<signed char>(side);
            }
        }
        grid_.require(supported,"pureTrace needs at most one prescribed inflow side on each planar cut cell");
    }
    const bool wet=grid_.model.carriesGradient() || grid_.model.usesContactGradient();
    if(!wet && grid_.model.wallNormal!=FDM::ImmiscibleInput::WallNormal::ConstrainedPLIC)return;
    for(int c:grid_.owned)for(int side=0;side<4;++side) {
        const auto* b=grid_.boundary(c,side);
        if(!b || (b->kind!=Kind::NoSlip && b->kind!=Kind::Slip))continue;
        const double angle=pi*b->liquidAngle/180.;
        contact_.push_back({c,side/2,side%2?1:-1,
            contactCosine(b->liquidAngle),
            b->liquidAngle==0. || b->liquidAngle==180.?0.:std::sin(angle)});
    }
    if(grid_.model.carriesGradient())wallIncrement_.resize(2*grid_.total);
    if(grid_.model.usesContactGradient()) {
        bool unique=true;
        for(std::size_t i=0;i<contact_.size();) {
            std::array<double,4> cosine{};
            contactAngles(i,cosine);
            unique=unique && Math::Geometry::contractiveContact(cosine);
        }
        grid_.require(unique,"contactGradient requires a contractive angle stencil. Opposed wall conditions in a single cell can make the gradient magnitude indeterminate");
    }
}

int GeometricTransport::contactAngles(std::size_t& i,std::array<double,4>& cosine) const {
    // 构造时按本地规范格顺序登记。角点多面须同时参与同一个模长方程。
    const int c=contact_[i].cell;
    do {
        const auto& w=contact_[i++];
        cosine[2*w.axis+(w.sign>0)]=w.cosine;
    } while(i<contact_.size() && contact_[i].cell==c);
    return c;
}

void GeometricTransport::reconstruct(const Array& a,const Array* predicted,int normalDepth,const Array* change) {
    bool valid=true;
    try {
        for(int c:grid_.owned)if(cutCell(a[c]) && (!change || (*change)[c]!=0.)) {
            const auto n=fittedNormal(grid_,a,c,predicted);
            normal_[c]=n[0];normal_[grid_.total+c]=n[1];
        }
        // 仅最终联合拟合带有预测距离。中间方向和点相交接不应消耗本步的转角。
        if(predicted && grid_.model.relativeFit())for(const auto& row:cutStart_)if(cutCell(a[row.cell])) {
            const int c=row.cell;
            const auto next=Math::Geometry::rotateCutNormal(row.actual,row.fit,{normal_[c],normal_[grid_.total+c]},
                grid_.span(c,0)/grid_.h,grid_.span(c,1)/grid_.h);
            normal_[c]=next[0];normal_[grid_.total+c]=next[1];
        }
    } catch(const std::exception&) {
        if(!(grid_.model.volumeFitPasses || (predicted && grid_.model.relativeFit())) || !grid_.runtime.distributed())throw;
        valid=false;
    }
    if(grid_.model.volumeFitPasses || (predicted && grid_.model.relativeFit()))
        grid_.require(valid,"Planar PLIC reconstruction needs a finite local volume fit and representable rotation for retained directions");
    constrainNormals(a,normalDepth,change);
}

void GeometricTransport::reconstructIntermediate(const Array& initial,const Array& speed,double scale,int first) {
    using Choice=FDM::ImmiscibleInput::IntermediateNormal;
    const auto method=grid_.model.intermediateNormal;
    const bool wedge=grid_.model.wallSweep==FDM::ImmiscibleInput::WallSweep::LinearNoSlip;
    const int total=grid_.total;
    bool valid=true;
    try {
        for(int c:grid_.owned)if(cutCell(intermediate[c])) {
            const int hi=first*total+c,lo=hi-grid_.stride[first],other=(1-first)*total+c;
            const bool mixed=cutCell(initial[c]);
            const std::array<double,2> old{mixed?normal_[c]:0.,mixed?normal_[total+c]:0.};
            const int wall=wedge?tangentWall_[hi]:0;
            const double low=stripFraction(grid_,c,first,scale*speed[lo]);
            const double high=stripFraction(grid_,c,first,scale*speed[hi]);
            std::optional<std::array<double,2>> gradient;
            // 孤立格的相量无法分辨气侧靠哪面。只在本格还保有一段旧截线时才能从上一步携带方向。
            const bool carry=method==Choice::IsolatedCut?mixed && isolatedCut(grid_,intermediate,c):method!=Choice::Refit && mixed;
            if(carry)
                gradient=PlanarCut(old[0],old[1],initial[c]).retainedGradient(first,wall,low,high);
            // 新生截线和已完全离开保留区的旧截线没有可运输方向，按中间体积分数定义新方向。
            auto n=gradient?old:fittedNormal(grid_,intermediate,c,nullptr);
            if(gradient && method!=Choice::FrozenCut && ((*gradient)[0]!=1. || (*gradient)[1]!=0.)) {
                // 旧隐函数沿出发映射作复合。梯度乘出发映射的转置，截距仍由实际中间气量反演。
                n[first]=(*gradient)[0]*old[first];
                n[1-first]=std::fma((*gradient)[1],old[first],old[1-first]);
                const double norm=std::hypot(n[0],n[1]);
                n[0]/=norm;n[1]/=norm;
            }
            normal_[c]=n[0];normal_[total+c]=n[1];
            if(sampleSplit_) {
                const int last=other-grid_.stride[1-first];
                // 其余混合邻格各有独立行。九位纯气标记足以无损重放含角点的中间拟合模板。
                int pure=0;
                for(int j=-1;j<=1;++j)for(int i=-1;i<=1;++i) {
                    const int t=c+i+j*grid_.stride[1];
                    if(grid_.active(t) && intermediate[t]==1.)pure|=1<<(4+i+3*j);
                }
                splitKeys_.push_back(2*grid_.globalCell(c)+first);
                // aEnd、施加边界后的方向和末向气量在第二次 advect 完成后由同一规范格补全。
                splitSamples_.insert(splitSamples_.end(),{double(wall),wedge?double(tangentWall_[other]):0.,
                    initial[c],intermediate[c],0.,old[0],old[1],n[0],n[1],0.,0.,
                    sweepArea(grid_,c,first,scale*speed[lo]),sweepArea(grid_,c,first,scale*speed[hi]),gas_[lo],gas_[hi],
                    sweepArea(grid_,c,1-first,scale*speed[last]),sweepArea(grid_,c,1-first,scale*speed[other]),
                    0.,0.,gradient?1.:0.,double(pure)});
            }
        }
    } catch(const std::exception&) {
        if(!grid_.model.volumeFitPasses || !grid_.runtime.distributed())throw;
        valid=false;
    }
    if(grid_.model.volumeFitPasses)
        grid_.require(valid,"Intermediate PLIC reconstruction failed during the local volume fit");
    constrainNormals(intermediate,1,nullptr);
}

void GeometricTransport::constrainNormals(const Array& a,int normalDepth,const Array* change,bool radial) {
    constexpr double tol=32.*std::numeric_limits<double>::epsilon();
    bool compatible=true;
    const auto rebuildCut=[&](int c){return cutCell(a[c]) && (!change || (*change)[c]!=0.);};
    if(!inletSide_.empty())for(int c:grid_.owned)if(inletSide_[c]>=0 && rebuildCut(c)) {
        const int side=inletSide_[c];
        const bool gas=grid_.model.boundary[side].gasFraction==1.;
        if(radial) {
            const auto trace=gasSection(a,c,side/2,side%2?1:-1);
            if((gas?trace.uncovered:trace.covered)>tol)compatible=false;
        } else {
            const auto n=Math::Geometry::normalCoveringFace({normal_[c],normal_[grid_.total+c]},a[c],side/2,side%2?1:-1,gas);
            normal_[c]=n[0];normal_[grid_.total+c]=n[1];
        }
    }
    const bool constrained=grid_.model.wallNormal==FDM::ImmiscibleInput::WallNormal::ConstrainedPLIC;
    if(constrained) {
        // contact_ 按单元连续存放。所有判交都读同一条未约束的截线，避免先修改的面改变下一次判交。
        for(std::size_t begin=0;begin<contact_.size();) {
            const int c=contact_[begin].cell;
            std::size_t end=begin+1;
            while(end<contact_.size() && contact_[end].cell==c)++end;
            if(rebuildCut(c)) {
                const std::array<double,2> raw{normal_[c],normal_[grid_.total+c]};
                const double b=PlanarCut(raw[0],raw[1],a[c]).offset();
                const ContactCell* hit[2]{};
                for(auto k=begin;k<end;++k) {
                    const auto& wall=contact_[k];
                    const int d=wall.axis;
                    if(std::abs(b-.5*wall.sign*raw[d])>.5*std::abs(raw[1-d]))continue;
                    if(hit[d] && std::abs(hit[d]->sign*hit[d]->cosine-wall.sign*wall.cosine)>tol)
                        compatible=false;
                    hit[d]=&wall;
                }
                auto prescribed=raw;
                if(hit[0] && hit[1]) {
                    const double x=hit[0]->sign*hit[0]->cosine,y=hit[1]->sign*hit[1]->cosine;
                    if(std::abs(std::hypot(x,y)-1.)>tol)compatible=false;
                    else prescribed={x,y};
                } else if(hit[0] || hit[1]) {
                    const auto& wall=*(hit[0]?hit[0]:hit[1]);
                    const int d=wall.axis;
                    prescribed[d]=wall.sign*wall.cosine;
                    prescribed[1-d]=std::copysign(wall.sine,raw[1-d]);
                }
                if(grid_.rectilinear() && (hit[0] || hit[1]))
                    prescribed=referenceNormal(grid_,c,prescribed[0],prescribed[1]);
                if(radial) {
                    if(std::hypot(raw[0]-prescribed[0],raw[1]-prescribed[1])>tol)compatible=false;
                } else {
                    normal_[c]=prescribed[0];normal_[grid_.total+c]=prescribed[1];
                }
                if(!inletSide_.empty() && inletSide_[c]>=0) {
                    const int side=inletSide_[c];
                    const auto trace=gasSection(a,c,side/2,side%2?1:-1);
                    if(std::abs(trace.covered-grid_.model.boundary[side].gasFraction)>tol)compatible=false;
                }
            }
            begin=end;
        }
    }
    if(constrained || (radial && !inletSide_.empty()))
        grid_.require(compatible,radial?
            "Initial alpha.bubbles radial normals and circle distance conflict with the selected pureTrace inlet or constrainedPLIC wall angle":
            "The intersected wall angles and any prescribed inlet trace need a compatible PLIC normal");
    grid_.copy(radial?"volume.initialNormal":"volume.cutNormal",normal_,2,normalDepth);
}

void GeometricTransport::calculateFractionSlopes(const Array& from,int axis,double* slope) const {
    const int s=grid_.stride[axis];
    for(int c:grid_.owned) {
        const double width=grid_.span(c,axis);
        // 定速入口和选定的静态接触迹距格心半格。斜率只改变靠墙内面的请求，固壁体积扫量为零。
        const auto sample=[&](int sign) {
            const int t=c+sign*s;
            if(grid_.active(t))return std::pair{from[t],width/grid_.spacing(c,t,axis)};
            const auto& b=*grid_.boundary(c,2*axis+(sign>0));
            if(grid_.model.slopeWall==FDM::ImmiscibleInput::FractionWall::CarriedGradient && (b.kind==Kind::NoSlip || b.kind==Kind::Slip))
                return std::pair{from[c]-wallIncrement_[wallSlot(c,axis,sign)],2.};
            if(grid_.model.slopeWall==FDM::ImmiscibleInput::FractionWall::ContactTrace &&
               (b.kind==Kind::NoSlip || b.kind==Kind::Slip)) {
                if(grid_.model.compressionWall!=FDM::ImmiscibleInput::FractionWall::ContactGradient)
                    return std::pair{contactFraction(from,c,2*axis+(sign>0)),2.};
                const double r=std::hypot(fractionGradient_[c],fractionGradient_[grid_.total+c]);
                const double cosine=contactCosine(b.liquidAngle);
                const double trace=Math::Geometry::contactGasTrace(from[c],cosine,r,width/grid_.h);
                return std::pair{trace,2.};
            }
            return std::pair{b.kind==Kind::Velocity?b.gasFraction:from[c],2.};
        };
        const auto lo=sample(-1),hi=sample(1);
        slope[c]=grid_.model.endpointProfile()?
            Math::Geometry::vanLeerMinimum(lo.first,from[c],hi.first,lo.second,hi.second,from[c]<.5):
            Math::Geometry::vanLeerSlope(lo.first,from[c],hi.first,lo.second,hi.second);
    }
}

void GeometricTransport::advect(const Array& initial,const Array& from,Array& to,
                               const Array& speed,double dt,int axis,bool lastSweep,const PlanarGrid::Displacement* volume) {
    const int total=grid_.total,s=grid_.stride[axis];
    const double scale=dt/grid_.h;
    const bool linear=grid_.model.wallSweep==FDM::ImmiscibleInput::WallSweep::LinearNoSlip;
    const bool algebraic=grid_.model.linearTransport();
    if(algebraic) {
        calculateFractionSlopes(from,axis,fractionSlope_.data());
        // 面持有者可能读取异地给体。相邻格不各自重算对方的限制器。
        grid_.copy("volume.fractionSlope",fractionSlope_,1,1);
    }
    // 每向都在实际给体的当前可用液体中取带。第二向使用中间占位，不能提前用步末候选。
    const Array* occupied=volume?(lastSweep?&volume->middle:&volume->old):nullptr;
    const bool selectLiquid=occupied && (!massMoment.empty() || !shearMass.empty());
    bool valid=true,validLiquid=true;
    for(const auto& face:grid_.faces)if(face.axis==axis) {
        const int f=face.slot;
        const int donor=speed[f]>=0.?face.lower:face.upper;
        const int metric=face.patch?face.interior():donor;
        const double weight=grid_.weight(metric),q=sweepArea(grid_,metric,axis,scale*speed[f]);
        const double width=std::abs(q)/weight;
        const bool inflow=face.exterior*q<0.;
        const double a=inflow?face.patch->gasFraction:from[donor];
        // 看给体的切向边。凹角上的同一张面，流向不同时可能只有一个方向是沿壁流动。
        const int parallel=(!shearMass.empty() || linear) && !inflow && width>0.?tangentWall_[axis*total+donor]:0;
        const int wall=linear?parallel:0;
        double gas,liquid;
        PlanarCut::StripIntegral small{};
        if(inflow || !cutCell(a)) {
            gas=q*a;liquid=q*(1.-a);
        } else if(algebraic) {
            // 宽度沿流向的线性剖面按实际扫掠区域积分，小的一相直接求值，另一相补齐规范面量。
            const auto moments=Math::Geometry::StripMoments::integrate(q/weight,wall!=0);
            const double slope=fractionSlope_[donor];
            if(slope*moments.center<=.5-a) {
                gas=Math::Geometry::linearStripIntegral(q,a,slope,moments.center);
                liquid=q-gas;
            } else {
                liquid=Math::Geometry::linearStripIntegral(q,1.-a,-slope,moments.center);
                gas=q-liquid;
            }
        } else {
            const double nx=normal_[donor],ny=normal_[total+donor];
            const int sign=q>=0.?1:-1;
            // 小相由其自身的条带直接积分，大相为剩余体积。两相通量之和恒为 q。
            const bool gasMinor=a<=.5;
            const auto cut=gasMinor?PlanarCut(nx,ny,a):PlanarCut(-nx,-ny,1.-a);
            if(wall)small=cut.linearSweep(axis,sign,wall,width);
            else small.area=cut.sweptArea(axis,sign,width);
            // 整个条带均为小相时使用原面量，避免一次除、乘格面积后引入不存在的另一相。
            const double amount=grid_.rectilinear() && small.area==width?q:sign*small.area*weight;
            if(gasMinor) {
                gas=amount;
                liquid=q-gas;
            } else {
                liquid=amount;
                gas=q-liquid;
            }
        }
        valid=valid && std::isfinite(gas) && std::isfinite(liquid) && gas*q>=0. && liquid*q>=0.;
        // q 是无散总量。点体积只能排走液体，其余液相可与总量反向，不能按总流向夹断。
        if(volume)liquid-=volume->sweep[f];
        gas_[f]=gas;liquid_[f]=liquid;
        massFlux[f]=grid_.model.gas.rho*gas+grid_.model.liquid.rho*liquid;
        // 小球在纯液格内按均匀孔隙率闭合。按实际载流方向重取给体，反向排液即使在 q=0 时也能输运动量。
        const int up=massFlux[f]>=0.?face.lower:face.upper;
        const bool counter=selectLiquid && !face.patch && (volume->sweep[f]!=0. || (*occupied)[up]>0.);
        const int source=counter?up:donor;
        const double strip=counter?liquid/((1.-(*occupied)[up])*grid_.weight(up)):q/weight;
        const int tangential=counter?(strip!=0. && (linear || !shearMass.empty())?tangentWall_[axis*total+source]:0):parallel;
        const int wedge=linear?tangential:0;
        if(counter && (gas!=0. || from[source]!=0. || !(std::abs(strip)<=(wedge?.5:1.)))) {
            // 此向的所有进程在面量 COPY 前一致拒绝。不能把非法条带送入几何反演。
            validLiquid=false;
            continue;
        }
        const double fraction=counter?from[source]:a;
        const bool profile=algebraic && !inflow && strip!=0.;
        const auto moments=profile?Math::Geometry::StripMoments::integrate(strip,wedge!=0):Math::Geometry::StripMoments{};
        // 线性质量密度的格内中心与斜率。有限占位面只允许纯液，此时密度斜率为零。
        const double slope=profile?(grid_.model.gas.rho-grid_.model.liquid.rho)*fractionSlope_[source]:0.;
        const double center=profile?slope/(12.*grid_.model.density(fraction)):0.;
        if(!massMoment.empty()) {
            // 定速入口和开口的边界迹不在域外重构。零通量也没有给体几何可读。
            if(face.patch || strip==0.)massMoment[f]=0.;
            else if(algebraic)massMoment[f]=massFlux[f]*(moments.center-center)+q*slope*moments.variance;
            else if(wedge) {
                const double sign=std::copysign(1.,strip);
                const double midpoint=sign*(.5-2.*std::abs(strip)/3.);
                if(!cutCell(fraction))massMoment[f]=massFlux[f]*midpoint;
                else {
                    const double jump=grid_.model.gas.rho-grid_.model.liquid.rho;
                    const auto moment=PlanarCut(normal_[source],normal_[total+source],fraction).firstMoment();
                    const double center=jump*(axis?moment.y:moment.x)/grid_.model.density(fraction);
                    // 先扣除整个三角形的中心，再以已求的小相积分修正质量矩。
                    massMoment[f]=massFlux[f]*(midpoint-center)+sign*(fraction<=.5?jump:-jump)*
                        (small.moment-small.area*midpoint)*weight;
                }
            } else massMoment[f]=weight*centeredMoment(grid_.model,axis,strip,gas/weight,liquid/weight,
                                                       massFlux[f]/weight,fraction,normal_[source],normal_[total+source]);
            // 原矩形向面一侧截取，中心必沿流向偏移。三角条带还选择横向位置，偏移允许变号。
            valid=valid && std::isfinite(massMoment[f]) && (wedge || massMoment[f]>=0.) &&
                  std::abs(massMoment[f])<=std::abs(massFlux[f]);
        }
        if(!shearMass.empty()) {
            // 入口已有给定迹。开口正向排出时用域内速度分布，端格的轴向斜率仍为零。
            if(tangential && algebraic) {
                // 距壁系数 2η 的全格平均为 1。保留 η 与轴向位置的协方差，不能把二者均值直接相乘。
                const double weighted=2.*(massFlux[f]*moments.height+q*slope*moments.covariance);
                const double first=2.*(massFlux[f]*moments.product+q*slope*moments.mixed)-weighted*center;
                shearMass[f]=weighted;
                if(!shearMoment.empty())shearMoment[f]=face.patch?0.:first;
                valid=valid && std::isfinite(weighted) && std::isfinite(first) &&
                    weighted*strip>=0. && std::abs(first)<=std::abs(weighted);
            } else if(tangential) {
                const auto [mass,first]=wallWeights(grid_.model,axis,tangential,strip,massFlux[f]/weight,fraction,
                    normal_[source],normal_[total+source],linear,small);
                shearMass[f]=weight*mass;
                if(!shearMoment.empty())shearMoment[f]=face.patch?0.:weight*first;
                valid=valid && std::isfinite(shearMass[f]) && std::isfinite(weight*first) &&
                    mass*strip>=0. && std::abs(first)<=std::abs(mass);
            } else {
                shearMass[f]=massFlux[f];
                if(!shearMoment.empty())shearMoment[f]=massMoment[f];
            }
        }
        if(face.opening())accountOpening(face,q,gas);
    }
    if(selectLiquid)grid_.require(validLiquid,"Particle counterflow moments need a pure-liquid donor with a finite strip inside its available volume");
    // 动量只在规范面读取一阶矩。取样时相邻格也需要同一面上的系数，和气液通量一次发布。
    if(sampleWalls_ && !shearMoment.empty())
        grid_.copyFaces({{"volume.gasSweep",gas_},{"volume.liquidSweep",liquid_},{"volume.massSweep",massFlux},
                         {"volume.massMoment",massMoment},{"volume.shearMass",shearMass},{"volume.shearMoment",shearMoment}},axis);
    else if(sampleWalls_ && !shearMass.empty())
        grid_.copyFaces({{"volume.gasSweep",gas_},{"volume.liquidSweep",liquid_},{"volume.massSweep",massFlux},
                         {"volume.shearMass",shearMass}},axis);
    else if(sampleWalls_ && !massMoment.empty())
        grid_.copyFaces({{"volume.gasSweep",gas_},{"volume.liquidSweep",liquid_},{"volume.massSweep",massFlux},
                         {"volume.massMoment",massMoment}},axis);
    else grid_.copyFaces({{"volume.gasSweep",gas_},{"volume.liquidSweep",liquid_},{"volume.massSweep",massFlux}},axis);
    for(int c:grid_.owned) {
        const int hi=axis*total+c,lo=hi-s;
        const double weight=grid_.weight(c);
        const double l=std::max(0.,-stripFraction(grid_,c,axis,scale*speed[lo]));
        const double r=std::max(0.,stripFraction(grid_,c,axis,scale*speed[hi]));
        // Weymouth–Yue 的系数在两次扫掠中固定。系数为一时守恒更新互补液相。
        const bool advanceGas=initial[c]<.5;
        const double sign=advanceGas?1.:-1.;
        const auto& flux=advanceGas?gas_:liquid_;
        const double fraction=advanceGas?from[c]:1.-from[c];
        const int wall=tangentWall_.empty()?0:tangentWall_[hi];
        if(selectLiquid && ((*occupied)[c]>0. || volume->sweep[lo]!=0. || volume->sweep[hi]!=0.)) {
            const double outgoing=std::max(0.,-liquid_[lo])+std::max(0.,liquid_[hi]);
            valid=valid && (linear && wall?2.:1.)*outgoing<=weight*(1.-(*occupied)[c]);
        }
        double remaining;
        if(advanceGas && fraction>0. && fraction<std::numeric_limits<double>::min()) {
            // 次正规数是同一最小单位的整数倍。两面已各舍入一次，从库存扣除实际发布量时相减精确。
            // 若库存不足，不能用流入抵消超支。该向全部进程在更新结束时共同检查。
            remaining=((fraction*weight-std::max(0.,-flux[lo]))-std::max(0.,flux[hi]))/weight;
            valid=valid && remaining>=0.;
        } else if(algebraic)
            remaining=Math::Geometry::linearRetained(fraction,sign*fractionSlope_[c],l,r,linear && wall);
        else if(linear && wall && cutCell(fraction) && (l>0. || r>0.))
            remaining=PlanarCut(sign*normal_[c],sign*normal_[total+c],fraction).linearRetained(axis,wall,l,r);
        else remaining=retained(sign*normal_[c],sign*normal_[total+c],fraction,axis,l,r);
        remaining+=(std::max(0.,flux[lo])+std::max(0.,-flux[hi]))/weight;
        to[c]=advanceGas?remaining:1.-remaining;
        valid=valid && remaining>=0. && remaining<=1.;
        // 仅存留截线要用到首向出发映射。三角条带远壁端须有正宽度，复用这一向的集体验收。
        using Choice=FDM::ImmiscibleInput::IntermediateNormal;
        if(!lastSweep && linear && wall && (grid_.model.intermediateNormal==Choice::FrozenCut ||
           grid_.model.intermediateNormal==Choice::MappedCut) && cutCell(initial[c]) && cutCell(to[c]))
            valid=valid && l+r<.5;
        if(sampleWalls_ && wall) {
            // 在本向给体法向被覆盖前摘取规范格记录。流量和一阶矩只读已发布的规范面。
            wallKeys_.push_back(2*grid_.globalCell(c)+axis);
            wallSamples_.insert(wallSamples_.end(),{double(wall),initial[c],from[c],to[c],
                algebraic?fractionSlope_[c]:normal_[c],algebraic?0.:normal_[total+c],
                sweepArea(grid_,c,axis,scale*speed[lo]),sweepArea(grid_,c,axis,scale*speed[hi]),
                gas_[lo],gas_[hi],liquid_[lo],liquid_[hi],massFlux[lo],massFlux[hi]});
            if(!massMoment.empty())wallSamples_.insert(wallSamples_.end(),{massMoment[lo],massMoment[hi]});
            if(!shearMass.empty())wallSamples_.insert(wallSamples_.end(),{shearMass[lo],shearMass[hi]});
            if(!shearMoment.empty())wallSamples_.insert(wallSamples_.end(),{shearMoment[lo],shearMoment[hi]});
        }
    }
    grid_.require(valid,"Split phase transport requires bounded volumes, no subnormal gas overdraft, oriented geometric fluxes, disjoint carrier outflow strips, positive retained-cut departure Jacobian and finite mass and wall moments");
    // 首向结果只为局部拟合和第二向的给体服务。末向结果还参与距离、粒子查询和七格高度列。
    const bool paired=!grid_.model.linearTransport() &&
        grid_.model.normalFit==FDM::ImmiscibleInput::NormalFit::PairedCrossing;
    grid_.copy("volume.advected",to,1,lastSweep?3:(paired?2:1));
}

void GeometricTransport::checkLiquidSupport(const Array& a,const PlanarGrid::Displacement& volume,LiquidStage stage,int sub) const {
    const bool swept=stage==LiquidStage::Swept;
    const auto& endpoint=stage==LiquidStage::Exchanged?volume.next:volume.old;
    const bool joint=swept && grid_.model.unsplit();
    const auto none=std::numeric_limits<std::int64_t>::max();
    auto failure=none;
    // 正常路径只归约一次。发生冲突时，由最小全局格号的规范行提供实际量，各分区共同报告。
    enum Cause {Start,Middle,End,GasFlux,Inflow,Outflow};
    Cause cause=Start;
    double observed=0.,limit=0.;
    const auto reject=[&](int c,Cause issue,double value,double bound=0.) {
        const auto id=grid_.globalCell(c);
        if(id>=failure)return;
        failure=id;cause=issue;observed=value;limit=bound;
    };
    // 即使格心帽函数在某一端点恰好为零，其沿运动方向的导数仍可非零。两侧都必须有纯液。
    for(int c:grid_.owned) {
        bool present=endpoint[c]!=0. || (swept && (volume.middle[c]!=0. || volume.next[c]!=0.));
        for(int axis=0;axis<2;++axis) {
            const int hi=axis*grid_.total+c,lo=hi-grid_.stride[axis];
            present=present || volume.rate[hi]!=0. || volume.rate[lo]!=0. ||
                (swept && (volume.sweep[hi]!=0. || volume.sweep[lo]!=0.));
        }
        if(!present)continue;
        // 已有点可占据开口的内侧半格。点沉积另验外面零点流，载流体在此仍须逐段纯液。
        // particleExclusion 在正占位格直接判气率为零。给定端点与位移面的支撑还可能含零占位格。
        if(a[c]!=0.)reject(c,Start,a[c]);
        if(!swept)continue;
        if(!joint && intermediate[c]!=0.)reject(c,Middle,intermediate[c]);
        if(alpha[c]!=0.)reject(c,End,alpha[c]);
        double in=0.,out=0.;
        for(int axis=0;axis<2;++axis)for(int side:{-1,1}) {
            const int f=axis*grid_.total+(side>0?c:c-grid_.stride[axis]);
            if(gas_[f]!=0.)reject(c,GasFlux,side*gas_[f]);
            if(joint) {
                const double amount=side*liquid_[f];
                if(amount>0.)out+=amount;
                else in-=amount;
            }
        }
        if(joint) {
            // 点流量两端都只能运输纯液。即使有同时流入，也不能预支本段的液体库存。
            const double half=.5*grid_.weight(c)*(1.-volume.occupancy(c,sub,grid_.model.sweepSubcycles));
            if(!(in<=half))reject(c,Inflow,in,half);
            if(!(out<=half))reject(c,Outflow,out,half);
        }
    }
    auto& runtime=grid_.runtime;
    const auto first=runtime.distributed()?runtime.globalMinimum(failure):failure;
    if(first==none)return;
    std::vector<double> details(3);
    if(first==failure)details={double(cause),observed,limit};
    if(runtime.distributed())runtime.globalSum(details);
    const auto issue=Cause(int(details[0]));
    constexpr const char* names[]={"gas fraction",
        "intermediate gas fraction","final gas fraction","outward gas sweep","incoming liquid","outgoing liquid"};
    std::ostringstream error;
    error<<std::setprecision(17)<<"Particle displacement needs pure liquid on both ends of all particle fluxes. Global cell "<<first;
    if(joint)error<<", subcycle "<<sub+1<<"/"<<grid_.model.sweepSubcycles;
    else error<<(swept?", split transport":stage==LiquidStage::Initial?", initialization":", phase transfer");
    error<<", "<<names[issue]<<" = "<<details[1]<<", limit = "<<details[2];
    if(issue>=GasFlux)error<<" (area / h^2)";
    throw std::runtime_error(error.str());
}

void GeometricTransport::accountOpening(const PlanarGrid::Face& face,double q,double gas) {
    const double area=face.exterior*grid_.h*grid_.h;
    if(face.exterior*q<0.) {openingBack-=area*q;openingBackGas-=area*gas;}
    else openingOut+=area*q;
}

double GeometricTransport::dilatationDensity(const Array& old,int cell) const {
    const auto& m=grid_.model;
    if(!integral_)return old[cell]<.5?m.liquid.rho:m.gas.rho;
    const int liquid=integral_->liquidCount[cell];
    if(!liquid)return m.gas.rho;
    if(liquid==m.sweepSubcycles)return m.liquid.rho;
    return m.density(double(m.sweepSubcycles-liquid)/m.sweepSubcycles);
}

const GeometricTransport::Array& GeometricTransport::sweep(const Array& initial,const Array& speed,double dt,
                                                              int step,int sub,const PlanarGrid::Displacement* volume) {
    const auto& model=grid_.model;
    if(!sub) {
        if(model.relativeFit()) {
            // 首向条带和子段重建会原地替换方向。只保存规范混合格，校正时无需再交换旧切面。
            cutStart_.clear();
            bool valid=true;
            try {
                for(int c:grid_.owned)if(cutCell(initial[c]))
                    cutStart_.push_back({c,{normal_[c],normal_[grid_.total+c]},fittedNormal(grid_,initial,c,&distance)});
            } catch(const std::exception&) {
                if(!model.volumeFitPasses || !grid_.runtime.distributed())throw;
                valid=false;
            }
            if(model.volumeFitPasses)
                grid_.require(valid,"relativeFit needs a converged step-start volume fit before the first sweep");
        }
        outwardGas=outwardMass=openingOut=openingBack=openingBackGas=0.;
        inletGas={};
        exchangeTotals={};
    }
    if(model.unsplit()) {
        const auto& interval=departure_?model.departureSampleInterval:model.correctionSampleInterval;
        const bool sample=interval && (step==1 || step%*interval==0);
        const int count=model.sweepSubcycles;
        if(!sub && sample)sweepRows_.resize(count);
        const double duration=dt/count;
        if(!(duration>0.))throw std::runtime_error("sweepSubcycles needs a representable positive phase interval");
        // 仅交换相量工作列。每次积分后 alpha 已有三层有效邻区，距离场和物理状态保持步首版本。
        if(sub)alpha.swap(integral_->previous);
        const auto& a=sub?integral_->previous:initial;
        if(sub && (departure_ || !correction_->motion.empty() || model.sweptSupport() || model.tangentialExchange()))
            reconstruct(a,nullptr,1);
        auto* rows=sample?&sweepRows_[sub]:nullptr;
        if(departure_)departureFlux(a,speed,duration,step,rows,volume,sub);
        else unsplitFlux(a,speed,duration,step,rows,volume,sub);
        if(volume)checkLiquidSupport(a,*volume,LiquidStage::Swept,sub);
        return a;
    }
    const int first=(step-1)%2;
    sampleSplit_=model.splitSampleInterval && (step==1 || step%*model.splitSampleInterval==0);
    if(sampleSplit_) {splitKeys_.clear();splitSamples_.clear();}
    sampleWalls_=model.wallSampleInterval && step%*model.wallSampleInterval==0;
    if(sampleWalls_) {wallKeys_.clear();wallSamples_.clear();}
    if(grid_.model.wallSweep==FDM::ImmiscibleInput::WallSweep::LinearNoSlip) {
        const double scale=dt/grid_.h;
        bool valid=true;
        // 两个三角条带在远壁端最宽。先在所有规范行上核对，失败时不能局部切回矩形条带。
        for(int c:grid_.owned)for(int axis=0;axis<2;++axis) {
            const int f=axis*grid_.total+c;
            if(!tangentWall_[f])continue;
            const double l=std::max(0.,-stripFraction(grid_,c,axis,scale*speed[f-grid_.stride[axis]]));
            const double r=std::max(0.,stripFraction(grid_,c,axis,scale*speed[f]));
            valid=valid && l+r<=.5;
        }
        grid_.require(valid,"Overlapping linearNoSlip sweeps: sum of the two outgoing face Courant numbers exceeds 1/2");
    }
    advect(initial,initial,intermediate,speed,dt,first,false,volume);
    if(!model.linearTransport()) {
        if(sampleSplit_ || model.intermediateNormal!=FDM::ImmiscibleInput::IntermediateNormal::Refit)
            reconstructIntermediate(initial,speed,dt/grid_.h,first);
        else reconstruct(intermediate,nullptr,1);
    }
    advect(initial,intermediate,alpha,speed,dt,1-first,true,volume);
    if(sampleSplit_) {
        std::size_t row=0;
        for(int c:grid_.owned)if(cutCell(intermediate[c])) {
            const int hi=(1-first)*grid_.total+c;
            double* record=splitSamples_.data()+splitColumns*row++;
            record[4]=alpha[c];record[9]=normal_[c];record[10]=normal_[grid_.total+c];
            record[17]=gas_[hi-grid_.stride[1-first]];record[18]=gas_[hi];
        }
    }
    if(volume)checkLiquidSupport(initial,*volume,LiquidStage::Swept);
    return initial;
}

void GeometricTransport::finishSweep(const Array& initial,const Array& before,int step,int sub) {
    if(!wallIncrement_.empty())updateWetting(before,alpha);
    if(integral_) {
        const auto& m=grid_.model;
        const int count=m.sweepSubcycles;
        auto& sum=*integral_;
        for(int c:grid_.owned) {
            const int liquid=before[c]<.5;
            if(sub==0)sum.liquidCount[c]=liquid;
            else sum.liquidCount[c]+=liquid;
        }
        // 总面速冻结。分相反流可能令各子段的净质量换向。同步动量已在本段消费，
        // 投影迭代以有向积分的符号确定全步给体，不能再使用独立子段的质量矩。
        for(const auto& face:grid_.faces) {
            const int f=face.slot;
            const auto collect=[&](Array& total,Array& value) {
                if(sub==0)total[f]=value[f];
                else total[f]+=value[f];
                if(sub+1==count)value[f]=total[f];
            };
            collect(sum.gas,gas_);
            collect(sum.liquid,liquid_);
            collect(sum.mass,massFlux);
            if(!massMoment.empty())collect(sum.moment,massMoment);
        }
        if(sub+1!=count)return;
        const auto& interval=departure_?m.departureSampleInterval:m.correctionSampleInterval;
        const bool sample=interval && (step==1 || step%*interval==0);
        // 子区间通量已被相量方程消费。最后发布唯一的全步有向积分，供截面、连通图和动量使用。
        bool valid=true;
        for(const auto& face:grid_.faces) {
            const int f=face.slot;
            valid=valid && std::isfinite(gas_[f]) && std::isfinite(liquid_[f]) && std::isfinite(massFlux[f])
                  && (massMoment.empty() || std::isfinite(massMoment[f]));
        }
        grid_.require(valid,"Unsplit phase subcycles need representable integrated face masses and moments");
        if((sample || (m.boundedMomentum() && m.momentumTime==FDM::ImmiscibleInput::MomentumTime::StepStart)) && !massMoment.empty())
            grid_.copyFaces({{"volume.gasSweep",gas_},{"volume.liquidSweep",liquid_},{"volume.massSweep",massFlux},
                             {"volume.massMoment",massMoment}});
        else grid_.copyFaces({{"volume.gasSweep",gas_},{"volume.liquidSweep",liquid_},{"volume.massSweep",massFlux}});

        if(sample) {
            auto& rows=integral_->rows;
            rows.keys.clear();rows.samples.clear();
            for(int c:grid_.owned) {
                const int liquid=integral_->liquidCount[c];
                if(initial[c]==alpha[c] && !cutCell(initial[c]) && (liquid==0 || liquid==count))continue;
                rows.keys.push_back(grid_.globalCell(c));
                rows.samples.insert(rows.samples.end(),{initial[c],alpha[c],double(liquid),dilatationDensity(initial,c)});
                for(int d=0;d<2;++d)for(int sign:{-1,1}) {
                    const int f=d*grid_.total+(sign>0?c:c-grid_.stride[d]);
                    rows.samples.insert(rows.samples.end(),{gas_[f],liquid_[f],massFlux[f]});
                    if(!massMoment.empty())rows.samples.push_back(massMoment[f]);
                }
            }
        }
    }
    // 物理边界可能横跨分区。按唯一内侧控制体计收支，避免在重复边界点上重复计算。
    for(int c:grid_.owned)for(int axis=0;axis<2;++axis)for(int sign:{-1,1}) {
        const int s=grid_.stride[axis];
        if(grid_.active(c+sign*s))continue;
        const int f=axis*grid_.total+(sign>0?c:c-s);
        outwardGas+=sign*gas_[f]*grid_.h*grid_.h;
        outwardMass+=sign*massFlux[f]*grid_.h*grid_.h;
        const int side=2*axis+(sign>0);
        if(grid_.model.boundary[side].faradaic && grid_.exteriorSide(c,side))
            inletGas[side]-=sign*gas_[f]*grid_.h*grid_.h;
    }
}

void GeometricTransport::transportDistance(const Array& speed,double dt) {
    const double scale=dt/grid_.h;
    for(int c:grid_.owned) {
        double value=distance[c];
        for(int axis=0;axis<2;++axis)for(int sign:{-1,1}) {
            const int s=grid_.stride[axis],f=axis*grid_.total+(sign>0?c:c-s);
            const double q=stripFraction(grid_,c,axis,sign*scale*speed[f]);
            if(q<0.) {
                const auto* b=grid_.boundary(c,2*axis+(sign>0));
                // 开口回流用纯相平台。选择入口整面迹时，定速入口按近场距离外推。
                const double up=!b?distance[c+sign*s]:
                    b->kind==Kind::Velocity && !inletSide_.empty()?inletDistance(distance[c],b->gasFraction,grid_.h,grid_.span(c,axis)):
                    (1.-2.*b->gasFraction)*radius*grid_.h;
                value-=q*(up-distance[c]);
            }
        }
        distanceWork_[c]=value;
    }
    grid_.copy("volume.advectedDistance",distanceWork_,1,1);
}

void GeometricTransport::correctDistance() {
    reconstruct(alpha,&distanceWork_);
    redistance(alpha);
    computeCurvature(alpha);
}

Math::Geometry::FaceCoverage GeometricTransport::gasSection(const Array& a,int c,int axis,int sign) const {
    if(a[c]==0. || a[c]==1.)return {a[c],1.-a[c],-1};
    return PlanarCut(normal_[c],normal_[grid_.total+c],a[c]).faceInterval(axis,sign);
}

template<class Visit>
void GeometricTransport::visitSegments(const Array& a,int left,int right,int bottom,int top,
                                       bool phaseBoundary,Visit&& segment) const {
    const int mx=grid_.mesh.MX(),n=grid_.total;
    // 这是对已同步几何的只读查询。分区边界两侧可以各自测距，不生成第二份面通量。
    const auto alongFace=[&](int i,int j,int c,int axis) {
        const int t=c+(axis==0?1:mx);
        if(!grid_.active(t))return; // 不把固壁或开口当作气液界面。
        const auto add=[&](double lo,double hi) {
            segment(i,j,axis==0?Segment2{{.5,lo},{.5,hi}}:Segment2{{lo,.5},{hi,.5}});
        };
        if(!cutCell(a[c]) && !cutCell(a[t])) {
            if(a[c]!=a[t])add(-.5,.5);
            return;
        }
        if(!phaseBoundary)return;
        // 两格给出的气相区间在公共面上未必完全拼合。只有一侧是气体的部分也在并集边界上。
        const auto l=gasSection(a,c,axis,1),r=gasSection(a,t,axis,-1);
        l.symmetricDifference(r,add);
    };
    for(int j=bottom;j<=top;++j)for(int i=left;i<=right;++i) {
        const int c=grid_.cell(i,j);
        if(!grid_.active(c))continue;
        if(cutCell(a[c]))segment(i,j,PlanarCut(normal_[c],normal_[n+c],a[c]).segment());
        else if(!inletSide_.empty() && inletSide_[c]>=0) {
            // 入口两侧尚为相反纯相时，界面正位于入口本身，没有格内截线。
            const int side=inletSide_[c];
            const double b=side%2?.5:-.5;
            if(a[c]!=grid_.model.boundary[side].gasFraction)
                segment(i,j,side/2==0?Segment2{{b,-.5},{b,.5}}:Segment2{{-.5,b},{.5,b}});
        }
        if(i<right)alongFace(i,j,c,0);
        if(j<top)alongFace(i,j,c,1);
    }
}

double GeometricTransport::pointDistance(const Array& a,int host,Math::Geometry::Point2 offset,
                                         Math::Geometry::PathDirection<2>* paths) const {
    int x,y,z;
    grid_.mesh.getIJK(grid_.fieldCell(host),x,y,z);
    const int g=grid_.mesh.NG();
    if(x<g || x>=g+grid_.mesh.NX() || y<g || y>=g+grid_.mesh.NY() || z!=g || !grid_.active(host)
        || !(offset.x>=-.5 && offset.x<.5 && offset.y>=-.5 && offset.y<.5))
        throw std::invalid_argument("PLIC distance needs a local active host and a point inside its half-open cell");
    const auto window=distanceWindows_.empty()?Window{}:distanceWindows_[(y-g)*grid_.mesh.NX()+x-g];
    // 点可偏离格心半格。7×7 矩形外任一点至少相距 3h，矩形边界外的邻格信息不参与查询。
    double nearest=pointBand;
    visitSegments(a,x-3,x+3,y-3,y+3,true,[&](int i,int j,Segment2 line) {
        const int c=grid_.cell(i,j);
        double dx=x-i,dy=y-j;
        if(grid_.rectilinear()) {
            dx=(grid_.x[host]-grid_.x[c])/grid_.h;
            dy=(grid_.y[host]-grid_.y[c])/grid_.h;
            const double wx=grid_.span(c,0)/grid_.h,wy=grid_.span(c,1)/grid_.h;
            line.a.x*=wx;line.b.x*=wx;line.a.y*=wy;line.b.y*=wy;
        }
        const double px=dx+offset.x*(grid_.span(host,0)/grid_.h);
        const double py=dy+offset.y*(grid_.span(host,1)/grid_.h);
        Math::Geometry::Point2 first;
        double d=line.distance(px,py,paths?&first:nullptr);
        if(paths?!paths->competes(d,nearest):d>=nearest)return;
        if(const int side=window.obstructingSide({i-x,j-y,0})) {
            // 点在宿主的闭包内。宿主只判候选角，是否遮挡仍取决于点的实际偏移和有限截线。
            const auto corner=metricCorner(host,window,side);
            d=Math::Geometry::distanceAroundCorner(line,{px,py},{dx+corner.x,dy+corner.y},
                corner.sx,corner.sy,paths?&first:nullptr);
        }
        if(paths && paths->competes(d,nearest))paths->add(d,{first.x,first.y});
        nearest=std::min(nearest,d);
    });
    if(nearest==0.)return 0.;
    bool gas=a[host]==1.;
    if(cutCell(a[host])) {
        // 以相同面积反演出的半平面判侧。既不能用宿主格平均值，也不能用四格距离插值替代。
        const double nx=normal_[host],ny=normal_[grid_.total+host];
        const double signedPlane=std::fma(nx,offset.x,ny*offset.y)-
            std::hypot(nx,ny)*PlanarCut(nx,ny,a[host]).offset();
        if(signedPlane==0.)return 0.;
        gas=signedPlane<0.;
    }
    return (gas?-grid_.h:grid_.h)*nearest;
}

void GeometricTransport::redistance(const Array& a) {
    const int g=grid_.mesh.NG();
    const int nx=grid_.mesh.NX(),ny=grid_.mesh.NY();
    for(int c:grid_.local)distance[c]=radius;
    // 将有限截线的最近距离散布到本分区的窄带。三层外区已包含全部候选，
    // 因此无需在分区边缘假设界面为无限直线或跨进程做距离平均。
    const auto segment=[&](int i,int j,Segment2 line) {
        const int c=grid_.cell(i,j);
        if(grid_.rectilinear()) {
            const double x=grid_.span(c,0)/grid_.h,y=grid_.span(c,1)/grid_.h;
            line.a.x*=x;line.b.x*=x;line.a.y*=y;line.b.y*=y;
        }
        for(int y=std::max(g,j-3);y<=std::min(g+ny-1,j+3);++y)
            for(int x=std::max(g,i-3);x<=std::min(g+nx-1,i+3);++x) {
                const int t=grid_.cell(x,y);
                if(!grid_.active(t))continue;
                const double px=grid_.rectilinear()?(grid_.x[t]-grid_.x[c])/grid_.h:x-i;
                const double py=grid_.rectilinear()?(grid_.y[t]-grid_.y[c])/grid_.h:y-j;
                double d=line.distance(px,py);
                // 欧氏距离是任何域内路径的下界，已超过当前最小值的候选无需判遮挡。
                if(d>=distance[t])continue;
                if(!distanceWindows_.empty()) {
                    const auto& window=distanceWindows_[(y-g)*nx+x-g];
                    if(const int side=window.obstructingSide({i-x,j-y,0})) {
                        const auto corner=metricCorner(t,window,side);
                        d=Math::Geometry::distanceAroundCorner(line,{px,py},{px+corner.x,py+corner.y},corner.sx,corner.sy);
                    }
                }
                distance[t]=std::min(distance[t],d);
            }
    };
    const bool phaseBoundary=grid_.model.distanceSurface==FDM::ImmiscibleInput::DistanceSurface::PhaseBoundary;
    visitSegments(a,g-3,g+nx+2,g-3,g+ny+2,phaseBoundary,segment);
    for(int c:grid_.owned)distance[c]*=a[c]>.5?-grid_.h:grid_.h;
    grid_.copy("volume.signedDistance",distance,1,distanceDepth());
}

int GeometricTransport::distanceDepth() const {
    return grid_.model.distanceNormal==FDM::ImmiscibleInput::DistanceNormal::MeanResultant?2:1;
}

void GeometricTransport::distanceNormals() {
    const int mx=grid_.stride[1];
    // 此时预测距离已经被截线重建消费，平滑的输入仅为刚重置的 distance。
    auto& smoothed=distanceWork_;
    const double h=grid_.h;
    const bool symmetric=grid_.model.curvatureFilter==FDM::ImmiscibleInput::CurvatureFilter::Symmetric;
    // 真实域内归一化。成对模板还保持一阶矩为零，直线距离即使靠墙也不会被平滑成人工弯曲。
    for(int c:grid_.owned) {
        double gradientMean=0.,weight=0.;
        // 各轴两侧按中心距反比分配权重，完整三点作用在一次距离上不移动零点。
        // 不等距的两条对角通常不共线。对称模板须同时保留四个角和两轴，才能消除两个一阶矩。
        double filter[2][3]{{1.,2.,1.},{1.,2.,1.}};
        bool corners=true;
        if(grid_.rectilinear()) {
            for(int d=0;d<2;++d) {
                const int step=grid_.stride[d];
                if(grid_.active(c-step) && grid_.active(c+step)) {
                    const double L=grid_.spacing(c,c-step,d),R=grid_.spacing(c,c+step,d);
                    filter[d][0]=2.*R/(L+R);filter[d][2]=2.*L/(L+R);
                } else if(symmetric)corners=false;
            }
            if(symmetric)for(int offset:{1+mx,1-mx})
                corners=corners && grid_.active(c+offset) && grid_.active(c-offset);
        }
        for(int j=-1;j<=1;++j)for(int i=-1;i<=1;++i) {
            const int t=c+i+j*mx;
            if(grid_.active(t) && (!symmetric || grid_.active(c-i-j*mx)) && (corners || !i || !j)) {
                const double w=filter[0][i+1]*filter[1][j+1];
                gradientMean+=w*distance[t];weight+=w;
            }
        }
        smoothed[c]=gradientMean/(weight*h);
    }
    // 内面另一端沿法向一格，取切向导数再沿正交方向一格，矩形一层含四个对角。
    grid_.copy("volume.mollifiedDistance",smoothed,1,1);
    const auto value=[&](int c){return smoothed[c];};
    const auto slope=[&](int c,int s){return tangentialSlope(grid_,c,s,value);};
    for(const auto& face:grid_.faces) {
        const int l=face.lower,r=face.upper,axis=face.axis,f=face.slot;
        if(face.patch) {
            const auto& b=*face.patch;
            if(b.kind==Kind::NoSlip || b.kind==Kind::Slip)
                normalFace_[f]=face.exterior*contactCosine(b.liquidAngle);
            else {
                const int c=face.interior();
                const double x=slope(c,grid_.stride[axis]),y=slope(c,grid_.stride[1-axis]);
                normalFace_[f]=x/std::sqrt(x*x+y*y+1.e-16);
            }
        } else {
            const int tangent=grid_.stride[1-axis];
            const double x=(smoothed[r]-smoothed[l])*(h/grid_.spacing(l,r,axis));
            const double y=grid_.atFace(l,r,axis,slope(l,tangent),slope(r,tangent));
            // 正则化无量纲法向，常数距离平台上的通量为零。
            normalFace_[f]=x/std::sqrt(x*x+y*y+1.e-16);
        }
    }
    if(grid_.model.distanceNormal==FDM::ImmiscibleInput::DistanceNormal::MeanResultant) {
        // 作用于内面距离曲率。墙面角度和开口闭合保持原值，零法向乘任意有限合长度仍为零。
        for(const auto& face:grid_.faces)if(!face.patch && normalFace_[face.slot]!=0.)
            normalFace_[face.slot]*=directionLength(grid_,distance,face.lower,face.axis);
    }
}

double GeometricTransport::fractionBase(const Array& a,int c,int d) const {
    // Gauss 梯度用相对本格的面增量。两侧同相时差严格为零，避免绝对常数的加权舍入成为法向。
    const double width=grid_.span(c,d);
    const auto increment=[&](int s) {
        const int t=c+s*grid_.stride[d];
        if(grid_.active(t))
            return (a[t]-a[c])*(width/(width+grid_.span(t,d)));
        const auto& b=*grid_.boundary(c,2*d+(s>0));
        return b.kind==Kind::Velocity?b.gasFraction-a[c]:0.;
    };
    return (increment(-1)-increment(1))*(grid_.h/width);
}

void GeometricTransport::updateWetting(const Array& before,const Array& after) {
    const double h=grid_.h;
    for(std::size_t first=0;first<contact_.size();) {
        const int c=contact_[first].cell;
        std::array<double,2> g{fractionBase(after,c,0),fractionBase(after,c,1)};
        // 法导数沿用上一段。先将边界试迹约束在当前格可达范围，角点不能按面更新后顺序读取。
        std::size_t end=first;
        while(end<contact_.size() && contact_[end].cell==c) {
            const auto& w=contact_[end++];
            const double old=wallIncrement_[wallSlot(c,w.axis,w.sign)];
            const double trial=Math::Geometry::wettingIncrement(after[c],after[c],old);
            g[w.axis]+=w.sign*trial*(h/grid_.span(c,w.axis));
        }
        for(std::size_t k=first;k<end;++k) {
            const auto& w=contact_[k];
            double& rise=wallIncrement_[wallSlot(c,w.axis,w.sign)];
            const double previous=before[c]-rise;
            const double tangent=.5*(grid_.span(c,w.axis)/h)*g[1-w.axis];
            const double target=w.cosine*std::hypot(rise,tangent);
            rise=Math::Geometry::wettingIncrement(after[c],previous,target);
        }
        first=end;
    }
}

double GeometricTransport::wettingFraction(const Array& a,const PlanarGrid::Face& wall) const {
    const int c=wall.interior();
    if(grid_.model.tractionWall==FDM::ImmiscibleInput::FractionWall::CarriedGradient)
        return a[c]-wallIncrement_[wall.slot];
    return contactFraction(a,c,2*wall.axis+(wall.exterior>0));
}

double GeometricTransport::contactFraction(const Array& a,int c,int face) const {
    std::array<double,4> cosine{};
    for(int side=0;side<4;++side) {
        const auto* b=grid_.boundary(c,side);
        if(b && (b->kind==Kind::NoSlip || b->kind==Kind::Slip))
            cosine[side]=contactCosine(b->liquidAngle);
    }
    // 应力可在非分向压缩之后取端点相量。此时旧工作梯度可能仍是末段起点，故按本次输入局部重算。
    const auto g=Math::Geometry::contactGradient({fractionBase(a,c,0),fractionBase(a,c,1)},cosine,
        {grid_.h/grid_.span(c,0),grid_.h/grid_.span(c,1)},a[c]);
    return Math::Geometry::contactGasTrace(a[c],cosine[face],
        std::hypot(g[0],g[1]),grid_.span(c,face/2)/grid_.h);
}

void GeometricTransport::fractionNormals(const Array& a,FDM::ImmiscibleInput::FractionWall trace,bool donorSlopes) {
    const int n=grid_.total;
    for(int c:grid_.owned)for(int d=0;d<2;++d)fractionGradient_[d*n+c]=fractionBase(a,c,d);
    if(trace==FDM::ImmiscibleInput::FractionWall::CarriedGradient) {
        for(const auto& w:contact_) {
            const double rise=wallIncrement_[wallSlot(w.cell,w.axis,w.sign)];
            fractionGradient_[w.axis*n+w.cell]+=w.sign*rise*(grid_.h/grid_.span(w.cell,w.axis));
        }
    } else if(trace==FDM::ImmiscibleInput::FractionWall::ContactGradient) {
        for(std::size_t i=0;i<contact_.size();) {
            std::array<double,4> cosine{};
            const int c=contactAngles(i,cosine);
            const auto g=Math::Geometry::contactGradient({fractionGradient_[c],fractionGradient_[c+n]},
                cosine,{grid_.h/grid_.span(c,0),grid_.h/grid_.span(c,1)},a[c]);
            fractionGradient_[c]=g[0];
            fractionGradient_[c+n]=g[1];
        }
    }
    if(donorSlopes) {
        for(int d=0;d<2;++d)calculateFractionSlopes(a,d,fractionSlope_.data()+d*n);
        grid_.copyFaceCells({{"volume.negativeFractionGradient",fractionGradient_,2},
                             {"volume.fractionSlope",fractionSlope_,2}});
    } else grid_.copyFaceCells({{"volume.negativeFractionGradient",fractionGradient_,2}});
    for(const auto& face:grid_.faces) {
        const int d=face.axis;
        if(face.patch && (face.patch->kind==Kind::NoSlip || face.patch->kind==Kind::Slip)) {
            normalFace_[face.slot]=face.exterior*contactCosine(face.patch->liquidAngle);
        } else {
            const auto component=[&](int k) {
                const int base=k*n;
                if(face.patch)return fractionGradient_[base+face.interior()];
                return grid_.atFace(face.lower,face.upper,d,fractionGradient_[base+face.lower],fractionGradient_[base+face.upper]);
            };
            const double x=component(d),y=component(1-d);
            normalFace_[face.slot]=x/(std::hypot(x,y)+1.e-8);
        }
    }
}

double GeometricTransport::capillaryTraceSkew(int lower,int upper,int axis) const {
    const double l=alpha[lower],r=alpha[upper];
    const bool left=cutCell(l),right=cutCell(r);
    const auto& model=grid_.model;
    // 仅一条截线时，纯格在公共面上的相迹由其整格占满条件给定。界面与整面重合则各占一半势跳。
    if(!left && !right)return 0.;
    if(!left)return -model.capillaryDifference(l,r);
    if(!right)return model.capillaryDifference(l,r);
    // 两侧独立截线在同一面给出两个几何估计。等权最小二乘确定共同迹，不平均任何跨区状态或通量。
    const auto low=gasSection(alpha,lower,axis,1);
    const auto high=gasSection(alpha,upper,axis,-1);
    const double trace=.5*(low.covered+high.covered);
    return model.capillaryDifference(l,trace)+model.capillaryDifference(r,trace);
}

double GeometricTransport::cutMeasure(const Array& a,int c) const {
    if(!cutCell(a[c]))return 0.;
    const PlanarCut cut(normal_[c],normal_[grid_.total+c],a[c]);
    return grid_.rectilinear()?cut.cutLength(grid_.span(c,0)/grid_.h,grid_.span(c,1)/grid_.h):cut.cutLength();
}

GeometricTransport::InterfaceLengths GeometricTransport::interfaceLengths(const Array& a) const {
    InterfaceLengths lengths;
    for(int c:grid_.owned)lengths.cuts+=grid_.h*cutMeasure(a,c);
    // 仅一侧有气的部分也是分片气区的边界，纯气和纯液在格面相接时计整张面。
    for(const auto& face:grid_.faces)if(!face.patch) {
        const int l=face.lower,r=face.upper,d=face.axis;
        const auto left=gasSection(a,l,d,1),right=gasSection(a,r,d,-1);
        lengths.seams+=grid_.span(l,1-d)*left.differenceLength(right);
    }
    return lengths;
}

void GeometricTransport::projectCutCurvature(const Array& a) {
    if(grid_.model.circleResidual()) {
        if(!bendInitialized_) {
            bool complete=true;
            for(auto& row:circleBends_) {
                row.initial=curvature[row.cell];
                complete=complete && heightWeight[row.cell]==1. && std::isfinite(row.initial);
            }
            grid_.require(complete,"circleResidual needs complete integratedArc height coverage in every initial mixed cell");
            bendInitialized_=true;
        }
        // 对解析平衡态作残差离散。参考格退出混合区后不施力，新混合格使用本次真实高度列。
        for(const auto& row:circleBends_)if(cutCell(a[row.cell]))
            curvature[row.cell]=row.exact+(curvature[row.cell]-row.initial);
        return;
    }
    if(grid_.model.circularPockets()) {
        bool valid=true;
        for(int c:grid_.owned)if(cutCell(a[c])) {
            if(const auto k=circularPocket(grid_,a,c)) {
                curvature[c]=*k;
                valid=valid && std::isfinite(*k);
            }
        }
        grid_.require(valid,"circularPockets needs representable signed inverse radius for each selected gas or liquid area");
        return;
    }
    if(!grid_.model.joinsCuts())return;
    // 截线端点只有在公共面的同一端共享正长度气迹、另一端共享正长度液迹时才配对。
    // 穿过角点或单侧整面覆盖都没有这个自由度。每条直截线至多配对两个端点。
    using Projection=FDM::ImmiscibleInput::CurvatureProjection;
    const auto projection=grid_.model.curvatureProjection;
    grid_.copyFaceCells({{"volume.cellCurvature",curvature}});
    auto& exchange=normalFace_;
    bool valid=true;
    for(const auto& face:grid_.faces) {
        double& flux=exchange[face.slot];
        flux=0.;
        const int l=face.lower,r=face.upper;
        if(face.patch || !cutCell(a[l]) || !cutCell(a[r]))continue;
        const auto left=gasSection(a,l,face.axis,1);
        const int side=left.mixedSide();
        if(!side)continue;
        const auto right=gasSection(a,r,face.axis,-1);
        if(side!=right.mixedSide())continue;
        // 左格收到 +F，右格收到 -F，回到线均值时再除本格的两倍弦长。
        // 两段即使同为极小三角形也无需先乘两个小量。
        const double u=cutMeasure(a,l),v=cutMeasure(a,r),small=std::min(u,v),large=std::max(u,v);
        const double change=curvature[r]-curvature[l];
        flux=(small/(1.+small/large))*change;
        if(projection==Projection::SharedTrace) {
            // 同向气迹从公共面的同一端起算。直接按另一端的位置求液迹，避免 1 减几乎全满的长迹。
            // g+w<=1，故 4gw<=1。仅在两侧都恰好对半时完整交换，趋近任一面端时连续消失。
            const double gas=std::min(left.covered,right.covered);
            const double liquid=std::min(left.uncovered,right.uncovered);
            const double weight=4.*gas*liquid;
            valid=valid && weight>0. && weight<=1.;
            flux*=weight;
        } else if(projection==Projection::MatchedTrace) {
            // 每相以 H/A 量化两边覆盖的一致性。直接用短端比例，避免小迹上 1−近一数的消减。
            const auto ratio=[](double x,double y) {
                const double q=2.*std::min(x,y)/(x+y);
                return std::fma(-q,q,2.*q);
            };
            const double gas=ratio(left.covered,right.covered);
            const double liquid=ratio(left.uncovered,right.uncovered);
            const double weight=gas*liquid;
            valid=valid && weight>0. && weight<=1.;
            flux*=weight;
        }
        valid=valid && small>0. && std::isfinite(flux) && (change==0. || flux!=0.);
    }
    grid_.copyFaces({{"volume.cutCurvatureExchange",exchange}});
    for(int c:grid_.owned)if(cutCell(a[c])) {
        const int y=c+grid_.total;
        const double net=(exchange[c]-exchange[c-1])+(exchange[y]-exchange[y-grid_.stride[1]]);
        if(net!=0.)curvature[c]+=.5*net/cutMeasure(a,c);
        valid=valid && std::isfinite(curvature[c]);
    }
    grid_.require(valid,"Joined PLIC curvature needs a positive cut length and representable endpoint transfers");
}

void GeometricTransport::computeCurvature(const Array& a) {
    const int mx=grid_.stride[1],n=grid_.total;
    const double h=grid_.h;
    if(grid_.model.curvature==FDM::ImmiscibleInput::Curvature::FractionDivergence)fractionNormals(a,grid_.model.curvatureWall);
    else distanceNormals();
    grid_.copyFaces({{"volume.normalFace",normalFace_}});
    // 仅在混合格或存在非零相分数差的力模板上需要曲率。在纯相平台不用虚构界面。
    const auto support=[&](int c) {
        if(cutCell(a[c]))return true;
        for(int s:grid_.stride)for(int t:{c-s,c+s})
            if(grid_.active(t) && a[t]!=a[c])return true;
        return false;
    };
    for(int c:grid_.owned) {
        if(grid_.rectilinear())curvature[c]=support(c)?
            (normalFace_[c]-normalFace_[c-1])/grid_.span(c,0)
            +(normalFace_[n+c]-normalFace_[n+c-mx])/grid_.span(c,1):0.;
        else curvature[c]=support(c)?((normalFace_[c]-normalFace_[c-1])
            +(normalFace_[n+c]-normalFace_[n+c-mx]))/h:0.;
    }
    // 两端的均值与截线长度权只读端点。变差权还读两端的 3×3 邻域，最远曲率在第二层。
    const int depth=grid_.model.curvatureTransfer==FDM::ImmiscibleInput::CurvatureTransfer::VariationWeighted?2:1;
    // 配对力在每个规范格累加相邻曲率差。即使规范面只需共享点，另一端的格仍要读完整一圈。
    const bool endpointsOnly=depth==1 && !grid_.model.pairedExchange();
    const auto close=[&] {
        projectCutCurvature(a);
        if(!grid_.model.averagesCurvature())return;
        const auto sample=[&](int c) {
            const double x=grid_.span(c,0)/h,y=grid_.span(c,1)/h;
            const double nx=normal_[c],ny=normal_[n+c];
            const PlanarCut line(nx,ny,a[c]);
            const auto chord=line.segment();
            // PLIC 系数属于单位方格。先除以真实格宽，才得到物理空间的单位方向。
            const double norm=std::hypot(nx/x,ny/y);
            return Math::SurfaceSample<2>{{nx/x/norm,ny/y/norm},
                {.5*x*(chord.a.x+chord.b.x),.5*y*(chord.a.y+chord.b.y)},{x,y},line.cutLength(x,y)};
        };
        const auto publish=[&](const char* key,Array& value,Array* share) {
            if(share)grid_.copy({{key,value},{"volume.surfaceShare",*share}},1);
            else grid_.copy(key,value,1,1);
        };
        averageCurvature(grid_.stride,grid_.owned,a,curvature,grid_.model.correctsAverage(),
            [&](int c){return grid_.active(c);},sample,publish,
            [&](bool ok,const char* why){grid_.require(ok,why);});
    };
    if(heightWeight.empty()) {
        close();
        if(endpointsOnly)grid_.copyFaceCells({{"volume.curvature",curvature}});
        else grid_.copy("volume.curvature",curvature,1,depth);
        return;
    }
    // 两种曲率的支撑由同一份 alpha 和活动掩码定义。高度列覆盖之外的份额由法向散度表达。
    using Height=Math::Geometry::HeightCurvature;
    const bool weightByTurn=grid_.model.curvature==FDM::ImmiscibleInput::Curvature::TurnWeightedHeight;
    const bool arcCorrected=grid_.model.heightBend==FDM::ImmiscibleInput::HeightBend::ArcCorrected;
    const bool integral=grid_.model.heightBend==FDM::ImmiscibleInput::HeightBend::IntegratedArc;
    const bool branch=grid_.model.heightSpan==FDM::ImmiscibleInput::HeightSpan::BoundedBranch;
    const bool orthogonal=grid_.model.heightBoundary==FDM::ImmiscibleInput::HeightBoundary::OrthogonalWall;
    bool valid=true;
    const auto column=[&](int c,int axis) {
        const int along=grid_.stride[axis],across=grid_.stride[1-axis];
        std::array<std::array<double,7>,3> aij;
        std::array<int,3> mid;
        // 先由中心列确定候选直壁。三列必须有完全相同的活动范围，且只在一端接同相完全润湿壁。
        int begin=0,end=6;
        if(grid_.model.heightBoundary==FDM::ImmiscibleInput::HeightBoundary::WettingTrace) {
            begin=end=3;
            while(begin>0 && grid_.active(c+(begin-4)*along))--begin;
            while(end<6 && grid_.active(c+(end-2)*along))++end;
            if(begin>0 && end<6)return Height{};
        }
        for(int j=-1;j<=1;++j) {
            const int t0=c+j*across;
            if(orthogonal && !grid_.active(t0)) {
                // 在高度方向平行于平直壁面时，90° 接触给出零横向一阶导数。
                // 偶延拓直接用内侧第一列的面积均值和宽度，不创建界面或改写壁外数据。
                for(int i=-3;i<=3;++i) {
                    const int inner=c+i*along;
                    if(!grid_.active(inner))return Height{};
                    const auto* patch=grid_.boundary(inner,2*(1-axis)+int(j>0));
                    if(!patch || (patch->kind!=Kind::Slip && patch->kind!=Kind::NoSlip) ||
                       patch->liquidAngle!=90.)return Height{};
                }
                mid[j+1]=c;
            } else mid[j+1]=t0;
            const int middle=mid[j+1];
            for(int i=0;i<7;++i) {
                const int t=middle+(i-3)*along;
                const bool present=i>=begin && i<=end;
                if(grid_.active(t)!=present)return Height{};
                if(present)aij[j+1][i]=a[t];
            }
            if(begin==0 && end==6)continue;
            const bool upper=end<6;
            const int cell=middle+((upper?end:begin)-3)*along;
            const auto* patch=grid_.boundary(cell,2*axis+int(upper));
            if(!patch || patch->kind!=Kind::NoSlip ||
               (patch->liquidAngle!=0. && patch->liquidAngle!=180.))return Height{};
            // 接触角按液侧定义。仅把已声明的迹用于高度差与单调性，不写入固体格或物理气量。
            const double trace=patch->liquidAngle==0.?0.:1.;
            if(j>-1 && trace!=aij[0][upper?6:0])return Height{};
            for(int i=0;i<begin;++i)aij[j+1][i]=trace;
            for(int i=end+1;i<7;++i)aij[j+1][i]=trace;
        }
        double margin;
        if(branch) {
            const auto full=[&](int cell,int sign,double phase) {
                const auto x=gasSection(a,cell,axis,sign);
                return phase==0.?x.covered==0.:x.uncovered==0.;
            };
            const auto both=[&](std::size_t j,int i,int sign,double phase) {
                if(i+sign<begin || i+sign>end)return false;
                const int cell=mid[j]+(i-3)*along;
                return full(cell,sign,phase) && full(cell+sign*along,-sign,phase);
            };
            if(!Height::boundedBranch(aij,both))return Height{};
        }
        if(grid_.rectilinear() || integral) {
            std::array<double,3> widths;
            std::array<double,7> spans;
            for(int j=0;j<3;++j)widths[j]=grid_.span(mid[j],1-axis)/h;
            // 迹在三列的同一行相等，对高度差的贡献恒为零。只有真实行读取物理宽度。
            for(int i=0;i<7;++i)spans[i]=i<begin || i>end ? 0. : grid_.span(c+(i-3)*along,axis)/h;
            if(integral) {
                if(!Height::monotone(aij,margin))return Height{};
                const auto value=Math::Geometry::integratedArc(Height::secant(aij,widths,spans,0),
                    Height::secant(aij,widths,spans,1),widths,weightByTurn);
                valid=valid && std::isfinite(value.bend);
                return value;
            }
            return Height::rectilinearColumn(aij,widths,spans,weightByTurn);
        }
        return Height::column(aij,weightByTurn,arcCorrected);
    };
    for(int c:grid_.owned) {
        heightWeight[c]=0.;
        if(!support(c))continue;
        const double div=curvature[c];
        const auto x=column(c,0),y=column(c,1);
        curvature[c]=Height::combine(x,y,div,h,heightWeight[c]);
        if(branch && integral && heightWeight[c]<1. && cutCell(a[c])) {
            // 对中心二图剩余的几何测度，投影同一格参与的四个偏置三列积分。
            // 同一界面在切向端格仍可作为单值图，距最外样本不超过两列三行。
            std::array<Height,6> sides{};
            sides[4]=x;sides[5]=y;
            int j=0;
            for(int axis:{0,1})for(int sign:{-1,1}) {
                const int neighbour=c+sign*grid_.stride[1-axis];
                if(grid_.active(neighbour))sides[j]=column(neighbour,axis);
                ++j;
            }
            double part=0.;
            const double projected=Height::projected<4>(sides,div,h,part,1.);
            const double centre=heightWeight[c];
            curvature[c]=Height::combine(x,y,projected,h,heightWeight[c]);
            heightWeight[c]=centre+(1.-centre)*part;
        }
    }
    if(integral)grid_.require(valid,"integratedArc needs finite converged cell-average slope moments in every supported column");
    close();
    if(endpointsOnly)grid_.copyFaceCells({{"volume.curvature",curvature},{"volume.heightWeight",heightWeight}});
    else grid_.copy({{"volume.curvature",curvature},{"volume.heightWeight",heightWeight}},depth);
}

void GeometricTransport::rebuildExchanged(const Array& change,const std::map<int,Math::Geometry::Point2>* radial) {
    // 点相重分配没有走过新的时间段。只在改变相量的格重新施加边界可行区间，不增加一次接触角推进。
    if(!wallIncrement_.empty())for(const auto& w:contact_)if(change[w.cell]!=0.) {
        auto& rise=wallIncrement_[wallSlot(w.cell,w.axis,w.sign)];
        rise=Math::Geometry::wettingIncrement(alpha[w.cell],alpha[w.cell],rise);
    }
    // 被移除的气区不再产生截线。新增截线没有步首距离可沿流回溯。未变格保留已完成的 CLSVOF 方向。
    if(radial) {
        // 圆距离 |X-C|-R 的梯度只给方向。其截距必须与圆盘实际截取的面积相容。
        bool valid=true;
        for(int c:grid_.owned)if(change[c]>0. && cutCell(alpha[c])) {
            const auto it=radial->find(c);
            if(it==radial->end()){valid=false;continue;}
            auto x=it->second;
            // 圆距离给物理空间方向。映到宿主的单位格时平面系数分别乘两轴格宽。
            if(grid_.rectilinear()) {
                x.x*=grid_.span(c,0)/grid_.h;
                x.y*=grid_.span(c,1)/grid_.h;
            }
            const double r=std::hypot(x.x,x.y);
            if(!(r>0. && std::isfinite(r))){valid=false;continue;}
            normal_[c]=x.x/r;normal_[grid_.total+c]=x.y/r;
        }
        grid_.require(valid,"supportDisk needs a nonzero radius vector in every new mixed cell");
        constrainNormals(alpha,3,&change);
    } else reconstruct(alpha,nullptr,3,&change);
    redistance(alpha);
    computeCurvature(alpha);
}

void GeometricTransport::rebuild(const Array& a) {
    reconstruct(a);
    redistance(a);
    computeCurvature(a);
}

void GeometricTransport::initialize(Array& initial,Array& velocity,int velocityDepth) {
    const auto& model=grid_.model;
    const bool bubbleVelocity=!model.disks.empty() && model.disks.front().velocity.has_value();
    const bool analytic=model.exactCircleDistance();
    const bool radial=analytic || bubbleVelocity;
    const double sign=model.alpha0==1.?-1.:1.;
    const double h=grid_.h;
    const int n=grid_.total;
    double required=1.;
    if(grid_.rectilinear() && !model.disks.empty())for(const auto& axis:*model.planarFaces)
        for(std::size_t k=1;k<axis.size();++k)required=std::max(required,(axis[k]-axis[k-1])/h);
    // 等距格使用全局整数格号。逐格用已舍入的物理坐标减圆心，
    // 会把本应相同的角点分成几个位置，在恰好相切的格内产生虚假的正面积。
    std::vector<std::array<double,3>> disks;
    disks.reserve(model.disks.size());
    for(const auto& disk:model.disks) {
        const double x=(disk.x-grid_.left)/h,y=(disk.y-grid_.bottom)/h,r=disk.radius/h;
        if(!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(r*r) || r<required)
            throw std::invalid_argument("Initial gas disks need finite coordinates, area and radius >= maximum cell width");
        disks.push_back({x,y,r});
    }
    std::vector<double> cells(disks.size());
    bool valid=true;
    for(int c:grid_.owned) {
        initial[c]=model.alpha0;
        for(int d=0;d<2;++d)velocity[d*n+c]=model.velocity0[d];
        if(model.cosine) {
            // 公共格面的坐标只由全局索引确定，相邻分区必须在同一个交点积分。
            const auto id=grid_.globalCell(c);
            const auto edge=[&](int axis,int i) {
                if(model.planarFaces)return (*model.planarFaces)[axis][i];
                return (axis==0?grid_.left:grid_.bottom)+(i-.5)*h;
            };
            const int i=id%grid_.width,j=id/grid_.width;
            const auto& wave=*model.cosine;
            initial[c]=Math::Geometry::cosineUpperFraction(edge(0,i),edge(0,i+1),edge(1,j),edge(1,j+1),
                wave.meanY,wave.amplitude,wave.wavelength,wave.originX);
            valid=valid && initial[c]>=0. && initial[c]<=1.;
        }
        if(disks.empty())continue;
        const auto id=grid_.globalCell(c);
        const double col=double(id%grid_.width),row=double(id/grid_.width);
        double nearest=radius;
        for(std::size_t i=0;i<disks.size();++i) {
            const auto [cx,cy,rd]=disks[i];
            const double x=grid_.rectilinear()?(grid_.x[c]-model.disks[i].x)/h:col-cx;
            const double y=grid_.rectilinear()?(grid_.y[c]-model.disks[i].y)/h:row-cy;
            const double r=std::hypot(x,y);
            if(analytic && r-rd<nearest) {
                double path=r;
                if(r>rd && !distanceWindows_.empty()) {
                    int ix,iy,iz;
                    grid_.mesh.getIJK(grid_.fieldCell(c),ix,iy,iz);
                    const int g=grid_.mesh.NG();
                    const auto& window=distanceWindows_[(iy-g)*grid_.mesh.NX()+ix-g];
                    // 用圆周最近点判遮挡。圆心可能在窗口外，不能把局部实体外推到整张圆盘。
                    if(window.arm>=0) {
                        const double fraction=(r-rd)/r;
                        for(int side:{-1,1}) {
                            const auto corner=metricCorner(c,window,side);
                            if(Math::Geometry::crossesCorner({0.,0.},{-x*fraction,-y*fraction},
                                    {corner.x,corner.y},corner.sx,corner.sy)) {
                                path=std::hypot(corner.x,corner.y)+std::hypot(x+corner.x,y+corner.y);
                                break;
                            }
                        }
                    }
                }
                nearest=std::min(nearest,path-rd);
            }
            if(std::abs(x)>rd+.5*required || std::abs(y)>rd+.5*required)continue;
            double a;
            if(grid_.rectilinear()) {
                // 两侧用相同的面坐标减去圆心，使相切于分段接缝的两个控制体共享一个角点。
                const auto& faces=*model.planarFaces;
                const auto& disk=model.disks[i];
                const auto ix=id%grid_.width,iy=id/grid_.width;
                const double x0=(faces[0][ix]-disk.x)/h,x1=(faces[0][ix+1]-disk.x)/h;
                const double y0=(faces[1][iy]-disk.y)/h,y1=(faces[1][iy+1]-disk.y)/h;
                a=Math::Geometry::circleRectangleArea(0.,0.,rd,x0,x1,y0,y1)/((x1-x0)*(y1-y0));
            } else a=Math::Geometry::circleRectangleArea(-x,-y,rd,-.5,.5,-.5,.5);
            if(a==0.)continue;
            // 一格只能表示一条界面。无解析法向的亚格气泡不能悄悄改作整格初值。
            valid=valid && initial[c]==model.alpha0 && a>0. && a<=1.;
            initial[c]=model.alpha0==1.?1.-a:a;
            cells[i]+=a*grid_.weight(c);
            if(model.circleResidual() && cutCell(initial[c]))
                circleBends_.push_back({c,(model.alpha0==0.?1.:-1.)/model.disks[i].radius,0.});
            if(!radial)continue;
            if(cutCell(initial[c])) {
                if(r>0. && grid_.rectilinear()) {
                    const auto normal=referenceNormal(grid_,c,sign*x,sign*y);
                    normal_[c]=normal[0];normal_[n+c]=normal[1];
                } else if(r>0.) {normal_[c]=sign*x/r;normal_[n+c]=sign*y/r;}
                else valid=false;
            }
            // 只向单流体传入一次总动量。滑移速度不再是一个独立自由度。
            if(bubbleVelocity)for(int d=0;d<2;++d)velocity[d*n+c]=((1.-a)*model.liquid.rho*model.velocity0[d]
                +a*model.gas.rho*(*model.disks[i].velocity)[d])/model.density(a);
        }
        // 距离采用与推进相同的有限带宽，气相取负。液滴外部的法向和距离一起反号。
        if(analytic)distance[c]=sign*h*std::max(-radius,nearest);
    }
    if(model.cosine)
        grid_.require(valid,"alpha.cosine needs positive rectangular widths, at least two cells per nonconstant wavelength and representable phase areas");
    if(!cells.empty()) {
        grid_.runtime.globalSum(cells);
        for(std::size_t i=0;i<cells.size();++i) {
            const double r=disks[i][2],target=pi*r*r;
            valid=valid && std::isfinite(target) && target>0. &&
                std::abs(cells[i]-target)<=1.e-11*target;
        }
        grid_.require(valid,"Disk initialization (alpha.circle, alpha.liquidCircle or alpha.bubbles) needs complete active coverage, distinct intersected cells and radius >= h for one-line PLIC");
    }
    grid_.copy("volume.initialFraction",initial);
    if(!wallIncrement_.empty())updateWetting(initial,initial);
    grid_.copy("volume.initialVelocity",velocity,2,velocityDepth);
    if(radial) {
        constrainNormals(initial,analytic?0:3,nullptr,true);
        if(analytic)grid_.copy("volume.initialDistance",distance,1,distanceDepth());
        else redistance(initial);
        computeCurvature(initial);
    } else rebuild(initial);
}
} // namespace SF::SolverAlgorithm
