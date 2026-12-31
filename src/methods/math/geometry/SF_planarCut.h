#pragma once
/// @file SF_planarCut.h
/// @brief 二维直线面积反演、裁剪、一阶矩、面区间、有限截线距离和圆盘与矩形交叠面积。

#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>
#include <optional>
#include <stdexcept>

namespace SF::Math::Geometry {

/// @brief 将两个拟合方向之间的物理转角作用到已有截线法向，保持逆时针为正。
/// @param[in] actual,before,after 同一矩形单位格坐标系中的实际、前拟合、后拟合系数。
/// @param[in] dx,dy 同单位正格宽。返回单位格坐标下的单位法向。退化方向直接报告。
inline std::array<double,2> rotateCutNormal(std::array<double,2> actual,std::array<double,2> before,
        std::array<double,2> after,double dx,double dy) {
    // 格内系数和真实法向相差 diag(dx,dy)。先在物理平面作转动，再映回同一格。
    if(!(dx>0. && dy>0. && std::isfinite(dx) && std::isfinite(dy)))
        throw std::invalid_argument("Cut rotation needs positive finite cell widths");
    const auto physical=[&](std::array<double,2> n) {
        return std::array<double,2>{n[0]/dx,n[1]/dy};
    };
    const auto p=physical(before),q=physical(after),a=physical(actual);
    const double dot=p[0]*q[0]+p[1]*q[1],cross=p[0]*q[1]-p[1]*q[0];
    const double x=dx*(dot*a[0]-cross*a[1]),y=dy*(cross*a[0]+dot*a[1]);
    const double length=std::hypot(x,y);
    if(!(length>0. && std::isfinite(length)))
        throw std::invalid_argument("Cut rotation needs nondegenerate directions and positive representable widths");
    // 完全相同的方向给出恒等转动。避免每个物理步又把已有单位向量舍入一次。
    if(before==after)return actual;
    return {x/length,y/length};
}

/// @brief 小相角点系中，切面负侧与法向条带是否有正测度交集。适用于矩形和长方体。
/// @param[in] depth,projection 小相深度与远面沿本轴的投影，已除以最大法向分量。近面投影为 0。
/// @param[in] width 正常向扫长除以该格全宽，须在 (0,1]。相切只共边界，不提供相体积。
inline bool intersectsMinorStrip(double depth,double projection,double width) {
    if(!(width>0. && width<=1.))throw std::invalid_argument("Normal strip width must be in (0,1]");
    // 等价于 depth > projection*(1-width)。避免极窄条带在 1-width 中消失。
    if(depth>=projection)return depth>0.;
    return width<=.5 ? std::fma(projection,width,depth-projection)>0. :
                       std::fma(-projection,1.-width,depth)>0.;
}

/// @brief 同一笛卡尔平面、同一长度单位下的点坐标。
struct Point2 { double x, y; };

/// @brief 共底边两侧各有一个相反的少数相三角形，反演穿过该边的共同直线。
/// @param[in] lower,upper 两三角形的面积除以整条底边长，同一长度单位且均为正。
/// @return 直线沿完整底边的法向落差绝对值，与输入同单位。调用者核对是否落在每格所容许的范围。
inline double twoTriangleRise(double lower,double upper) {
    // 两段底边在总长中所占份额之比为 sqrt(lower):sqrt(upper)。
    const double sum=std::sqrt(lower)+std::sqrt(upper);
    return 2.*sum*sum;
}

/// @brief 直截线在单位边上从低端 (-1) 或高端 (+1) 起的连续覆盖。
/// @details 短迹直接保留。长迹可能舍入到 1，判断全覆盖必须读 uncovered==0。
struct FaceCoverage {
    double covered,uncovered; ///< 负、正半平面各占的边长比例，纯相也按同一规则表示。
    int start; ///< 负半平面覆盖的起端，沿全局切向正坐标排序。

    /// @return 面内存在分界点时返回起端，单相面返回 0。
    int mixedSide() const { return covered>0. && uncovered>0. ? start : 0; }

    /// @return 两侧在同一切向上的交集有正长度。只有一个相切点不算连通。
    bool overlaps(const FaceCoverage& b) const {
        if(start==b.start)return covered>0. && b.covered>0.;
        return start<0 ? b.before(*this) : before(b);
    }

    /// @return 只有一侧覆盖的边长比例。同向近满时用短余量相减，避免丢失可表示的端点差。
    double differenceLength(const FaceCoverage& b) const {
        if(start!=b.start)return std::min(covered,b.uncovered)+std::min(uncovered,b.covered);
        return covered>uncovered && b.covered>b.uncovered
            ?std::abs(uncovered-b.uncovered):std::abs(covered-b.covered);
    }

    /// @brief 按切向由低至高遍历只被一侧覆盖的线段。先按端距定拓扑，再转换到格心坐标。
    /// @param[in] visit 接收两个有序格心坐标 [-0.5,0.5]。短于该坐标分辨率的非空段仍访问一次。
    template<class Visit> void symmetricDifference(const FaceCoverage& b,Visit&& visit) const {
        const bool first=before(b);
        const auto& left=first?*this:b;
        const auto& right=first?b:*this;
        if(start==b.start) {
            if(first || b.before(*this))visit(left.coordinate(),right.coordinate());
        } else {
            if(left.low()>0.)visit(-.5,left.coordinate());
            if(right.high()>0.)visit(right.coordinate(),.5);
        }
    }

private:
    // 分界点的次序只比较靠近相应端点的短距离，不从格心坐标反推长度。
    double low() const {return start<0?covered:uncovered;}
    double high() const {return start<0?uncovered:covered;}
    double coordinate() const {return low()<=high()?low()-.5:.5-high();}
    bool before(const FaceCoverage& other) const {
        const bool left=low()<=high();
        if(left!=(other.low()<=other.high()))return left;
        return left?low()<other.low():high()>other.high();
    }
};

/// @brief 固定混合格面积，将单位法向投到使指定半平面覆盖整条给定边的可行方向弧。
/// @param[in] normal 指向正侧的单位法向，alpha 是负半平面在单位正方形内的面积分数。
/// @param[in] axis,side 该边的法向轴 (0 或 1) 及坐标侧 (-1 或 +1)。
/// @param[in] negative 取真要求负半平面覆盖整边，取假要求正半平面覆盖整边。
/// @return 可行时沿用输入，另取同侧最接近的端点。无切向偏向时取满足反射对称的轴向。
inline std::array<double,2> normalCoveringFace(std::array<double,2> normal,double alpha,
                                               int axis,int side,bool negative) {
    if((axis!=0 && axis!=1) || (side!=-1 && side!=1) || !(alpha>0. && alpha<1.) ||
       !std::isfinite(normal[0]) || !std::isfinite(normal[1]) || (normal[0]==0. && normal[1]==0.))
        throw std::invalid_argument("Complete face trace needs a mixed cell, a nonzero normal and a signed axis");
    const int t=1-axis;
    const double sign=negative?-side:side;
    // 斜率 m 在边端点相切时包入的面积是 m/2 或 1-1/(2m)。
    // 以分子分母直接表示可行弧的端点，避免 1-alpha 再求补丢掉很小的气体面积。
    const bool small=negative?alpha<=.5:alpha>=.5;
    const double ratio=2.*std::min(alpha,1.-alpha);
    const double along=small?1.:ratio,across=small?ratio:1.;
    if(std::abs(normal[t])*along<=sign*normal[axis]*across)return normal;
    if(normal[t]==0.)normal[axis]=sign;
    else {
        const double length=std::hypot(along,across);
        normal[axis]=sign*along/length;
        normal[t]=std::copysign(across/length,normal[t]);
    }
    return normal;
}

/// @brief 两端点确定的闭线段。端点顺序不表示法向。
struct Segment2 {
    Point2 a, b;

    /// @return 到有限线段的无符号距离，单位与端点相同，重合端点定义一个点。
    /// @param[out] first 可选。从垂足或最近端点指向查询点的位移。零距离方向未定义。
    double distance(double x, double y,Point2* first=nullptr) const {
        const double dx=b.x-a.x, dy=b.y-a.y;
        const double px=x-a.x, py=y-a.y, qx=x-b.x, qy=y-b.y;
        const double length=std::hypot(dx,dy);
        if (!std::isfinite(length) || !std::isfinite(px) || !std::isfinite(py)
            || !std::isfinite(qx) || !std::isfinite(qy))
            throw std::invalid_argument("Segment distance requires finite coordinate differences");
        if(first)*first={px,py};
        if (length==0.) return std::hypot(px,py);
        const double tx=dx/length, ty=dy/length;
        if (px*tx+py*ty<=0.) return std::hypot(px,py);
        if (qx*tx+qy*ty>=0.) {
            if(first)*first={qx,qy};
            return std::hypot(qx,qy);
        }
        const double signedLength=std::fma(px,ty,-py*tx);
        if(first)*first={signedLength*ty,-signedLength*tx};
        return std::abs(signedLength);
    }
};

/// @brief 中心为原点的单位正方形内，以负半平面面积给定截线的分片线性重构。
///
/// 法向指向正侧。物理矩形映射到局部坐标时，应传入 (nx*dx, ny*dy)。
/// 对称变换把较小一侧放在 [0,1]² 左下角，写作 u + ratio*v <= depth。
/// 截距相对角点保存，避免极小面积在中心截距减去半个单元时丢失。
class PlanarCut {
    // 积分在放大后的面积单位内完成，最后一次乘格内权重后才还原。
    // 单位格内所有比值至多为 1。二进制幂留下 128 位指数余量，无须扩大几何坐标或改动截面位置。
    static constexpr double areaScale=0x1p128;
    static constexpr double inverseLength=0x1p-64;
    double alpha_, ratio_, depth_;
    int sx_, sy_;
    bool transpose_, complement_;

    Point2 point(double u, double v) const {
        if (transpose_) std::swap(u,v);
        return {sx_*(u-.5), sy_*(v-.5)};
    }

    // 子矩形先平移到自身的左下角。两条边在法向的投影给出三角形和梯形的分界。
    double integrate(double du, double dv, double depth) const {
        return integrate(du,dv,depth,du*dv);
    }
    // total=1 直接得到子矩形内的覆盖率。极窄扫掠不能先舍入为整格面积再除回条带宽度。
    double integrate(double du, double dv, double depth,double total) const {
        return projectedArea(du,ratio_*dv,depth,total);
    }

    // 空间矩形与面×时间矩形在法向上的两个投影长度为 x、y，角点深度从投影的低端量起。
    double projectedArea(double x,double y,double depth,double total) const {
        if (depth<=0.) return complement_ ? total : 0.;
        const double small=std::min(x,y), large=std::max(x,y);
        if (depth>=large) {
            const double reverse=small-(depth-large);
            if (reverse<=0.) return complement_ ? 0. : total;
            const double cap=.5*areaScale*(reverse/small)*(reverse/large);
            return total*(complement_ ? cap : areaScale-cap)/areaScale;
        }
        if (depth<small) {
            const double cap=.5*areaScale*(depth/small)*(depth/large);
            return total*(complement_ ? areaScale-cap : cap)/areaScale;
        }
        const double span=complement_ ? (large-depth)+.5*small : depth-.5*small;
        return total*(span/large);
    }

public:
    /// @brief 条带与负半平面的交集对 1、x、w、xw 的积分，不带流向符号。
    /// @details x 为沿扫掠轴相对格心的坐标，w 为从给定边量起的横向距离，均以边长 h 为单位。
    /// 物理面积、一阶矩、混合二阶矩分别需乘 h²、h³、h⁴。
    struct StripIntegral {double area,moment,distance,product;};

private:
    struct Vertex {double x,height,w;}; ///< 轴向格心坐标、截线内侧为正的有符号投影、距指定边的距离。

    // 顶点在切向端边。沿扫掠轴从 side 向内移 inset。相对于小相角点求投影，
    // 避免用 1/2 减极小截距来判定角上气迹。高度共用一个正比例，交点由比值确定。
    Vertex vertex(int axis,int tangent,int side,double inset,int wall) const {
        const int direction=axis==0?sx_:sy_;
        const int across=axis==0?sy_:sx_;
        const bool primary=axis==(transpose_?1:0);
        const double axial=primary?1.:ratio_;
        const double depth=across==tangent?depth_-(primary?ratio_:1.):depth_;
        const double height=direction!=side?std::fma(-axial,inset,depth):
            inset<.5?std::fma(axial,inset,depth-axial):std::fma(-axial,1.-inset,depth);
        return {side*(.5-inset),complement_?-height:height,tangent==wall?0.:1.};
    }

    // 三角形重心坐标的平均满足 E[λᵢ²]=1/6、E[λᵢλⱼ]=1/12 (i≠j)，因此可精确积分双线性项。
    static double productMean(Vertex a,Vertex b,Vertex c) {
        return ((a.x+b.x+c.x)*(a.w+b.w+c.w)+a.x*a.w+b.x*b.w+c.x*c.w)/12.;
    }

    // 私有积分统一返回放大 areaScale 倍的三角形均值。一个内点时两条边比先相乘再乘条带宽会有两次次正规舍入。
    // 只有一个外点时，按内侧两块三角形正向积分，薄片无须从两块接近的整面积作差。
    static StripIntegral triangle(Vertex a,Vertex b,Vertex c) {
        if(a.height>=0. && b.height>=0. && c.height>=0.)
            return {areaScale,areaScale*(a.x+b.x+c.x)/3.,areaScale*(a.w+b.w+c.w)/3.,
                    areaScale*productMean(a,b,c)};
        if(a.height<=0. && b.height<=0. && c.height<=0.)return {};
        if((a.height>0.)==(b.height>0.))std::swap(a,c);
        else if((a.height>0.)==(c.height>0.))std::swap(a,b);
        // a 是唯一正顶点或唯一非正顶点。混合三角形必有严格正、负两种高度。
        if(a.height>0.) {
            const double su=(areaScale*a.height)/(a.height-b.height);
            const double sv=(areaScale*a.height)/(a.height-c.height);
            const double u=su/areaScale,v=sv/areaScale;
            const double area=su*sv/areaScale;
            const Vertex p{a.x+u*(b.x-a.x),0.,a.w+u*(b.w-a.w)};
            const Vertex r{a.x+v*(c.x-a.x),0.,a.w+v*(c.w-a.w)};
            return {area,area*((a.x+p.x+r.x)/3.),area*((a.w+p.w+r.w)/3.),area*productMean(a,p,r)};
        }
        const double su=(areaScale*b.height)/(b.height-a.height);
        const double sv=(areaScale*c.height)/(c.height-a.height);
        const double u=su/areaScale,v=sv/areaScale;
        const double du=-a.height/(b.height-a.height),dv=-a.height/(c.height-a.height);
        const Vertex p{b.x+u*(a.x-b.x),0.,b.w+u*(a.w-b.w)};
        const Vertex r{c.x+v*(a.x-c.x),0.,c.w+v*(a.w-c.w)};
        const double area=u<=.5 && v<=.5?su+du*sv:areaScale*(1.-du*dv);
        return {area,(su*(b.x+c.x+p.x)+du*sv*(c.x+p.x+r.x))/3.,
                (su*(b.w+c.w+p.w)+du*sv*(c.w+p.w+r.w))/3.,
                su*productMean(b,c,p)+du*sv*productMean(c,p,r)};
    }

public:
    /// @brief 给定沿面线性变化的扫掠宽度，返回负相的真实三角形扫掠积分。
    /// @param[in] axis,side 扫掠轴 0 或 1、出流面所在侧 -1 或 +1。
    /// @param[in] wall 切向坐标上宽度为零的边，-1 或 +1。对边宽度是平均宽的两倍。
    /// @param[in] width 沿面平均的无量纲非负宽度，不超过 1/2。
    StripIntegral linearSweep(int axis,int side,int wall,double width) const {
        if((axis!=0 && axis!=1) || (side!=1 && side!=-1) || (wall!=1 && wall!=-1) ||
           !(width>=0. && width<=.5))
            throw std::invalid_argument("Linear sweep needs a signed face and wall, axis and mean width in [0,1/2]");
        if(width==0. || alpha_==0.)return {};
        if(alpha_==1.)return {width,side*width*(.5-2.*width/3.),width*(2./3.),side*width*(1./3.-.5*width)};
        const auto part=triangle(vertex(axis,wall,side,0.,wall),vertex(axis,-wall,side,0.,wall),
                                 vertex(axis,-wall,side,2.*width,wall));
        return {width*part.area/areaScale,width*part.moment/areaScale,
                width*part.distance/areaScale,width*part.product/areaScale};
    }

    /// @brief 等宽矩形条带的同组积分。width=1 时给出全格积分。
    /// @param[in] axis,side 扫掠轴 0 或 1 和出流面所在侧 -1 或 +1。
    /// @param[in] wall 横向距离 w 的零点侧 -1 或 +1。
    /// @param[in] width 相对边长的非负宽度，最大为 1。
    StripIntegral rectangleSweep(int axis,int side,int wall,double width) const {
        if((axis!=0 && axis!=1) || (side!=1 && side!=-1) || (wall!=1 && wall!=-1) ||
           !(width>=0. && width<=1.))
            throw std::invalid_argument("Rectangle sweep needs a signed face and wall, axis and width in [0,1]");
        if(width==0. || alpha_==0.)return {};
        const double half=.5*width;
        if(alpha_==1.)return {width,side*half*(1.-width),half,side*.5*half*(1.-width)};
        const auto a=vertex(axis,wall,side,0.,wall),b=vertex(axis,-wall,side,0.,wall);
        const auto c=vertex(axis,-wall,side,width,wall),d=vertex(axis,wall,side,width,wall);
        const auto p=triangle(a,b,c),r=triangle(a,c,d);
        return {half*(p.area+r.area)/areaScale,half*(p.moment+r.moment)/areaScale,
                half*(p.distance+r.distance)/areaScale,half*(p.product+r.product)/areaScale};
    }

    /// @brief 与 linearSweep 使用相同顶点。直接积分两侧三角形扫出后留在控制体内的负相面积。
    /// @param[in] axis,wall 扫掠轴 0 或 1、切向零宽侧 -1 或 +1。
    /// @param[in] left,right 从低端与高端流出的平均宽度，两项均非负且和不超过 1/2。
    double linearRetained(int axis,int wall,double left,double right) const {
        if((axis!=0 && axis!=1) || (wall!=1 && wall!=-1) || !(left>=0. && right>=0. && left+right<=.5))
            throw std::invalid_argument("Linear retained region needs two disjoint triangular sweeps");
        if(alpha_==0. || (left==0. && right==0.))return alpha_;
        if(alpha_==1.)return 1.-left-right;
        const auto a=vertex(axis,wall,-1,0.,wall),b=vertex(axis,wall,1,0.,wall);
        const auto c=vertex(axis,-wall,1,2.*right,wall),d=vertex(axis,-wall,-1,2.*left,wall);
        // 共用 ac 对角。两块的完整面积分别为 1/2 和 (1-2L-2R)/2。
        return (.5*triangle(a,b,c).area+(.5-(left+right))*triangle(a,c,d).area)/areaScale;
    }

    /// @brief 两侧流出后，求旧截线在保留域内所成弦的出发坐标梯度。
    /// @param[in] axis 扫掠方向 0 或 1。返回分量分别沿该轴与另一条正坐标轴。
    /// @param[in] wall 0 取均匀条带，±1 指定三角条带的零速横边。
    /// @param[in] low,high 低侧和高侧面有符号位移除以 h，均沿正轴计。出发映射须保向。
    /// @return 旧线严格分开保留域时返回两端回映后中点处的 ∇X。全流出、纯相、只触边或点时为空。
    /// @details 目标点 (x,y) 的出发位置为 (X,y)，X=x−w(y)Q(x)。矩形条带时 X 仿射；
    /// 三角条带时 X 双线性，两端差恰等于中点梯度点乘弦向量。只给取向，不直接确定新截距。
    std::optional<std::array<double,2>> retainedGradient(int axis,int wall,double low,double high) const {
        const double left=std::max(0.,-low),right=std::max(0.,high),factor=wall?2.:1.;
        if((axis!=0 && axis!=1) || wall<-1 || wall>1 || !std::isfinite(low) || !std::isfinite(high)
            || !(factor*(left+right)<1.))
            throw std::invalid_argument("Retained gradient needs a positive axial departure Jacobian on the closed strip");
        if(alpha_==0. || alpha_==1.)return std::nullopt;
        // 直接使用小相角点的投影，不能用已经相消为同一点的两个格心相对坐标判定存留。
        const int side=wall?wall:-1;
        const std::array<Vertex,4> v{
            vertex(axis,side,-1,wall?0.:left,side),vertex(axis,side,1,wall?0.:right,side),
            vertex(axis,-side,1,factor*right,side),vertex(axis,-side,-1,factor*left,side)};
        bool negative=false,positive=false;
        for(const auto& p:v) {
            negative=negative || p.height<0.;
            positive=positive || p.height>0.;
        }
        if(!negative || !positive)return std::nullopt;
        const double delta=high-low;
        if(!wall)return std::array<double,2>{1.-delta,0.};
        const double mean=.5*(low+high);
        double midX=0.,midW=0.;
        // 凸四边形与穿过内部的直线有两个端点。把零高顶点统一归到非正侧，只计一次。
        for(int i=0;i<4;++i) {
            const auto& a=v[i];const auto& b=v[(i+1)%4];
            if((a.height>0.)==(b.height>0.))continue;
            const double u=a.height/(a.height-b.height);
            const double oldX=std::fma(u,b.x-a.x,a.x);
            const double w=2.*std::fma(u,b.w-a.w,a.w);
            midX+=.5*(std::fma(w,mean,oldX)/std::fma(-w,delta,1.));
            midW+=.5*w;
        }
        return std::array<double,2>{std::fma(-midW,delta,1.),2.*wall*std::fma(midX,delta,mean)};
    }

    /// @param[in] nx,ny 局部法向的有限分量，不必归一化，不能同时为零。
    /// @param[in] alpha 负侧在整个单元内的面积分数，必须属于 [0,1]。
    PlanarCut(double nx, double ny, double alpha) : alpha_(alpha) {
        if (!std::isfinite(nx) || !std::isfinite(ny) || (nx==0. && ny==0.))
            throw std::invalid_argument("Planar cut needs a finite nonzero normal");
        if (!(alpha>=0. && alpha<=1.))
            throw std::invalid_argument("Planar cut fraction must be in [0,1]");
        complement_=alpha>.5;
        sx_=((nx<0.)!=complement_) ? -1 : 1;
        sy_=((ny<0.)!=complement_) ? -1 : 1;
        const double ax=std::abs(nx), ay=std::abs(ny);
        transpose_=ay>ax;
        ratio_=std::min(ax,ay)/std::max(ax,ay);
        const double f=complement_ ? 1.-alpha : alpha;
        // 三角形分支满足 2f/r < 1。先对 2f 放大，再开方，防止根号内丢掉小相有效位。
        depth_=2.*f<ratio_ ? ratio_*std::sqrt((2.*areaScale*f)/ratio_)*inverseLength : f+.5*ratio_;
    }

    /// @brief 小相与紧贴指定面的条带有无正面积交集。面积相等时小相取输入法向的负侧。
    /// @param[in] axis,side 面的坐标轴和方向 ±1。width 为正的相对扫宽，至多为 1。
    bool minorityInStrip(int axis,int side,double width) const {
        if((axis!=0 && axis!=1) || (side!=-1 && side!=1))
            throw std::invalid_argument("Invalid planar strip axis or side");
        const double projection=side==(axis?sy_:sx_)?(axis==int(transpose_)?1.:ratio_):0.;
        return intersectsMinorStrip(depth_,projection,width);
    }

    /// @brief 法向冻结、截距随时间线性变化。精确积分单位面与单位时间上的负侧面积。
    /// @param[in] axis,side 面法向轴 (0 或 1) 和给体面侧 (-1 或 +1)。
    /// @param[in] motion 一步内的有向截距增量，法向按最大绝对分量归一。正值扩大负侧。
    /// @return 面被负半平面覆盖的时间平均比例。纯相给体在本步没有截线，不作跨格外推。
    double movingFaceFraction(int axis,int side,double motion) const {
        if((axis!=0 && axis!=1) || (side!=-1 && side!=1) || !std::isfinite(motion))
            throw std::invalid_argument("Moving face cut needs an axis, signed side and finite displacement");
        if(alpha_==0. || alpha_==1.)return alpha_;
        const bool major=axis==int(transpose_);
        const double across=major?ratio_:1.;
        const double fixed=side==(axis?sy_:sx_)?(major?1.:ratio_):0.;
        // 对小相积分。扩大时从终点反向量时间；收缩时从起点向后量时间。
        const double advance=complement_?-motion:motion;
        const double reach=advance>0.?advance:0.;
        const double depth=reach>.5*fixed?depth_+(reach-fixed):(depth_-fixed)+reach;
        return projectedArea(across,std::abs(advance),depth,1.);
    }

    /// @brief 沿指定轴、从一侧向相对侧行进时，半平面覆盖横截面的比例是分段仿射函数。
    struct Slice {
        double thickness,first,last; ///< 段厚度（以格距计），本段起末端的覆盖比例。允许零厚度和端点跳跃。
    };
    /// @param[in] axis,side 起始边的法向轴 (0 或 1) 及坐标侧 (-1 或 +1)。
    /// @return 按行进方向排列的三段。每个非空段内按两端比例线性插值，积分恰为负侧面积。
    std::array<Slice,3> widthProfile(int axis,int side) const {
        if((axis!=0 && axis!=1) || (side!=-1 && side!=1))
            throw std::invalid_argument("Cut profile needs a coordinate axis and starting side");
        // 小相以 u+r*v<=d 表示。沿 u 行进先满、再斜、后空，沿 v 行进时全宽段退化。
        const bool major=axis==int(transpose_);
        const double full=depth_>ratio_?depth_-ratio_:0.;
        const double end=depth_<ratio_?depth_/ratio_:1.;
        std::array<Slice,3> parts{};
        if(major)parts={Slice{full,1.,1.},Slice{std::min(ratio_,depth_),end,0.},Slice{1.-depth_,0.,0.}};
        else parts={Slice{end,depth_,full},Slice{1.-end,0.,0.},Slice{}};
        if(complement_)for(auto& p:parts) {
            p.first=1.-p.first;
            p.last=1.-p.last;
        }
        if(side==(axis==0?sx_:sy_)) {
            std::reverse(parts.begin(),parts.end());
            for(auto& p:parts)std::swap(p.first,p.last);
        }
        return parts;
    }

    /// @param[in] dx,dy 正的两轴宽度，使用同一长度单位。默认值 1 表示单位方格。
    /// @return 与输入宽度同单位的截线长度。纯相格内部无截线。
    /// @details 在较小相坐标中计算两端点的相对位移，避免微小三角形的端点均舍入到同一顶点。
    double cutLength(double dx=1.,double dy=1.) const {
        if(alpha_==0. || alpha_==1.)return 0.;
        const double u=transpose_?dy:dx,v=transpose_?dx:dy;
        return depth_<ratio_ ? std::hypot(u*depth_,v*(depth_/ratio_)) : std::hypot(u*ratio_,v);
    }

    /// @return n·x <= offset 的中心截距，n 是按局部欧氏长度归一化的原始法向。
    double offset() const {
        const double f=complement_ ? 1.-alpha_ : alpha_;
        const double gap=1.-ratio_;
        const double c=2.*f<ratio_
            ? -(2.*ratio_*(.5-f)+.25*gap*gap)/(depth_+.5*(1.+ratio_))
            : f-.5;
        return (complement_ ? -c : c)/std::hypot(1.,ratio_);
    }

    /// @return 单元内轴对齐子矩形 [x0,x1]×[y0,y1] 的负侧面积，以整个单元面积为单位。
    double area(double x0, double x1, double y0, double y1) const {
        if (!(-.5<=x0 && x0<=x1 && x1<=.5 && -.5<=y0 && y0<=y1 && y1<=.5))
            throw std::invalid_argument("Planar cut needs ordered bounds within [-0.5,0.5]");
        const double dx=x1-x0, dy=y1-y0;
        if (dx==0. || dy==0. || alpha_==0.) return 0.;
        if (alpha_==1.) return dx*dy;
        if (x0==-.5 && x1==.5 && y0==-.5 && y1==.5) return alpha_;
        const double x=.5+(sx_>0 ? x0 : -x1), y=.5+(sy_>0 ? y0 : -y1);
        return transpose_ ? integrate(dy,dx,std::fma(-ratio_,x,depth_-y))
                          : integrate(dx,dy,std::fma(-ratio_,y,depth_-x));
    }

    /// @param[in] axis 0 为 x，1 为 y。
    /// @param[in] side -1 为负向面，+1 为正向面，均指本单元局部面。
    /// @param[in] width 沿 axis 的条带宽度，按该向网格间距归一化，须在 [0,1]。
    /// @return 以单元面积为单位的负侧扫掠面积。通量的方向与时间因子由调用方处理。
    double sweptArea(int axis, int side, double width) const {
        if ((axis!=0 && axis!=1) || (side!=-1 && side!=1) || !(width>=0. && width<=1.))
            throw std::invalid_argument("Invalid planar sweep axis, side or width");
        if (width==0. || alpha_==0.) return 0.;
        if (width==1.) return alpha_;
        if (alpha_==1.) return width;
        const bool alongU=axis==(transpose_ ? 1 : 0);
        const bool nearCorner=side*(axis==0 ? sx_ : sy_)<0;
        const double projection=alongU ? 1. : ratio_;
        if (nearCorner && projection*width>=depth_)
            return complement_ ? width-(1.-alpha_) : alpha_;
        // 不从两个接近 1/2 的端点相减获得窄条宽度。
        const double d=nearCorner ? depth_ : width<.5
            ? std::fma(projection,width,depth_-projection)
            : std::fma(-projection,1.-width,depth_);
        return alongU ? integrate(width,1.,d) : integrate(1.,width,d);
    }

    /// @brief 先从横向两端切去条带，再在靠 side 的一侧取宽 width 的子矩形，返回其中的负侧比例。
    /// @param[in] axis 轴 0 或 1。side 是该轴的 -1 或 +1 侧。width 为沿该轴、相对原格全宽的长度。
    /// @param[in] lo,hi 从另一轴的负端、正端切去的相对长度。用于多面不重叠分配，二者之和须小于一。
    double edgeFraction(int axis,int side,double width,double lo,double hi) const {
        const double span=1.-(lo+hi);
        if((axis!=0 && axis!=1) || (side!=-1 && side!=1) ||
           !(width>0. && width<=1. && lo>=0. && hi>=0. && span>0.))
            throw std::invalid_argument("Invalid edge rectangle for planar cut");
        if(alpha_==0. || alpha_==1.)return alpha_;
        const bool alongU=axis==(transpose_?1:0);
        const double projection=alongU?1.:ratio_,cross=alongU?ratio_:1.;
        const bool nearSide=side*(axis==0?sx_:sy_)<0;
        const double trimmed=(axis==0?sy_:sx_)>0?lo:hi;
        // 正远端的窄带用投影后的角点深度，避免用两个约为 1 的坐标相减求宽。
        const double atEdge=nearSide?depth_:width<.5?
            std::fma(projection,width,depth_-projection):std::fma(-projection,1.-width,depth_);
        const double depth=std::fma(-cross,trimmed,atEdge);
        return alongU?integrate(width,span,depth,1.):integrate(span,width,depth,1.);
    }

    /// @brief 四周切去已发放的宽度，直接积分剩余中心矩形。不从总量减四份近相等的扫量。
    /// @param[in] trim 从西、东、南、北分别切掉的相对长度。返回量按整个给体面积归一。
    double retainedArea(const std::array<double,4>& trim) const {
        const double dx=1.-(trim[0]+trim[1]),dy=1.-(trim[2]+trim[3]);
        if(!(dx>0. && dy>0.) || !std::all_of(trim.begin(),trim.end(),[](double t){return t>=0.;}))
            throw std::invalid_argument("Invalid interior rectangle for planar cut");
        if(alpha_==0. || alpha_==1.)return alpha_*dx*dy;
        const double x=trim[sx_>0?0:1],y=trim[sy_>0?2:3];
        const double u=transpose_?y:x,v=transpose_?x:y;
        const double du=transpose_?dy:dx,dv=transpose_?dx:dy;
        if(u==0. && v==0. && depth_<=du && depth_<=ratio_*dv)
            return complement_?du*dv-(1.-alpha_):alpha_;
        if(dx==1. && dy==1. && x==0. && y==0.)return alpha_;
        return integrate(du,dv,std::fma(-ratio_,v,depth_-u));
    }

    /// @return 单元内的截线端点，局部坐标。纯相没有内部截线，拒绝查询。
    Segment2 segment() const {
        if (alpha_==0. || alpha_==1.)
            throw std::domain_error("A pure cell has no internal planar cut segment");
        const Point2 a=point(depth_,0.);
        return {a,depth_<ratio_ ? point(0.,depth_/ratio_) : point(depth_-ratio_,1.)};
    }

    /// @return 局部单位正方形坐标下到有限截线的无符号欧氏距离。
    double distance(double x, double y) const { return segment().distance(x,y); }

    /// @return 负侧区域在单位正方形内相对于单元中心的无量纲面积一阶矩 ∫(x,y) dA。
    /// @param[in] scale 可选的正积分比例，作用在原始面积上，避免先将极小矩舍为零。
    /// @details 空格和满格均为零。在物理坐标下还要按各轴间距缩放并加回单元中心的贡献。
    Point2 firstMoment(double scale=1.) const {
        if (alpha_==0. || alpha_==1.) return {0.,0.};
        const double f=complement_ ? 1.-alpha_ : alpha_;
        const double amount=scale*f;
        double u,v;
        if (depth_<ratio_) {
            // 三角形质心等于三个顶点的算术平均。
            u=amount*(depth_/3.-.5);
            v=amount*((depth_/ratio_)/3.-.5);
        } else {
            // 梯形沿 v 的宽度为 f+k(1/2-v)，在中心坐标下直接积分。
            u=-.5*amount*(1.-f)+(scale*ratio_)*ratio_/24.;
            v=-(scale*ratio_)/12.;
        }
        if (transpose_) std::swap(u,v);
        // 整格的中心一阶矩为零，故近满格直接取补集一阶矩的相反数。
        const int sign=complement_ ? -1 : 1;
        return {sign*sx_*u,sign*sy_*v};
    }

    /// @param[in] axis 面法向轴，0 为 x，1 为 y。
    /// @param[in] side 该轴上的负向面 (-1) 或正向面 (+1)。
    /// @return 从面的一端量起的负半平面覆盖及对端补长。相邻格沿同一切向正方向度量。
    FaceCoverage faceInterval(int axis, int side) const {
        if ((axis!=0 && axis!=1) || (side!=-1 && side!=1))
            throw std::invalid_argument("Invalid planar face axis or side");
        if (alpha_==0. || alpha_==1.)return {alpha_,1.-alpha_,-1};
        const bool fixedU=axis==(transpose_ ? 1 : 0);
        const bool nearCorner=side*(axis==0 ? sx_ : sy_)<0;
        const double twice=2.*(complement_?1.-alpha_:alpha_);
        const bool triangle=twice<ratio_;
        double extent=0.,gap=1.;
        if(fixedU && nearCorner) {
            // u=0 上的小侧长度 e=sqrt(2f/k)。接近整面时直接求 (1-e²)/(1+e)。
            extent=triangle?depth_/ratio_:1.;
            gap=triangle?(extent<=.5?1.-extent:((ratio_-twice)/ratio_)/(1.+extent)):0.;
        } else if(!fixedU && nearCorner) {
            // v=0 上 e=d。梯形情形将 1-f-k/2 拆成两个非负量。
            extent=depth_;
            gap=extent<=.5?1.-extent:(triangle?std::fma(-twice,ratio_,1.)/(1.+extent):
                                                 .5*((1.-twice)+(1.-ratio_)));
        } else if(!fixedU && !triangle) {
            // v=1 上先算 2f-k，避免 d-k 在临界处把正覆盖舍为零。
            extent=.5*(twice-ratio_);
            gap=1.-extent;
        }
        const int tangent=axis==0?sy_:sx_;
        return complement_?FaceCoverage{gap,extent,tangent}:FaceCoverage{extent,gap,-tangent};
    }
};

namespace PlanarDetail {

// 小圆心角下直接相减会丢失整块弓形面积。展开到 17 阶，下一项 <= theta^19/19!。
inline double arcExcess(double theta) {
    if (theta>.5) return theta-std::sin(theta);
    const double z=theta*theta;
    double factor=1.;
    for (int k=17;k>=5;k-=2) factor=1.-z*factor/(k*(k-1));
    return theta*z*factor/6.;
}

// 圆心平移至原点后，矩形位于第一象限。弧下部分分成矩形、梯形和弓形，
// 避免在接近相切时用两个接近四分之一圆的大面积相减。
struct Partition { double inside, outside; };
inline Partition quadrantArea(double r, double a, double b, double c, double d) {
    if (b<=a || d<=c) return {0.,0.};
    if (std::hypot(a,c)>=r) return {0.,(b-a)*(d-c)};
    if (std::hypot(b,d)<=r) return {(b-a)*(d-c),0.};
    const auto chord=[r](double s) { return std::sqrt((r-s)*(r+s)); };
    const double start=d<r ? chord(d) : 0., end=chord(c);
    const double left=std::min(b,std::max(a,start)), right=std::min(b,end);
    const double full=(left-a)*(d-c);
    if (right<=left) return {full,(b-left)*(d-c)};
    // 与水平边相交时直接使用该边高度，避免重复开方造成端点越出矩形。
    const double topLeft=d<r && a<=start ? d : chord(left);
    const double topRight=b>=end ? c : chord(right);
    const double dx=right-left;
    const double theta=2.*std::asin(.5*std::hypot(dx,topLeft-topRight)/r);
    const double arc=.5*r*r*arcExcess(theta);
    // 近满格直接积分圆外小角。上边到圆弧的高度差用平方差求，保留薄片。
    const auto gap=[&](double x,double y) {
        return d>=r ? (d-r)+x*(x/(r+y)) : (x-start)*((x+start)/(d+y));
    };
    return {full+.5*dx*((topLeft-c)+(topRight-c))+arc,
            (b-right)*(d-c)+.5*dx*(gap(left,topLeft)+gap(right,topRight))-arc};
}

} // namespace PlanarDetail

/// @brief 圆盘与轴对齐矩形的解析交叠面积，圆心、半径和四边坐标须采用同一长度单位。
/// @param[in] cx,cy 圆心坐标。
/// @param[in] radius 正半径，平方须可表示为有限正数。
/// @param[in] x0,x1,y0,y1 矩形的有序边界坐标。
/// @return 面积，单位为输入长度的平方。相切或零宽返回零。
inline double circleRectangleArea(double cx, double cy, double radius,
                                  double x0, double x1, double y0, double y1) {
    const double a=x0-cx, b=x1-cx, c=y0-cy, d=y1-cy;
    if (!(radius>0. && radius*radius>0.) || !std::isfinite(radius*radius)
        || !std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || !std::isfinite(d)
        || !(x0<=x1 && y0<=y1))
        throw std::invalid_argument("Invalid circle radius, centre or rectangle bounds");
    if (x0==x1 || y0==y1) return 0.;
    double inside=0., outside=0.;
    for (int sx : {-1,1}) {
        const double left=std::max(0.,sx<0 ? -b : a), right=sx<0 ? -a : b;
        if (right<=left) continue;
        for (int sy : {-1,1}) {
            const double low=std::max(0.,sy<0 ? -d : c), high=sy<0 ? -c : d;
            const auto part=PlanarDetail::quadrantArea(radius,left,right,low,high);
            inside+=part.inside;
            outside+=part.outside;
        }
    }
    const double area=outside<inside ? (x1-x0)*(y1-y0)-outside : inside;
    if (!std::isfinite(area) || !(outside>=0.) || !(area>=0.))
        throw std::overflow_error("Circle-rectangle intersection area is not representable");
    return area;
}

/// @brief 判定连接两流体点的线段是否穿入由 (sx,sy) 选定的开象限，沿壁或与角点相切不算穿入。
/// @details 顶点为 corner，两端均须位于流体闭域。反射后屏障位于第一象限。
inline bool crossesCorner(Point2 p,Point2 q,Point2 corner,int sx,int sy) {
    const double px=sx*(p.x-corner.x),py=sy*(p.y-corner.y);
    const double qx=sx*(q.x-corner.x),qy=sy*(q.y-corner.y);
    return (px>0. && qy>0. && px*qy>py*qx) || (py>0. && qx>0. && py*qx>px*qy);
}

/// @brief 到有限线段的域内最短距离，域为去掉一个开象限的矩形，允许沿壁行走。
/// @param[in] line,p 位于流体闭域内的线段和查询点，和角点使用相同的局部长度单位。
/// @param[in] corner 内凹角顶点。
/// @param[in] sx,sy 取 ±1，实体满足 sx*(x-corner.x)>0 且 sy*(y-corner.y)>0。
/// @param[out] first 可选。由第一转折点或直达垂足指向查询点的位移。
/// @return 若直达最近点被挡，最短路经这个唯一的凹角转折。
inline double distanceAroundCorner(const Segment2& line, Point2 p, Point2 corner, int sx, int sy,Point2* first=nullptr) {
    if ((sx!=1 && sx!=-1) || (sy!=1 && sy!=-1))
        throw std::invalid_argument("Corner orientation needs two signed axes");
    const double dx=line.b.x-line.a.x,dy=line.b.y-line.a.y;
    const double length=std::hypot(dx,dy);
    Point2 q=line.a;
    if (length>0.) {
        const double tx=dx/length,ty=dy/length;
        if ((p.x-line.b.x)*tx+(p.y-line.b.y)*ty>=0.) q=line.b;
        else {
            const double along=(p.x-line.a.x)*tx+(p.y-line.a.y)*ty;
            if (along>0.) q={line.a.x+along*tx,line.a.y+along*ty};
        }
    }
    if (crossesCorner(p,q,corner,sx,sy)) {
        if(first)*first={p.x-corner.x,p.y-corner.y};
        return std::hypot(p.x-corner.x,p.y-corner.y)+line.distance(corner.x,corner.y);
    }
    return line.distance(p.x,p.y,first);
}

} // namespace SF::Math::Geometry
