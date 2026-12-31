#pragma once
/// @file SF_heightCurvature.h
/// @brief 平面三列面积或空间九列、十三列体积的高度曲率，给出与距离曲率组合的几何权重。
#include <algorithm>
#include <array>
#include <cmath>

namespace SF::Math::Geometry {

/// @brief 单轴图形的无量纲曲率及几何权重。无单值高度支撑的方向在复合公式中测度为零。
struct HeightCurvature {
    double bend=0.; ///< 参考长度乘 κ，法向从给定相向外。等距格取 h，非等距格取 h0。
    double support=0.; ///< 端点余量、方向倾斜及可选切线转角给出的几何权重。
    double cosine4=0.; ///< 当两向均有高度时，按 support 乘以法向方向余弦四次方分配。

    /// @param[in] a 三列七行的面积分数，先切向、后列高方向。已在输运或初值步骤验证 0 ≤ a ≤ 1。
    /// @param[in] weightByTurn 为真时，支撑再乘两段相邻切线正夹角余弦的四次方。
    /// @param[in] arcCorrected 为真时按三列面积平均值的局部圆弧展开消去 O((h κ)^3) 偏差，不改变支撑。
    /// @return 每列必须是同向单调且两端为异相纯格。多次穿界、未完整跨界时没有该方向的高度测度。
    static HeightCurvature column(const std::array<std::array<double,7>,3>& a,
                                  bool weightByTurn,bool arcCorrected) {
        const bool increasing=a[1][0]==0.;
        double margin=1.;
        std::array<double,3> height;
        for(int j=0;j<3;++j) {
            const auto& row=a[j];
            if(row[0]!=(increasing?0.:1.) || row[6]!=(increasing?1.:0.))return {};
            for(int i=1;i<7;++i)if(increasing?row[i]<row[i-1]:row[i]>row[i-1])return {};
            margin=std::min(margin,std::abs(row[5]-row[1]));
            // 对称列成对加，交换列的正负方向不会改变求和次序。
            height[j]=((row[0]+row[6])+(row[1]+row[5]))+((row[2]+row[4])+row[3]);
        }
        const double slope=.5*(height[2]-height[0]);
        const double second=(height[2]-height[1])+(height[0]-height[1]);
        const double cosine2=1./(1.+slope*slope);
        // 不超过 45° 的图直接使用内侧余量。更陡的图按法向余弦四次方连续减小其影响。
        const double tilt=std::min(1.,2.*cosine2);
        double support=margin*tilt*tilt;
        if(weightByTurn) {
            // 取两条有向割线 (1,u)、(1,v) 的点积与叉积。在折返处，中心斜率仍可能接近零。
            const double u=height[1]-height[0],v=height[2]-height[1];
            const double dot=1.+u*v;
            if(dot<=0.)return {};
            const double cosine=dot/std::hypot(dot,u-v);
            const double square=cosine*cosine;
            support*=square*square;
        }
        double bend=-second*cosine2*std::sqrt(cosine2);
        if(arcCorrected) {
            // 以格距为单位，三列均值的二阶差与中点斜率共同产生 3/8 (h κ)^2 (1+m²) 的相对偏差。
            // 分母用二阶展开匹配局部圆弧，对正负曲率对称，且不在大转角处人为反转符号。
            bend/=std::hypot(1.,.5*std::sqrt(3.)*second*cosine2);
        }
        return {bend,support,cosine2*cosine2};
    }

    /// @brief 中心差分、波动修正和积分反演共用的无量纲平均列高。
    /// @param[in] rows 横向第一坐标优先、中心位于 N/2 的同向气量。
    /// @param[out] v,margin 成功时写入各列气量之和与所有列的共同端点余量。
    /// @return 是否存在同向、两端为异相纯格的单调高度图。
    template<std::size_t N>
    static bool surfaceMeans(const std::array<std::array<double,7>,N>& rows,
                             std::array<double,N>& v,double& margin) {
        if(!monotone(rows,margin))return false;
        for(std::size_t j=0;j<N;++j) {
            const auto& r=rows[j];
            v[j]=((r[0]+r[6])+(r[1]+r[5]))+((r[2]+r[4])+r[3]);
        }
        return true;
    }

    /// @brief 等边立方格 3×3 个七格高的积分列，按气相体积构成图面。法向由气体指向外侧。
    /// @param[in] rows 横向 x 优先，索引为 (x+1)+3*(y+1)，x,y 均从 -1 至 1。各列按同一正轴排列。
    /// @param[in] sphereCorrected 按局部球面展开修正列平均和中心差分的三次曲率偏差。
    ///            只作用于本方向弯度，默认保留中心式。一般光滑图面仍为二阶一致。
    /// @return h 乘两主曲率之和，过陡、端点和方向权重。若无同向单值图，该方向的几何测度为零。
    static HeightCurvature surface(const std::array<std::array<double,7>,9>& rows,
                                   bool sphereCorrected=false) {
        std::array<double,9> v;
        double margin;
        if(!surfaceMeans(rows,v,margin))return {};
        return graph(v,margin,sphereCorrected);
    }

    /// @brief 小斜率图面补偿冻结面投影与高度离散的二阶频散。仍按实际局部斜率使用中心曲率。
    /// @param[in] rows 以格宽为单位的 13 个七层柱，先 v 后 u 遍历 |u|+|v|≤2，中心下标 6。
    /// @return hκ、共同余量和方向权。以中心列相位而非全局坐标判别跨层位置。
    static HeightCurvature waveSurface(const std::array<std::array<double,7>,13>& rows) {
        std::array<double,13> H;
        double margin;
        if(!surfaceMeans(rows,H,margin))return {};
        auto result=graph({H[1],H[2],H[3],H[5],H[6],H[7],H[9],H[10],H[11]},margin,false);
        const auto pair=[&](int i){return (H[i]-H[6])+(H[12-i]-H[6]);};
        const double near=pair(2)+pair(5),corner=pair(1)+pair(3),far=pair(0)+pair(4);
        // L 为正的五点负拉普拉斯。以中心为基准消去共同满层。
        // 将系数置于 L² 之外，斜面跨越多层时也不会对格内相位作差分。
        const double square=(far+2.*corner)-8.*near,cross=corner-2.*near;
        const double offset=(H[6]-std::floor(H[6]))-.5;
        result.bend+=offset*offset*square-.25*cross;
        return result;
    }

private:
    // 中心九柱共享的非线性图面公式。余量由各自完整的外层支撑提供。
    static HeightCurvature graph(const std::array<double,9>& v,double margin,bool sphereCorrected) {
        const double x=.5*(v[5]-v[3]),y=.5*(v[7]-v[1]);
        const double xx=(v[5]-v[4])+(v[3]-v[4]),yy=(v[7]-v[4])+(v[1]-v[4]);
        const double xy=.25*((v[8]-v[6])-(v[2]-v[0]));
        const double cos2=1./(1.+x*x+y*y),tilt=std::min(1.,3.*cos2);
        // H 总是气体的列高。气体在高端时，几何高度和外法向同时反向，两负号抵消。
        double bend=-((1.+y*y)*xx+(1.+x*x)*yy-2.*x*y*xy)*cos2*std::sqrt(cos2);
        if(sphereCorrected) {
            // 球面 K=hκ 的中心估计为 K+C K³+O(K⁵)。混合差分使 C 随面内方向变号。
            // 正负两支的增益关于 1 对称，同为 1-z+O(z²)，且对固定坡度保号、单调。
            const double a=x*x,b=y*y,s=a+b;
            const double coefficient=(20.+s*(6.-12.*s)-(36.+90.*s)*(a*b))/192.;
            const double z=coefficient*(bend*bend);
            const double ratio=1./std::sqrt(1.+2.*std::abs(z));
            bend*=z<0.?2.-ratio:ratio;
        }
        return {bend,margin*tilt*tilt,cos2*cos2};
    }
public:

    /// @brief 三个坐标方向支撑的并集权重。未覆盖的部分持续由距离法向散度 [1/m] 承担。
    /// @param[out] weight 三个方向的高度曲率在总曲率中所占份额 [0,1]。
    static double combine(const std::array<HeightCurvature,3>& axes,double divergence,double h,double& weight) {
        const double maximum=std::max({axes[0].support,axes[1].support,axes[2].support});
        weight=0.;
        if(maximum==0.)return divergence;
        double mass=0.,total=0.;
        for(const auto& a:axes) {
            weight+=a.support*(1.-weight);
            const double w=(a.support/maximum)*a.cosine4;
            mass+=w;
            total+=w*a.bend;
        }
        return (1.-weight)*divergence+weight*(total/mass)/h;
    }

    /// @brief 各列同向单调的几何条件。返回 false 表示存在折返或至少一列未跨过完整界面。
    /// @param[out] margin 各列从第二行至倒数第二行的最小相差，只在成功时使用。
    template<std::size_t N>
    static bool monotone(const std::array<std::array<double,7>,N>& a,double& margin) {
        const bool increasing=a[N/2][0]==0.;
        margin=1.;
        for(const auto& row:a) {
            if(row[0]!=(increasing?0.:1.) || row[6]!=(increasing?1.:0.))return false;
            for(int i=1;i<7;++i)if(increasing?row[i]<row[i-1]:row[i]>row[i-1])return false;
            margin=std::min(margin,std::abs(row[5]-row[1]));
        }
        return true;
    }

    /// @brief 提取跨越中心层的唯一单调支。三列或九列必须共享两端截面。
    /// @param[in,out] rows 仅用于积分的七层列副本。成功时支外填共同积分常数，不写回物理格。
    /// @param[in] trace 从第 j 列、第 i 层向 sign 方向查询指定纯相截面，必须同时核对两侧的迹。
    /// @return 没有完整支撑或两种相序都成立时为假。之后仍由高度公式核对外侧完整性。
    template<std::size_t N,class Trace>
    static bool boundedBranch(std::array<std::array<double,7>,N>& rows,const Trace& trace) {
        double margin;
        if(monotone(rows,margin))return true;
        const auto endRow=[&](int sign,double phase) {
            for(int i=3;i>=0 && i<7;i+=sign) {
                bool closed=true;
                for(std::size_t j=0;j<N;++j) {
                    const double f=rows[j][i];
                    if(i!=3 && (phase==0.?f>rows[j][i-sign]:f<rows[j][i-sign]))return -1;
                    if(f==phase)continue;
                    if(f==0. || f==1. || i+sign<0 || i+sign>=7 || !trace(j,i,sign,phase))closed=false;
                }
                if(closed)return i;
            }
            return -1;
        };
        int lo=-1,hi=-1;
        double lowPhase=0.;
        for(double phase:{0.,1.}) {
            const int from=endRow(-1,phase);
            if(from<0)continue;
            const int to=endRow(1,1.-phase);
            if(to<0)continue;
            if(lo>=0)return false;
            lo=from;
            hi=to;
            lowPhase=phase;
        }
        if(lo<0)return false;
        // 各列在支外贡献同一常数，对高度的一阶和二阶差分都没有贡献。
        for(auto& row:rows) {
            std::fill(row.begin(),row.begin()+lo,lowPhase);
            std::fill(row.begin()+hi+1,row.end(),1.-lowPhase);
        }
        return true;
    }

    /// @brief 求相邻列平均高度之差与列心距之比。三列七行的张量网格，宽度和层厚使用同一单位。
    static double secant(const std::array<std::array<double,7>,3>& a,
                         const std::array<double,3>& widths,const std::array<double,7>& spans,int j) {
        // 先取同层差再积分，可消去两列共有的满层，避免两个接近满高的浮点数相减。
        const auto term=[&](int i){return (a[j+1][i]-a[j][i])*spans[i];};
        const double rise=((term(0)+term(6))+(term(1)+term(5)))+((term(2)+term(4))+term(3));
        return rise/(.5*(widths[j]+widths[j+1]));
    }

    /// @brief 正交张量格上从三列面积平均值恢复局部二次图形。只使用中心高度曲率。
    /// @param[in] a 三列七层的有界面积分数，先切向后高度向。调用方已核对活动域并准备含角邻区。
    /// @param[in] widths 切向从负到正的三列宽度，除以同一参考长度 h0 后的正有限值。
    /// @param[in] spans 高度向从 −3 到 +3 的七层厚度除以 h0，三列共用相同的层边界。物理行须为正，三列相同的完全润湿迹占零厚度。
    /// @param[in] weightByTurn 是否以左右物理割线夹角余弦正部的四次方调节支撑。
    /// @return bend 为 h0 κ，支撑和朝向权无量纲。各列须同向单调且端点为相反纯相。
    /// @pre 网格绑定已经验证度量及尺度。等距圆弧校正不适用于本入口，选择冲突须在调用前拒绝。
    static HeightCurvature rectilinearColumn(const std::array<std::array<double,7>,3>& a,
                                             const std::array<double,3>& widths,
                                             const std::array<double,7>& spans,
                                             bool weightByTurn) {
        double margin;
        if(!monotone(a,margin))return {};
        const double u=secant(a,widths,spans,0),v=secant(a,widths,spans,1);
        // 平均二次图在宽 w 的列上比列心值多 k w²/24。
        // 除以列心距后两条割线是导数在 −left 和 +right 处的值，不能用等距中点代替。
        const double left=(2.*widths[0]+widths[1])/6.;
        const double right=(2.*widths[2]+widths[1])/6.;
        const double slope=(right*u+left*v)/(left+right);
        const double second=(v-u)/(left+right);
        const double cosine2=1./(1.+slope*slope);
        const double tilt=std::min(1.,2.*cosine2);
        double support=margin*tilt*tilt;
        if(weightByTurn) {
            const double dot=1.+u*v;
            if(dot<=0.)return {};
            const double cosine=dot/std::hypot(dot,u-v);
            const double square=cosine*cosine;
            support*=square*square;
        }
        return {-second*cosine2*std::sqrt(cosine2),support,cosine2*cosine2};
    }

    /// @brief 按局部有向半径的一致程度在中心图未覆盖的部分引入偏置图。
    /// @param[in] graphs 前 Off 项为偏置估计，其余是中心图。平面有 4+2 项，三维有 24+3 项。
    /// @param[in] divergence,h 法向散度 [1/m] 和公共参考长度 [m]。
    /// @param[out] weight 1−∏(1−w_i Q_i)。返回有量纲复合曲率。
    /// @param[in] factorRadius 有向半径以 h 归一时的分子，平面 1、空间 2。
    template<std::size_t Off,std::size_t N>
    static double projected(const std::array<HeightCurvature,N>& graphs,double divergence,double h,
                            double& weight,double factorRadius) {
        static_assert(Off<N);
        // 单侧二阶差分会把目标列置于差分端点，在交替扰动下与中心差分异号。
        // 将各图面有符号半径差以 h 归一。仅让同一格有独立约束的图面参与偏置图积分。
        std::array<double,Off> mass{};
        double largest=0.;
        weight=0.;
        for(std::size_t i=0;i<Off;++i) {
            const auto& a=graphs[i];
            if(a.support==0.)continue;
            double cover=0.,match=0.;
            for(std::size_t j=0;j<N;++j)if(i!=j && graphs[j].support>0.) {
                const auto& b=graphs[j];
                const double d=factorRadius*(a.bend-b.bend),product=a.bend*b.bend;
                const double factor=d==0.?1.:product/std::hypot(d,product);
                // 按相同次序累计非负分子与分母，保持一致度为凸组合。
                const double portion=b.support*factor*factor;
                cover+=b.support;
                match+=portion;
            }
            if(cover==0.)continue;
            const double w=a.support*(match/cover);
            weight+=(1.-weight)*w;
            mass[i]=w;
            largest=std::max(largest,w);
        }
        if(largest==0.)return divergence;
        double total=0.,bend=0.;
        for(std::size_t i=0;i<Off;++i) {
            const double w=(mass[i]/largest)*graphs[i].cosine4;
            total+=w;
            bend+=w*graphs[i].bend;
        }
        return (1.-weight)*divergence+weight*(bend/total/h);
    }

    /// @brief 复合两轴子图与距离法向散度。端点同相或非活动列在几何上没有完整子图。
    /// @param[in] x,y 分别沿 x、y 求出的无量纲子图曲率。
    /// @param[in] divergence 既有距离曲率 [1/m]。
    /// @param[in] h 两个方向统一的正参考长度 [m]，等距格取格距，非等距格取 h0。
    /// @param[out] weight 本格实际采用的高度份额，等于 1−(1−c_x)(1−c_y)。
    /// @return 复合格心曲率 [1/m]。两轴均无支撑时距离份额按定义为一。
    static double combine(const HeightCurvature& x,const HeightCurvature& y,
                          double divergence,double h,double& weight) {
        const double m=std::max(x.support,y.support);
        weight=m+(1.-m)*std::min(x.support,y.support);
        if(weight==0.)return divergence;
        // 同除以 m 后至少一向保留完整的方向权重。微小的内侧余量不会与 h 相乘形成过小分母。
        const double a=(x.support/m)*x.cosine4,b=(y.support/m)*y.cosine4;
        const double estimate=(a*x.bend+b*y.bend)/(a+b)/h;
        return (1.-weight)*divergence+weight*estimate;
    }
};
}
