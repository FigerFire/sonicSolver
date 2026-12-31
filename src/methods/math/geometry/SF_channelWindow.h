#pragma once
/// @file SF_channelWindow.h
/// @brief 由完整半径三的活动格掩码识别矩形、L 形、T 形截面及轴向挤出，不访问网格或通信器。
#include <algorithm>
#include <array>
#include <cstdint>
#include <optional>

namespace SF::Math::Geometry {

/// @brief 以查询格为原点的局部直角通道。arm=-1 表示裁去空层后为完整矩形或长方体。
/// @details 主干满足 sign*(2*i-wall)<0，支管沿 arm 轴向 sign 方向延伸，横向开口为 lo<2*j<hi。
/// wall、lo、hi 是奇数半格下标，矩形网格应以它们定位全域格面，不能按等距解释物理长度。
struct ChannelWindow {
    std::int8_t arm=-1,span=0,sign=0,wall=0,lo=0,hi=0;

    /// @return 格心到目标格闭包间可能挡路的唯一凹角，-1 指开口低端，1 指高端，0 表示无需绕行。
    /// @param[in] delta 目标格相对查询格的整格偏移。两格均须在已核对的活动掩码内。
    int obstructingSide(const std::array<int,3>& delta) const {
        if(arm<0)return 0;
        const bool inBranch=sign*wall<0;
        if(inBranch==(sign*(2*delta[arm]-wall)>0))return 0;
        // 两点分属主干与支管时，只有主干端所在一侧的开口角可能遮挡。
        const int level=inBranch?2*delta[span]:0;
        return level<lo?-1:level>hi?1:0;
    }

    /// @brief 按拓扑而非候选方向的测距结果选择局部几何，只在绑定固定掩码时调用。
    /// @param[in] active 读取已就绪的三层含角掩码，参数为整数偏移 (i,j,k)，二维 k 固定为零。
    /// @return 完整窗口通过逐格核对时返回描述。中心非活动或超出可表示拓扑时返回空。
    template<int dimension,class Active>
    static std::optional<ChannelWindow> identify(const Active& active) {
        static_assert(dimension==2 || dimension==3);
        if(!active(0,0,0))return {};
        std::array<int,3> low{},high{};
        int count=0;
        constexpr int z=dimension==3?3:0;
        for(int k=-z;k<=z;++k)for(int j=-3;j<=3;++j)for(int i=-3;i<=3;++i) {
            if(!active(i,j,k))continue;
            ++count;
            const std::array<int,3> x{i,j,k};
            for(int d=0;d<dimension;++d) {
                low[d]=std::min(low[d],x[d]);
                high[d]=std::max(high[d],x[d]);
            }
        }
        ChannelWindow window;
        if(count==(high[0]-low[0]+1)*(high[1]-low[1]+1)*(high[2]-low[2]+1))return window;
        const auto match=[&](int p,int q,int direction) {
            const int r=3-p-q,outer=direction>0?high[p]:low[p],inner=direction>0?low[p]:high[p];
            const auto open=[&](int i,int j,int k) {
                std::array<int,3> x{};
                x[p]=i;x[q]=j;x[r]=k;
                return bool(active(x[0],x[1],x[2]));
            };
            // 由最外排确定支管开口，沿开口外的一排确定分界。最后验证全部格，包括每一个挤出层。
            int a=high[q]+1,b=low[q]-1;
            for(int j=low[q];j<=high[q];++j)if(open(outer,j,0)) {
                a=std::min(a,j);
                b=std::max(b,j);
            }
            if(a>b || (a==low[q] && b==high[q]))return false;
            const int end=a>low[q]?low[q]:high[q];
            int cut=inner;
            while(cut!=outer && open(cut,end,0))cut+=direction;
            if(cut==inner)return false;
            for(int k=low[r];k<=high[r];++k)for(int j=low[q];j<=high[q];++j)
                for(int i=low[p];i<=high[p];++i)
                    if((direction*(i-cut)<0 || (a<=j && j<=b))!=open(i,j,k))return false;
            window.arm=p;
            window.span=q;
            window.sign=direction;
            window.wall=2*cut-direction;
            window.lo=2*a-1;
            window.hi=2*b+1;
            return true;
        };
        for(int p=0;p<dimension;++p)for(int q=0;q<dimension;++q)
            if(q!=p && (match(p,q,1) || match(p,q,-1)))return window;
        return {};
    }
};

} // namespace SF::Math::Geometry
