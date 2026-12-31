#pragma once
/// @file SF_boxCut.h
/// @brief 单位立方格的平面反演、扫掠占比、有限切面与绕棱距离、球及余弦曲面的体积分数初值。

#include <array>
#include <optional>

namespace SF::Math::Geometry {

/// @brief 保留原法向的三维平面切盒。以格心为原点，各坐标按对应格宽归一化。
/// @details 气相位于 n·x<=d。为避免薄片深度被半格偏移吞没，存储小相一侧
///          的角点深度。三成员可原样传给另一格重建对象，默认空值不能查询。
///          所有查询只读，不持有网格、相场或通信缓冲。
struct BoxCut {
    std::array<double,3> normal{}; ///< 气相外法向 n，保持输入尺度。
    double depth=0.;              ///< 从小相起点量起的平面截距，除以 max |n_i|。
    bool complement=false;        ///< 为真时深度从液相起点量起，反向切割。

    /// @brief 有限切面在单位盒中的面积和面积质心。等格物理面积需乘格宽平方。
    struct Moments {
        double area{};
        std::array<double,3> centroid{}; ///< 各分量相对格心，以对应格宽计。
    };

    /// @brief 反演混合格气相体积分数，纯相由调用者另行处理。
    /// @param[in] n 在归一化坐标中的非零气相外法向，可不归一。
    /// @param[in] alpha 严格介于 0 和 1 的气相占比。
    /// @return 可复用的截面。输入无效、量级不可表示或反演未收敛时报错。
    static BoxCut fromFraction(const std::array<double,3>& n,double alpha);

    /// @brief 同向切面拟合期间必须保持的单相面。side=±1 为本格相对于格心的低/高侧。
    struct PureTrace { int axis,side; bool gas; };

    /// @brief 单层薄膜的公共面完全由少数相覆盖。保持倾斜方位，求不超过原斜率的最大可行倾角。
    /// @param[in] slope 法向量，指定轴的分量模为 1，指向气相外部。alpha 为本格实际气率。
    /// @return 满足单相面约束的斜率，保留指定轴的分量。归一化后按实际气量反演截距。
    static std::array<double,3> filmSlope(const std::array<double,3>& slope,double alpha,PureTrace trace);

    /// @brief 在原切向方位上选与候选夹角最小、且覆盖指定入口方形面的体积守恒切面。
    /// @param[in] unit 候选气相外单位法向。已可行则原样采用，无切向偏向时取轴对称方向。
    /// @param[in] alpha 本格气相体积比例，必须严格介于 0 与 1。
    /// @param[in] trace 入口的有向侧及指定的纯相。面、长度、斜率均以单位格定义。
    /// @return 使用实际截距与归一化法向复核过的切面。不可表示时报错。
    static BoxCut coveringFace(const std::array<double,3>& unit,double alpha,PureTrace trace);

    /// @brief 同时核对存储的截距及以公开的气率和法向重建的薄膜。α 必须属于本切面。
    /// @return 面完全由指定相占据，且少数相覆盖整面时其四角厚度均非负。
    bool preservesTrace(double alpha,PureTrace trace) const;

    /// @brief 以中心混合格气率固定截距，比较初始法向与规定轮数的切向拟合候选。
    /// @param[in] trace 若指定，只比较保持该面完全单相的切面，且初始截面必须满足此约束。
    /// @param[in] unit 气相外单位法向。gas 按 3×3×3 逐格排列，x 最快，中心下标 13，盒外无值。
    /// @param[in] passes 正整数。每轮用邻盒截面积和质心求体积导数，只在局部迭代，无邻区读写。
    /// @param[in] osculating 为真时以混合格截距和截面二阶矩定义带等向弯曲的局部拟合，否则用延伸平面的邻格气率。
    /// @return 按各自加权目标择优的切面。相同误差保留较早方向。
    static BoxCut fitVolume(const std::array<double,3>& unit,
                            const std::array<std::optional<double>,27>& gas,int passes,bool osculating,
                            const std::optional<PureTrace>& trace);

    /// @brief 指定面是否完全由给定相覆盖，忽略零面积的棱和顶点接触。
    /// @param[in] axis 坐标轴 0、1、2。side 为 -1 或 +1，gas 为真查询气相，否则查询液相。
    /// @return 检查截面极值，保留面上小相的可分辨正厚度。仅表示当前单元一侧的迹。
    bool pureFace(int axis,int side,bool gas) const;

    /// @brief 从指定面起取宽度为格宽 width 倍的法向条带，判断它与小相是否有正体积交集。
    /// @param[in] axis,side 轴 0..2、外向号 ±1。width 必须在 (0,1]。仅供混合格使用。
    bool minorityInStrip(int axis,int side,double width) const;

    /// @brief 两个相邻混合格的气侧在公共面内是否有正面积交集。仅棱或顶点接触返回假。
    /// @param[in] neighbor 已重建的邻格切面，与本格使用同向且对齐的两条切向单位坐标。
    /// @param[in] axis 公共面法向轴 0、1、2。
    /// @param[in] side 本格的面号 -1 或 +1，邻格使用 -side。交换两格并反转面号不改变结果。
    /// @details 只读两个切面，不作插值或通信。若一侧是纯气，调用者应对混合格查询
    ///          !pureFace(axis,混合格的面号,false)。若一侧是纯液，则无公共气相开口。
    /// @throws std::invalid_argument 轴、面号或切面无效。
    /// @throws std::overflow_error 法向分量比下溢，切面尺度不可表示。
    bool overlapsGas(const BoxCut& neighbor,int axis,int side) const;

    /// @brief 积分固定面的气相覆盖率，平面在步内按 n·x<=d+t*travel 等速平移。
    /// @param[in] axis 坐标轴 0、1、2。
    /// @param[in] side 固定坐标为 side/2，取 -1 或 +1。
    /// @param[in] travel 原始 n 点乘本步位移，位移各分量以相应格宽计。
    /// @return 在单位时间 t∈[0,1] 和整个单位面上的平均占比，无速度符号。
    double sweptFace(int axis,int side,double travel) const;

    /// @brief 从同一平面解析积分有限切面，面积和质心均在单位格坐标中计算。
    /// @param[out] meanSquare 非空时额外写出相对于本格中心的平均半径平方，单位为格宽平方。
    Moments moments(double* meanSquare=nullptr) const;

    /// @brief 判断闭单位格内一点在平面哪侧。仅作判侧，不把无界平面的偏差当作有限距离。
    /// @param[in] query 相对格心坐标，三个分量均在 [-1/2,1/2]，可位于公共面的棱或顶点。
    /// @return -1 气侧，0 在平面上，+1 液侧。小相补集不改变此物理方向。
    int side(const std::array<double,3>& query) const;

    /// @brief 等宽正交格中查询点到盒内有限切面多边形的无符号欧氏距离。
    /// @param[in] query 相对本格中心的坐标，可在盒外，三个方向共用一个长度单位。
    /// @return 以格宽计的距离。相别与符号由调用者确定。
    /// @param[out] first 可选。有限多边形最近点指向 query 的位移，与 query 使用相同坐标和长度尺度。
    double distance(const std::array<double,3>& query,std::array<double,3>* first=nullptr) const;

    /// @brief 与某一坐标轴平行的内凹壁棱。令 u=(axis+1)%3，v=(axis+2)%3。
    /// @details 实体是 sx*(p[u]-x)>0 且 sy*(p[v]-y)>0 的开象限沿 axis 的挤出。
    ///          允许贴壁及沿棱行走。x、y 以目标格心为原点，等宽格的格宽为单位。
    struct Edge {
        int axis;   ///< 挤出轴 0、1、2。
        int sx,sy;  ///< 两个横向的实体朝向，均为 -1 或 +1。
        double x,y; ///< 横截面中凹角的 u、v 坐标，位于格面交线上。
    };

    /// @brief 查询格心到本格有限切面的域内最短距离平方。
    /// @param[in] query 查询格心相对本格中心的坐标，三个分量均以格宽计。
    /// @param[in] edge 本次查询唯一可能遮挡直达路径的凹棱。调用方负责验证掩码及支撑范围。
    /// @return 以格宽平方计的距离。可见时沿用 distance() 的欧氏结果，遮挡时在整张切面上择优。
    /// @throws std::invalid_argument 棱、点或切面无效，或查询点或目标格位于实体内部。
    /// @throws std::overflow_error 几何量不可表示，或无法以浮点长度精度确定最短路。
    double squaredDistanceAroundEdge(const std::array<double,3>& query,const Edge& edge) const;

    /// @brief 查询格心到单位格完整正侧方形面的域内最短距离平方，用于纯相间的整面跳跃。
    /// @param[in] query,edge 坐标、单位与单棱支撑要求同 squaredDistanceAroundEdge()。
    /// @param[in] faceAxis 目标面法向轴 0、1、2，该轴坐标固定为 +1/2。
    /// @return 以格宽平方计的距离。无需构造虚拟混合格或读取相量。
    /// @throws std::invalid_argument 面号、凹棱或几何支撑无效。
    /// @throws std::overflow_error 距离不可表示。
    static double positiveFaceSquaredDistanceAroundEdge(const std::array<double,3>& query,
                                                       int faceAxis,const Edge& edge);
};

/// @brief 球与单位立方格的交叠体积，用于等宽正交格上的球体初值。
/// @param[in] centre 球心相对格心的坐标，以格宽计。
/// @param[in] radius 有限正半径，以格宽计。
/// @return 球内体积分数。几何量不可表示或分段积分未收敛时显式报错。
double sphereCellFraction(const std::array<double,3>& centre,double radius);

/// @brief 余弦乘积图形上方的气体占盒体积。每个水平方向至多半波，不要求界面落在同一格层中。
/// @param[in] low,high 各轴格面的全域坐标 [m]，按 x、y、z 排列，逐分量递增。
/// @param[in] mean,amplitude 平均高度及有符号振幅 [m]。各余弦的原点与波长均为 m。
/// @throws std::invalid_argument 尺度不合法。分段求积或几何无法表示时抛出异常。
double cosineProductFraction(const std::array<double,3>& low,const std::array<double,3>& high,
                             double mean,double amplitude,double wavelengthX,double originX,
                             double wavelengthZ,double originZ);

} // namespace SF::Math::Geometry
