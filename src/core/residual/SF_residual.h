/*--------------Sonic Fluid-------------------*/
/*---------copyright by Li Pengfei------------*/
/*----------code by LPF, 2026.07.01-----------*/

#pragma once

/// @file SF_residual.h
/// @brief 守恒残差与源项存储容器。
///
/// @par 接口约定
/// x、y、z、boundaryFlux 及 source 属于求解工作区，分量、节点与通量装配采用同一布局。

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace SF {

/// @brief 结构网格守恒残差容器。
///
/// `resX/resY/resZ` 保存连通面的公共通量。隔断面两侧的有向通量按节点
/// 分别累加到 `boundaryFlux`，和面差一起乘逆体积。显式源项单独保存在
/// `source`。局部强残差与 GlobalDof 汇总值分开存储。索引为 `[k][j][i][v]`。
class Residual {
public:
    /// @brief 默认构造,不分配内存。
    Residual() = default;

    /// @brief 初始化残差存储。
    /// @param mx 含虚胞的x方向存储点数。
    /// @param my 含虚胞的y方向存储点数。
    /// @param mz 含虚胞的z方向存储点数。
    /// @param nVar 守恒变量个数。
    void setup(int mx, int my, int mz, int nVar);

    /// @brief 查询既有 allocation 是否仍可服务指定 Field 形状；不修改存储。
    bool isCompatibleWith(int mx, int my, int mz, int nVar) const {
        return mx_ == mx && my_ == my && mz_ == mz && nVar_ == nVar;
    }

    /// @brief 开始新装配，清空面通量、源项、本地与共享残差并撤销上次发布。
    void clear();

    /// @brief 只清空源项。
    void clearSource();

    /// @brief x方向半点面通量缓存。
    double& x(int i, int j, int k, int v);
    double x(int i, int j, int k, int v) const;

    /// @brief y方向半点面通量缓存。
    double& y(int i, int j, int k, int v);
    double y(int i, int j, int k, int v) const;

    /// @brief z方向半点面通量缓存。
    double& z(int i, int j, int k, int v);
    double z(int i, int j, int k, int v) const;

    /// @brief 将被壁面隔断的半面有向通量累加到本侧节点。尚未乘逆体积，不属于源项。
    void addBoundaryFlux(int i,int j,int k,int v,double signedFlux);
    bool hasBoundaryFlux() const { return !boundaryFlux_.empty(); }
    double boundaryFlux(int i,int j,int k,int v) const {
        return boundaryFlux_.empty() ? 0. : boundaryFlux_[index(i,j,k,v)];
    }

    /// @brief 显式源项缓存。
    double& source(int i, int j, int k, int v);
    double source(int i, int j, int k, int v) const;

    /// @brief x方向残差数组长度,用于兼容旧诊断。
    std::size_t xSize() const { return resX_.size(); }

    /// @brief 完成面及源项装配后冻结输入，进入局部求值与共享自由度 SUM。
    /// 此前借用的面与源项写引用不得跨越此调用。重新装配须先 clear()。
    void beginSpatialAssembly();
    /// @brief 只在所有块的局部求值与必要的 SUM 成功返回后调用，不触发通信。
    void publishSpatialAssembly();
    /// @brief 时间更新或历史快照读取完成后撤销发布。未冻结的独立核不占用此发布。
    void finishSpatialRead();
    /// @return 未冻结的直接求值返回 false，完整发布返回 true，尚在汇总或已经消费则报错。
    bool spatialReady() const {
        if (phase_ == Phase::Published) return true;
        if (phase_ == Phase::Direct) return false;
        throw std::logic_error("Spatial residual read before SUM completed or after consumption.");
    }

    /// @brief 保存当前算子完整装配后的本地强形式残差。只在局部求值期间调用。
    void stageLocal(int i, int j, int k, int v, double value);
    /// @brief 原始局部槽供 SUM 和诊断读取。时间推进通过 spatialReady() 核验发布。
    double local(int i, int j, int k, int v) const;
    /// @brief 写入按对偶体积汇总后的 GlobalDof 强形式残差。
    void setGlobal(int i, int j, int k, int v, double value);
    /// @brief 当前点是否已有 Runtime 汇总后的 GlobalDof 残差。
    bool hasGlobal(int i, int j, int k) const;
    /// @brief 读取 Runtime 汇总后的 GlobalDof 残差。
    double global(int i, int j, int k, int v) const;
private:
    enum class Phase { Direct, Assembling, Published, Consumed };
    Phase phase_ = Phase::Direct;
    void requireWritable() const;

    int mx_ = 0;
    int my_ = 0;
    int mz_ = 0;
    int nVar_ = 0;
    std::vector<double> resX_;
    std::vector<double> resY_;
    std::vector<double> resZ_;
    std::vector<double> source_;
    std::vector<double> boundaryFlux_;
    std::vector<double> local_;
    std::vector<double> global_;
    std::vector<unsigned char> globalMask_;

    /// @brief 计算平铺数组索引。
    std::size_t index(int i, int j, int k, int v) const;
    std::size_t pointIndex(int i, int j, int k) const;
};

} // namespace SF
