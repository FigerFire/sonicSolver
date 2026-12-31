#pragma once
/// @file SF_periodicAxis.h
/// @brief 单块共形平移的节点及半面所有权。周期长度为物理节点数减一。
#include <array>
#include <vector>
namespace SF {
struct PeriodicAxis {
    using Index=std::array<int,3>;
    struct Pair {Index owner, replica;};
    int axis=-1, first=0, last=0;
    double length=0.;
    std::vector<Pair> nodes;
    std::array<std::vector<Pair>,3> faces;
    /// @brief 末端重复节点和两侧 halo 映射到半开区间 [first,last)。
    int wrap(int value) const {
        return value<first?value+(last-first):value>=last?value-(last-first):value;
    }
    bool replicaFace(int dir,int i,int j,int k) const {
        if(axis<0) return false;
        int x=Index{i,j,k}[axis];
        return x==last || (axis==dir && x==first-1);
    }
    /// @brief 对所有已分配的横向位置复制节点。调用者提供相同布局的状态或工作区。
    template<class F> void copy(F assign) const {
        for(const auto& p:nodes) assign(p.owner,p.replica);
    }
};
}
