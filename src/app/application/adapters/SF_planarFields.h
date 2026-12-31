#pragma once
/// @file SF_planarFields.h
/// @brief 按已声明的物理状态分配分量优先的单元场。
#include <map>
#include <string>
#include <vector>

namespace SF {
class Field;
namespace State {struct StateBundle;}
namespace System {struct ResolvedSimulationSystem;}
namespace Application::Execution::Detail {
/// @brief 本地块物理数组。场视图引用 map 的稳定结点，执行期间不得更换容器或数组。
struct NamedCellFields {
    /// @param[in,out] state 将单元视图注册到现有 STATE；初值在网格和运行时就绪后统一设置。
    NamedCellFields(Field&,State::StateBundle& state,const System::ResolvedSimulationSystem&,int block);
    NamedCellFields(const NamedCellFields&)=delete;
    NamedCellFields& operator=(const NamedCellFields&)=delete;
private:
    std::map<std::string,std::vector<double>> storage_;
};
}
}
