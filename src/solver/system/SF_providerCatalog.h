/// @file
/// @brief 按 WHICH 已选方法查找数值实现并核对所需能力。
///
/// @par 接口约定
/// 目录保存能绑定到实际数学或项的实现。编译期的能力检查不会替用户更换方法，资源绑定与执行是后续步骤。

#pragma once

#include "SF_runtimeRequirements.h"
#include <string_view>

namespace SF::System {

struct ProviderDescriptor {
    std::string id;
    std::vector<OperationCapability> capabilities;
};

/// Validate the implementation selected by WHICH; never nominate alternatives.
class ProviderCatalog {
public:
    void add(ProviderDescriptor descriptor);
    ResolvedOperationBinding resolve(const ExecutableOperation& operation,
                                     std::string_view selectedProvider) const;
    static ProviderCatalog builtIn();
private:
    std::vector<ProviderDescriptor> descriptors_;
};

} // namespace SF::System
