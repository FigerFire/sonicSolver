/// @file SF_methodObjects.cpp
/// @brief Compile immutable built-in time coefficients without allocating a method registry.
#include "SF_methodObjects.h"

namespace SF::System {
CompiledTimeRecipe compileTimeRecipe(FDM::TimeRecipe selected) {
    using Id=FDM::TimeRecipeId;
    switch(selected.id()) {
        case Id::ForwardEuler:
            return CompiledTimeRecipe::fromMethod(selected,{{{0.0,0.0,1.0}}},1,
                ExplicitStageBackend::ForwardEuler);
        case Id::SSPRK3:
            return CompiledTimeRecipe::fromMethod(selected,
                {{{0.0,0.0,1.0},{1.0,0.75,0.25},{0.5,1.0/3.0,2.0/3.0}}},3,
                ExplicitStageBackend::SSPRK3);
        case Id::ClassicalRK4:
            return CompiledTimeRecipe::fromMethod(selected,
                {{{0.0,0.0,0.5},{0.5,0.0,0.5},{0.5,0.0,1.0},{1.0,0.0,0.0}}},
                4,ExplicitStageBackend::ClassicalRK4,{{1.0,2.0,2.0,1.0}},6.0);
        case Id::PartitionedFixedEuler:
            return CompiledTimeRecipe::fromMethod(selected,{{{1.0,0.0,1.0}}},1,ExplicitStageBackend::ForwardEuler);
    }
    throw std::runtime_error("Unknown time recipe");
}
} // namespace SF::System
