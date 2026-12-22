add_library(SF_solverSystem STATIC
    SF_declarations.cpp
    SF_declarations.h
    SF_affine.cpp
    SF_block.cpp
    SF_cell.cpp
    SF_scalarMethod.cpp
    SF_sstMethod.cpp
    SF_systemBuilder.cpp
    SF_systemQuery.cpp
    SF_eulerianRelations.cpp
    SF_eulerianCoupling.cpp
    SF_multiphaseMethods.cpp
    SF_levelSetMethods.cpp
    SF_eulerianMethods.cpp
    SF_eulerianTurbulence.cpp
    SF_eulerianAssembly.cpp
    SF_presets.cpp
    SF_presets.h
    SF_systemDescription.cpp
    SF_singleFluidPreset.cpp
    SF_builtinState.cpp
    SF_builtinState.h
    SF_stateRealization.cpp
    SF_stateRealization.h
    SF_pressureWhat.cpp
    SF_pressureCoupling.cpp
    SF_pressureCoupling.h
    SF_couplingPreset.h
    SF_equationContribution.cpp
    SF_transformation.cpp
    SF_solvePlan.cpp
    SF_systemPrinter.cpp
    SF_systemValidator.cpp
    SF_stateRealizer.cpp
    SF_fusedSpatial.cpp
    SF_numericalCompiler.cpp
    SF_numericalCompiler.h
    SF_formulaCompiler.cpp
    SF_formulaCompiler.h
    SF_formulaStorage.cpp
    SF_formulaStorage.h
    SF_executionContract.cpp
    SF_builtinNumerics.cpp
    SF_builtinProviders.cpp
    SF_lowering.cpp
    SF_lowering.h
    SF_methodObjects.cpp
    SF_methodObjects.h
    SF_providerResolver.cpp
    SF_providerResolver.h
    SF_providerCatalog.cpp
    SF_providerCatalog.h
    SF_termProviderCatalog.cpp
    SF_termProviderCatalog.h
    SF_physicsTemplate.h
    # Independent numerical methods export their exact binder with the
    # compiled call. These implementations do not depend on a solver host.
    ../algorithm/SF_equationBinding.cpp
    ../algorithm/SF_faceBinding.cpp
    ../algorithm/scalar/SF_affineBinding.cpp
    ../algorithm/scalar/SF_blockBinding.cpp
    ../algorithm/scalar/SF_cellBinding.cpp
    ../algorithm/scalar/SF_scalarBinding.cpp
    ../algorithm/scalar/SF_sstBinding.cpp
)

target_include_directories(SF_solverSystem PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
)

# contribution 实现由各自 owning target 编译；system 只消费它们。
target_link_libraries(SF_solverSystem PUBLIC
    SF_headers
    SF_solverConfig
    SF_solverInterfaces
    SF_equation
    SF_formula
    SF_linearAlgebra
)
target_link_libraries(SF_solverSystem PRIVATE
    SF_run
    SF_discretization
    SF_boundary
)

set_lib_output(SF_solverSystem solverSystem)
