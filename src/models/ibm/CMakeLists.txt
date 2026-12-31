add_library(SF_ibm STATIC
    SF_IBM.cpp
    SF_ibmSystemContribution.cpp
    SF_ibmSystemContribution.h
    SF_compositeIBM.cpp
    common/SF_capabilityConfig.cpp
    common/SF_diagnosticsFormat.cpp
    common/SF_geometrySetup.cpp
    common/SF_methodSelection.cpp
    common/SF_methodSetup.cpp
    common/SF_setupLog.cpp
    descriptor/SF_algorithmDescriptor.cpp
    method/ghost/SF_wallContract.cpp
    method/ghost/SF_wallSection.cpp
    method/ghost/SF_viscousStencil.cpp
    method/ghost/SF_ilwClosure.cpp
    method/ghost/SF_slipWall.cpp
)
target_include_directories(SF_ibm PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_CURRENT_SOURCE_DIR}/common
    ${CMAKE_CURRENT_SOURCE_DIR}/constraint
    ${CMAKE_CURRENT_SOURCE_DIR}/constraint/variational
    ${CMAKE_CURRENT_SOURCE_DIR}/descriptor
    ${CMAKE_CURRENT_SOURCE_DIR}/method
    ${CMAKE_CURRENT_SOURCE_DIR}/method/fictitiousDomain/implicit
    ${CMAKE_CURRENT_SOURCE_DIR}/method/ghost
    ${CMAKE_CURRENT_SOURCE_DIR}/operations
    ${CMAKE_CURRENT_SOURCE_DIR}/solid
    ${CMAKE_CURRENT_SOURCE_DIR}/transfer
    ${CMAKE_CURRENT_SOURCE_DIR}/topology
    ${CMAKE_SOURCE_DIR}/src/methods/numerics
    ${CMAKE_SOURCE_DIR}/src/methods/numerics/immersed
    ${CMAKE_SOURCE_DIR}/src/methods/math
    ${CMAKE_SOURCE_DIR}/src/methods/math/frame
    ${CMAKE_SOURCE_DIR}/src/methods/math/discrete
)

target_link_libraries(SF_ibm PUBLIC
    SF_geometry
    SF_boundary
    SF_equation
    SF_headers
    SF_field
    SF_mesh
    SF_flux
    SF_solverInterfaces
)

set_lib_output(SF_ibm ibm)
