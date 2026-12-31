add_subdirectory(numerics)

add_library(SF_geometry STATIC
    math/geometry/SF_boundaryRegions.cpp
    math/geometry/SF_boxCut.cpp
    math/geometry/SF_primitiveFit.cpp
    math/geometry/SF_bezierPatch.cpp
    math/geometry/SF_boundaryRepresentation.cpp
    math/geometry/SF_surfaceQueries.cpp
)
target_link_libraries(SF_geometry PUBLIC SF_headers)
set_lib_output(SF_geometry methods)
