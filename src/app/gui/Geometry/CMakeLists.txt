# Geometry and Mesh share the native block editor and preview widgets.
add_library(SF_guiBlockWorkspace STATIC
    SF_blockPage.cpp
    SF_blockPage.h
    SF_sketchModel.cpp
    SF_sketchModel.h
    SF_sketchWorkspace.cpp
    SF_sketchWorkspace.h
    SF_blockMeshWorkspace.cpp
    SF_blockMeshWorkspace.h
)
target_include_directories(SF_guiBlockWorkspace PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(SF_guiBlockWorkspace PUBLIC SF_guiWorkspace SF_guiVTKView)
set_lib_output(SF_guiBlockWorkspace gui)
