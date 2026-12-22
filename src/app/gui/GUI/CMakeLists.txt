add_library(SF_guiWidgets STATIC
    SF_GUI.cpp
    SF_mainWindowLayout.cpp
    SF_mainWindowTree.cpp
    SF_workspaces.cpp
    SF_GUI.h
    SF_mainWindow.h
)
target_include_directories(SF_guiWidgets PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(SF_guiWidgets PUBLIC SF_guiWorkspace SF_guiHotKey SF_guiResources)
set_lib_output(SF_guiWidgets gui)
