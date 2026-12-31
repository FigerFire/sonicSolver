add_library(SF_guiWorkspace STATIC SF_workspacePage.h)
target_include_directories(SF_guiWorkspace PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(SF_guiWorkspace PUBLIC Qt${QT_VERSION_MAJOR}::Widgets SF_guiIO)
set_lib_output(SF_guiWorkspace gui)
