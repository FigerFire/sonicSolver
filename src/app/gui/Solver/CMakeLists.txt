find_package(Qt${QT_VERSION_MAJOR} COMPONENTS WebEngineWidgets REQUIRED)
# The macOS SDK C headers are already supplied by -isysroot. Adding them as
# -isystem ahead of libc++ breaks its include_next wrappers (Cups/PrintSupport).
if(APPLE AND TARGET Cups::Cups)
    get_target_property(_sonic_cups_includes Cups::Cups INTERFACE_INCLUDE_DIRECTORIES)
    if(_sonic_cups_includes)
        list(REMOVE_ITEM _sonic_cups_includes "${CMAKE_OSX_SYSROOT}/usr/include")
        set_property(TARGET Cups::Cups PROPERTY INTERFACE_INCLUDE_DIRECTORIES "${_sonic_cups_includes}")
    endif()
endif()
add_library(SF_guiSolver STATIC SF_solverWorkspace.cpp SF_solverWorkspace.h SF_formulaView.cpp SF_formulaView.h)
target_include_directories(SF_guiSolver PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(SF_guiSolver PUBLIC Qt${QT_VERSION_MAJOR}::Widgets Qt${QT_VERSION_MAJOR}::WebEngineWidgets SF_guiWorkspace)
set_lib_output(SF_guiSolver gui)
