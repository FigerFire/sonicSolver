set(CMAKE_AUTOMOC ON)
set(CMAKE_AUTORCC ON)

find_package(QT NAMES Qt5 Qt6 COMPONENTS Widgets QUIET)
if(NOT QT_FOUND)
    message(WARNING "Qt5/Qt6 Widgets was not found; sonicGui will not be built.")
    return()
endif()

find_package(Qt${QT_VERSION_MAJOR} COMPONENTS Widgets REQUIRED)

# macOS AMFI 可能拒绝带下载 provenance 的 Homebrew rcc。默认仍使用 Qt 自带
# Qt::rcc；仅在用户显式提供时替换工具路径，便于受限机器完成可复现构建。
set(SONIC_QT_RCC_EXECUTABLE "" CACHE FILEPATH
    "Optional trusted Qt rcc executable used by AUTORCC")
if(SONIC_QT_RCC_EXECUTABLE AND TARGET Qt${QT_VERSION_MAJOR}::rcc)
    if(NOT EXISTS "${SONIC_QT_RCC_EXECUTABLE}")
        message(FATAL_ERROR
            "SONIC_QT_RCC_EXECUTABLE does not exist: ${SONIC_QT_RCC_EXECUTABLE}")
    endif()
    set_target_properties(Qt${QT_VERSION_MAJOR}::rcc PROPERTIES
        IMPORTED_LOCATION "${SONIC_QT_RCC_EXECUTABLE}"
        IMPORTED_LOCATION_RELEASE "${SONIC_QT_RCC_EXECUTABLE}"
        IMPORTED_LOCATION_RELWITHDEBINFO "${SONIC_QT_RCC_EXECUTABLE}"
        IMPORTED_LOCATION_MINSIZEREL "${SONIC_QT_RCC_EXECUTABLE}"
        IMPORTED_LOCATION_DEBUG "${SONIC_QT_RCC_EXECUTABLE}"
    )
endif()

set(SONIC_GUI_APPS "sonicGui;sonicGeometry;sonicMesh;sonicSolverEditor;sonicSetting"
    CACHE STRING "GUI application targets to configure (semicolon separated)")
set(_sonic_gui_choices sonicGui sonicGeometry sonicMesh sonicSolverEditor sonicSetting)
if(NOT SONIC_GUI_APPS)
    message(FATAL_ERROR "SONIC_GUI_APPS must list at least one GUI application")
endif()
foreach(app IN LISTS SONIC_GUI_APPS)
    if(NOT app IN_LIST _sonic_gui_choices)
        message(FATAL_ERROR "Unknown GUI application: ${app}. Choose from: ${_sonic_gui_choices}")
    endif()
endforeach()
list(REMOVE_DUPLICATES SONIC_GUI_APPS)

set(SONIC_GUI_VTK_FOUND OFF)
set(SONIC_GUI_HAS_BLOCK OFF)
if("sonicGui" IN_LIST SONIC_GUI_APPS OR "sonicGeometry" IN_LIST SONIC_GUI_APPS
        OR "sonicMesh" IN_LIST SONIC_GUI_APPS)
    set(SONIC_GUI_HAS_BLOCK ON)
endif()
if(SONIC_GUI_HAS_BLOCK OR "sonicSetting" IN_LIST SONIC_GUI_APPS)
    find_package(VTK QUIET COMPONENTS
        CommonCore CommonDataModel FiltersCore FiltersGeometry
        GUISupportQt InteractionStyle IOGeometry IOXML
        RenderingAnnotation RenderingCore RenderingOpenGL2
    )
    if(VTK_FOUND)
        set(SONIC_GUI_VTK_FOUND ON)
        message(STATUS "Sonic desktop: VTK preview enabled")
    else()
        message(WARNING "Sonic desktop: VTK not found; 3D preview is unavailable")
    endif()
endif()

add_subdirectory(IO)
add_subdirectory(Workspace)
add_subdirectory(Resources)
add_subdirectory(hotKey)
if(SONIC_GUI_HAS_BLOCK OR "sonicSetting" IN_LIST SONIC_GUI_APPS)
    add_subdirectory(ViewerControls)
    add_subdirectory(VTKView)
endif()
if(SONIC_GUI_HAS_BLOCK)
    add_subdirectory(Geometry)
endif()
if("sonicGui" IN_LIST SONIC_GUI_APPS OR "sonicSolverEditor" IN_LIST SONIC_GUI_APPS)
    add_subdirectory(Solver)
endif()
if("sonicGui" IN_LIST SONIC_GUI_APPS OR "sonicSetting" IN_LIST SONIC_GUI_APPS)
    add_subdirectory(Setting)
endif()
add_subdirectory(GUI)
add_subdirectory(Controller)
add_subdirectory(Splash)
add_subdirectory(Application)
