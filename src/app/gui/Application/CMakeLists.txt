set(SONIC_GUI_APP_ICON "${CMAKE_CURRENT_SOURCE_DIR}/../Resources/icons/sonicGui.icns")
set_source_files_properties(${SONIC_GUI_APP_ICON} PROPERTIES MACOSX_PACKAGE_LOCATION "Resources")

if(APPLE)
    option(SONIC_GUI_DEPLOY_MACOS "Collect dynamic libraries and plugins during app installation" OFF)
    if(SONIC_GUI_DEPLOY_MACOS)
        if(TARGET Qt${QT_VERSION_MAJOR}::qmake)
            get_target_property(_qt_qmake Qt${QT_VERSION_MAJOR}::qmake IMPORTED_LOCATION)
            get_filename_component(_qt_bin "${_qt_qmake}" DIRECTORY)
        endif()
        find_program(SONIC_GUI_MACDEPLOYQT NAMES macdeployqt HINTS "${_qt_bin}")
        if(NOT SONIC_GUI_MACDEPLOYQT)
            message(FATAL_ERROR "SONIC_GUI_DEPLOY_MACOS requires macdeployqt from the selected Qt installation")
        endif()
        get_filename_component(_deploy_bin "${SONIC_GUI_MACDEPLOYQT}" DIRECTORY)
        get_filename_component(_deploy_prefix "${_deploy_bin}" DIRECTORY)
        set(SONIC_GUI_DEPLOY_LIBRARY_DIRS "${_deploy_prefix}/lib" CACHE STRING
            "Additional macdeployqt library search directories")
    endif()
endif()

foreach(app IN LISTS SONIC_GUI_APPS)
    add_executable(${app} MACOSX_BUNDLE main.cpp SF_application.cpp SF_application.h ${SONIC_GUI_APP_ICON})
    target_compile_definitions(${app} PRIVATE
        SONIC_GUI_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
        SONIC_GUI_APP_NAME="${app}"
    )
    target_link_libraries(${app} PRIVATE SF_guiController SF_guiSplash)

    if(app STREQUAL "sonicGui" OR app STREQUAL "sonicGeometry" OR app STREQUAL "sonicMesh")
        target_link_libraries(${app} PRIVATE SF_guiBlockWorkspace)
        if(NOT app STREQUAL "sonicMesh")
            target_compile_definitions(${app} PRIVATE SONIC_GUI_HAS_GEOMETRY)
        endif()
        if(NOT app STREQUAL "sonicGeometry")
            target_compile_definitions(${app} PRIVATE SONIC_GUI_HAS_MESH)
        endif()
    endif()
    if(app STREQUAL "sonicGui" OR app STREQUAL "sonicSolverEditor")
        target_compile_definitions(${app} PRIVATE SONIC_GUI_HAS_SOLVER)
        target_link_libraries(${app} PRIVATE SF_guiSolver)
    endif()
    if(app STREQUAL "sonicGui" OR app STREQUAL "sonicSetting")
        target_compile_definitions(${app} PRIVATE SONIC_GUI_HAS_SETTING)
        target_link_libraries(${app} PRIVATE SF_guiSetting)
    endif()

    if(SONIC_GUI_VTK_FOUND AND COMMAND vtk_module_autoinit AND NOT app STREQUAL "sonicSolverEditor")
        vtk_module_autoinit(TARGETS ${app} MODULES ${VTK_LIBRARIES})
    endif()

    set(bundleIdentifier "com.sonicsolver.${app}")
    if(app STREQUAL "sonicGui")
        set(bundleIdentifier "com.sonicsolver.sonicFlow")
    endif()
    set_target_properties(${app} PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}"
        MACOSX_BUNDLE_BUNDLE_NAME "${app}"
        MACOSX_BUNDLE_GUI_IDENTIFIER "${bundleIdentifier}"
        MACOSX_BUNDLE_ICON_FILE "sonicGui.icns"
    )

    if(TARGET sonicSolver AND NOT app STREQUAL "sonicGeometry")
        add_dependencies(${app} sonicSolver)
        if(APPLE)
            # Recopy the command helper when it is rebuilt, even if GUI sources are unchanged.
            set_property(TARGET ${app} APPEND PROPERTY LINK_DEPENDS "$<TARGET_FILE:sonicSolver>")
            add_custom_command(TARGET ${app} POST_BUILD
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    "$<TARGET_FILE:sonicSolver>" "$<TARGET_FILE_DIR:${app}>/$<TARGET_FILE_NAME:sonicSolver>"
                VERBATIM
            )
        else()
            install(TARGETS sonicSolver RUNTIME DESTINATION bin COMPONENT ${app})
        endif()
    endif()

    install(TARGETS ${app}
        BUNDLE DESTINATION . COMPONENT ${app}
        RUNTIME DESTINATION bin COMPONENT ${app}
    )
    if(APPLE AND SONIC_GUI_DEPLOY_MACOS)
        set(SONIC_GUI_DEPLOY_APP "${app}")
        set(SONIC_GUI_DEPLOY_LOCAL_PLUGINS OFF)
        if(app STREQUAL "sonicGui" OR app STREQUAL "sonicSolverEditor")
            # Formula rendering is local. Package the desktop platform/style
            # without pulling unrelated image engines and virtual-keyboard QML.
            set(SONIC_GUI_DEPLOY_LOCAL_PLUGINS ON)
            if(NOT SONIC_GUI_QT_PLUGINS_DIR)
                if(NOT _qt_qmake)
                    find_program(_qt_qmake NAMES qmake6 qmake HINTS "${_deploy_bin}")
                endif()
                if(_qt_qmake)
                    execute_process(COMMAND "${_qt_qmake}" -query QT_INSTALL_PLUGINS
                        OUTPUT_VARIABLE _qt_plugins OUTPUT_STRIP_TRAILING_WHITESPACE)
                endif()
                set(SONIC_GUI_QT_PLUGINS_DIR "${_qt_plugins}" CACHE PATH "Qt macOS plugin root")
            endif()
            if(NOT EXISTS "${SONIC_GUI_QT_PLUGINS_DIR}/platforms/libqcocoa.dylib")
                message(FATAL_ERROR "Set SONIC_GUI_QT_PLUGINS_DIR to the matching Qt plugin directory")
            endif()
        endif()
        configure_file(SF_deployApp.cmake.in "deploy-${app}.cmake" @ONLY)
        install(SCRIPT "${CMAKE_CURRENT_BINARY_DIR}/deploy-${app}.cmake" COMPONENT ${app})
    endif()
endforeach()

if(SONIC_GUI_VTK_FOUND AND COMMAND vtk_module_autoinit)
    vtk_module_autoinit(TARGETS SF_guiVTKView MODULES ${VTK_LIBRARIES})
endif()
