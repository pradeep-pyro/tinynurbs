add_executable(unittests catch.hpp test_main.cpp
                         test_curve.cpp test_rational_curve.cpp
                         test_surface.cpp test_rational_surface.cpp)
target_include_directories(unittests PRIVATE ${GLM_INCLUDE_DIRS})
target_link_libraries(unittests PUBLIC tinynurbs::tinynurbs)
add_test(NAME unittests COMMAND unittests)

foreach(bundled_glm ON OFF)
    add_test(
        NAME consumer_glm_${bundled_glm}
        COMMAND ${CMAKE_CTEST_COMMAND}
            --build-and-test "${CMAKE_CURRENT_SOURCE_DIR}/consumer"
                             "${CMAKE_CURRENT_BINARY_DIR}/consumer-${bundled_glm}"
            --build-generator "${CMAKE_GENERATOR}"
            --build-config "$<CONFIG>"
            --build-options
                "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
                "-DCMAKE_OSX_SYSROOT=${CMAKE_OSX_SYSROOT}"
                "-DTINYNURBS_USE_OWN_GLM=${bundled_glm}"
                "-DGLM_ROOT_DIR=${CMAKE_CURRENT_SOURCE_DIR}/../dependencies/glm"
            --test-command consumer
    )
endforeach()
