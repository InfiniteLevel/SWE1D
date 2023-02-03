add_library(${META_PROJECT_NAME} OBJECT)
display_header("Creating Makefile of ${META_PROJECT_NAME}")

file(GLOB_RECURSE SOURCES CONFIGURE_DEPENDS "*")
list(FILTER SOURCES EXCLUDE REGEX ".*Main\\.cpp$")
source_group(TREE ${CMAKE_CURRENT_SOURCE_DIR} FILES ${SOURCES})
target_sources(${META_PROJECT_NAME} PRIVATE ${SOURCES})
target_include_directories(${META_PROJECT_NAME} PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

find_package(swe-solvers REQUIRED)
target_link_libraries(${META_PROJECT_NAME}
    PUBLIC
        project_options
        project_warnings
        SWE-Solvers
)

option(ENABLE_SINGLE_PRECISION "Enable single floating-point precision" OFF)
if(ENABLE_SINGLE_PRECISION)
    target_compile_definitions(${META_PROJECT_NAME} PUBLIC ENABLE_SINGLE_PRECISION)
endif()

option(ENABLE_EXACT_SGM_SOLVER "Enables the exact Riemann solver for the surface gradient method" ON)

if(ENABLE_EXACT_SGM_SOLVER)
    target_compile_definitions(${META_PROJECT_NAME} PUBLIC ENABLE_EXACT_SGM_SOLVER)
else()
    target_compile_definitions(${META_PROJECT_NAME} PUBLIC ENABLE_FWAVE_SGM_SOLVER)
endif()

option(ENABLE_SGM_BLOCK "Enables using the surface gradient block for computations. If set to off, the wave propagation block will be used instead" ON)

if(ENABLE_SGM_BLOCK)
    target_compile_definitions(${META_PROJECT_NAME} PUBLIC ENABLE_SGM_BLOCK)
endif()

add_executable(${META_PROJECT_NAME}-Runner Main.cpp)
target_link_libraries(${META_PROJECT_NAME}-Runner PRIVATE ${META_PROJECT_NAME})
