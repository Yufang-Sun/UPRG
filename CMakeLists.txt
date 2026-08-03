cmake_minimum_required(VERSION 3.16)

project(UPRG VERSION 0.1.0 LANGUAGES CXX)

include(GNUInstallDirs)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(UPRG_NATIVE_ARCH "Enable -march=native for local benchmarking" ON)

find_package(Threads REQUIRED)

add_library(uprg INTERFACE)
add_library(UPRG::uprg ALIAS uprg)
target_compile_features(uprg INTERFACE cxx_std_17)
target_include_directories(
    uprg
    INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/uprg>
)
target_link_libraries(uprg INTERFACE Threads::Threads)

if(UPRG_NATIVE_ARCH AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(uprg INTERFACE -march=native)
endif()

foreach(app IN ITEMS buildindex search group_recall)
    add_executable(${app} apps/${app}.cpp)
    target_link_libraries(${app} PRIVATE UPRG::uprg)
endforeach()

install(TARGETS buildindex search group_recall RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/uprg)
install(FILES README.md DESTINATION ${CMAKE_INSTALL_DOCDIR})
