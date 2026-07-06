cmake_minimum_required(VERSION 3.16)

project(PRAIA LANGUAGES CXX)

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT OR CMAKE_INSTALL_PREFIX STREQUAL "/usr/local")
    set(CMAKE_INSTALL_PREFIX "${CMAKE_CURRENT_SOURCE_DIR}" CACHE PATH
        "Default install path for PRAIA"
        FORCE
    )
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(OpenMP REQUIRED)

file(GLOB PRAIA_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp"
)

add_executable(PRAIA ${PRAIA_SOURCES})

target_include_directories(PRAIA PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/include"
)

target_link_libraries(PRAIA PRIVATE OpenMP::OpenMP_CXX)

target_compile_options(PRAIA PRIVATE
    -Wall
    -Wextra
)

install(TARGETS PRAIA
    RUNTIME DESTINATION .
)
