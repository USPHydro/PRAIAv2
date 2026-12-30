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
add_executable(gubser_ico "${CMAKE_CURRENT_SOURCE_DIR}/ico/gubser.cpp")

target_include_directories(PRAIA PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/include"
)

target_link_libraries(PRAIA PRIVATE OpenMP::OpenMP_CXX)
target_link_libraries(gubser_ico PRIVATE OpenMP::OpenMP_CXX)

target_compile_options(PRAIA PRIVATE
    -Wall
    -Wextra
)
target_compile_options(gubser_ico PRIVATE
    -Wall
    -Wextra
)

# Allows the vectorization of sqrt and of the kernel branches in the neighbor loops
set_source_files_properties("${CMAKE_CURRENT_SOURCE_DIR}/src/field_sph.cpp" PROPERTIES
    COMPILE_OPTIONS "-fno-math-errno;-fno-trapping-math"
)

option(PRAIA_BUILD_TESTS "Build the PRAIA tests" OFF)
if(PRAIA_BUILD_TESTS)
    enable_testing()
    add_executable(test_charge_diffusion
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_charge_diffusion.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/charge_diffusion.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/kernel.cpp"
    )
    target_include_directories(test_charge_diffusion PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    target_compile_options(test_charge_diffusion PRIVATE -Wall -Wextra)
    add_executable(eos_vd2_table
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/eos_vd2_table.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/charge_diffusion.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/kernel.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/eos2d.cpp"
    )
    target_include_directories(eos_vd2_table PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    add_test(NAME charge_diffusion_algebra COMMAND test_charge_diffusion)
    add_executable(test_vorticity
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_vorticity.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/vorticity.cpp"
    )
    target_include_directories(test_vorticity PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    target_compile_options(test_vorticity PRIVATE -Wall -Wextra)
    add_test(NAME vorticity_algebra COMMAND test_vorticity)
    add_executable(test_proton_field "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_proton_field.cpp")
    target_include_directories(test_proton_field PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    target_compile_options(test_proton_field PRIVATE -Wall -Wextra)
    add_test(NAME proton_field COMMAND test_proton_field)
    add_executable(test_eos_charges
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_eos_charges.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/eos2d.cpp"
    )
    target_include_directories(test_eos_charges PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    target_compile_options(test_eos_charges PRIVATE -Wall -Wextra)
    add_test(NAME eos_charges COMMAND test_eos_charges)
    add_executable(test_axial_glasma
        "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_axial_glasma.cpp"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/axial_glasma.cpp"
    )
    target_include_directories(test_axial_glasma PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    target_link_libraries(test_axial_glasma PRIVATE OpenMP::OpenMP_CXX)
    target_compile_options(test_axial_glasma PRIVATE -Wall -Wextra)
    add_test(NAME axial_glasma COMMAND test_axial_glasma)
endif()

install(TARGETS PRAIA
    RUNTIME DESTINATION .
)
install(TARGETS gubser_ico
    RUNTIME DESTINATION .
)
