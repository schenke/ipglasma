# Unit test executable: links the same IP-Glasma library sources as the
# main "ipglasma" target (see src/Sources.cmake), minus main.cpp, plus the
# doctest test files below. None of the library sources have a hard MPI
# dependency (Init.cpp's MPI calls are commented out), so this target never
# links MPI, regardless of the disableMPI setting used for the main build.
include(${CMAKE_SOURCE_DIR}/src/Sources.cmake)

# (a loop rather than list(TRANSFORM ...), which needs CMake 3.12)
set(LIB_SOURCES "")
foreach(source ${IPGLASMA_LIB_SOURCES})
    list(APPEND LIB_SOURCES "${CMAKE_SOURCE_DIR}/src/${source}")
endforeach()

set(TEST_SOURCES
    test_main.cpp
    test_matrix.cpp
    test_su3.cpp
    test_group.cpp
    test_random.cpp
    test_input_file.cpp
    test_glauber.cpp
    test_parameters.cpp
    test_fft.cpp
    test_lattice.cpp
    test_wilson_line_io.cpp
    test_cell.cpp
    test_prettyostream.cpp
    test_instrumentation.cpp
    test_fragmentation.cpp
    test_init.cpp
    test_nucleon_model.cpp
    test_nuclear_qs_table.cpp
    test_nucleus_sampler.cpp
    test_collision_geometry.cpp
    test_forward_lightcone.cpp
    test_evolution.cpp
    test_eccentricity.cpp
    test_output_formats.cpp
    test_landau_matching.cpp
    test_energy_momentum_tensor.cpp
    test_gluon_multiplicity.cpp
    test_jimwlk.cpp
    test_running_coupling.cpp
    test_device.cpp
    )

add_executable(ipglasma_tests ${TEST_SOURCES} ${LIB_SOURCES}
    ${IPGLASMA_DEVICE_SOURCES})
target_include_directories(ipglasma_tests PRIVATE
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/third_party
    )
target_link_libraries(ipglasma_tests ${GSL_LIBRARIES} ${FFTW_LIBRARIES} Threads::Threads ${FILESYSTEM_LIBS} ${OPENMP_LIBS} ${IPGLASMA_DEVICE_LIBS})
target_compile_definitions(ipglasma_tests PRIVATE ${IPGLASMA_DEVICE_DEFINITIONS})
target_include_directories(ipglasma_tests PRIVATE ${IPGLASMA_DEVICE_INCLUDES})
# lets tests read the shipped input files (input, validations/input_*)
target_compile_definitions(ipglasma_tests PRIVATE
    IPGLASMA_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
if (APPLE)
    # Matches src/CMakeLists.txt: PrettyOstream::getMemoryUsage() reads
    # ru_maxrss in different units on macOS vs. Linux and picks the
    # conversion based on this define.
    target_compile_definitions(ipglasma_tests PRIVATE APPLE)
endif (APPLE)

add_test(NAME ipglasma_unit_tests COMMAND ipglasma_tests)
