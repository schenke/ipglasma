# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2011-2026 The IP-Glasma authors (see AUTHORS)
# This file is part of IP-Glasma; the license text is in LICENSE.
#
# Saturation-scale table generator. Builds standalone or via add_subdirectory()
# from IP-Glasma; it needs no external library and adds none to IP-Glasma.
cmake_minimum_required(VERSION 3.16)
project(ipglasma_qs_table VERSION 1.0.0 LANGUAGES CXX)

set(QS_TABLE_TOP_LEVEL OFF)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(QS_TABLE_TOP_LEVEL ON)
  if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release)  # only when built on its own
  endif()
  enable_testing()
endif()

option(QS_TABLE_SANITIZE "Build qs_table with AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
option(QS_TABLE_REQUIRE_REFERENCE "Fail configuration if no reference table is found" OFF)
set(QS_TABLE_REFERENCE "" CACHE FILEPATH
    "Distributed table for the full regression test (default: qs2Adj_vs_Tp_vs_Y_240.in two directories up)")
set(QS_TABLE_REFERENCE_SHA256 "34dedfb65b7cdbd52ba1c975a5c9018edf6171f7e02e5c1c8e8accb7d6434415")

add_library(qs_table_physics INTERFACE)
target_include_directories(qs_table_physics INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(qs_table_physics INTERFACE cxx_std_17)
set(QS_TABLE_WARNINGS "")
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  set(QS_TABLE_WARNINGS -Wall -Wextra -Wpedantic)
  if(QS_TABLE_SANITIZE)
    target_compile_options(qs_table_physics INTERFACE -fsanitize=address,undefined -fno-omit-frame-pointer
                                                      -fno-sanitize-recover=all)
    target_link_libraries(qs_table_physics INTERFACE -fsanitize=address,undefined)
  endif()
endif()

foreach(tool generate_qs_table compare_qs_tables qs_evaluate)
  add_executable(qs_table_${tool} src/${tool}.cpp)
  set_target_properties(qs_table_${tool} PROPERTIES OUTPUT_NAME ${tool} CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON
                                                     CXX_EXTENSIONS OFF)
  target_compile_options(qs_table_${tool} PRIVATE ${QS_TABLE_WARNINGS})
  target_link_libraries(qs_table_${tool} PRIVATE qs_table_physics)
endforeach()
add_executable(qs_table_tests tests/test_qs_table.cpp)
set_target_properties(qs_table_tests PROPERTIES OUTPUT_NAME test_qs_table CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON
                                                CXX_EXTENSIONS OFF)
target_compile_options(qs_table_tests PRIVATE ${QS_TABLE_WARNINGS})
target_link_libraries(qs_table_tests PRIVATE qs_table_physics)
add_executable(qs_table_validate tests/validate_independent.cpp)
set_target_properties(qs_table_validate PROPERTIES OUTPUT_NAME validate_independent CXX_STANDARD 17
                                                   CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
target_compile_options(qs_table_validate PRIVATE ${QS_TABLE_WARNINGS})
target_link_libraries(qs_table_validate PRIVATE qs_table_physics)

# ---- tests ---------------------------------------------------------------
set(GEN $<TARGET_FILE:qs_table_generate_qs_table>)
set(CMP $<TARGET_FILE:qs_table_compare_qs_tables>)
set(EVAL $<TARGET_FILE:qs_table_qs_evaluate>)
set(WORK ${CMAKE_CURRENT_BINARY_DIR}/test_output)
file(MAKE_DIRECTORY ${WORK})
# expect(NAME CODE [STDOUT file] COMMAND args...): run COMMAND, require exit CODE.
# expect(NAME CODE [STDOUT file] [MATCH regex] COMMAND args...)
function(qs_table_expect name code)
  cmake_parse_arguments(E "" "STDOUT;MATCH" "COMMAND" ${ARGN})
  string(REPLACE ";" "|" cmd "${E_COMMAND}")
  set(match_arg "")
  if(E_MATCH)
    set(match_arg "-DMATCH=${E_MATCH}")
  endif()
  add_test(NAME qs_table_${name}
           COMMAND ${CMAKE_COMMAND} -DEXPECT=${code} "-DCMD=${cmd}" -DSTDOUT=${E_STDOUT} ${match_arg}
                   -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/run_expect.cmake)
endfunction()

add_test(NAME qs_table_unit COMMAND qs_table_tests)

set(SMALL --set n_thickness=2 --set n_rapidity=3)
qs_table_expect(cli_unknown_option 2 COMMAND ${GEN} --bogus)
qs_table_expect(cli_n_thickness_junk 2 COMMAND ${GEN} --n-thickness 1junk)
qs_table_expect(cli_n_thickness_fraction 2 COMMAND ${GEN} --n-thickness 1.5)
qs_table_expect(cli_unknown_key 2 COMMAND ${GEN} --set no_such_key=1)
qs_table_expect(cli_bad_value 2 COMMAND ${GEN} --set A_g=two)
qs_table_expect(cli_unknown_preset 2 COMMAND ${GEN} --preset nope)
qs_table_expect(cli_invalid_combination 2 COMMAND ${GEN} --set q2_max=1)
qs_table_expect(cli_missing_config 2 COMMAND ${GEN} --config ${WORK}/does_not_exist.cfg)
qs_table_expect(cli_unwritable_directory 1 COMMAND ${GEN} ${SMALL} --output ${WORK}/no_such_dir/t.dat)
qs_table_expect(cli_root_outside_domain 1 MATCH "outside the evolution domain" COMMAND ${GEN} ${SMALL} --set thickness_min=10 --set q2_max=5)
qs_table_expect(cli_thickness_out_of_range 2 MATCH "thickness grid" COMMAND ${GEN} ${SMALL} --set thickness_min=1e12)
if(EXISTS /dev/full)
  qs_table_expect(cli_stdout_write_failure 1 STDOUT /dev/full COMMAND ${GEN} ${SMALL})
endif()
qs_table_expect(cli_alias_output_diagnostics 1 MATCH "different files"
  COMMAND ${GEN} ${SMALL} --force --output ${WORK}/alias.dat --diagnostics ${WORK}/./alias.dat)
qs_table_expect(cli_alias_params_diagnostics 1 MATCH "different files"
  COMMAND ${GEN} ${SMALL} --force --output ${WORK}/alias2.dat --diagnostics ${WORK}/./alias2.dat.params)
# On a case-insensitive file system (the macOS default) names that differ only
# in case are one file; the outputs must not replace each other. Registered
# only where the build directory is case-insensitive.
file(WRITE ${WORK}/CaseProbe "x")
if(EXISTS ${WORK}/caseprobe)
  qs_table_expect(cli_alias_case_insensitive 1 MATCH "same file|different files"
    COMMAND ${GEN} ${SMALL} --force --output ${WORK}/CaseAlias.dat --diagnostics ${WORK}/casealias.dat)
endif()
file(WRITE ${WORK}/cwd_params/.params "stray\n")
# Clean only the diagnostics output before each run, retaining the stray file.
file(GENERATE OUTPUT ${WORK}/stray_params_$<CONFIG>.cmake CONTENT
"file(REMOVE \"${WORK}/cwd_params/d.csv\")\nexecute_process(COMMAND \"${GEN}\" --set n_thickness=2 --set n_rapidity=3 --diagnostics d.csv WORKING_DIRECTORY \"${WORK}/cwd_params\" RESULT_VARIABLE rv)\nif(NOT rv STREQUAL \"0\")\n  message(FATAL_ERROR \"stdout diagnostics run failed: \${rv}\")\nendif()\n")
add_test(NAME qs_table_cli_stray_params_ignored
         COMMAND ${CMAKE_COMMAND} -P ${WORK}/stray_params_$<CONFIG>.cmake)
# no overwrite without --force: create, refuse, replace
qs_table_expect(cli_overwrite_create 0 COMMAND ${GEN} ${SMALL} --force --output ${WORK}/small.dat)
qs_table_expect(cli_overwrite_refused 1 COMMAND ${GEN} ${SMALL} --output ${WORK}/small.dat)
qs_table_expect(cli_overwrite_forced 0 COMMAND ${GEN} ${SMALL} --force --output ${WORK}/small.dat)
set_tests_properties(qs_table_cli_overwrite_create PROPERTIES FIXTURES_SETUP qs_table_small)
set_tests_properties(qs_table_cli_overwrite_refused PROPERTIES FIXTURES_REQUIRED qs_table_small)
set_tests_properties(qs_table_cli_overwrite_forced PROPERTIES DEPENDS qs_table_cli_overwrite_refused
                                                              FIXTURES_REQUIRED qs_table_small)
# the parameter file reproduces the table it describes
qs_table_expect(params_write 0 COMMAND ${GEN} --preset rezaeian2013 ${SMALL} --force --output ${WORK}/r.dat)
qs_table_expect(params_replay 0 COMMAND ${GEN} --config ${WORK}/r.dat.params --force --no-params-file
                                        --output ${WORK}/r_replay.dat)
add_test(NAME qs_table_params_identical COMMAND ${CMAKE_COMMAND} -E compare_files ${WORK}/r.dat ${WORK}/r_replay.dat)
set_tests_properties(qs_table_params_write PROPERTIES FIXTURES_SETUP qs_table_params)
set_tests_properties(qs_table_params_replay PROPERTIES FIXTURES_REQUIRED qs_table_params FIXTURES_SETUP qs_table_replay)
set_tests_properties(qs_table_params_identical PROPERTIES FIXTURES_REQUIRED "qs_table_params;qs_table_replay")
# limits checked before any allocation; no integer overflow
qs_table_expect(cli_absurd_n_colors 2 MATCH "n_colors must be in" COMMAND ${GEN} --set n_colors=1000000000 --print-params)
qs_table_expect(cli_huge_grid 2 MATCH "10\\^7 entries" COMMAND ${GEN} --set n_thickness=100000 --set n_rapidity=100000)
qs_table_expect(cli_x_too_small 2 MATCH "1e-14" COMMAND ${GEN} --set n_rapidity=200)
# an existing directory entry is never replaced without --force, even a dangling symlink
add_test(NAME qs_table_symlink_setup COMMAND ${CMAKE_COMMAND} -E create_symlink ${WORK}/no/such/file ${WORK}/dangling.dat)
set_tests_properties(qs_table_symlink_setup PROPERTIES FIXTURES_SETUP qs_table_symlink)
qs_table_expect(cli_dangling_symlink_refused 1 MATCH "refusing" COMMAND ${GEN} ${SMALL} --output ${WORK}/dangling.dat)
add_test(NAME qs_table_symlink_kept COMMAND ${CMAKE_COMMAND} -DPATH=${WORK}/dangling.dat
                                            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/assert_symlink.cmake)
set_tests_properties(qs_table_cli_dangling_symlink_refused PROPERTIES FIXTURES_REQUIRED qs_table_symlink)
set_tests_properties(qs_table_symlink_kept PROPERTIES FIXTURES_REQUIRED qs_table_symlink
                                                       DEPENDS qs_table_cli_dangling_symlink_refused)
qs_table_expect(cli_directory_refused 1 MATCH "is a directory" COMMAND ${GEN} ${SMALL} --force --output ${WORK})
# the parameter file names the preset and the active coupling; --preset resets earlier settings
qs_table_expect(params_record_preset 0 MATCH "preset rezaeian2013.*alpha_s_at_mz is inactive"
                COMMAND ${GEN} --preset rezaeian2013 --print-params)
qs_table_expect(preset_resets_earlier 0 MATCH "A_g 2.308" COMMAND ${GEN} --set A_g=3 --preset ipglasma --print-params)
# M_Z is always used (anchor, or where the effective alpha_s(M_Z) is reported)
qs_table_expect(cli_mz_zero 2 MATCH "mz must be > 0" COMMAND ${GEN} --preset rezaeian2013 --set mz=0 --print-params)
qs_table_expect(cli_mz_below_lambda 2 MATCH "mz must be above lambda_qcd"
                COMMAND ${GEN} --preset rezaeian2013 --set mz=0.1 --print-params)
# replaying a FILE.params names the file and the preset it records, not the defaults
qs_table_expect(params_replay_provenance 0 MATCH "configuration loaded from .*records: preset rezaeian2013"
                COMMAND ${GEN} --config ${WORK}/r.dat.params --print-params)
set_tests_properties(qs_table_params_replay_provenance PROPERTIES FIXTURES_REQUIRED qs_table_params)
# a failed forced replacement keeps the previous table and its parameters
find_program(QS_TABLE_BASH bash)
if(QS_TABLE_BASH AND UNIX)
  add_test(NAME qs_table_pair_rollback
           COMMAND ${CMAKE_COMMAND} -DGEN=${GEN} -DBASH=${QS_TABLE_BASH} -DDIR=${WORK}/pair
                   -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_pair_rollback.cmake)
endif()
qs_table_expect(evaluate_xg 0 COMMAND ${EVAL} xg 1e-3 10)
# independent audit 2026-11-25, N01/N02: numerical controls outside the
# validated ranges are rejected (the audit's counterexamples)
qs_table_expect(evaluate_coarse_segments_rejected 2 MATCH "segment_scale must be in"
                COMMAND ${EVAL} --set segment_scale=100 xg 1e-3 10)
qs_table_expect(evaluate_low_order_rejected 2 MATCH "quadrature_order must be one of"
                COMMAND ${EVAL} --set quadrature_order=4 xg 1e-14 1e8)
qs_table_expect(evaluate_huge_q2max_rejected 2 MATCH "q2_max must be <= 1e10"
                COMMAND ${EVAL} --set q2_max=1e18 xg 1e-14 1.51)
# independent audit 2026-11-25, N03: mu0^2 above the 20 GeV^2 reference scale
qs_table_expect(evaluate_mu0_above_20 0 MATCH "^3\\.99297818904" COMMAND ${EVAL} --set mu0_squared=30 xg 1e-3 40)
# independent audit 2026-11-25, R01: a reversed radius bracket is rejected by
# both tools before any root is searched
qs_table_expect(cli_reversed_radius_rejected 2 MATCH "r_max must be above r_min" COMMAND ${GEN} --set r_max=1e-5 --print-params)
qs_table_expect(evaluate_reversed_radius_rejected 2 MATCH "r_max must be above r_min"
                COMMAND ${EVAL} --set r_max=1e-5 qs 1e8 2.302585092994046)
qs_table_expect(evaluate_usage 2 COMMAND ${EVAL} xg 1e-3)
qs_table_expect(compare_usage 2 COMMAND ${CMP} only_one_file)
# independent audit 2026-11-25, R03: the comparator never overwrites its inputs
if(UNIX)
  add_test(NAME qs_table_compare_inputs_protected
           COMMAND ${CMAKE_COMMAND} -DCMP=${CMP} -DDIR=${WORK}/compare_inputs
                   -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_comparator_inputs.cmake)
endif()

# Independent reference values (tests/data, independent audit 2026-11-25),
# one category per test:
#  1. gluon evolution and inverse Mellin transform (xg corpus, conventions,
#     corners of the validated numerical ranges);
#  2. saturation-root determination (full default grid);
#  3. agreement with the historical table: qs_table_regression_compare below;
#  4. sensitivity to the physics prescription (not an accuracy test).
set(DATA ${CMAKE_CURRENT_SOURCE_DIR}/tests/data)
set(VAL $<TARGET_FILE:qs_table_validate>)
add_test(NAME qs_table_independent_xg_corpus COMMAND ${VAL} xg-corpus ${DATA}/independent_xg_dehoog_2026-11-25.txt)
add_test(NAME qs_table_independent_xg_conventions
         COMMAND ${VAL} xg-conventions ${DATA}/independent_xg_conventions_2026-11-25.txt)
add_test(NAME qs_table_numerical_corners COMMAND ${VAL} corners ${DATA}/independent_xg_dehoog_2026-11-25.txt)
add_test(NAME qs_table_independent_roots_corpus COMMAND ${VAL} roots ${DATA}/independent_qs2_roots_2026-11-25.txt)
add_test(NAME qs_table_sensitivity_rezaeian2013 COMMAND ${VAL} sensitivity)
# full-precision diagnostics (C1)
add_test(NAME qs_table_diagnostics_generate
         COMMAND ${GEN} --force --no-params-file --diagnostics ${WORK}/diag.csv --output ${WORK}/diag_table.dat)
set_tests_properties(qs_table_diagnostics_generate PROPERTIES FIXTURES_SETUP qs_table_diag)
add_test(NAME qs_table_diagnostics_check COMMAND ${VAL} check-diagnostics ${WORK}/diag.csv 10560)
set_tests_properties(qs_table_diagnostics_check PROPERTIES FIXTURES_REQUIRED qs_table_diag)
file(WRITE ${WORK}/empty_diag.csv "y,T,x,qs2_stored,qs2_fundamental,r_s,mu2,unused\n")
qs_table_expect(diagnostics_empty 1 MATCH "no diagnostics rows"
  COMMAND ${VAL} check-diagnostics ${WORK}/empty_diag.csv)
qs_table_expect(diagnostics_wrong_count 1 MATCH "unexpected diagnostics row count"
  COMMAND ${VAL} check-diagnostics ${WORK}/diag.csv 10559)
set_tests_properties(qs_table_diagnostics_wrong_count PROPERTIES FIXTURES_REQUIRED qs_table_diag)
qs_table_expect(evaluate_diagnostics 0 MATCH "initial_condition_error" COMMAND ${EVAL} --diagnostics qs 1 5)

# full regression: every entry against the distributed table
if(NOT QS_TABLE_REFERENCE AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../../qs2Adj_vs_Tp_vs_Y_240.in)
  get_filename_component(QS_TABLE_REFERENCE ${CMAKE_CURRENT_SOURCE_DIR}/../../qs2Adj_vs_Tp_vs_Y_240.in ABSOLUTE)
endif()
if(QS_TABLE_REFERENCE AND EXISTS ${QS_TABLE_REFERENCE})
  message(STATUS "qs_table: full regression against ${QS_TABLE_REFERENCE}")
  add_test(NAME qs_table_reference_sha256
           COMMAND ${CMAKE_COMMAND} -DFILE=${QS_TABLE_REFERENCE} -DSHA256=${QS_TABLE_REFERENCE_SHA256}
                   -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/check_sha256.cmake)
  add_test(NAME qs_table_regression_generate
           COMMAND ${GEN} --force --no-params-file --output ${WORK}/qs2_regression_240.dat)
  set_tests_properties(qs_table_regression_generate PROPERTIES FIXTURES_SETUP qs_table_full)
  add_test(NAME qs_table_regression_compare
           COMMAND ${CMP} ${QS_TABLE_REFERENCE} ${WORK}/qs2_regression_240.dat --max-rel 6e-4 --median-rel 1e-4
                   --csv ${WORK}/qs2_regression_240.csv --force-csv)
  set_tests_properties(qs_table_regression_compare PROPERTIES FIXTURES_REQUIRED qs_table_full)
elseif(QS_TABLE_REQUIRE_REFERENCE)
  message(FATAL_ERROR "qs_table: no reference table; set -DQS_TABLE_REFERENCE=/path/to/qs2Adj_vs_Tp_vs_Y_240.in")
else()
  message(WARNING "qs_table: no reference table found; the full regression test will be reported as SKIPPED. "
                  "Set -DQS_TABLE_REFERENCE=/path/to/qs2Adj_vs_Tp_vs_Y_240.in")
  add_test(NAME qs_table_regression_SKIPPED_no_reference
           COMMAND ${CMAKE_COMMAND} -E echo "no reference table: set -DQS_TABLE_REFERENCE")
  set_tests_properties(qs_table_regression_SKIPPED_no_reference PROPERTIES SKIP_REGULAR_EXPRESSION "no reference table")
endif()
