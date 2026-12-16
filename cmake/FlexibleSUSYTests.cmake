#  ====================================================================
#  This file is part of FlexibleSUSY.
#
#  FlexibleSUSY is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published
#  by the Free Software Foundation, either version 3 of the License,
#  or (at your option) any later version.
#
#  FlexibleSUSY is distributed in the hope that it will be useful, but
#  WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
#  General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with FlexibleSUSY.  If not, see
#  <http://www.gnu.org/licenses/>.
#  ====================================================================

# fs_test(): registers one test of test/tests.cmake with CTest.
#
# The tests run in the build directory, which mirrors the layout of the
# make build (models/<M>/run_<M>.x, test/test_<name>.x, test/data, utils,
# model_files), so that the shell tests find the executables and inputs
# relative to their own location, as they do in the make build.  Their
# outputs are written to <build>/test.
#
# CTest names are the file names of the make build: test_<name>.x for
# compiled tests, test_<name>.sh and test_<name>.m for shell and
# Mathematica tests.

# tests that test the make build itself or need parts of it that the
# CMake build doesn't have (flexiblesusy-config --compile-cmd, depgen)
set(FS_TEST_MAKE_ONLY
  test_depgen.sh               # depgen is the make build's dependency generator
  test_space_dir.sh            # builds a Makefile with config/*.mk
  test_standalone.sh           # builds examples/ with make
  test_flexiblesusy-config.sh  # --compile-cmd, --libs, ...
  test_Mh_uncertainties.sh     # flexiblesusy-config --math-cmd + LibraryLink
)

# tests that need parts of the CMake build that don't exist yet
set(FS_TEST_NOT_YET
  test_pv_crosschecks.sh       # test_pv_{fflite,looptools,softsusy}.x (fflite)
)

# value of a FEATURES entry of fs_test()
function(_fs_test_feature feature result_var)
  set(enabled OFF)
  if(feature STREQUAL "META")
    set(enabled ${FLEXIBLESUSY_ENABLE_META})
  elseif(feature STREQUAL "COLLIER" OR feature STREQUAL "LOOPTOOLS"
         OR feature STREQUAL "SQLITE" OR feature STREQUAL "THREADS")
    set(enabled ${FLEXIBLESUSY_ENABLE_${feature}})
  elseif(feature STREQUAL "FEYNARTS" OR feature STREQUAL "FORMCALC")
    if(FLEXIBLESUSY_ENABLE_META AND FLEXIBLESUSY_MATHEMATICA_${feature}_VERSION)
      set(enabled ON)
    endif()
  elseif(feature STREQUAL "SHARED_LIBS")
    set(enabled ${BUILD_SHARED_LIBS})
  elseif(DEFINED FLEXIBLESUSY_ENABLE_${feature})
    # FFLITE, LIBRARYLINK, GM2CALC, HIGGSTOOLS, LILITH, HIMALAYA, TSIL
    set(enabled ${FLEXIBLESUSY_ENABLE_${feature}})
  endif()
  set(${result_var} ${enabled} PARENT_SCOPE)
endfunction()

# Whether the conditions of a test hold; sets <result_var> to "" if they
# do, otherwise to the reason.
function(_fs_test_conditions result_var)
  cmake_parse_arguments(PARSE_ARGV 1 ARG "NOT_APPLE" "LOOP_LIBRARY"
    "MODELS;DECAYS;FEATURES;SOLVERS")
  get_property(built GLOBAL PROPERTY FLEXIBLESUSY_BUILT_MODELS)
  set(reason "")
  foreach(model IN LISTS ARG_MODELS)
    if(NOT model IN_LIST built)
      set(reason "model ${model}")
    endif()
  endforeach()
  foreach(model IN LISTS ARG_DECAYS)
    get_property(decays GLOBAL PROPERTY FLEXIBLESUSY_${model}_HAS_DECAYS)
    if(NOT decays)
      set(reason "decays of ${model}")
    endif()
  endforeach()
  foreach(feature IN LISTS ARG_FEATURES)
    _fs_test_feature(${feature} enabled)
    if(NOT enabled)
      set(reason "${feature}")
    endif()
  endforeach()
  foreach(solver IN LISTS ARG_SOLVERS)
    if(NOT solver IN_LIST FLEXIBLESUSY_SOLVERS)
      set(reason "solver ${solver}")
    endif()
  endforeach()
  if(DEFINED ARG_LOOP_LIBRARY
     AND NOT "${FLEXIBLESUSY_TEST_LOOP_LIBRARY}" STREQUAL "${ARG_LOOP_LIBRARY}")
    set(reason "FLEXIBLESUSY_TEST_LOOP_LIBRARY=${ARG_LOOP_LIBRARY}")
  endif()
  if(ARG_NOT_APPLE AND APPLE)
    set(reason "macOS")
  endif()
  set(${result_var} "${reason}" PARENT_SCOPE)
endfunction()

# source file of a compiled test; some are created from templates
function(_fs_test_source name models result_var)
  set(src "${FLEXIBLESUSY_SOURCE_DIR}/test/${name}.cpp")
  set(gen "${CMAKE_CURRENT_BINARY_DIR}/src/${name}.cpp")
  if(name MATCHES "^test_looplibrary_(softsusy|collier|looptools|fflite)$")
    configure_file("${FLEXIBLESUSY_SOURCE_DIR}/test/test_looplibrary.cpp.in"
      "${gen}" COPYONLY)
    set(src "${gen}")
  elseif(name MATCHES "^test_(.+)_uv_finiteness$")
    set(model "${CMAKE_MATCH_1}")
    set(tmpl "${FLEXIBLESUSY_SOURCE_DIR}/test/test_uv_finiteness.cpp.in")
    file(READ "${tmpl}" text)
    string(REPLACE "@ModelName@" "${model}" text "${text}")
    file(CONFIGURE OUTPUT "${gen}" CONTENT "${text}" @ONLY)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${tmpl}")
    set(src "${gen}")
  elseif(EXISTS "${FLEXIBLESUSY_SOURCE_DIR}/test/${name}.meta")
    _fs_test_meta_source(${name} "${models}" src)
  endif()
  set(${result_var} "${src}" PARENT_SCOPE)
endfunction()

# Directory in which the Mathematica scripts test/<name>.meta create
# their test sources: it has the layout of the FlexibleSUSY root they
# expect (meta/, templates/, config/, sarah/, utils/, Output/ = this
# build's SARAH output, models/<M>/FlexibleSUSY.m = this build's model
# file, models/<M>/cxx_qft = the generated code), and they write
# test/<name>.cpp in it.
function(_fs_test_meta_root result_var)
  set(root "${CMAKE_BINARY_DIR}/codegen/test-root")
  set(src "${FLEXIBLESUSY_SOURCE_DIR}")
  file(MAKE_DIRECTORY "${root}/test" "${root}/models")
  foreach(dir IN ITEMS meta templates config sarah utils)
    if(NOT EXISTS "${root}/${dir}")
      file(CREATE_LINK "${src}/${dir}" "${root}/${dir}" SYMBOLIC)
    endif()
  endforeach()
  if(NOT EXISTS "${root}/Output")
    file(MAKE_DIRECTORY "${FLEXIBLESUSY_SARAH_OUTPUT_DIR}")
    file(CREATE_LINK "${FLEXIBLESUSY_SARAH_OUTPUT_DIR}" "${root}/Output" SYMBOLIC)
  endif()
  file(GLOB inputs "${src}/test/*.meta" "${src}/test/*.in")
  foreach(input IN LISTS inputs)
    get_filename_component(name "${input}" NAME)
    if(NOT EXISTS "${root}/test/${name}")
      file(CREATE_LINK "${input}" "${root}/test/${name}" SYMBOLIC)
    endif()
  endforeach()
  set(${result_var} "${root}" PARENT_SCOPE)
endfunction()

# test_<name>.cpp created by Mathematica from test/<name>.meta for the
# generated code of <models>: target generate-tests (part of generate),
# as the code generation is never started by a normal build.  Sets
# <result_var> to the source if it exists, otherwise to "".
function(_fs_test_meta_source name models result_var)
  set(${result_var} "" PARENT_SCOPE)
  if(NOT FLEXIBLESUSY_ENABLE_META)
    return()
  endif()
  _fs_test_meta_root(root)
  set(deps "${FLEXIBLESUSY_SOURCE_DIR}/test/${name}.meta" ${FS_CODEGEN_COMMON_DEPENDS})
  file(GLOB templates "${FLEXIBLESUSY_SOURCE_DIR}/test/${name}*.in")
  list(APPEND deps ${templates})
  foreach(model IN LISTS models)
    file(MAKE_DIRECTORY "${root}/models/${model}")
    foreach(pair IN ITEMS "FlexibleSUSY.m|${CMAKE_BINARY_DIR}/codegen/${model}/FlexibleSUSY.m"
                          "cxx_qft|${CMAKE_BINARY_DIR}/generated/models/${model}/cxx_qft")
      string(REPLACE "|" ";" pair "${pair}")
      list(GET pair 0 link)
      list(GET pair 1 target)
      if(NOT EXISTS "${root}/models/${model}/${link}")
        file(CREATE_LINK "${target}" "${root}/models/${model}/${link}" SYMBOLIC)
      endif()
    endforeach()
    list(APPEND deps "${CMAKE_BINARY_DIR}/codegen/${model}/generated.stamp")
  endforeach()

  set(output "${root}/test/${name}.cpp")
  set(log "${root}/test/${name}.meta.log")
  set(trigger "${CMAKE_BINARY_DIR}/codegen/tests.trigger")
  if(NOT EXISTS "${trigger}")
    file(TOUCH "${trigger}")
  endif()
  set_property(DIRECTORY "${CMAKE_SOURCE_DIR}" APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${trigger}")
  add_custom_command(
    OUTPUT "${output}"
    COMMAND "${CMAKE_COMMAND}" -E rm -f "${output}"
    COMMAND sh "${FLEXIBLESUSY_SOURCE_DIR}/config/run_mathematica.sh" "--log=${log}"
            "${FLEXIBLESUSY_MATHEMATICA_KERNEL}" "test/${name}.meta"
    COMMAND "${CMAKE_COMMAND}" -DOUTPUT=${output} -DLOG=${log}
            -P "${FLEXIBLESUSY_SOURCE_DIR}/cmake/check_meta_source.cmake"
    COMMAND "${CMAKE_COMMAND}" -E touch "${trigger}"
    DEPENDS ${deps}
    WORKING_DIRECTORY "${root}"
    COMMENT "Creating test/${name}.cpp (Mathematica)"
    JOB_POOL fs_codegen
    VERBATIM)
  if(NOT TARGET generate-tests)
    add_custom_target(generate-tests)
    add_dependencies(generate generate-tests)
  endif()
  add_custom_target(generate-${name} DEPENDS "${output}")
  add_dependencies(generate-tests generate-${name})
  if(EXISTS "${output}")
    set(${result_var} "${output}" PARENT_SCOPE)
  endif()
endfunction()

# fs_test(<file> [MODELS ...] [DECAYS ...] [FEATURES ...] [SOLVERS ...]
#         [LOOP_LIBRARY <n>] [NOT_APPLE] [LIBRARIES <model> ...]
#         [DEFINITIONS ...])
#
# <file> is test_<name>.cpp, .sh or .m in test/.  The test is added if
# the models are built (with decays for DECAYS), the features enabled,
# the solvers built, FLEXIBLESUSY_TEST_LOOP_LIBRARY equals <n> and, with
# NOT_APPLE, the system isn't macOS.  A test registered several times
# (under different conditions, as in test/module.mk) is added once.
function(fs_test file)
  cmake_parse_arguments(PARSE_ARGV 1 ARG "NOT_APPLE" "LOOP_LIBRARY"
    "MODELS;DECAYS;FEATURES;SOLVERS;LIBRARIES;DEFINITIONS")
  get_filename_component(name "${file}" NAME_WE)
  get_filename_component(ext "${file}" LAST_EXT)
  if(ext STREQUAL ".cpp")
    set(test_name "${name}.x")
  else()
    set(test_name "${file}")
  endif()

  get_property(added GLOBAL PROPERTY FLEXIBLESUSY_TESTS)
  if(test_name IN_LIST added)
    return()
  endif()
  set(cond_args MODELS ${ARG_MODELS} DECAYS ${ARG_DECAYS} FEATURES ${ARG_FEATURES}
    SOLVERS ${ARG_SOLVERS})
  if(DEFINED ARG_LOOP_LIBRARY)
    list(APPEND cond_args LOOP_LIBRARY ${ARG_LOOP_LIBRARY})
  endif()
  if(ARG_NOT_APPLE)
    list(APPEND cond_args NOT_APPLE)
  endif()
  _fs_test_conditions(reason ${cond_args})
  if(test_name IN_LIST FS_TEST_MAKE_ONLY OR file IN_LIST FS_TEST_MAKE_ONLY)
    set(reason "make build only")
  elseif(file IN_LIST FS_TEST_NOT_YET)
    set(reason "not yet in the CMake build")
  endif()
  if(NOT reason STREQUAL "")
    set_property(GLOBAL APPEND PROPERTY FLEXIBLESUSY_SKIPPED_TESTS "${test_name} (${reason})")
    return()
  endif()

  set(env "")
  if(DEFINED ARG_LOOP_LIBRARY)
    list(APPEND env "FLEXIBLESUSY_LOOP_LIBRARY=${ARG_LOOP_LIBRARY}")
  endif()

  if(ext STREQUAL ".cpp")
    foreach(model IN LISTS ARG_LIBRARIES)
      if(NOT TARGET ${model})
        set_property(GLOBAL APPEND PROPERTY FLEXIBLESUSY_SKIPPED_TESTS
          "${test_name} (links model ${model})")
        return()
      endif()
    endforeach()
    _fs_test_source(${name} "${ARG_MODELS}" src)
    if(src STREQUAL "")
      set_property(GLOBAL APPEND PROPERTY FLEXIBLESUSY_SKIPPED_TESTS
        "${test_name} (source created by Mathematica: build the target generate-tests)")
      return()
    endif()
    add_executable(${name} "${src}")
    set_target_properties(${name} PROPERTIES
      SUFFIX ".x"
      RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/test")
    target_link_libraries(${name} PRIVATE ${ARG_LIBRARIES} fs_test_common)
    target_compile_definitions(${name} PRIVATE ${ARG_DEFINITIONS})
    add_test(NAME ${test_name}
      COMMAND ${name} --log_level=test_suite
      WORKING_DIRECTORY "${CMAKE_BINARY_DIR}")
    list(APPEND env "BOOST_TEST_CATCH_SYSTEM_ERRORS=no")
    set(label "compiled")
  elseif(ext STREQUAL ".sh")
    add_test(NAME ${test_name}
      COMMAND "${CMAKE_BINARY_DIR}/test/${file}"
      WORKING_DIRECTORY "${CMAKE_BINARY_DIR}")
    if(FLEXIBLESUSY_MATHEMATICA_KERNEL)
      list(APPEND env "MATH_CMD=${FLEXIBLESUSY_MATHEMATICA_KERNEL}")
    endif()
    set(label "shell")
  elseif(ext STREQUAL ".m")
    if(NOT FLEXIBLESUSY_ENABLE_META)
      set_property(GLOBAL APPEND PROPERTY FLEXIBLESUSY_SKIPPED_TESTS "${test_name} (META)")
      return()
    endif()
    add_test(NAME ${test_name}
      COMMAND "${CMAKE_COMMAND}"
              -DKERNEL=${FLEXIBLESUSY_MATHEMATICA_KERNEL}
              -DTEST=test/${file}
              -P "${FLEXIBLESUSY_SOURCE_DIR}/cmake/run_meta_test.cmake"
      WORKING_DIRECTORY "${FLEXIBLESUSY_SOURCE_DIR}")
    # one Mathematica test at a time (licence)
    set_tests_properties(${test_name} PROPERTIES RESOURCE_LOCK mathematica)
    set(label "meta")
  else()
    message(FATAL_ERROR "fs_test: unknown kind of test: ${file}")
  endif()
  set_tests_properties(${test_name} PROPERTIES LABELS "${label}")
  if(env)
    set_tests_properties(${test_name} PROPERTIES ENVIRONMENT "${env}")
  endif()
  set_property(GLOBAL APPEND PROPERTY FLEXIBLESUSY_TESTS ${test_name})
endfunction()

# Symbolic links that give the build directory the layout of the make
# build: <build>/test/<input> for the inputs of test/ (files tracked by
# git, or matching the patterns of inputs without git), and <build>/utils,
# model_files, meta, src and the scripts configure, createmodel and
# createaddon (whose options test_shell_completions.sh reads).
function(fs_test_mirror_layout)
  set(srcdir "${FLEXIBLESUSY_SOURCE_DIR}")
  set(bindir "${CMAKE_BINARY_DIR}")
  set(files "")
  find_package(Git QUIET)
  if(GIT_FOUND AND EXISTS "${srcdir}/.git")
    execute_process(COMMAND "${GIT_EXECUTABLE}" ls-files -- test
      WORKING_DIRECTORY "${srcdir}" OUTPUT_VARIABLE out RESULT_VARIABLE res
      OUTPUT_STRIP_TRAILING_WHITESPACE)
    if(res EQUAL 0)
      string(REPLACE "\n" ";" files "${out}")
    endif()
  endif()
  if(NOT files)
    file(GLOB files RELATIVE "${srcdir}"
      "${srcdir}/test/*.sh" "${srcdir}/test/*.m" "${srcdir}/test/*.meta"
      "${srcdir}/test/*.in" "${srcdir}/test/*.dat" "${srcdir}/test/*.gpl"
      "${srcdir}/test/*.bc" "${srcdir}/test/*.xsl"
      "${srcdir}/test/test_*.in.spc" "${srcdir}/test/test_*_no_ewsb.spc")
    list(APPEND files test/data/x test/model_files/x)
  endif()
  set(entries "")
  foreach(f IN LISTS files)
    # top-level entry of test/
    string(REGEX REPLACE "^test/([^/]+).*" "\\1" entry "${f}")
    if(entry MATCHES "\\.(cpp|hpp|h|mk)$" OR entry MATCHES "^(cmake|SOFTSUSY|CMakeLists.txt|\\.gitignore)$")
      continue()
    endif()
    list(APPEND entries "${entry}")
  endforeach()
  list(REMOVE_DUPLICATES entries)
  file(MAKE_DIRECTORY "${bindir}/test")
  foreach(entry IN LISTS entries)
    if(EXISTS "${srcdir}/test/${entry}" AND NOT EXISTS "${bindir}/test/${entry}")
      file(CREATE_LINK "${srcdir}/test/${entry}" "${bindir}/test/${entry}" SYMBOLIC)
    endif()
  endforeach()
  foreach(dir IN ITEMS utils model_files meta src configure createmodel createaddon)
    if(NOT EXISTS "${bindir}/${dir}")
      file(CREATE_LINK "${srcdir}/${dir}" "${bindir}/${dir}" SYMBOLIC)
    endif()
  endforeach()
endfunction()

# <build>/flexiblesusy-config for the shell tests: answers the queries
# --with-<model>, --enable-<feature>, --models, --solvers, --math-cmd and
# --cxx of the make build's script.
function(fs_test_write_config_script)
  get_property(models GLOBAL PROPERTY FLEXIBLESUSY_BUILT_MODELS)
  set(cases "")
  foreach(model IN LISTS models)
    string(APPEND cases "        --with-${model}) out=\"$out yes\" ;;\n")
  endforeach()
  foreach(feature IN ITEMS COLLIER LOOPTOOLS FFLITE GM2CALC HIGGSTOOLS HIMALAYA
                           LILITH TSIL LIBRARYLINK SQLITE THREADS META)
    _fs_test_feature(${feature} enabled)
    string(TOLOWER "${feature}" lower)
    if(enabled)
      set(value yes)
    else()
      set(value no)
    endif()
    string(APPEND cases "        --enable-${lower}) out=\"$out ${value}\" ;;\n")
  endforeach()
  string(REPLACE ";" " " models_str "${models}")
  string(REPLACE ";" " " solvers_str "${FLEXIBLESUSY_SOLVERS}")
  file(CONFIGURE OUTPUT "${CMAKE_BINARY_DIR}/flexiblesusy-config" CONTENT [==[
#!/bin/sh
# Written by CMake for the tests: a subset of the make build's
# flexiblesusy-config.  Use find_package(FlexibleSUSY) to build against
# FlexibleSUSY with CMake.
out=""
for arg in "$@"; do
    case "$arg" in
@cases@        --with-*) out="$out no" ;;
        --enable-*) out="$out no" ;;
        --models) out="$out @models_str@" ;;
        --solvers) out="$out @solvers_str@" ;;
        --math-cmd) out="$out @FLEXIBLESUSY_MATHEMATICA_KERNEL@" ;;
        --cxx) out="$out @CMAKE_CXX_COMPILER@" ;;
        *) echo "flexiblesusy-config (CMake build): unsupported option $arg" >&2; exit 1 ;;
    esac
done
echo $out
]==] @ONLY)
  file(CHMOD "${CMAKE_BINARY_DIR}/flexiblesusy-config"
    PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE
                WORLD_READ WORLD_EXECUTE)
endfunction()
