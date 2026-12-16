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


# Code generation: runs FlexibleSUSY's meta code (Mathematica + SARAH)
# for the models in FLEXIBLESUSY_MODELS, into the build directory
# (<build>/generated/models/<model>), so that several build directories
# with different settings can use the same checkout.
#
# The code generation is an explicit step: a normal build never starts
# Mathematica.
#
#   cmake --build <build> --target generate          # all models
#   cmake --build <build> --target generate-<model> # one model
#   cmake --build <build>                           # configures again, compiles
#
# The input of a model is models/<model>/FlexibleSUSY.m (created by
# ./createmodel, which CMake runs when the directory is missing).

# Number of code generations that may run at once (Ninja job pool).
# Each one takes a main kernel licence, and models that use the same
# SARAH model must not be generated at the same time when they share
# the SARAH output directory.
set(FLEXIBLESUSY_CODEGEN_JOBS 1 CACHE STRING
  "Code generations that may run at once (Ninja)")
set_property(GLOBAL APPEND PROPERTY JOB_POOLS fs_codegen=${FLEXIBLESUSY_CODEGEN_JOBS})
# Ninja shows a command's output only when it has finished, except in
# its console pool (USES_TERMINAL), which runs one command at a time:
# with one code generation at a time it runs there, so that the kernel's
# output appears while it runs, as with make.  With more, the outputs
# come at the end of each generation.
if(FLEXIBLESUSY_CODEGEN_JOBS EQUAL 1)
  set(_fs_codegen_pool USES_TERMINAL)
else()
  set(_fs_codegen_pool JOB_POOL fs_codegen)
endif()

# SARAH's cache of the model calculations (Output/ with make)
set(FLEXIBLESUSY_SARAH_OUTPUT_DIR "${CMAKE_BINARY_DIR}/sarah-output" CACHE PATH
  "SARAH's output directory (its cache); share it between build directories only if they never generate code at the same time")

set(_fs_run_math "${FLEXIBLESUSY_SOURCE_DIR}/config/run_mathematica.sh")

# _fs_run_kernel(<name> <code> <result-var>)
#
# Runs <code> in a Mathematica kernel (with config/run_mathematica.sh,
# which waits for a free licence).  <code> writes its result with
# Export[$fsResultFile, ..., "String"]; <result-var> gets the result,
# or is empty when the kernel failed.
function(_fs_run_kernel name code result_var)
  set(dir "${CMAKE_BINARY_DIR}/CMakeFiles/fs_mathematica")
  set(result_file "${dir}/${name}.result")
  file(REMOVE "${result_file}")
  file(WRITE "${dir}/${name}.m" "$fsResultFile = \"${result_file}\";\n${code}\nQuit[0];\n")
  execute_process(
    COMMAND sh "${_fs_run_math}" --log=${dir}/${name}.log
            "${FLEXIBLESUSY_MATHEMATICA_KERNEL}" "${dir}/${name}.m"
    RESULT_VARIABLE status)
  set(result "")
  if(status EQUAL 0 AND EXISTS "${result_file}")
    file(READ "${result_file}" result)
    string(STRIP "${result}" result)
  endif()
  set(${result_var} "${result}" PARENT_SCOPE)
endfunction()

# Asks the kernel once for SARAH's directory and version, the
# Mathematica version and whether FeynArts and FormCalc are available
# (cached; delete the cache entry FLEXIBLESUSY_MATHEMATICA_SARAH_DIR to
# ask again).
function(_fs_query_mathematica)
  if(DEFINED CACHE{FLEXIBLESUSY_MATHEMATICA_SARAH_DIR})
    return()
  endif()
  message(STATUS "Asking Mathematica for SARAH, FeynArts and FormCalc")
  _fs_run_kernel(sarah [=[
If[Needs["SARAH`"] === $Failed || !StringQ[$sarahDir] || !ValueQ[SA`Version], Quit[1]];
Export[$fsResultFile, StringRiffle[{$sarahDir, SA`Version, ToString[$VersionNumber]}, "\n"], "String"];
]=] sarah)
  if(sarah STREQUAL "")
    message(FATAL_ERROR "SARAH can't be loaded with ${FLEXIBLESUSY_MATHEMATICA_KERNEL} "
      "(log: ${CMAKE_BINARY_DIR}/CMakeFiles/fs_mathematica/sarah.log). "
      "Install SARAH, or configure with -DFLEXIBLESUSY_ENABLE_META=OFF.")
  endif()
  string(REPLACE "\n" ";" sarah "${sarah}")
  list(GET sarah 0 sarah_dir)
  list(GET sarah 1 sarah_version)
  list(GET sarah 2 math_version)
  foreach(pkg IN ITEMS FeynArts FormCalc)
    _fs_run_kernel(${pkg} "
Needs[\"${pkg}`\"];
If[!MemberQ[$Packages, \"${pkg}`\"], Quit[1]];
Export[$fsResultFile, If[Head[${pkg}`$${pkg}] === List, StringRiffle[ToString /@ ${pkg}`$${pkg}, \".\"], ToString[${pkg}`$${pkg}]], \"String\"];
" ${pkg}_version)
    if(NOT ${pkg}_version STREQUAL "")
      message(STATUS "  ${pkg} ${${pkg}_version}")
    else()
      message(STATUS "  ${pkg} not found: the NPointFunctions observables (BrLTo3L, LToLConversion, ...) are left out")
    endif()
  endforeach()
  set(FLEXIBLESUSY_MATHEMATICA_SARAH_DIR "${sarah_dir}" CACHE INTERNAL "")
  set(FLEXIBLESUSY_MATHEMATICA_SARAH_VERSION "${sarah_version}" CACHE INTERNAL "")
  set(FLEXIBLESUSY_MATHEMATICA_KERNEL_VERSION "${math_version}" CACHE INTERNAL "")
  set(FLEXIBLESUSY_MATHEMATICA_FEYNARTS_VERSION "${FeynArts_version}" CACHE INTERNAL "")
  set(FLEXIBLESUSY_MATHEMATICA_FORMCALC_VERSION "${FormCalc_version}" CACHE INTERNAL "")
endfunction()

# writes <file> only when its content changes (keeps the time stamp)
function(_fs_write_if_changed file content)
  if(EXISTS "${file}")
    file(READ "${file}" old)
    if(old STREQUAL content)
      return()
    endif()
  endif()
  file(WRITE "${file}" "${content}")
endfunction()

# Writes the files of config/ that the meta code reads and configure
# writes otherwise.
function(_fs_write_meta_config)
  set(cfg "${FLEXIBLESUSY_SOURCE_DIR}/config")
  file(STRINGS "${FLEXIBLESUSY_SOURCE_DIR}/configure" lines
    REGEX "^required_sarah_(major|minor|patch)=" LIMIT_COUNT 3)
  set(v "")
  foreach(line IN LISTS lines)
    string(REGEX REPLACE "^[^=]*=\"?([^\"]*)\"?$" "\\1" n "${line}")
    list(APPEND v "${n}")
  endforeach()
  string(REPLACE ";" ", " v "${v}")
  _fs_write_if_changed("${cfg}/required_sarah_version.m" "{${v}}\n")
  _fs_write_if_changed("${cfg}/flexiblesusy-version" "${PROJECT_VERSION}${FLEXIBLESUSY_VERSION_EXTRA}\n")
  execute_process(COMMAND git rev-parse HEAD
    WORKING_DIRECTORY "${FLEXIBLESUSY_SOURCE_DIR}"
    OUTPUT_VARIABLE commit OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(commit STREQUAL "")
    set(commit "unknown")
  endif()
  _fs_write_if_changed("${cfg}/git_commit" "${commit}\n")
endfunction()

function(fs_setup_codegen)
  if(NOT FLEXIBLESUSY_MATHEMATICA_KERNEL)
    message(FATAL_ERROR "No Mathematica kernel found for the code generation: set "
      "FLEXIBLESUSY_MATHEMATICA_KERNEL, or -DFLEXIBLESUSY_ENABLE_META=OFF to compile code generated before")
  endif()
  _fs_query_mathematica()
  _fs_write_meta_config()
  # config.h records the versions of the code generation
  set(FLEXIBLESUSY_SARAH_VERSION "${FLEXIBLESUSY_MATHEMATICA_SARAH_VERSION}" CACHE STRING
    "SARAH version the code was generated with (written to config.h)" FORCE)
  set(FLEXIBLESUSY_MATHEMATICA_VERSION "${FLEXIBLESUSY_MATHEMATICA_KERNEL_VERSION}" CACHE STRING
    "Mathematica version the code was generated with (written to config.h)" FORCE)

  file(GLOB_RECURSE meta_files CONFIGURE_DEPENDS
    "${FLEXIBLESUSY_SOURCE_DIR}/meta/*.m")
  file(GLOB_RECURSE template_files CONFIGURE_DEPENDS
    "${FLEXIBLESUSY_SOURCE_DIR}/templates/*")
  set(FS_CODEGEN_COMMON_DEPENDS ${meta_files} ${template_files}
    "${FLEXIBLESUSY_SOURCE_DIR}/cmake/start.m.in" PARENT_SCOPE)
  # ("codegen" is reserved since CMake 3.31)
  add_custom_target(generate)
endfunction()

# the files of a SARAH model, in SARAH's search order (FlexibleSUSY's
# sarah/ first, then SARAH's Models/)
function(_fs_sarah_model_files model submodel result_var)
  if(submodel STREQUAL "")
    set(sub "${model}")
    set(main "${model}.m")
  else()
    set(sub "${model}/${submodel}")
    set(main "${model}-${submodel}.m")
  endif()
  foreach(dir IN ITEMS "${FLEXIBLESUSY_SOURCE_DIR}/sarah" "${FLEXIBLESUSY_MATHEMATICA_SARAH_DIR}/Models")
    set(files "")
    foreach(f IN ITEMS ${main} parameters.m particles.m)
      if(EXISTS "${dir}/${sub}/${f}")
        list(APPEND files "${dir}/${sub}/${f}")
      endif()
    endforeach()
    list(LENGTH files n)
    if(n EQUAL 3)
      set(${result_var} ${files} PARENT_SCOPE)
      return()
    endif()
  endforeach()
  message(FATAL_ERROR "SARAH model ${sub} not found in ${FLEXIBLESUSY_SOURCE_DIR}/sarah "
    "or ${FLEXIBLESUSY_MATHEMATICA_SARAH_DIR}/Models")
endfunction()

# fs_add_codegen(<model> <output-dir-var>)
#
# Defines the target generate-<model> and sets <output-dir-var> to the
# directory of the generated code.
function(fs_add_codegen model outdir_var)
  set(src "${FLEXIBLESUSY_SOURCE_DIR}/models/${model}")
  if(NOT EXISTS "${src}/FlexibleSUSY.m")
    message(STATUS "Creating models/${model} with createmodel")
    execute_process(COMMAND ./createmodel --name=${model}
      WORKING_DIRECTORY "${FLEXIBLESUSY_SOURCE_DIR}"
      RESULT_VARIABLE status OUTPUT_QUIET)
    if(NOT status EQUAL 0)
      message(FATAL_ERROR "createmodel --name=${model} failed: is there a model_files/${model}?")
    endif()
  endif()

  # SARAH model from start.m (written by createmodel)
  file(STRINGS "${src}/start.m" start REGEX "^Start\\[")
  if(NOT start MATCHES "^Start\\[\"([^\"]+)\"(, *\"([^\"]+)\")?\\]")
    message(FATAL_ERROR "No Start[...] in ${src}/start.m")
  endif()
  set(sarah_model "${CMAKE_MATCH_1}")
  set(sarah_submodel "${CMAKE_MATCH_3}")
  _fs_sarah_model_files("${sarah_model}" "${sarah_submodel}" sarah_files)

  set(gendir "${CMAKE_BINARY_DIR}/generated/models/${model}")
  set(workdir "${CMAKE_BINARY_DIR}/codegen/${model}")
  file(MAKE_DIRECTORY "${gendir}" "${workdir}")

  # The model file without the settings configure appends to it (they
  # belong to a build), followed by the settings of this build.
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${src}/FlexibleSUSY.m")
  file(READ "${src}/FlexibleSUSY.m" model_file)
  string(REGEX REPLACE "\n(FSLoopLibraries|FSFeynArtsAvailable|FSFormCalcAvailable|FSEnableColors|FSEnableCompile) *=[^\n]*" ""
    model_file "\n${model_file}")
  string(SUBSTRING "${model_file}" 1 -1 model_file)
  foreach(flag IN ITEMS FEYNARTS FORMCALC)
    if(FLEXIBLESUSY_MATHEMATICA_${flag}_VERSION STREQUAL "")
      set(${flag} False)
    else()
      set(${flag} True)
    endif()
  endforeach()
  if(FLEXIBLESUSY_ENABLE_COLORS)
    set(COLORS True)
  else()
    set(COLORS False)
  endif()
  string(APPEND model_file "
(* settings of the CMake build ${CMAKE_BINARY_DIR} *)
FSFeynArtsAvailable = ${FEYNARTS};
FSFormCalcAvailable = ${FORMCALC};
FSEnableColors = ${COLORS};
")
  _fs_write_if_changed("${workdir}/FlexibleSUSY.m" "${model_file}")

  set(FS_SOURCE_DIR "${FLEXIBLESUSY_SOURCE_DIR}")
  set(FS_SARAH_OUTPUT_DIR "${FLEXIBLESUSY_SARAH_OUTPUT_DIR}")
  if(sarah_submodel STREQUAL "")
    set(FS_START_ARGS "\"${sarah_model}\"")
  else()
    set(FS_START_ARGS "\"${sarah_model}\", \"${sarah_submodel}\"")
  endif()
  set(FS_MODEL_FILE "${workdir}/FlexibleSUSY.m")
  set(FS_OUTPUT_DIR "${gendir}")
  configure_file("${FLEXIBLESUSY_SOURCE_DIR}/cmake/start.m.in" "${workdir}/start.m" @ONLY)

  # After a code generation the trigger file is newer than the build
  # system, so that the next build configures again and reads the new
  # source lists.
  set(trigger "${workdir}/generated.trigger")
  if(NOT EXISTS "${trigger}")
    file(TOUCH "${trigger}")
  endif()
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${trigger}")

  set(stamp "${workdir}/generated.stamp")
  set(deps "${workdir}/start.m" "${workdir}/FlexibleSUSY.m" ${sarah_files} ${FS_CODEGEN_COMMON_DEPENDS})
  add_custom_command(
    OUTPUT "${stamp}"
    COMMAND sh "${_fs_run_math}" "${FLEXIBLESUSY_MATHEMATICA_KERNEL}" "${workdir}/start.m"
    COMMAND "${CMAKE_COMMAND}" -E touch "${stamp}" "${trigger}"
    DEPENDS ${deps}
    WORKING_DIRECTORY "${FLEXIBLESUSY_SOURCE_DIR}"
    COMMENT "Generating the code of ${model} (Mathematica)"
    ${_fs_codegen_pool}
    VERBATIM)
  add_custom_target(generate-${model} DEPENDS "${stamp}")
  add_dependencies(generate generate-${model})
  # Only Ninja knows job pools: with other generators the code
  # generations run one after another (each target waits for the one
  # of the previous model; up-to-date models cost nothing).
  if(NOT CMAKE_GENERATOR MATCHES "Ninja" AND FLEXIBLESUSY_CODEGEN_JOBS EQUAL 1)
    get_property(previous GLOBAL PROPERTY _FS_LAST_GENERATE_TARGET)
    if(previous)
      add_dependencies(generate-${model} ${previous})
    endif()
    set_property(GLOBAL PROPERTY _FS_LAST_GENERATE_TARGET generate-${model})
  endif()

  # Every build checks whether the generated code is older than its
  # inputs and warns (it doesn't generate it): the check runs only when
  # an input is newer than its last successful run.
  set(checked "${workdir}/uptodate.checked")
  string(REPLACE ";" "\n" deps_lines "${deps}")
  file(WRITE "${workdir}/generate.deps" "${deps_lines}\n")
  add_custom_command(
    OUTPUT "${checked}"
    COMMAND "${CMAKE_COMMAND}" -DMODEL=${model} -DSTAMP=${stamp} -DCHECKED=${checked}
            -DDEPS=${workdir}/generate.deps -DBUILD_DIR=${CMAKE_BINARY_DIR}
            -P "${FLEXIBLESUSY_SOURCE_DIR}/cmake/check_generated.cmake"
    DEPENDS ${deps}
    COMMENT "Checking the generated code of ${model}"
    VERBATIM)
  add_custom_target(check-generated-${model} ALL DEPENDS "${checked}")

  if(NOT EXISTS "${gendir}/CMakeLists.txt")
    message(STATUS "${model}: no generated code yet; run: cmake --build ${CMAKE_BINARY_DIR} --target generate")
  elseif(EXISTS "${stamp}")
    foreach(dep IN LISTS deps)
      if("${dep}" IS_NEWER_THAN "${stamp}")
        file(RELATIVE_PATH rel "${FLEXIBLESUSY_SOURCE_DIR}" "${dep}")
        message(WARNING "The generated code of ${model} is older than ${rel}: "
          "run cmake --build ${CMAKE_BINARY_DIR} --target generate-${model}")
        break()
      endif()
    endforeach()
  endif()
  set(${outdir_var} "${gendir}" PARENT_SCOPE)
endfunction()
