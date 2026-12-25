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


# Functions that turn the lists written by the meta code into targets.

# Installation directory of the headers; the include paths of the
# installed targets are below it.
set(FLEXIBLESUSY_INSTALL_INCLUDEDIR "${CMAKE_INSTALL_INCLUDEDIR}/FlexibleSUSY")

# fs_model_list(<kind> <text>)
#
# Appends the files of <text> to FS_MODEL_<kind> in the calling scope.
# <text> is a list in the format of the make fragments written by the
# meta code (separated by blanks, newlines and backslashes; $(DIR) is
# the model directory; other relative paths are relative to the
# FlexibleSUSY root), so that the templates of both build systems can
# share the placeholders.
function(fs_model_list kind text)
  string(REPLACE "$(DIR)" "${CMAKE_CURRENT_SOURCE_DIR}" text "${text}")
  string(REGEX REPLACE "[ \t\r\n\\\\]+" ";" items "${text}")
  set(result ${FS_MODEL_${kind}})
  foreach(item IN LISTS items)
    if(item STREQUAL "")
      continue()
    endif()
    if(NOT IS_ABSOLUTE "${item}")
      set(item "${FLEXIBLESUSY_SOURCE_DIR}/${item}")
    endif()
    list(APPEND result "${item}")
  endforeach()
  set(FS_MODEL_${kind} ${result} PARENT_SCOPE)
endfunction()

# installs the headers below <dir> to <destination>, keeping their
# relative paths
function(fs_install_headers dir destination)
  install(DIRECTORY "${dir}/"
    DESTINATION "${destination}"
    FILES_MATCHING PATTERN "*.hpp" PATTERN "*.h" PATTERN "*.inc"
    PATTERN "CMakeFiles" EXCLUDE)
endfunction()

# fs_add_model_specific(<name> SOURCES ... HEADERS ... [DEPENDS <module>...])
#
# Defines the library FlexibleSUSY::model_specific_<name> of a
# directory in model_specific/.  DEPENDS names the other modules of
# model_specific/ it uses (MODmodel_specific_<name>_MOD in module.mk).
function(fs_add_model_specific name)
  cmake_parse_arguments(PARSE_ARGV 1 ARG "" "" "SOURCES;HEADERS;DEPENDS")
  set(target model_specific_${name})
  add_library(${target} ${ARG_SOURCES})
  add_library(FlexibleSUSY::${target} ALIAS ${target})
  set(incdir "${FLEXIBLESUSY_INSTALL_INCLUDEDIR}/model_specific/${name}")
  target_include_directories(${target} PUBLIC
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>"
    "$<INSTALL_INTERFACE:${incdir}>")
  foreach(mod IN LISTS ARG_DEPENDS)
    target_link_libraries(${target} PUBLIC FlexibleSUSY::model_specific_${mod})
    set_property(GLOBAL APPEND PROPERTY FLEXIBLESUSY_MODEL_SPECIFIC_MODULES ${mod})
  endforeach()
  target_link_libraries(${target} PUBLIC FlexibleSUSY::flexisusy)
  install(TARGETS ${target} EXPORT FlexibleSUSYTargets)
  fs_install_headers("${CMAKE_CURRENT_SOURCE_DIR}" "${incdir}")
endfunction()

# fs_add_model()
#
# Defines the targets of a model from the variables FS_MODEL_NAME,
# FS_MODEL_SPECIFIC_MODULES and the lists FS_MODEL_LIB_SRC,
# FS_MODEL_EXE_SRC, ... of models/<model>/CMakeLists.txt:
#
#  - FlexibleSUSY::<model>: the model library
#  - one executable per entry of FS_MODEL_EXE_SRC (run_<model>.x, ...),
#    written to models/<model>/ in the build tree, as with make
function(fs_add_model)
  set(model ${FS_MODEL_NAME})
  set(lib_src ${FS_MODEL_LIB_SRC})
  list(REMOVE_DUPLICATES lib_src)

  add_library(${model} ${lib_src})
  add_library(FlexibleSUSY::${model} ALIAS ${model})
  set(incdir "${FLEXIBLESUSY_INSTALL_INCLUDEDIR}/models/${model}")
  target_include_directories(${model} PUBLIC
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>"
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/cxx_qft>"
    "$<INSTALL_INTERFACE:${incdir}>"
    "$<INSTALL_INTERFACE:${incdir}/cxx_qft>")
  foreach(mod IN LISTS FS_MODEL_SPECIFIC_MODULES)
    target_link_libraries(${model} PUBLIC FlexibleSUSY::model_specific_${mod})
    set_property(GLOBAL APPEND PROPERTY FLEXIBLESUSY_MODEL_SPECIFIC_MODULES ${mod})
  endforeach()
  target_link_libraries(${model} PUBLIC FlexibleSUSY::flexisusy)
  install(TARGETS ${model} EXPORT FlexibleSUSYTargets)
  fs_install_headers("${CMAKE_CURRENT_SOURCE_DIR}" "${incdir}")

  set(outdir "${CMAKE_BINARY_DIR}/models/${model}")
  foreach(src IN LISTS FS_MODEL_EXE_SRC)
    get_filename_component(exe "${src}" NAME_WE)
    add_executable(${exe} "${src}")
    target_link_libraries(${exe} PRIVATE ${model})
    set_target_properties(${exe} PROPERTIES
      SUFFIX ".x"
      RUNTIME_OUTPUT_DIRECTORY "${outdir}")
    install(TARGETS ${exe} EXPORT FlexibleSUSYTargets)
  endforeach()

  # LibraryLink library <model>_librarylink.so, loaded by
  # <model>_librarylink.m from the directory of the executables.  It
  # contains the static FlexibleSUSY libraries, whose symbols are hidden:
  # otherwise the libraries of two models loaded into one kernel share
  # their global objects, which are then destroyed twice (as configure).
  if(FLEXIBLESUSY_ENABLE_LIBRARYLINK AND FS_MODEL_LL_SRC)
    set(ll ${model}_librarylink)
    add_library(${ll} MODULE ${FS_MODEL_LL_SRC})
    target_link_libraries(${ll} PRIVATE ${model} Mathematica::LibraryLink)
    set_target_properties(${ll} PROPERTIES
      PREFIX ""
      SUFFIX ".so"
      LIBRARY_OUTPUT_DIRECTORY "${outdir}")
    if(NOT BUILD_SHARED_LIBS AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
      target_link_options(${ll} PRIVATE "LINKER:--exclude-libs,ALL")
    endif()
    file(GLOB ll_scripts "${CMAKE_CURRENT_SOURCE_DIR}/*_librarylink.m"
                         "${CMAKE_CURRENT_SOURCE_DIR}/run_${model}.m")
    install(TARGETS ${ll} LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}/FlexibleSUSY/${model}")
  else()
    set(ll_scripts "")
  endif()

  file(GLOB slha_inputs "${CMAKE_CURRENT_SOURCE_DIR}/LesHouches.in.*")
  install(FILES ${slha_inputs} DESTINATION "${CMAKE_INSTALL_DATADIR}/FlexibleSUSY/${model}")
  # next to the executables, where the tests (and users of the make
  # build) look for them
  if(NOT CMAKE_CURRENT_SOURCE_DIR STREQUAL outdir)
    # with generated code in the build directory, the inputs of
    # createmodel are in models/<model> of the source tree
    file(GLOB model_inputs "${FLEXIBLESUSY_SOURCE_DIR}/models/${model}/LesHouches.in.*")
    file(MAKE_DIRECTORY "${outdir}")
    foreach(input IN LISTS model_inputs slha_inputs ll_scripts)
      get_filename_component(name "${input}" NAME)
      file(CREATE_LINK "${input}" "${outdir}/${name}" SYMBOLIC)
    endforeach()
  endif()

  if(FS_MODEL_HAS_DECAYS)
    set_property(GLOBAL PROPERTY FLEXIBLESUSY_${model}_HAS_DECAYS ON)
  endif()

  set_property(GLOBAL APPEND PROPERTY FLEXIBLESUSY_BUILT_MODELS ${model})
endfunction()
