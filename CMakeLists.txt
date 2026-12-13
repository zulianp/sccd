cmake_minimum_required(VERSION 3.16)
project(sccd LANGUAGES C CXX)

set(SCCD_VERSION_MAJOR 0)
set(SCCD_VERSION_MINOR 1)
set(SCCD_VERSION_PATCH 0)
set(SCCD_VERSION "${SCCD_VERSION_MAJOR}.${SCCD_VERSION_MINOR}.${SCCD_VERSION_PATCH}")

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(SCCDOptions)
include(SCCDDependencies)

# NOTE: every SCCD_* option is declared in cmake/SCCDOptions.cmake, which is
# included above. Re-declaring them here would be a silent no-op.
# SCCD library
file(GLOB_RECURSE SCCD_HEADERS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.hpp")
file(GLOB_RECURSE SCCD_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp")
list(FILTER SCCD_SOURCES EXCLUDE REGEX "/tests/")
if(NOT SCCD_ENABLE_SMESH)
  list(FILTER SCCD_SOURCES EXCLUDE REGEX "/integrations/smesh/")
  list(FILTER SCCD_HEADERS EXCLUDE REGEX "/integrations/smesh/")
endif()

if(SCCD_ENABLE_CUDA)
  file(GLOB_RECURSE SCCD_CUDA_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cu")
  file(GLOB_RECURSE SCCD_CUDA_HEADERS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cuh")
  # A backup kept next to the translation unit it was copied from still ends in
  # .cu, so the glob compiles both and the linker sees every symbol twice.
  list(FILTER SCCD_CUDA_SOURCES EXCLUDE REGEX "\\.bkp\\.cu$")
  if(SCCD_ENABLE_HIP)
    set_source_files_properties(${SCCD_CUDA_SOURCES} PROPERTIES LANGUAGE HIP)
  endif()
  list(APPEND SCCD_SOURCES ${SCCD_CUDA_SOURCES})
  list(APPEND SCCD_HEADERS ${SCCD_CUDA_HEADERS})

  set(_sccd_library_include_dirs "")
  foreach(_file IN LISTS SCCD_CUDA_HEADERS)
    if(_file MATCHES "\\.(h|hh|hpp|hxx|inl|cuh)$")
      get_filename_component(_file_dir "${_file}" DIRECTORY)
      list(APPEND _sccd_library_include_dirs "${_file_dir}")
    endif()
  endforeach()

  list(REMOVE_DUPLICATES _sccd_library_include_dirs)
  set(_sccd_library_build_include_dirs "")
  foreach(_inc_dir IN LISTS _sccd_library_include_dirs)
      list(APPEND _sccd_library_build_include_dirs "$<BUILD_INTERFACE:${_inc_dir}>")
endforeach()

endif()

if(SCCD_BUILD_SHARED_LIBS)
  add_library(sccd SHARED ${SCCD_SOURCES})
else()
  add_library(sccd STATIC ${SCCD_SOURCES})
endif()
target_compile_features(sccd PUBLIC cxx_std_17)

# SCCD is almost entirely header-only, and the AVX2/AVX-512/NEON kernels in
# vaabb.hpp are guarded on __AVX2__/__AVX512F__/__ARM_NEON. Those macros only
# exist if the ISA flags are on the command line, so without this the hottest
# broadphase kernel silently degrades to the scalar fallback -- in consumer
# translation units as much as in ours. Hence PUBLIC, not PRIVATE.
if(SCCD_ENABLE_NATIVE_ARCH)
  include(CheckCXXCompilerFlag)
  check_cxx_compiler_flag("-march=native" SCCD_HAS_MARCH_NATIVE)
  if(SCCD_HAS_MARCH_NATIVE)
    target_compile_options(sccd PUBLIC $<$<COMPILE_LANGUAGE:CXX>:-march=native>)
    message(STATUS "SCCD: building for the host CPU (-march=native)")
  else()
    check_cxx_compiler_flag("/arch:AVX2" SCCD_HAS_ARCH_AVX2)
    if(SCCD_HAS_ARCH_AVX2)
      target_compile_options(sccd PUBLIC $<$<COMPILE_LANGUAGE:CXX>:/arch:AVX2>)
      message(STATUS "SCCD: building with /arch:AVX2")
    else()
      message(WARNING "SCCD: no host-arch flag available; the vectorized AABB kernels will fall back to scalar code")
    endif()
  endif()
else()
  message(WARNING
    "SCCD_ENABLE_NATIVE_ARCH=OFF: __AVX2__/__AVX512F__ will be undefined and the "
    "vectorized AABB overlap kernels will fall back to scalar code. Pass an explicit "
    "-march=/-mavx2 in CMAKE_CXX_FLAGS if you need a portable binary with SIMD.")
endif()

target_include_directories(sccd
    PUBLIC
        ${_sccd_library_build_include_dirs}
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

add_library(SCCD::sccd ALIAS sccd)
set_target_properties(sccd PROPERTIES
  EXPORT_NAME sccd
  VERSION "${SCCD_VERSION}"
  SOVERSION "${SCCD_VERSION_MAJOR}"
)

if(TARGET OpenMP::OpenMP_CXX)
  target_link_libraries(sccd PUBLIC OpenMP::OpenMP_CXX)
endif()

if(TARGET TBB::tbb)
  target_link_libraries(sccd PUBLIC TBB::tbb)
endif()

# Per-query box counts in both narrow phases, host and device.
#
# PUBLIC rather than PRIVATE because the counters live in headers the drivers
# include, so a library compiled with them and a driver compiled without them
# disagree about whether the counts exist and the driver reports zero. Passed as
# a bare -D on the command line it reached neither: nothing declared it, so CMake
# stored it as an unused UNINITIALIZED cache entry and sccd_np_trace printed
# "built without -DSCCD_NP_COUNT_BOXES" against a cache that said ON.
#
# The counters are a diagnostic and change what they measure -- a global atomic
# on the device's hot path serialises the kernel -- so an instrumented build's
# timings mean nothing and only its counts do.
option(SCCD_NP_COUNT_BOXES "Count narrow-phase boxes per query (diagnostic; distorts timings)" OFF)
if(SCCD_NP_COUNT_BOXES)
  target_compile_definitions(sccd PUBLIC SCCD_NP_COUNT_BOXES)
endif()

if(SCCD_ENABLE_CUDA)
  target_compile_definitions(sccd PUBLIC SCCD_ENABLE_CUDA)
  if(SCCD_ENABLE_HIP)
    target_compile_definitions(sccd PUBLIC SCCD_ENABLE_HIP
                                           SCCD_HIP_WAVEFRONT_SIZE=${SCCD_HIP_WAVEFRONT_SIZE})
    # hipCUB, rocPRIM and rocThrust headers, for the .cu files only (see
    # SCCDDependencies.cmake for why the targets are not linked).
    foreach(_sccd_hip_hdr_target hip::hipcub roc::rocprim roc::rocthrust)
      target_include_directories(sccd PRIVATE
        "$<$<COMPILE_LANGUAGE:HIP>:$<TARGET_PROPERTY:${_sccd_hip_hdr_target},INTERFACE_INCLUDE_DIRECTORIES>>")
    endforeach()
  endif()

  # The narrow-phase DFS kernels are register-bound: they carry a box, a set of
  # corner values and the per-query geometry live across the whole loop, and the
  # double instantiations sit near the point where nvcc starts spilling to local
  # memory. Spills there are invisible in a timing run but cost several times the
  # kernel's runtime, so make the register and spill counts printable.
  option(SCCD_CUDA_VERBOSE_PTXAS "Print per-kernel register and spill counts" OFF)
  if(SCCD_CUDA_VERBOSE_PTXAS)
    target_compile_options(sccd PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-Xptxas=-v,-warn-spills>)
  endif()

  # Kernels launch asynchronously, so a release build reports a memory fault at
  # whichever API call next returns a status -- typically a stage or two after
  # the launch that caused it. This puts a device synchronize back into every
  # SCCD_CHECK_CUDA, which names the offending launch. It costs a full device
  # stall per launch, which on the narrow phase's drain loop doubles the
  # per-round cost, so it is a diagnostic switch and not a default.
  option(SCCD_CUDA_SYNC_CHECKS "Synchronize the device inside every CUDA error check" OFF)
  if(SCCD_CUDA_SYNC_CHECKS)
    target_compile_definitions(sccd PUBLIC SCCD_CUDA_SYNC_CHECKS)
    target_compile_options(sccd PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-lineinfo>)
  endif()

  # Device asserts are off in every configuration but Debug.
  #
  # An assert inside a kernel is not a cheap check. It puts a trap path and a
  # call to __assertfail into the kernel, which holds registers live across it,
  # and the narrow-phase search kernels above are already at the edge of
  # spilling. NDEBUG does arrive with CMAKE_CUDA_FLAGS_<CONFIG> for the optimised
  # configurations, but that is a default a consumer can replace wholesale and
  # the loss would be silent, so name it here as well. Target options are
  # appended after CMAKE_CUDA_FLAGS_<CONFIG>, and the last -D or -U on the
  # command line is the one that counts, which also makes the switch below work.
  option(SCCD_CUDA_DEVICE_ASSERTS "Keep assert() live inside CUDA kernels" OFF)
  if(SCCD_CUDA_DEVICE_ASSERTS)
    # Turns the range and two-pass count checks the kernels already carry back
    # into runtime failures. Pair it with SCCD_CUDA_SYNC_CHECKS when chasing a
    # device memory fault: the assert says which invariant broke and the
    # synchronize says which launch broke it.
    target_compile_options(sccd PRIVATE $<$<COMPILE_LANGUAGE:CUDA,HIP>:-UNDEBUG>)
  else()
    target_compile_options(sccd PRIVATE
      $<$<COMPILE_LANGUAGE:CUDA,HIP>:$<$<NOT:$<CONFIG:Debug>>:-DNDEBUG>>)
  endif()

  # Device optimisation, stated rather than inherited.
  #
  # nvcc's own -O sets the level for the *host* half of a .cu; the device back
  # end is ptxas, whose default happens to be -O3. Naming it keeps a toolchain
  # whose default moves from quietly halving device performance. Measured on
  # this build, the default and -Xptxas=-O3 produce byte-identical cubins, and
  # -O0 produces one 2.6 times larger.
  target_compile_options(sccd PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:$<$<NOT:$<CONFIG:Debug>>:-Xptxas=-O3>>)

  # No fast-math, ever.
  #
  # --use_fast_math implies -ftz=true, -prec-div=false and -prec-sqrt=false. The
  # narrow phase's guarantee rests on a certified error bound around exact IEEE
  # arithmetic, so flushing subnormals or approximating a division would let the
  # search reject a box that holds a root -- a missed collision, which is the one
  # failure the library exists to prevent. The default the build relies on is
  # visible in nvcc's fatbinary line: -ftz=0 -prec_div=1 -prec_sqrt=1 -fmad=1.
  #
  # The HIP compiler's defaults are the same -- IEEE division and square root,
  # contraction into fused multiply-adds -- except that flushing subnormals is a
  # per-target choice, so keeping them is stated rather than inherited.
  target_compile_options(sccd PRIVATE
    $<$<COMPILE_LANGUAGE:HIP>:-fno-gpu-flush-denormals-to-zero>)

  # The host half of a .cu compiles like any other host translation unit, and it
  # was getting none of the architecture flags above, which are scoped to CXX and
  # so skip CUDA entirely. nvcc rejects -march=native as its own option, so it
  # goes through -Xcompiler.
  if(SCCD_ENABLE_NATIVE_ARCH AND SCCD_HAS_MARCH_NATIVE)
    target_compile_options(sccd PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-march=native>)
  endif()
endif()

# Demoted code. Off by default, never installed, never in the correctness gate;
# spikes/README.md states the rules and what is in there and why. hacks/ moved
# under it -- SCCD_ENABLE_HACKS is gone, since hacks/ cannot configure on its own
# and the spike switch is now the one knob for all of this.
if(SCCD_ENABLE_SPIKES)
  add_subdirectory(spikes)
endif()

if(SCCD_ENABLE_SMESH)
  target_include_directories(sccd PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src/integrations/smesh>)
  target_link_libraries(sccd PUBLIC smesh::smesh)
endif()

target_link_libraries(sccd PUBLIC ${SCCD_DEP_LIBRARIES})
target_link_libraries(sccd PRIVATE ${SCCD_DEP_PRIVATE_LIBRARIES})

include(GNUInstallDirs)

configure_file("${CMAKE_CURRENT_SOURCE_DIR}/src/core/sccd_config.hpp.in" "${CMAKE_CURRENT_BINARY_DIR}/sccd_config.hpp")
# Includes are written flat -- `#include "sccd_narrowphase.hpp"`, not
# `#include "narrowphase/sccd_narrowphase.hpp"` -- so every directory holding a
# header goes on the path, in the build tree and after install alike. The
# `sccd_` prefix plus one descriptive name per file keeps basenames unique,
# which is what makes flat includes safe.
# One entry per installed header directory. Each becomes an INSTALL_INTERFACE
# include path on the exported target, so a directory listed here that does not
# exist in the install tree makes find_package(SCCD) fail outright -- which is
# what happens if cuda is listed in a build that installs no .cuh.
set(_sccd_header_dirs api core broadphase narrowphase)
if(SCCD_ENABLE_CUDA)
  list(APPEND _sccd_header_dirs cuda)
endif()
if(SCCD_ENABLE_SMESH)
  list(APPEND _sccd_header_dirs integrations/smesh)
endif()
set(_sccd_build_includes
    $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>)
set(_sccd_install_includes $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
foreach(_d IN LISTS _sccd_header_dirs)
  list(APPEND _sccd_build_includes $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src/${_d}>)
  list(APPEND _sccd_install_includes $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/${_d}>)
endforeach()

target_include_directories(sccd
  PUBLIC
    ${_sccd_build_includes}
    ${_sccd_install_includes}
)

# Installation
include(CMakePackageConfigHelpers)

set(SCCD_INSTALL_CMAKEDIR "${CMAKE_INSTALL_LIBDIR}/cmake/SCCD")

configure_package_config_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/cmake/SCCDConfig.cmake.in"
  "${CMAKE_CURRENT_BINARY_DIR}/SCCDConfig.cmake"
  INSTALL_DESTINATION "${SCCD_INSTALL_CMAKEDIR}"
)

write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/SCCDConfigVersion.cmake"
  VERSION "${SCCD_VERSION}"
  COMPATIBILITY SameMajorVersion
)

install(TARGETS sccd
  EXPORT SCCD_TARGETS
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

# The installed header set is listed, not globbed.
#
# A flat `install(FILES ${SCCD_HEADERS})` made every header under src/ public API
# by accident -- that is how broadphase_lb.hpp, which had no caller outside
# hacks/, came to be installed next to narrowphase.hpp. Listing them means adding
# a header is a decision someone makes rather than something that happens.
#
# Everything here is header-only templates, so the support headers are installed
# too: a consumer of narrowphase.hpp needs everything it includes.
set(SCCD_PUBLIC_HEADERS
  # The C ABI. The one declaration of the extern "C" entry points.
  src/api/sccd.h
  # Entry points.
  src/narrowphase/sccd_narrowphase.hpp
  src/narrowphase/sccd_narrowphase_quad.hpp
  src/narrowphase/sccd_narrowphase_ff.hpp
  src/broadphase/sccd_broadphase_sweep.hpp
  src/broadphase/sccd_broadphase_cell2d.hpp
  src/broadphase/sccd_broadphase_strategy.hpp
  # Configuration and shared vocabulary.
  src/core/sccd_base.hpp
  src/narrowphase/sccd_narrowphase_mode.hpp
  # Implementation headers, public because the entry points include them.
  src/narrowphase/sccd_rootfinder.hpp
  src/narrowphase/sccd_rootfinder_quad.hpp
  src/narrowphase/sccd_rootfinder_ff.hpp
  src/narrowphase/sccd_narrowphase_tight.hpp
  src/core/sccd_aabb.hpp
  src/core/sccd_math.hpp
  src/narrowphase/sccd_tolerance.hpp
  src/narrowphase/sccd_numerical_error.hpp
  src/core/sccd_parallel.hpp
)

# The device API. Installed only in a CUDA build, but classified in every build
# so the guard below can see them: a header that is in neither list is an
# omission, and CUDA headers used to be in neither because the guard globbed
# only *.hpp.
set(SCCD_PUBLIC_CUDA_HEADERS
  src/cuda/sccd_narrowphase.cuh
  src/cuda/sccd_narrowphase_vq.cuh
  src/cuda/sccd_narrowphase_ff.cuh
  src/cuda/sccd_broadphase.cuh
  src/cuda/sccd_device_output_pool.cuh
  src/cuda/sccd_device_free.cuh
  src/cuda/sccd_cell2d_broadphase.cuh
  src/cuda/sccd_vaabb.cuh
  src/cuda/sccd_gpu_runtime.h
)

# Implementation headers for the device kernels. Included only by .cu files
# inside src/cuda/ (and by spikes), never by a public header, so they are not
# installed -- but they are classified, which is what keeps the guard honest.
set(SCCD_INTERNAL_HEADERS
  src/cuda/sccd_cuda_base.cuh
  src/cuda/sccd_reduce.cuh
  src/cuda/sccd_device_workspace.cuh
  src/cuda/sccd_device_box_search.cuh
  src/cuda/sccd_device_dfs_stack.cuh
  src/cuda/sccd_gpu_cub.cuh
)

if(SCCD_ENABLE_SMESH)
  list(APPEND SCCD_PUBLIC_HEADERS src/integrations/smesh/sccd_smesh_ccd.hpp)
endif()
if(SCCD_ENABLE_CUDA)
  list(APPEND SCCD_PUBLIC_HEADERS ${SCCD_PUBLIC_CUDA_HEADERS})
endif()

# Fail configure if a header exists that nobody has classified. Without this the
# list silently drifts from the tree and we are back to guessing.
file(GLOB_RECURSE _sccd_all_headers RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}"
     CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/*.hpp"
                       "${CMAKE_CURRENT_SOURCE_DIR}/src/*.h"
                       "${CMAKE_CURRENT_SOURCE_DIR}/src/*.cuh")
list(FILTER _sccd_all_headers EXCLUDE REGEX "^src/tests/")
if(NOT SCCD_ENABLE_SMESH)
  list(FILTER _sccd_all_headers EXCLUDE REGEX "^src/integrations/smesh/")
endif()
set(_sccd_classified ${SCCD_PUBLIC_HEADERS} ${SCCD_PUBLIC_CUDA_HEADERS} ${SCCD_INTERNAL_HEADERS})
foreach(_hdr IN LISTS _sccd_all_headers)
  if(NOT _hdr IN_LIST _sccd_classified)
    message(FATAL_ERROR
      "SCCD: ${_hdr} is in no header list. Add it to SCCD_PUBLIC_HEADERS (or "
      "SCCD_PUBLIC_CUDA_HEADERS) if it is part of the public surface, to "
      "SCCD_INTERNAL_HEADERS if it is an implementation header, or move it to "
      "spikes/ if it is neither. See spikes/README.md.")
  endif()
endforeach()

foreach(_hdr IN LISTS SCCD_PUBLIC_HEADERS)
  get_filename_component(_hdr_dir "${_hdr}" DIRECTORY)
  string(REGEX REPLACE "^src/?" "" _hdr_dir "${_hdr_dir}")
  install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/${_hdr}"
          DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/${_hdr_dir}")
endforeach()
install(FILES "${CMAKE_CURRENT_SOURCE_DIR}/python/sccd.py" DESTINATION python)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/sccd_config.hpp" DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

install(EXPORT SCCD_TARGETS
  FILE SCCDTargets.cmake
  NAMESPACE SCCD::
  DESTINATION "${SCCD_INSTALL_CMAKEDIR}"
)

install(
  FILES
    "${CMAKE_CURRENT_BINARY_DIR}/SCCDConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/SCCDConfigVersion.cmake"
  DESTINATION "${SCCD_INSTALL_CMAKEDIR}"
)

# install(FILES sccd.hpp DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/sccd RENAME sccd.hpp)


if(SCCD_ENABLE_EXECUTABLES)
  # Demos that need nothing but the library itself build in every configuration --
  # they are what a reader checks the API against, so gating them on an optional
  # dependency would defeat the point.
  add_executable(sccd_minimal "${CMAKE_CURRENT_SOURCE_DIR}/demo/sccd_minimal.exe.cpp")
  target_link_libraries(sccd_minimal PRIVATE sccd)
  add_test(NAME sccd_minimal COMMAND $<TARGET_FILE:sccd_minimal>)

  # The same pipeline on the GPU. Gated on CUDA and nothing else: like its host
  # counterpart it needs the library alone, so it is not filed with the demos that
  # require smesh. It exits 0 with a message when no device is present, so it is
  # registered as a test on any CUDA build rather than only where a GPU is
  # attached.
  if(SCCD_ENABLE_CUDA)
    add_executable(sccd_minimal_cuda
                   "${CMAKE_CURRENT_SOURCE_DIR}/demo/cuda/sccd_minimal_cuda.exe.cpp")
    target_link_libraries(sccd_minimal_cuda PRIVATE sccd)
    add_test(NAME sccd_minimal_cuda COMMAND $<TARGET_FILE:sccd_minimal_cuda>)
  endif()

  # The ctypes binding is installed as public surface, so it is tested like public
  # surface. It needs nothing but the standard library -- no NumPy, no SymPy -- so
  # any python3 on PATH will do, and the test is simply skipped when there is none.
  find_package(Python3 COMPONENTS Interpreter QUIET)
  # A sanitizer build cannot be dlopen'd by an uninstrumented interpreter: the
  # runtime has to be loaded before main, and ctypes loads it after. That is a
  # property of the sanitizer, not of the binding, so the test is not registered
  # there rather than failing there.
  string(FIND "${CMAKE_CXX_FLAGS}" "-fsanitize" _sccd_sanitized)
  # ctypes loads a shared library only; a static build has nothing for it to open.
  get_target_property(_sccd_type sccd TYPE)
  if(NOT Python3_Interpreter_FOUND)
    message(STATUS "No python3 interpreter: skipping sccd_binding_test")
  elseif(NOT _sccd_type STREQUAL "SHARED_LIBRARY")
    message(STATUS "Static SCCD: skipping sccd_binding_test (ctypes cannot load it)")
  elseif(NOT _sccd_sanitized EQUAL -1)
    message(STATUS "Sanitizer build: skipping sccd_binding_test (ctypes cannot dlopen it)")
  else()
    add_test(NAME sccd_binding_test
             COMMAND "${Python3_EXECUTABLE}"
                     "${CMAKE_CURRENT_SOURCE_DIR}/python/sccd_binding_test.py")
    set_tests_properties(sccd_binding_test PROPERTIES
      ENVIRONMENT "SCCD_LIB_PATH=$<TARGET_FILE_DIR:sccd>")
  endif()

  if(SCCD_ENABLE_SMESH)
    file(GLOB DEMO_DRIVERS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/demo/*.exe.cpp")
    list(FILTER DEMO_DRIVERS EXCLUDE REGEX "sccd_minimal\\.exe\\.cpp$")
    foreach(DEMO_DRIVER ${DEMO_DRIVERS})
      get_filename_component(DEMO_TARGET ${DEMO_DRIVER} NAME_WE)
      string(REGEX REPLACE "\\.exe$" "" DEMO_TARGET "${DEMO_TARGET}")
      add_executable(${DEMO_TARGET} ${DEMO_DRIVER})
      target_link_libraries(${DEMO_TARGET} PRIVATE sccd)
    endforeach()

    if(SCCD_ENABLE_CUDA)
      file(GLOB_RECURSE SCCD_CUDA_DEMOS CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/demo/cuda/*.exe.cpp")
      # Registered above, on CUDA alone; it must not be defined twice.
      list(FILTER SCCD_CUDA_DEMOS EXCLUDE REGEX "sccd_minimal_cuda\\.exe\\.cpp$")
      foreach(SCCD_CUDA_DEMO ${SCCD_CUDA_DEMOS})
        get_filename_component(SCCD_CUDA_DEMO_TARGET ${SCCD_CUDA_DEMO} NAME_WE)
        string(REGEX REPLACE "\\.exe$" "" SCCD_CUDA_DEMO_TARGET "${SCCD_CUDA_DEMO_TARGET}")
        add_executable(${SCCD_CUDA_DEMO_TARGET} ${SCCD_CUDA_DEMO})
        target_link_libraries(${SCCD_CUDA_DEMO_TARGET} PRIVATE sccd)
      endforeach()
    endif()

    add_executable(sccd_bench "${CMAKE_CURRENT_SOURCE_DIR}/benchmark/bench.exe.cpp")
    target_link_libraries(sccd_bench PRIVATE sccd)

    # Scaling study over surface refinement. Needs smesh for the mesh, refine and
    # skin operations, so it lives with the other smesh-gated targets.
    add_executable(sccd_refine_scaling "${CMAKE_CURRENT_SOURCE_DIR}/benchmark/refine_scaling.exe.cpp")
    target_link_libraries(sccd_refine_scaling PRIVATE sccd)
  endif()

  # Per-query box counts, host and device, one query at a time. Needs neither smesh
  # nor TightInclusion -- it reads the datasets' query CSVs directly -- so it builds
  # in the default configuration and is the tool to reach for when a box count needs
  # explaining. Configure with -DSCCD_NP_COUNT_BOXES=ON for the counts to exist;
  # without it the driver still runs and reports times of impact, and says so.
  add_executable(sccd_np_trace "${CMAKE_CURRENT_SOURCE_DIR}/benchmark/np_trace.exe.cpp")
  target_link_libraries(sccd_np_trace PRIVATE sccd)
  if(SCCD_ENABLE_CUDA AND NOT SCCD_ENABLE_HIP)
    target_link_libraries(sccd_np_trace PRIVATE CUDA::cudart)
  endif()

  # Accuracy oracle: compares every narrow-phase mode against TightInclusion on the
  # CCD benchmark query sets. Needs TightInclusion but deliberately not smesh, so
  # it can be built and run without the mesh stack.
  if(SCCD_ENABLE_TIGHT_INCLUSION)
    add_executable(ti_oracle "${CMAKE_CURRENT_SOURCE_DIR}/benchmark/ti_oracle.exe.cpp")
    target_link_libraries(ti_oracle PRIVATE sccd)
    if(SCCD_ENABLE_CUDA AND NOT SCCD_ENABLE_HIP)
      # The oracle stays a plain C++ translation unit -- it only calls the host-side
      # narrow_phase_* entry points -- but it needs cuda_runtime.h for the buffer
      # management and libcudart to link. Under HIP, hip::host arrives with sccd.
      target_link_libraries(ti_oracle PRIVATE CUDA::cudart)
    endif()
  endif()

  include(SCCDTests)
endif()

# Third-party CCD run over the same benchmark, for the comparison table. Off by
# default: these pull dependencies the shipped library does not have, and
# benchmark/competitors/README.md states the rules such a comparison follows.
#
# The harnesses are benchmarks, so they build only with SCCD_ENABLE_EXECUTABLES.
# They come after SCCDTests, which is where enable_testing() lives: the harnesses
# register a test that their CSV schema still matches sccd_bench's, and an add_test
# before enable_testing is silently dropped.
option(SCCD_ENABLE_COMPETITORS "Build the competitor benchmark harnesses" OFF)
if(SCCD_ENABLE_COMPETITORS)
  if(NOT SCCD_ENABLE_EXECUTABLES)
    message(FATAL_ERROR
      "SCCD_ENABLE_COMPETITORS=ON needs SCCD_ENABLE_EXECUTABLES=ON: the harnesses "
      "compare against sccd_bench and register tests.")
  endif()
  add_subdirectory(benchmark/competitors)
endif()
