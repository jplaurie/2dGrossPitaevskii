cmake_minimum_required(VERSION 3.20)
project(GrossPitaevskii2D VERSION 0.6.0 LANGUAGES C CXX)

find_package(Git QUIET)
set(GP2D_GIT_COMMIT "unknown")
set(GP2D_GIT_DIRTY "unknown")
if(Git_FOUND)
  execute_process(COMMAND ${GIT_EXECUTABLE} rev-parse --short=12 HEAD
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE GP2D_GIT_COMMIT_CANDIDATE OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE GP2D_GIT_COMMIT_RESULT
    ERROR_QUIET)
  if(GP2D_GIT_COMMIT_RESULT EQUAL 0)
    set(GP2D_GIT_COMMIT "${GP2D_GIT_COMMIT_CANDIDATE}")
  endif()
  execute_process(COMMAND ${GIT_EXECUTABLE} status --porcelain
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE GP2D_GIT_STATUS OUTPUT_STRIP_TRAILING_WHITESPACE
    RESULT_VARIABLE GP2D_GIT_STATUS_RESULT
    ERROR_QUIET)
  if(GP2D_GIT_STATUS_RESULT EQUAL 0)
    if(GP2D_GIT_STATUS STREQUAL "")
      set(GP2D_GIT_DIRTY "false")
    else()
      set(GP2D_GIT_DIRTY "true")
    endif()
  endif()
endif()

option(GP2D_OPENMP "Enable OpenMP and threaded FFTW" ON)
option(FFTW_PREFER_OPENMP "Prefer the OpenMP FFTW library when available" ON)
option(GP2D_MPI "Build the hybrid MPI/OpenMP backend" ON)
option(GP2D_CUDA "Build the CUDA/cuFFT backend" ON)
option(GP2D_HDF5 "Enable optional HDF5 field snapshots and exporter" ON)
option(GP2D_BACKEND_TESTS "Run MPI/CUDA integration tests (requires runtime access)" OFF)
set(GP2D_CUDA_ARCHITECTURES "" CACHE STRING "Optional CUDA architecture override")

find_path(FFTW_INCLUDE_DIR fftw3.h REQUIRED)
find_library(FFTW_LIBRARY NAMES fftw3 REQUIRED)
find_library(FFTW_THREADS_LIBRARY NAMES fftw3_threads)
if(GP2D_HDF5)
  find_package(HDF5 COMPONENTS C QUIET)
endif()

set(GP2D_COMMON_SOURCES
    src/parameters.cpp
    src/fftw_utils.cpp
    src/spectral.cpp
    src/integrator.cpp
    src/diagnostics.cpp
    src/vortex_diagnostics.cpp
    src/vortex_tracking.cpp
    src/hdf5_io.cpp
    src/output.cpp
    src/output_transaction.cpp
    src/solver.cpp)
# Apply host warnings only to C++ compilation, including CUDA programs' C++ sources.
add_compile_options("$<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang>:-Wall;-Wextra;-Wpedantic>")

function(add_common_library target)
  add_library(${target} ${GP2D_COMMON_SOURCES})
  target_include_directories(${target} PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src ${FFTW_INCLUDE_DIR})
  target_link_libraries(${target} PUBLIC ${FFTW_LIBRARY})
  target_compile_features(${target} PUBLIC cxx_std_20)
  target_compile_definitions(${target} PUBLIC
    GP2D_VERSION="${PROJECT_VERSION}" GP2D_GIT_COMMIT="${GP2D_GIT_COMMIT}"
    GP2D_GIT_DIRTY="${GP2D_GIT_DIRTY}")
  if(GP2D_HDF5 AND HDF5_FOUND)
    target_include_directories(${target} PUBLIC ${HDF5_INCLUDE_DIRS})
    target_link_libraries(${target} PUBLIC ${HDF5_LIBRARIES})
    target_compile_definitions(${target} PUBLIC GP2D_HAVE_HDF5=1)
  endif()
endfunction()

add_common_library(gp2d_common)
if(GP2D_HDF5 AND NOT HDF5_FOUND)
  message(WARNING "HDF5 not found; HDF5 field output and exporter will not be available")
endif()

if(GP2D_OPENMP)
  find_package(OpenMP)
  if(OpenMP_CXX_FOUND)
    target_link_libraries(gp2d_common PUBLIC OpenMP::OpenMP_CXX)
  endif()
endif()

set(FFTW_PARALLEL_LIBRARY "${FFTW_THREADS_LIBRARY}")
if(GP2D_OPENMP AND OpenMP_CXX_FOUND AND FFTW_PREFER_OPENMP)
  find_library(FFTW_OPENMP_LIBRARY NAMES fftw3_omp)
  if(FFTW_OPENMP_LIBRARY)
    set(FFTW_PARALLEL_LIBRARY "${FFTW_OPENMP_LIBRARY}")
  endif()
endif()
if(FFTW_PARALLEL_LIBRARY AND GP2D_OPENMP)
  message(STATUS "FFTW thread library: ${FFTW_PARALLEL_LIBRARY}")
endif()

set(GP2D_SERIAL_COMMON gp2d_common)
if(GP2D_OPENMP AND OpenMP_CXX_FOUND)
  add_common_library(gp2d_common_serial)
  set(GP2D_SERIAL_COMMON gp2d_common_serial)
endif()

# Each executable links exactly one implementation of the backend interface.
function(add_backend_program target source backend)
  add_executable(${target} ${source})
  target_link_libraries(${target} PRIVATE gp2d_backend_${backend})
endfunction()

function(add_host_backend backend source)
  add_library(gp2d_backend_${backend} OBJECT ${source})
  target_link_libraries(gp2d_backend_${backend} PUBLIC gp2d_common)
  if(FFTW_PARALLEL_LIBRARY)
    target_link_libraries(gp2d_backend_${backend} PRIVATE ${FFTW_PARALLEL_LIBRARY})
    target_compile_definitions(gp2d_backend_${backend} PRIVATE GP2D_HAVE_FFTW_THREADS=1)
  endif()
endfunction()

add_host_backend(cpu src/backend_cpu.cpp)
add_library(gp2d_backend_cpu_serial OBJECT src/backend_cpu.cpp)
target_link_libraries(gp2d_backend_cpu_serial PUBLIC ${GP2D_SERIAL_COMMON})
foreach(backend IN ITEMS cpu cpu_serial)
  add_backend_program(gross_pitaevskii_${backend} src/main.cpp ${backend})
  add_backend_program(gp2d_benchmark_${backend} src/benchmark.cpp ${backend})
endforeach()

add_library(gp2d_initial_conditions initial_conditions/vortex_field.cpp)
target_include_directories(gp2d_initial_conditions PUBLIC
  ${CMAKE_CURRENT_SOURCE_DIR}/initial_conditions)
target_link_libraries(gp2d_initial_conditions PUBLIC gp2d_common)
target_compile_features(gp2d_initial_conditions PUBLIC cxx_std_20)

add_executable(gp2d_vortex_imprint initial_conditions/vortex_imprint.cpp)
target_link_libraries(gp2d_vortex_imprint PRIVATE gp2d_initial_conditions)

if(GP2D_HDF5 AND HDF5_FOUND)
  add_executable(gp2d_hdf5_export src/hdf5_export.cpp)
  target_link_libraries(gp2d_hdf5_export PRIVATE gp2d_common)
endif()

# Imaginary-time relaxation deliberately uses the production CPU nonlinear
# backend, so its dealiasing and normalization stay identical to real-time runs.
add_backend_program(gp2d_relax initial_conditions/imaginary_time.cpp cpu)
target_link_libraries(gp2d_relax PRIVATE gp2d_initial_conditions)

if(NOT FFTW_PARALLEL_LIBRARY)
  message(WARNING "FFTW threads library not found; CPU FFT plans remain single-threaded")
endif()

if(GP2D_MPI)
  find_package(MPI COMPONENTS CXX)
  find_path(FFTW_MPI_INCLUDE_DIR fftw3-mpi.h)
  find_library(FFTW_MPI_LIBRARY NAMES fftw3_mpi)
  if(MPI_CXX_FOUND AND FFTW_MPI_INCLUDE_DIR AND FFTW_MPI_LIBRARY)
    add_host_backend(mpi src/backend_mpi.cpp)
    target_include_directories(gp2d_backend_mpi PRIVATE ${FFTW_MPI_INCLUDE_DIR})
    target_link_libraries(gp2d_backend_mpi PRIVATE MPI::MPI_CXX ${FFTW_MPI_LIBRARY})
    add_backend_program(gross_pitaevskii_mpi src/main.cpp mpi)
    add_backend_program(gp2d_benchmark_mpi src/benchmark.cpp mpi)
  else()
    message(WARNING "MPI and/or FFTW-MPI not found; gross_pitaevskii_mpi will not be built")
  endif()
endif()

if(GP2D_CUDA)
  include(CheckLanguage)
  check_language(CUDA)
  if(CMAKE_CUDA_COMPILER)
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
    foreach(backend IN ITEMS cuda cuda_mixed)
      add_library(gp2d_backend_${backend} OBJECT src/backend_cuda.cu)
      target_link_libraries(gp2d_backend_${backend} PUBLIC gp2d_common PRIVATE CUDA::cudart CUDA::cufft)
      set_target_properties(gp2d_backend_${backend} PROPERTIES CUDA_STANDARD 20 CUDA_STANDARD_REQUIRED ON)
      if(NOT GP2D_CUDA_ARCHITECTURES STREQUAL "")
        set_target_properties(gp2d_backend_${backend} PROPERTIES CUDA_ARCHITECTURES "${GP2D_CUDA_ARCHITECTURES}")
      endif()
      if(backend STREQUAL "cuda_mixed")
        target_compile_definitions(gp2d_backend_${backend} PUBLIC GP2D_CUDA_MIXED=1)
      endif()
      add_backend_program(gross_pitaevskii_${backend} src/main.cpp ${backend})
      add_backend_program(gp2d_benchmark_${backend} src/benchmark.cpp ${backend})
    endforeach()
  else()
    message(WARNING "CUDA toolkit not found; gross_pitaevskii_cuda will not be built")
  endif()
endif()

include(CTest)
if(BUILD_TESTING)
  if(TARGET gp2d_hdf5_export)
    add_executable(gp2d_hdf5_validation_tests tests/hdf5_validation.cpp)
    target_link_libraries(gp2d_hdf5_validation_tests PRIVATE gp2d_common)
    add_test(NAME hdf5_metadata_validation COMMAND gp2d_hdf5_validation_tests)
  endif()
  add_executable(gp2d_parameters_tests tests/parameters.cpp)
  target_link_libraries(gp2d_parameters_tests PRIVATE gp2d_common)
  add_test(NAME parameter_parsing COMMAND gp2d_parameters_tests)

  add_backend_program(gp2d_numerics_tests tests/numerics.cpp cpu)
  add_test(NAME nonlinear_conservation COMMAND gp2d_numerics_tests)
  add_executable(gp2d_runtime_guard_tests tests/runtime_guards.cpp)
  target_link_libraries(gp2d_runtime_guard_tests PRIVATE gp2d_common)
  add_test(NAME runtime_guards COMMAND gp2d_runtime_guard_tests)
  add_executable(gp2d_vortex_tracking_tests tests/vortex_tracking.cpp)
  target_link_libraries(gp2d_vortex_tracking_tests PRIVATE gp2d_common)
  add_test(NAME vortex_tracking COMMAND gp2d_vortex_tracking_tests)

  add_executable(gp2d_initial_condition_tests tests/initial_conditions.cpp)
  target_link_libraries(gp2d_initial_condition_tests PRIVATE gp2d_initial_conditions)
  add_test(NAME initial_condition_math COMMAND gp2d_initial_condition_tests)
  set(GP2D_SMOKE_DIR "${CMAKE_CURRENT_BINARY_DIR}/smoke")
  file(MAKE_DIRECTORY "${GP2D_SMOKE_DIR}")
  configure_file(tests/smoke.cmake.in "${CMAKE_CURRENT_BINARY_DIR}/smoke.cmake" @ONLY)
  add_test(NAME cpu_output_smoke COMMAND ${CMAKE_COMMAND} -P "${CMAKE_CURRENT_BINARY_DIR}/smoke.cmake")
  set(GP2D_INITIAL_SMOKE_DIR "${CMAKE_CURRENT_BINARY_DIR}/initial_condition_smoke")
  configure_file(tests/initial_conditions_smoke.cmake.in
                 "${CMAKE_CURRENT_BINARY_DIR}/initial_conditions_smoke.cmake" @ONLY)
  add_test(NAME initial_condition_workflow
           COMMAND ${CMAKE_COMMAND} -P "${CMAKE_CURRENT_BINARY_DIR}/initial_conditions_smoke.cmake")
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy, matplotlib"
      RESULT_VARIABLE GP2D_PLOTTING_IMPORT_STATUS OUTPUT_QUIET ERROR_QUIET)
    if(GP2D_PLOTTING_IMPORT_STATUS EQUAL 0)
      add_test(NAME plotting_normalization COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/plotting.py)
      add_test(NAME time_average_notebook COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/time_average.py)
      set_tests_properties(plotting_normalization time_average_notebook PROPERTIES
        ENVIRONMENT "MPLCONFIGDIR=${CMAKE_CURRENT_BINARY_DIR}/matplotlib-cache;MPLBACKEND=Agg")
    endif()
    add_test(NAME regression_cpu COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression.py cpu
      --cpu $<TARGET_FILE:gross_pitaevskii_cpu>)
    add_test(NAME diagnostic_sampling_cpu COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/diagnostic_sampling.py
      --solver $<TARGET_FILE:gross_pitaevskii_cpu>)
    add_test(NAME temporal_convergence COMMAND ${Python3_EXECUTABLE}
      ${CMAKE_CURRENT_SOURCE_DIR}/tests/convergence.py
      --cpu $<TARGET_FILE:gross_pitaevskii_cpu>)
    if(TARGET gp2d_hdf5_export)
      add_test(NAME hdf5_output COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/tests/hdf5_output.py
        --cpu $<TARGET_FILE:gross_pitaevskii_cpu>
        --exporter $<TARGET_FILE:gp2d_hdf5_export>
        --writer $<TARGET_FILE:gp2d_hdf5_validation_tests>)
    endif()
    if(GP2D_BACKEND_TESTS)
      foreach(backend IN ITEMS mpi cuda cuda_mixed)
        if(TARGET gross_pitaevskii_${backend})
          set(launcher)
          if(backend STREQUAL "mpi")
            list(APPEND launcher --mpiexec ${MPIEXEC_EXECUTABLE}
              --mpi-numproc-flag=${MPIEXEC_NUMPROC_FLAG})
          endif()
          if(backend STREQUAL "cuda_mixed")
            list(APPEND launcher --tolerance 5e-8)
          endif()
          add_test(NAME regression_${backend} COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression.py backend
            --cpu $<TARGET_FILE:gross_pitaevskii_cpu>
            --candidate $<TARGET_FILE:gross_pitaevskii_${backend}> ${launcher})
          set_tests_properties(regression_${backend} PROPERTIES LABELS "backend" TIMEOUT 300)
          set(sampling_launcher)
          if(backend STREQUAL "mpi")
            list(APPEND sampling_launcher --mpiexec ${MPIEXEC_EXECUTABLE}
              --mpi-numproc-flag=${MPIEXEC_NUMPROC_FLAG})
          endif()
          add_test(NAME diagnostic_sampling_${backend} COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/tests/diagnostic_sampling.py
            --solver $<TARGET_FILE:gross_pitaevskii_${backend}> ${sampling_launcher})
          set_tests_properties(diagnostic_sampling_${backend} PROPERTIES LABELS "backend" TIMEOUT 300)
          if(backend STREQUAL "mpi")
            # On the 12x14 grid, three ranks leave one padded slab without
            # retained modes, exercising zero-count output gathers.
            add_test(NAME regression_mpi_three_ranks COMMAND ${Python3_EXECUTABLE}
              ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression.py backend
              --cpu $<TARGET_FILE:gross_pitaevskii_cpu>
              --candidate $<TARGET_FILE:gross_pitaevskii_mpi> ${launcher} --mpi-ranks 3)
            set_tests_properties(regression_mpi_three_ranks
              PROPERTIES LABELS "backend" TIMEOUT 300)
          endif()
        endif()
      endforeach()
    endif()
  endif()
endif()
