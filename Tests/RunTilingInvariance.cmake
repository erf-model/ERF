cmake_minimum_required(VERSION 3.24)

include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

# Tiling and threading invariance, checked bit for bit.
#
# A loop that iterates correctly over MFIter tiles does the same arithmetic on
# every cell as the untiled loop, only in a different order of cells, so the
# answer must not change in a single bit when tiling or the OpenMP thread count
# changes.  This script runs one deck
#
#   1. untiled on one thread -- the reference;
#   2. once on one thread for each tile size in TILE_SIZES, which catches loops
#      that read or write outside their tile, per-box scratch arrays indexed by
#      tile, and a tile reading what another tile already wrote;
#   3. REPEATS times on THREADS threads with the last tile size (OpenMP builds
#      only), which catches races between threads.  A race need not show up on
#      every run, hence the repeats;
#   4. optionally, untiled on one thread with a second executable named by the
#      environment variable ERF_TILING_REFERENCE_EXE -- typically a build of the
#      code before the change under test -- which catches any change of answer
#      from the change itself.
#
# Every plotfile is compared with the reference with fcompare at zero tolerance.
#
# With TILE_DEPENDENT_SUMS ON the deck goes through a solve whose answer depends on
# the tile size by itself: AMReX sums and dot products (FabArray::sum, Dot, used
# by MLMG) add up one tile at a time, so the rounding of those sums follows the
# tiling.  Such a deck cannot be tile-size invariant, but it is still checked bit
# for bit:
#   - every run sets amrex.regtest_reduction=1, so those sums are serial and depend
#     on the tile size alone, not on the thread count;
#   - the threaded runs are compared with the one-thread run of the same tile size
#     instead of with the untiled reference;
#   - the tiled runs are compared with nothing in step 2, but in step 4 the
#     executable before the change is run with every tile size too, and each run
#     must equal the run of the same tile size.  Without ERF_TILING_REFERENCE_EXE
#     the tiled runs are therefore checked only against threading.
#
# Two runs that agree prove nothing if they are both untiled or if the fields
# compared are constant, so the script also requires
#   - for each tile size, at least one level-0 box at least twice the tile size
#     in each direction the tile size limits (FabArrayBase::buildTileArray splits
#     a direction into max(n/tilesize,1) tiles), and
#   - every field in VARYING to take more than one value in the reference.
#
# Arguments (-D):
#   MPIEXEC, MPIEXEC_NUMPROC_FLAG, MPIEXEC_PREFLAGS, NRANKS   launcher
#   TEST_EXE, INPUT, WORKING_DIRECTORY, FCOMPARE, PLTFILE     required
#   TILE_SIZES    tile sizes separated by '|', e.g. "1024000 8 8|8 8 1024000|4 4 4"
#   RUNTIME_OPTIONS  extra inputs for every run
#   OPENMP        ON if TEST_EXE was built with OpenMP
#   THREADS       thread count for the threaded runs (default 4)
#   REPEATS       number of threaded runs (default 2)
#   FEXTREMA, VARYING   fields that must vary in the reference
#   TILE_DEPENDENT_SUMS ON if the deck's answer depends on the tile size (see above)

foreach(_required NRANKS TEST_EXE INPUT WORKING_DIRECTORY FCOMPARE PLTFILE TILE_SIZES)
  if(NOT DEFINED ${_required} OR "${${_required}}" STREQUAL "")
    message(FATAL_ERROR "RunTilingInvariance.cmake requires ${_required}")
  endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
  message(FATAL_ERROR "RunTilingInvariance.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()
if("${THREADS}" STREQUAL "")
  set(THREADS 4)
endif()
if("${REPEATS}" STREQUAL "")
  set(REPEATS 2)
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTilingInvariance.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunTilingInvariance.cmake: fcompare")

erf_mpi_launcher_command(_mpi_run
    LAUNCHER "${MPIEXEC}" NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS} PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTilingInvariance.cmake")
erf_mpi_launcher_command(_mpi_one
    LAUNCHER "${MPIEXEC}" NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS 1 PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTilingInvariance.cmake")

set(_runtime_options)
if(NOT "${RUNTIME_OPTIONS}" STREQUAL "")
  separate_arguments(_runtime_options UNIX_COMMAND "${RUNTIME_OPTIONS}")
endif()
if(TILE_DEPENDENT_SUMS)
  list(APPEND _runtime_options amrex.regtest_reduction=1)
endif()
string(REPLACE "|" ";" _tile_sizes "${TILE_SIZES}")
list(LENGTH _tile_sizes _ntile_sizes)
math(EXPR _last "${_ntile_sizes} - 1")
list(GET _tile_sizes ${_last} _threaded_tile_size)
set(_untiled_size "1024000 1024000 1024000")

# run_case(<name> <exe> <threads> <tile size>) runs the deck in its own directory
function(run_case name exe threads tile_size)
  set(_dir "${WORKING_DIRECTORY}/${name}")
  file(REMOVE_RECURSE "${_dir}")
  file(MAKE_DIRECTORY "${_dir}")
  # the deck's support files (soundings, terrain files, ...) are named relative to
  # the directory the run starts in
  file(GLOB _support LIST_DIRECTORIES false "${WORKING_DIRECTORY}/*")
  if(_support)
    file(COPY ${_support} DESTINATION "${_dir}")
  endif()
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env OMP_NUM_THREADS=${threads} OMP_DYNAMIC=FALSE
            ${_mpi_run} "${exe}" "${INPUT}" ${_runtime_options}
            "fabarray.mfiter_tile_size=${tile_size}"
            erf.plot_file_1=plt erf.check_int=-1
    WORKING_DIRECTORY "${WORKING_DIRECTORY}/${name}"
    OUTPUT_FILE "${_dir}/run.log"
    ERROR_FILE "${_dir}/run.log"
    RESULT_VARIABLE _result)
  if(NOT _result EQUAL 0)
    message(FATAL_ERROR "${name} (${threads} threads, tile size ${tile_size}) failed with "
                        "exit code ${_result}; see ${_dir}/run.log")
  endif()
  if(NOT EXISTS "${_dir}/plt${PLTFILE}/Header")
    message(FATAL_ERROR "${name} wrote no plt${PLTFILE}; see ${_dir}/run.log")
  endif()
  if(OPENMP)
    file(READ "${_dir}/run.log" _log)
    if(NOT _log MATCHES "OMP initialized with ${threads} OMP threads")
      message(FATAL_ERROR "${name} did not run on ${threads} OpenMP threads; see ${_dir}/run.log")
    endif()
  endif()
endfunction()

# compare_case(<name> [<against>]) requires plt<PLTFILE> of <name> to equal that of
# <against> bit for bit; <against> defaults to the untiled one-thread reference
function(compare_case name)
  set(_against reference)
  if(ARGC GREATER 1)
    set(_against "${ARGV1}")
  endif()
  execute_process(
    COMMAND "${CMAKE_COMMAND}" -E env OMP_NUM_THREADS=1
            ${_mpi_one} "${FCOMPARE}" --abort_if_not_all_found --rel_tol 0 --abs_tol 0
            "${WORKING_DIRECTORY}/${_against}/plt${PLTFILE}"
            "${WORKING_DIRECTORY}/${name}/plt${PLTFILE}"
    OUTPUT_FILE "${WORKING_DIRECTORY}/${name}/fcompare.log"
    ERROR_FILE "${WORKING_DIRECTORY}/${name}/fcompare.log"
    RESULT_VARIABLE _result)
  if(NOT _result EQUAL 0)
    file(READ "${WORKING_DIRECTORY}/${name}/fcompare.log" _fc)
    message(STATUS "${_fc}")
    message(FATAL_ERROR "${name} differs from ${_against}; "
                        "see ${WORKING_DIRECTORY}/${name}/fcompare.log")
  endif()
  message(STATUS "RunTilingInvariance: ${name} identical to ${_against}")
endfunction()

# require_tiled(<tile size>) checks that the tile size splits some level-0 box in
# every direction it limits, or the comparison would be with an untiled run
function(require_tiled tile_size)
  set(_cell_h "${WORKING_DIRECTORY}/reference/plt${PLTFILE}/Level_0/Cell_H")
  if(NOT EXISTS "${_cell_h}")
    message(FATAL_ERROR "RunTilingInvariance.cmake: no ${_cell_h}")
  endif()
  separate_arguments(_ts UNIX_COMMAND "${tile_size}")
  file(STRINGS "${_cell_h}" _lines REGEX "^\\(\\(")
  foreach(_d 0 1 2)
    list(GET _ts ${_d} _t)
    if(_t GREATER_EQUAL 1024)
      continue()
    endif()
    math(EXPR _twice "2 * ${_t}")
    set(_split OFF)
    foreach(_line IN LISTS _lines)
      if(_line MATCHES "^\\(\\((-?[0-9]+),(-?[0-9]+),(-?[0-9]+)\\) \\((-?[0-9]+),(-?[0-9]+),(-?[0-9]+)\\)")
        math(EXPR _lo_i "${_d} + 1")
        math(EXPR _hi_i "${_d} + 4")
        math(EXPR _n "${CMAKE_MATCH_${_hi_i}} - ${CMAKE_MATCH_${_lo_i}} + 1")
        if(_n GREATER_EQUAL _twice)
          set(_split ON)
          break()
        endif()
      endif()
    endforeach()
    if(NOT _split)
      message(FATAL_ERROR "RunTilingInvariance.cmake: tile size '${tile_size}' splits no level-0 "
                          "box in direction ${_d}; every box there is narrower than ${_twice} cells. "
                          "Widen the boxes or the domain in the deck, or drop that tile size")
    endif()
  endforeach()
endfunction()

# 1. the reference
run_case(reference "${TEST_EXE}" 1 "${_untiled_size}")

# the reference must be worth comparing with
if(NOT "${VARYING}" STREQUAL "")
  if("${FEXTREMA}" STREQUAL "" OR NOT EXISTS "${FEXTREMA}")
    message(FATAL_ERROR "RunTilingInvariance.cmake: VARYING needs FEXTREMA (got '${FEXTREMA}')")
  endif()
  separate_arguments(_varying UNIX_COMMAND "${VARYING}")
  foreach(_var IN LISTS _varying)
    execute_process(
      COMMAND "${CMAKE_COMMAND}" -E env OMP_NUM_THREADS=1
              ${_mpi_one} "${FEXTREMA}" -v "${_var}" "${WORKING_DIRECTORY}/reference/plt${PLTFILE}"
      OUTPUT_VARIABLE _extrema ERROR_VARIABLE _extrema_err RESULT_VARIABLE _result)
    string(REGEX REPLACE "\n[0-9]+:[ \t]*" "\n " _extrema "\n${_extrema}")
    if(NOT _result EQUAL 0 OR
       NOT "${_extrema}" MATCHES "\n ${_var}[ \t]+([^ \t\n]+)[ \t]+([^ \t\n]+)[ \t]*\n")
      message(FATAL_ERROR "fextrema could not read ${_var} from the reference:\n${_extrema}${_extrema_err}")
    endif()
    if(NOT CMAKE_MATCH_1 LESS CMAKE_MATCH_2)
      message(FATAL_ERROR "${_var} is uniform (${CMAKE_MATCH_1}) in the reference, so its "
                          "agreement is vacuous; change the deck so it varies")
    endif()
  endforeach()
endif()

# 2. tile sizes on one thread
foreach(_ts IN LISTS _tile_sizes)
  require_tiled("${_ts}")
  string(REPLACE " " "_" _tag "${_ts}")
  run_case("tiled_${_tag}" "${TEST_EXE}" 1 "${_ts}")
  if(NOT TILE_DEPENDENT_SUMS)
    compare_case("tiled_${_tag}")
  endif()
endforeach()

# 3. threads
if(OPENMP)
  string(REPLACE " " "_" _tag "${_threaded_tile_size}")
  foreach(_r RANGE 1 ${REPEATS})
    run_case("threads${THREADS}_${_tag}_run${_r}" "${TEST_EXE}" ${THREADS} "${_threaded_tile_size}")
    if(TILE_DEPENDENT_SUMS)
      compare_case("threads${THREADS}_${_tag}_run${_r}" "tiled_${_tag}")
    else()
      compare_case("threads${THREADS}_${_tag}_run${_r}")
    endif()
  endforeach()
else()
  message(STATUS "RunTilingInvariance: not an OpenMP build; thread-count runs skipped")
endif()

# 4. the code before the change
if(NOT "$ENV{ERF_TILING_REFERENCE_EXE}" STREQUAL "")
  set(_old "$ENV{ERF_TILING_REFERENCE_EXE}")
  if(NOT EXISTS "${_old}")
    message(FATAL_ERROR "ERF_TILING_REFERENCE_EXE=${_old} does not exist")
  endif()
  run_case(reference_exe "${_old}" 1 "${_untiled_size}")
  compare_case(reference_exe)
  if(TILE_DEPENDENT_SUMS)
    foreach(_ts IN LISTS _tile_sizes)
      string(REPLACE " " "_" _tag "${_ts}")
      run_case("reference_exe_tiled_${_tag}" "${_old}" 1 "${_ts}")
      compare_case("reference_exe_tiled_${_tag}" "tiled_${_tag}")
    endforeach()
  endif()
endif()
