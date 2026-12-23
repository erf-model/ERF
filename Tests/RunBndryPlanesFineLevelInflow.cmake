cmake_minimum_required(VERSION 3.24)

include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")

# Write boundary planes whose velocity varies along the face, read them in an anelastic run
# on an inflow face that a refined level touches, and require the smallest and the largest
# value of VARIABLE (default divU) in the reader's last plotfile, over both levels, to lie in
# [-TOL, TOL].
#
# divU: the normal momentum of the fine faces on an inflow face is a boundary value (the
# planes, read along the face). When the projection instead balanced the value interpolated
# from the coarse level there, the first fine cells beside the face kept a divergence of the
# size of the difference between the two over a fine cell.
#
# z_velocity, with planes of a steady parallel shear flow and a reader that starts from it:
# the vertical velocity stays zero only if the fine faces on the inflow face carry the
# plane's volume flux over every plane cell. When the normal velocity was interpolated
# linearly between plane cell centers, the fine faces carried a little more than the coarse
# face under them, the coarse level put the plane value back at every step, and the
# difference left through the top of the refined level as a vertical velocity that grew
# with every step.
#
# READER_OPTIONS holds inputs for the reader, with | between them: the faces and the refined
# box. WRITER_OPTIONS, which may be empty, holds inputs for the writer in the same form.

foreach(_required MPIEXEC MPIEXEC_NUMPROC_FLAG NRANKS TEST_EXE FEXTREMA WRITER READER
                  WORKING_DIRECTORY READER_OPTIONS TOL)
  if(NOT DEFINED ${_required} OR "${${_required}}" STREQUAL "")
    message(FATAL_ERROR "RunBndryPlanesFineLevelInflow.cmake requires ${_required}")
  endif()
endforeach()
if(NOT EXISTS "${FEXTREMA}")
  message(FATAL_ERROR "RunBndryPlanesFineLevelInflow.cmake: FEXTREMA=${FEXTREMA} does not exist; "
                      "set the FEXTREMA_EXE cache entry to the amrex_fextrema built "
                      "alongside amrex_fcompare")
endif()

if(NOT DEFINED VARIABLE OR "${VARIABLE}" STREQUAL "")
  set(VARIABLE divU)
endif()

string(REPLACE "|" ";" _reader_options "${READER_OPTIONS}")
string(REPLACE "|" ";" _writer_options "${WRITER_OPTIONS}")

erf_mpi_launcher_command(_mpi_run
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunBndryPlanesFineLevelInflow.cmake")
erf_mpi_launcher_command(_mpi_one
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS 1
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunBndryPlanesFineLevelInflow.cmake")

file(REMOVE_RECURSE "${WORKING_DIRECTORY}/BndryFiles")
file(GLOB _stale "${WORKING_DIRECTORY}/plt*" "${WORKING_DIRECTORY}/chk*")
if(_stale)
  file(REMOVE_RECURSE ${_stale})
endif()

execute_process(
  COMMAND ${_mpi_run} "${TEST_EXE}" "${WRITER}" ${_writer_options} amrex.call_addr2line=0
  WORKING_DIRECTORY "${WORKING_DIRECTORY}"
  OUTPUT_FILE "${WORKING_DIRECTORY}/writer.log"
  ERROR_FILE "${WORKING_DIRECTORY}/writer.log"
  RESULT_VARIABLE _result)
if(NOT _result EQUAL 0)
  message(FATAL_ERROR "the plane writer failed (${_result}); see ${WORKING_DIRECTORY}/writer.log")
endif()

# The reader runs two steps on one level and writes a checkpoint; the run restarted from it
# makes the refined level at its first regrid, as a run that adds a refined level to a spun-up
# coarse solution does
execute_process(
  COMMAND ${_mpi_run} "${TEST_EXE}" "${READER}" ${_reader_options} amr.max_level=0 max_step=2
          erf.check_file=chk erf.check_int=2 erf.plot_int_1=-1 amrex.call_addr2line=0
  WORKING_DIRECTORY "${WORKING_DIRECTORY}"
  OUTPUT_FILE "${WORKING_DIRECTORY}/reader_one_level.log"
  ERROR_FILE "${WORKING_DIRECTORY}/reader_one_level.log"
  RESULT_VARIABLE _result)
if(NOT _result EQUAL 0)
  message(FATAL_ERROR "the one-level leg of the plane reader failed (${_result}); "
                      "see ${WORKING_DIRECTORY}/reader_one_level.log")
endif()

execute_process(
  COMMAND ${_mpi_run} "${TEST_EXE}" "${READER}" ${_reader_options} erf.restart=chk00002
          erf.regrid_int=1 amrex.call_addr2line=0
  WORKING_DIRECTORY "${WORKING_DIRECTORY}"
  OUTPUT_FILE "${WORKING_DIRECTORY}/reader.log"
  ERROR_FILE "${WORKING_DIRECTORY}/reader.log"
  RESULT_VARIABLE _result)
if(NOT _result EQUAL 0)
  message(FATAL_ERROR "the plane reader failed (${_result}); see ${WORKING_DIRECTORY}/reader.log")
endif()

file(GLOB _plts LIST_DIRECTORIES true "${WORKING_DIRECTORY}/plt*")
list(SORT _plts)
list(LENGTH _plts _nplt)
if(_nplt EQUAL 0)
  message(FATAL_ERROR "the plane reader wrote no plotfile; see ${WORKING_DIRECTORY}/reader.log")
endif()
list(GET _plts -1 _plt)
if(NOT EXISTS "${_plt}/Level_1")
  message(FATAL_ERROR "${_plt} has no refined level, so the test checks nothing")
endif()

execute_process(
  COMMAND ${_mpi_one} "${FEXTREMA}" -v ${VARIABLE} "${_plt}"
  WORKING_DIRECTORY "${WORKING_DIRECTORY}"
  OUTPUT_VARIABLE _extrema
  ERROR_VARIABLE _extrema_err
  RESULT_VARIABLE _result)
file(WRITE "${WORKING_DIRECTORY}/fextrema.log" "${_extrema}${_extrema_err}")
# Some launchers label task output with a per-line "<rank>: " prefix; strip it.
string(REGEX REPLACE "\n[0-9]+:[ \t]*" "\n " _extrema "\n${_extrema}")
# fextrema prints one line per variable: " name   min   max"
if(NOT _result EQUAL 0 OR
   NOT "${_extrema}" MATCHES "\n ${VARIABLE}[ \t]+([^ \t\n]+)[ \t]+([^ \t\n]+)[ \t]*\n")
  message(FATAL_ERROR "fextrema could not read ${VARIABLE} from ${_plt}; "
                      "see ${WORKING_DIRECTORY}/fextrema.log")
endif()
set(_min "${CMAKE_MATCH_1}")
set(_max "${CMAKE_MATCH_2}")
if(VARIABLE STREQUAL "divU")
  set(_unit "1/s")
  set(_reason "the velocity beside the inflow face of the refined level is not divergence-free")
else()
  set(_unit "m/s")
  set(_reason "the flux of the refined level through the inflow face is not the flux of the planes")
endif()
# Written so that a value that is not a number (nan, inf, text) fails: CMake's
# LESS and GREATER are both false for it.
if(NOT (_min GREATER_EQUAL -${TOL} AND _max LESS_EQUAL ${TOL}))
  message(FATAL_ERROR "${VARIABLE} lies in [${_min}, ${_max}] ${_unit}, outside [-${TOL}, ${TOL}]: "
                      "${_reason}")
endif()
message(STATUS "${VARIABLE} lies in [${_min}, ${_max}] ${_unit}, inside [-${TOL}, ${TOL}]")
