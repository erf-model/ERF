include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")

if(NOT DEFINED TEST_EXE OR NOT DEFINED INPUT OR
   NOT DEFINED WORKING_DIRECTORY OR NOT DEFINED SIMULATION_LOG OR
   NOT DEFINED CHECKER_LOG OR NOT DEFINED CHECKER OR NOT DEFINED PLOTFILE)
    message(FATAL_ERROR "RunTwoStreamRadiation.cmake missing required argument")
endif()

# Build the launcher prefix. A build without MPI passes an empty MPIEXEC, in
# which case the executables are run directly instead of through a launcher.
function(two_stream_launcher nranks out_var)
    erf_mpi_launcher_command(launcher
        LAUNCHER "${MPIEXEC}"
        NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
        NRANKS ${nranks}
        PREFLAGS "${MPIEXEC_PREFLAGS}"
        CONTEXT "RunTwoStreamRadiation.cmake")
    set(${out_var} "${launcher}" PARENT_SCOPE)
endfunction()

# Echo a log to the test output so a CI failure is diagnosable without having
# to fetch the attached files.
function(two_stream_report_log label path)
    if(EXISTS "${path}")
        file(READ "${path}" contents)
        message(STATUS "---- ${label} (${path}) ----\n${contents}\n---- end ${label} ----")
    else()
        message(STATUS "---- ${label}: ${path} was never written ----")
    endif()
endfunction()

if(NOT DEFINED NRANKS OR "${NRANKS}" STREQUAL "")
    set(NRANKS 1)
endif()

# Extra command-line inputs for the simulation (optional).
if(DEFINED RUNTIME_OPTIONS AND NOT "${RUNTIME_OPTIONS}" STREQUAL "")
    separate_arguments(runtime_options NATIVE_COMMAND "${RUNTIME_OPTIONS}")
else()
    set(runtime_options "")
endif()

# The domain-mean diagnostics CSV must not depend on the decomposition: the
# NRANKS run writes one file, a 1-rank run of the same deck writes another,
# and the two must match byte for byte. Rank-local means (no MPI reduction)
# fail this whenever the columns differ, as they do over terrain.
set(diag_nranks "${WORKING_DIRECTORY}/radiation_diag_np${NRANKS}.dat")
set(diag_serial "${WORKING_DIRECTORY}/radiation_diag_np1.dat")
file(REMOVE "${diag_nranks}" "${diag_serial}")
set(diag_options erf.radiation.diag_csv_enable=true erf.radiation.diag_enable=true)

two_stream_launcher(${NRANKS} simulation_launcher)
execute_process(
    COMMAND ${simulation_launcher} ${TEST_EXE} ${INPUT} ${runtime_options}
            ${diag_options} erf.radiation.diag_file=${diag_nranks}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${SIMULATION_LOG}"
    ERROR_FILE "${SIMULATION_LOG}"
    RESULT_VARIABLE simulation_result)
if(NOT simulation_result EQUAL 0)
    two_stream_report_log("simulation log" "${SIMULATION_LOG}")
    message(FATAL_ERROR "TwoStream radiation simulation failed: ${simulation_result}")
endif()

if(NRANKS GREATER 1)
    two_stream_launcher(1 serial_launcher)
    execute_process(
        COMMAND ${serial_launcher} ${TEST_EXE} ${INPUT} ${runtime_options}
                ${diag_options} erf.radiation.diag_file=${diag_serial}
                erf.plot_int_1=-1 erf.plot2d_int_1=-1
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_FILE "${SIMULATION_LOG}.np1"
        ERROR_FILE "${SIMULATION_LOG}.np1"
        RESULT_VARIABLE serial_result)
    if(NOT serial_result EQUAL 0)
        two_stream_report_log("1-rank simulation log" "${SIMULATION_LOG}.np1")
        message(FATAL_ERROR "TwoStream radiation 1-rank simulation failed: ${serial_result}")
    endif()
    execute_process(
        COMMAND ${CMAKE_COMMAND} -E compare_files "${diag_nranks}" "${diag_serial}"
        RESULT_VARIABLE csv_result)
    if(NOT csv_result EQUAL 0)
        two_stream_report_log("${NRANKS}-rank diagnostics" "${diag_nranks}")
        two_stream_report_log("1-rank diagnostics" "${diag_serial}")
        message(FATAL_ERROR "TwoStream radiation diagnostics differ between ${NRANKS} ranks and 1 rank")
    endif()
endif()

# Levels to run the column check on, as a comma-separated string; default "0". Tests name
# them as a CMake list (CHECK_LEVELS 0 1) and add_test_two_stream_radiation joins them with
# commas on the way here -- one spelling per layer, and the comma is why:
# not just the coarse one's; each level gets the same assertions. Comma rather
# than semicolon because a semicolon in a -D argument is split when the
# COMMAND is built, which silently reduced this to level 0 only.
if(NOT DEFINED CHECK_LEVELS OR "${CHECK_LEVELS}" STREQUAL "")
    set(CHECK_LEVELS "0")
endif()
string(REPLACE "," ";" check_level_list "${CHECK_LEVELS}")
# Levels required to appear in the diagnostics CSV; defaults to the checked levels.
if(NOT DEFINED DIAG_LEVELS OR "${DIAG_LEVELS}" STREQUAL "")
    set(DIAG_LEVELS "${CHECK_LEVELS}")
endif()
string(REPLACE "," ";" diag_level_list "${DIAG_LEVELS}")
message(STATUS "TwoStream column check will run on level(s): ${check_level_list}")

set(slm_shortwave_args "")
if((DEFINED SLM_SHORTWAVE_COMPONENTS AND NOT "${SLM_SHORTWAVE_COMPONENTS}" STREQUAL "") OR
   (DEFINED SLM_SHORTWAVE_TOTAL AND NOT "${SLM_SHORTWAVE_TOTAL}" STREQUAL ""))
    if(NOT DEFINED SLM_SHORTWAVE_COMPONENTS OR NOT DEFINED SLM_SHORTWAVE_TOTAL OR
       "${SLM_SHORTWAVE_COMPONENTS}" STREQUAL "" OR "${SLM_SHORTWAVE_TOTAL}" STREQUAL "")
        message(FATAL_ERROR
            "SLM_SHORTWAVE_COMPONENTS and SLM_SHORTWAVE_TOTAL must be given together")
    endif()
    list(APPEND slm_shortwave_args "${SLM_SHORTWAVE_COMPONENTS}" "${SLM_SHORTWAVE_TOTAL}")
endif()

# The diagnostics CSV must actually carry a row for every level that was checked.
#
# The 1-rank vs NRANKS byte-comparison above cannot see this: it passes just as well if
# every fine-level row is dropped in both runs, which is precisely the defect the per-level
# writer fixes (one shared writer deduplicates on (step, call_site, time), which every level
# reports identically). So assert the content, not only that two runs agree.
# A missing file is a failure, not a skip: the runner forces
# erf.radiation.diag_csv_enable=true above, so no file at all means the writer produced
# nothing -- a superset of the defect this block exists to catch, and exactly the "passes
# vacuously" mode the CHECK_LEVELS plumbing was fixed for.
if(NOT EXISTS "${diag_nranks}")
    message(FATAL_ERROR
        "TwoStream diagnostics CSV ${diag_nranks} was not written, though the runner forces "
        "erf.radiation.diag_csv_enable=true; the diagnostics writer produced nothing")
endif()
file(STRINGS "${diag_nranks}" diag_lines)
list(POP_FRONT diag_lines diag_header)
if(NOT diag_header MATCHES ",level$")
    message(FATAL_ERROR
        "TwoStream diagnostics CSV header does not end with the level column: ${diag_header}")
endif()
foreach(check_level IN LISTS diag_level_list)
    set(found_level FALSE)
    foreach(row IN LISTS diag_lines)
        if(row MATCHES ",${check_level}$")
            set(found_level TRUE)
            break()
        endif()
    endforeach()
    if(NOT found_level)
        message(FATAL_ERROR
            "TwoStream diagnostics CSV has no row for level ${check_level}; the per-level "
            "writer is not emitting one row set per level")
    endif()
endforeach()
message(STATUS "TwoStream diagnostics CSV carries rows for level(s): ${diag_level_list}")

two_stream_launcher(1 checker_launcher)
foreach(check_level IN LISTS check_level_list)
    set(level_log "${CHECKER_LOG}.lev${check_level}")
    execute_process(
        COMMAND ${checker_launcher} ${CHECKER} ${PLOTFILE} ${check_level} ${slm_shortwave_args}
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_FILE "${level_log}"
        ERROR_FILE "${level_log}"
        RESULT_VARIABLE checker_result)
    # Keep the un-suffixed log too, so an existing single-level test's attached
    # file name still resolves.
    configure_file("${level_log}" "${CHECKER_LOG}" COPYONLY)
    if(NOT checker_result EQUAL 0)
        two_stream_report_log("checker log (level ${check_level})" "${level_log}")
        message(FATAL_ERROR
            "TwoStream radiation column check failed at level ${check_level}: ${checker_result}")
    endif()
endforeach()

# The prognostic surface state, when the deck asks for it. average_down leaves each coarse
# cell holding the mean of the fine cells above it; the checker asserts that equality on a
# 1-d slice (the companion case varies in x only, so one slice carries the whole field).
# Run last, so a failure here is not confused with a failure of the column checks above.
if(DEFINED SEB_PARITY_PLOTFILE AND NOT "${SEB_PARITY_PLOTFILE}" STREQUAL "")
    foreach(required PYTHON_EXE SEB_PARITY_CHECKER FEXTRACT)
        if(NOT DEFINED ${required} OR "${${required}}" STREQUAL "")
            message(FATAL_ERROR
                "SEB_PARITY_PLOTFILE was given but ${required} is empty; the parity check "
                "would be skipped silently")
        endif()
    endforeach()
    set(seb_parity_log "${CHECKER_LOG}.seb_parity")
    set(seb_fail_message "the coarse surface state is not the average of the fine one, so "
                         "the levels disagree about the ground they share")
    set(seb_nest_arg "")
    if(NOT "${SEB_NEST_LIKE_UNCOVERED}" STREQUAL "")
        set(seb_nest_arg --nest-like-uncovered ${SEB_NEST_LIKE_UNCOVERED})
        set(seb_fail_message "the shallow nest skin does not follow the uncovered coarse "
                             "skin (its surface energy balance did not run on the "
                             "parent's fluxes), or is not averaged down")
    endif()
    # With erf.radiation.seb_surface_layer_uses_skin: the surface layer's t_surf must be
    # the skin of the output one step before, as a potential temperature.
    set(seb_skin_sl_arg "")
    if(DEFINED SEB_SKIN_TO_SURFACE_LAYER_FROM AND NOT "${SEB_SKIN_TO_SURFACE_LAYER_FROM}" STREQUAL "")
        set(seb_skin_sl_arg --skin-to-surface-layer ${SEB_SKIN_TO_SURFACE_LAYER_FROM}
                            --most-surf-temp ${SEB_MOST_SURF_TEMP})
        list(APPEND seb_fail_message ", or the surface layer does not take its surface "
                                     "temperature from the skin of its own level")
    endif()
    set(seb_created_arg "")
    if(DEFINED SEB_CREATED_FROM AND NOT "${SEB_CREATED_FROM}" STREQUAL "")
        set(seb_created_arg --created-from ${SEB_CREATED_FROM})
        set(seb_fail_message "a fine level created mid-run did not start from the surface "
                             "its parent had reached")
    endif()
    set(seb_regridded_arg "")
    if(DEFINED SEB_REGRIDDED_FROM AND NOT "${SEB_REGRIDDED_FROM}" STREQUAL "")
        set(seb_regridded_arg --regridded-from ${SEB_REGRIDDED_FROM})
        set(seb_fail_message "a regrid that moved the fine level did not keep its surface "
                             "state, or did not start the newly covered cells from the parent")
    endif()
    execute_process(
        COMMAND ${PYTHON_EXE} ${SEB_PARITY_CHECKER}
                --plotfile ${SEB_PARITY_PLOTFILE}
                --fextract ${FEXTRACT}
                --tol ${SEB_PARITY_TOL}
                ${seb_nest_arg}
                ${seb_skin_sl_arg}
                ${seb_created_arg}
                ${seb_regridded_arg}
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_FILE "${seb_parity_log}"
        ERROR_FILE "${seb_parity_log}"
        RESULT_VARIABLE seb_parity_result)
    two_stream_report_log("SEB parity check" "${seb_parity_log}")
    # The checker separates the two: 1 means it compared the levels and they disagree,
    # 2 means it could not make the comparison at all (missing field, mismatched level
    # coverage, or a field so uniform that agreeing would prove nothing). Reporting a 2 as
    # a parity failure would send the reader after the wrong defect.
    if(seb_parity_result EQUAL 1)
        message(FATAL_ERROR
            "TwoStream prognostic SEB parity check failed: " ${seb_fail_message})
    elseif(NOT seb_parity_result EQUAL 0)
        message(FATAL_ERROR
            "TwoStream prognostic SEB parity check could not run (${seb_parity_result}); see "
            "the checker log above -- this is a broken check, not a parity failure")
    endif()
endif()
