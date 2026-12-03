# Run the RRTMGP_SEBHeldDown deck (RRTMGP driving the force-restore ground, RRTMGP every
# third step) and check the legs with check_rrtmgp_seb_held_down.py:
#   coupled  the deck: the surface layer takes the ground's skin;
#   restart  the deck checkpointed at step 4, between two RRTMGP calls, and restarted: its
#            last 2D and 3D plotfiles equal the coupled leg's (the held down fluxes are
#            checkpointed);
#   wall     no surface layer (zlo SlipWall): RRTMGP's lower boundary is the ground alone,
#            with no land-surface model and no surface layer;
#   snow     the coupled leg on snow (seb_snow_enable, 50 kg/m^2 at the start): RRTMGP's
#            albedo at each call, the first included, is the ground's snow-covered one;
#   snow_restart  the snow leg checkpointed at step 3, an RRTMGP call, and restarted: its
#            last plotfiles equal the snow leg's.
# -DX= defines X as empty, so test for a value, not for DEFINED
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FCOMPARE PYTHON_EXE CHECKER RRTMGP_ROOT)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunRRTMGPSEBHeldDown.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunRRTMGPSEBHeldDown.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunRRTMGPSEBHeldDown.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunRRTMGPSEBHeldDown.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunRRTMGPSEBHeldDown.cmake")

get_filename_component(input_dir "${INPUT}" DIRECTORY)

# Make WORKING_DIRECTORY/<name> with the sounding and RRTMGP's tables (from the RRTMGP
# submodule); FRESH empties it first.
function(prepare name fresh)
    set(dir "${WORKING_DIRECTORY}/${name}")
    if(NOT fresh)
        return()
    endif()
    file(REMOVE_RECURSE "${dir}")
    file(MAKE_DIRECTORY "${dir}/radiation_data")
    file(COPY "${input_dir}/input_sounding" DESTINATION "${dir}")
    foreach(path rrtmgp/data/rrtmgp-data-sw-g224-2018-12-04.nc
                 rrtmgp/data/rrtmgp-data-lw-g256-2018-12-04.nc
                 extensions/cloud_optics/rrtmgp-cloud-optics-coeffs-sw.nc
                 extensions/cloud_optics/rrtmgp-cloud-optics-coeffs-lw.nc)
        get_filename_component(fname "${path}" NAME)
        if(NOT EXISTS "${RRTMGP_ROOT}/${path}")
            message(FATAL_ERROR "RunRRTMGPSEBHeldDown.cmake: no ${RRTMGP_ROOT}/${path}; "
                                "check out the RRTMGP submodule")
        endif()
        file(CREATE_LINK "${RRTMGP_ROOT}/${path}" "${dir}/radiation_data/${fname}"
             SYMBOLIC RESULT link_result)
        if(NOT link_result STREQUAL "0")
            message(FATAL_ERROR "RunRRTMGPSEBHeldDown.cmake: cannot link ${fname}: ${link_result}")
        endif()
    endforeach()
endfunction()

# Run the deck in WORKING_DIRECTORY/<name>, writing <log>; extra inputs after log.
function(run_in name log fresh)
    prepare(${name} ${fresh})
    set(dir "${WORKING_DIRECTORY}/${name}")
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${INPUT} ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/${log}"
        ERROR_FILE "${dir}/${log}"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunRRTMGPSEBHeldDown.cmake: the ${name} run failed: ${_result} (see ${dir}/${log})")
    endif()
endfunction()

# fcompare the last 2D and 3D plotfiles of the straight leg <straight> and the restarted <restarted>.
function(compare_last straight restarted)
    foreach(last sfc00007 plt00007)
        execute_process(
            COMMAND ${FCOMPARE} --abort_if_not_all_found
                    "${WORKING_DIRECTORY}/${straight}/${last}" "${WORKING_DIRECTORY}/${restarted}/${last}"
            WORKING_DIRECTORY "${WORKING_DIRECTORY}"
            OUTPUT_FILE "${WORKING_DIRECTORY}/${restarted}/fcompare_${last}.log"
            ERROR_FILE "${WORKING_DIRECTORY}/${restarted}/fcompare_${last}.log"
            RESULT_VARIABLE fcompare_result)
        if(NOT fcompare_result EQUAL 0)
            file(READ "${WORKING_DIRECTORY}/${restarted}/fcompare_${last}.log" fcompare_output)
            message(FATAL_ERROR "RunRRTMGPSEBHeldDown.cmake: the ${restarted} leg's ${last} differs from "
                                "the ${straight} leg's:\n${fcompare_output}")
        endif()
    endforeach()
endfunction()

run_in(coupled simulation.log TRUE)

# Checkpointed at step 4: the restart's first step (RRTMGP's step 4) is not an RRTMGP call,
# so the ground takes the held values from the checkpoint.
run_in(restart checkpoint.log TRUE max_step=4 erf.check_int=4 erf.check_file=chk)
run_in(restart restart.log FALSE erf.restart=chk00004)
compare_last(coupled restart)

# No surface layer: the ground takes the scalar defaults for H and LE, and RRTMGP's lower
# boundary is the ground's skin, emissivity and albedo alone.
run_in(wall simulation.log TRUE zlo.type=SlipWall erf.radiation.seb_surface_layer_uses_skin=false)

set(snow_inputs erf.radiation.seb_snow_enable=true
    erf.radiation.seb_snow_initial_swe_kg_m2=50.0
    erf.radiation.seb_precipitation_source=microphysics
    erf.radiation.seb_soil_porosity=0.45)
run_in(snow simulation.log TRUE ${snow_inputs})

# The snow leg checkpointed at step 3, an RRTMGP call, and restarted: the restart's first
# step calls RRTMGP with the ground's checkpointed skin, snow and albedo as its lower
# boundary, and its last plotfiles equal the snow leg's.
run_in(snow_restart checkpoint.log TRUE ${snow_inputs} max_step=3 erf.check_int=3 erf.check_file=chk)
run_in(snow_restart restart.log FALSE ${snow_inputs} erf.restart=chk00003)
compare_last(snow snow_restart)

execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" "${WORKING_DIRECTORY}"
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${WORKING_DIRECTORY}/checker.log"
    ERROR_FILE "${WORKING_DIRECTORY}/checker.log"
    RESULT_VARIABLE checker_result)
file(READ "${WORKING_DIRECTORY}/checker.log" checker_output)
message(STATUS "${checker_output}")
if(NOT checker_result EQUAL 0)
    message(FATAL_ERROR "RunRRTMGPSEBHeldDown.cmake: check_rrtmgp_seb_held_down.py failed")
endif()
