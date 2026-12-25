# Run the TwoStream_SEBAlbedo deck (erf.radiation.seb_albedo_saturated and
# seb_albedo_sun_angle) in the legs below, and check them with check_two_stream_seb_albedo.py
# (see Tests/test_files/TwoStream_SEBAlbedo/README.md):
#   off          both inputs left out: the one albedo of before;
#   wet          the deck as it is;
#   restart      the wet leg checkpointed half-way and restarted: its last 2D plotfile equals
#                the wet leg's;
#   calendar     the sun of a date and a place in place of the fixed one;
#   two_level    the wet leg with a level 1 made half-way over the middle half of x;
#   veg_off, veg the TwoStream_SEBLeafAreaDate deck (cropland grass on the same loam) without
#                and with both inputs;
#   veg_diffuse, veg_restart  the same with scattering, straight and across a restart, where
#                the canopy resistance reads the shortwave down of the checkpoint;
#   nest         the TwoStream_PrognosticSEBShallowNestSurfaceLayer deck with both inputs and
#                scattering: a nest whose balance takes its parent's beam and diffuse light.
# -DX= defines X as empty, so test for a value, not for DEFINED
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

set(me "RunTwoStreamSEBAlbedo.cmake")
foreach(arg NRANKS TEST_EXE INPUT VEG_INPUT NEST_INPUT WORKING_DIRECTORY FCOMPARE PYTHON_EXE CHECKER)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "${me}: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "${me}: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}" CONTEXT "${me}: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}" CONTEXT "${me}: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "${me}")

# Make WORKING_DIRECTORY/<leg> anew, with the sounding the deck reads from where it runs.
function(make_leg leg deck)
    get_filename_component(_input_dir "${deck}" DIRECTORY)
    file(REMOVE_RECURSE "${WORKING_DIRECTORY}/${leg}")
    file(MAKE_DIRECTORY "${WORKING_DIRECTORY}/${leg}")
    file(COPY "${_input_dir}/input_sounding" DESTINATION "${WORKING_DIRECTORY}/${leg}")
endfunction()

function(run_in leg log deck steps)
    set(dir "${WORKING_DIRECTORY}/${leg}")
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${deck} max_step=${steps} ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/${log}"
        ERROR_FILE "${dir}/${log}"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "${me}: the ${leg} run failed: ${_result} (see ${dir}/${log})")
    endif()
endfunction()

function(check mode)
    execute_process(
        COMMAND "${PYTHON_EXE}" "${CHECKER}" ${mode} ${ARGN}
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_VARIABLE _out
        ERROR_VARIABLE _out
        RESULT_VARIABLE _result)
    message("${_out}")
    file(APPEND "${WORKING_DIRECTORY}/checker.log" "${mode} ${ARGN}\n${_out}\n")
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "${me}: the ${mode} check failed")
    endif()
endfunction()

function(same_plotfile leg_a leg_b file)
    execute_process(
        COMMAND ${FCOMPARE} --abort_if_not_all_found
                "${WORKING_DIRECTORY}/${leg_a}/${file}" "${WORKING_DIRECTORY}/${leg_b}/${file}"
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_FILE "${WORKING_DIRECTORY}/${leg_b}/fcompare.log"
        ERROR_FILE "${WORKING_DIRECTORY}/${leg_b}/fcompare.log"
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        file(READ "${WORKING_DIRECTORY}/${leg_b}/fcompare.log" _out)
        message(FATAL_ERROR "${me}: ${file} of ${leg_b} differs from that of ${leg_a}:\n${_out}")
    endif()
endfunction()

file(REMOVE "${WORKING_DIRECTORY}/checker.log")

# The deck without the two inputs: they are commented out of a copy, so the run is that of a
# deck that never names them.
make_leg(off ${INPUT})
file(READ "${INPUT}" _deck)
string(REGEX REPLACE "\nerf\\.radiation\\.seb_albedo_[a-z_]+ *=" "\n# &" _deck "${_deck}")
string(REPLACE "# \nerf." "# erf." _deck "${_deck}")
file(WRITE "${WORKING_DIRECTORY}/off/off.i" "${_deck}")
run_in(off simulation.log "${WORKING_DIRECTORY}/off/off.i" 3)
check(off --dir "${WORKING_DIRECTORY}/off" --steps 3)

make_leg(wet ${INPUT})
run_in(wet simulation.log ${INPUT} 10)
check(wet --dir "${WORKING_DIRECTORY}/wet" --off "${WORKING_DIRECTORY}/off" --branches)

make_leg(restart ${INPUT})
run_in(restart checkpoint.log ${INPUT} 5 erf.check_int=5)
run_in(restart restart.log ${INPUT} 10 erf.restart=chk00005)
same_plotfile(wet restart plt2d00010)

make_leg(calendar ${INPUT})
run_in(calendar simulation.log ${INPUT} 1 "start_datetime=\"2026-04-01 15:00:00\""
       erf.fixed_solar_zenith_angle=-1.0 erf.rad_cons_lat=40.0 erf.rad_cons_lon=-105.0)
check(calendar --dir "${WORKING_DIRECTORY}/calendar")

# Level 1 over the middle half of x, the whole depth, made after step 5 and regridded every
# step, without subcycling.
make_leg(two_level ${INPUT})
run_in(two_level simulation.log ${INPUT} 10
       "geometry.prob_extent=800 400 800" "amr.n_cell=8 4 16"
       amr.max_level=1 "amr.ref_ratio_vect=2 2 1" amr.n_error_buf=0 amr.blocking_factor=2
       amr.refine_whole_domain_dir=2 erf.refinement_indicators=patch erf.patch.max_level=1
       "erf.patch.in_box_lo=200.0 0.0" "erf.patch.in_box_hi=600.0 400.0"
       erf.patch.start_time=5.5 erf.regrid_int=1 erf.dt_ref_ratio=1)
check(wet --dir "${WORKING_DIRECTORY}/two_level" --levels 2)

set(albedo erf.radiation.surface_albedo_sw=0.25)
set(both erf.radiation.seb_albedo_saturated=0.15 erf.radiation.seb_albedo_sun_angle=true)
set(vars "erf.plot2d_vars_1=seb_albedo seb_albedo_dir seb_q_sfc seb_sw_net seb_canopy_resistance")
set(scatter erf.radiation.single_scattering_albedo=0.9 erf.radiation.tau_per_layer=0.02)
make_leg(veg_off ${VEG_INPUT})
run_in(veg_off simulation.log ${VEG_INPUT} 3 ${albedo} ${vars})
make_leg(veg ${VEG_INPUT})
run_in(veg simulation.log ${VEG_INPUT} 3 ${albedo} ${both} ${vars})
check(veg --dir "${WORKING_DIRECTORY}/veg" --veg-off "${WORKING_DIRECTORY}/veg_off" --steps 3)

make_leg(veg_diffuse ${VEG_INPUT})
run_in(veg_diffuse simulation.log ${VEG_INPUT} 6 ${albedo} ${both} ${vars} ${scatter})
make_leg(veg_restart ${VEG_INPUT})
run_in(veg_restart checkpoint.log ${VEG_INPUT} 5 ${albedo} ${both} ${vars} ${scatter} erf.check_int=5)
run_in(veg_restart restart.log ${VEG_INPUT} 6 ${albedo} ${both} ${vars} ${scatter} erf.restart=chk00005)
same_plotfile(veg_diffuse veg_restart plt2d00006)

make_leg(nest ${NEST_INPUT})
run_in(nest simulation.log ${NEST_INPUT} 3 ${albedo} ${both} ${scatter}
       erf.radiation.seb_q_sfc_default=0.10 erf.radiation.seb_q_deep_default=0.30
       erf.radiation.seb_moisture_restore_timescale_s=40.0
       "erf.plot2d_vars_1=seb_albedo seb_albedo_dir seb_q_sfc seb_sw_net")
check(nest --dir "${WORKING_DIRECTORY}/nest" --steps 3)
