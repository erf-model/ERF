# CTest driver of TwoStream_SEBTerrainShading: the terrain's shadow and the slope
# (erf.topo_shading, erf.slope_rad) on the two-stream force-restore ground.
#
# Legs (each in WORKING_DIRECTORY/<leg>):
#   on, off     the ridge deck with and without the two inputs, one step: the net shortwave of
#               each column differs by (1 - albedo) times the change of the direct shortwave
#               down that the correction writes (surface_sw_flux_dn - unshaded_sw_flux_dn);
#   slope       erf.slope_rad alone: no column is in the terrain's shadow, and the factor is the
#               incidence over the flat cosine;
#   run, restart  with the inputs, STEPS steps straight and restarted from the checkpoint of
#               step STEPS / 2: the last 2D plotfiles equal (fcompare);
#   bld_on, bld_off  the pair with the immersed buildings of buildings.txt in both legs
#               (erf.ibseb.two_stream_buildings): a footprint takes no shortwave, and the
#               beam goes once in a building's shadow, also on the slope facing the sun;
#   lev_on, lev_off  the pair with a level 1 over the ridge that spans the column, made at
#               the start and subcycled: the relation on level 1;
#   rrtmgp_on, rrtmgp_off  with RRTMGP_INPUT (given only in NetCDF builds with RRTMGP's
#               tables under RRTMGP_ROOT), the pair with RRTMGP: the ground holds the
#               corrected shortwave down;
#   rrtmgp_held, rrtmgp_restart  RRTMGP every third step, 4 steps straight and restarted from
#               the checkpoint of step 3: the held shortwave is the corrected one, and the
#               last 2D plotfiles equal (fcompare).
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FCOMPARE PYTHON_EXE CHECKER STEPS)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunTwoStreamSEBTerrainShading.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunTwoStreamSEBTerrainShading.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBTerrainShading.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBTerrainShading.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTwoStreamSEBTerrainShading.cmake")

get_filename_component(input_dir "${INPUT}" DIRECTORY)
set(both erf.topo_shading=true erf.slope_rad=true)
set(vars "erf.plot2d_vars_1=seb_t_sfc seb_sw_net seb_albedo topographic_shadow surface_direct_factor terrain_incidence unshaded_sw_flux_dn surface_sw_flux_dn")

function(run_in name log deck steps)
    set(dir "${WORKING_DIRECTORY}/${name}")
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${deck} max_step=${steps} ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/${log}"
        ERROR_FILE "${dir}/${log}"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBTerrainShading.cmake: the ${name} run failed: ${_result} (see ${dir}/${log})")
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
        message(FATAL_ERROR "RunTwoStreamSEBTerrainShading.cmake: the ${mode} check failed")
    endif()
endfunction()

file(REMOVE "${WORKING_DIRECTORY}/checker.log")
set(legs on off slope run restart bld_on bld_off lev_on lev_off)
if(NOT "${RRTMGP_INPUT}" STREQUAL "")
    list(APPEND legs rrtmgp_on rrtmgp_off rrtmgp_held rrtmgp_restart)
endif()
# The deck reads input_sounding and terrain.txt from where it runs.
foreach(leg IN LISTS legs)
    file(REMOVE_RECURSE "${WORKING_DIRECTORY}/${leg}")
    file(MAKE_DIRECTORY "${WORKING_DIRECTORY}/${leg}")
    file(COPY "${input_dir}/input_sounding" "${input_dir}/terrain.txt" "${input_dir}/buildings.txt"
         DESTINATION "${WORKING_DIRECTORY}/${leg}")
endforeach()

run_in(on simulation.log ${INPUT} 1 ${both} "${vars}")
run_in(off simulation.log ${INPUT} 1 "erf.plot2d_vars_1=seb_t_sfc seb_sw_net seb_albedo")
check(pair --on "${WORKING_DIRECTORY}/on" --off "${WORKING_DIRECTORY}/off" --shadow)

run_in(slope simulation.log ${INPUT} 1 erf.slope_rad=true "${vars}")
check(pair --on "${WORKING_DIRECTORY}/slope" --off "${WORKING_DIRECTORY}/off" --no-shadow)

set(bld erf.buildings_type=ImmersedForcing erf.buildings_file_name=buildings.txt
        eb2.small_volfrac=0.005 eb2.cover_multiple_cuts=1
        erf.ibseb.enable=true erf.ibseb.prognostic=false erf.ibseb.csv_int=-1
        erf.ibseb.T_skin_init=300.0 erf.ibseb.T_interior=293.0 erf.ibseb.n_slab_layers=2
        erf.ibseb.radiation=two_stream erf.ibseb.sun_mode=fixed
        erf.ibseb.sun_zenith_deg=69.51268488 erf.ibseb.sun_azimuth_deg=90.0)
# seb_surface_heat_capacity is -999 where the balance does not run (a building's footprint or water;
# the deck has no water): the checker finds the footprints by it.
set(bvars "erf.plot2d_vars_1=seb_sw_net seb_albedo ibseb_ground_shadow seb_surface_heat_capacity surface_direct_factor unshaded_sw_flux_dn surface_sw_flux_dn")
run_in(bld_on simulation.log ${INPUT} 1 ${both} ${bld} "${bvars}")
run_in(bld_off simulation.log ${INPUT} 1 ${bld} "erf.plot2d_vars_1=seb_sw_net seb_albedo ibseb_ground_shadow seb_surface_heat_capacity")
check(buildings --on "${WORKING_DIRECTORY}/bld_on" --off "${WORKING_DIRECTORY}/bld_off")

set(lev amr.max_level=1 "amr.ref_ratio_vect=2 2 1" amr.n_error_buf=0
        amr.refine_whole_domain_dir=2 erf.refinement_indicators=patch erf.patch.max_level=1
        "erf.patch.in_box_lo=200.0 0.0" "erf.patch.in_box_hi=600.0 200.0")
run_in(lev_on simulation.log ${INPUT} 1 ${both} ${lev} "${vars}")
run_in(lev_off simulation.log ${INPUT} 1 ${lev} "erf.plot2d_vars_1=seb_t_sfc seb_sw_net seb_albedo")
check(pair --on "${WORKING_DIRECTORY}/lev_on" --off "${WORKING_DIRECTORY}/lev_off" --shadow --level 1)

math(EXPR chk_step "${STEPS} / 2")
string(LENGTH "${chk_step}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
run_in(run simulation.log ${INPUT} ${STEPS} ${both} "${vars}")
run_in(restart checkpoint.log ${INPUT} ${chk_step} ${both} "${vars}" erf.check_int=${chk_step})
run_in(restart restart.log ${INPUT} ${STEPS} ${both} "${vars}" erf.restart=chk${_zeros}${chk_step})
string(LENGTH "${STEPS}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
set(last2d "plt2d${_zeros}${STEPS}")
execute_process(
    COMMAND ${FCOMPARE} --abort_if_not_all_found
            "${WORKING_DIRECTORY}/run/${last2d}" "${WORKING_DIRECTORY}/restart/${last2d}"
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${WORKING_DIRECTORY}/restart/fcompare.log"
    ERROR_FILE "${WORKING_DIRECTORY}/restart/fcompare.log"
    RESULT_VARIABLE fcompare_result)
if(NOT fcompare_result EQUAL 0)
    file(READ "${WORKING_DIRECTORY}/restart/fcompare.log" fcompare_output)
    message(FATAL_ERROR "RunTwoStreamSEBTerrainShading.cmake: the restarted ${last2d} differs "
                        "from the straight run's:\n${fcompare_output}")
endif()
message("RunTwoStreamSEBTerrainShading.cmake: restart: ${last2d} equal to the straight run's")

if(NOT "${RRTMGP_INPUT}" STREQUAL "")
    foreach(leg rrtmgp_on rrtmgp_off rrtmgp_held rrtmgp_restart)
        file(MAKE_DIRECTORY "${WORKING_DIRECTORY}/${leg}/radiation_data")
        foreach(path rrtmgp/data/rrtmgp-data-sw-g224-2018-12-04.nc
                     rrtmgp/data/rrtmgp-data-lw-g256-2018-12-04.nc
                     extensions/cloud_optics/rrtmgp-cloud-optics-coeffs-sw.nc
                     extensions/cloud_optics/rrtmgp-cloud-optics-coeffs-lw.nc)
            get_filename_component(fname "${path}" NAME)
            if(NOT EXISTS "${RRTMGP_ROOT}/${path}")
                message(FATAL_ERROR "RunTwoStreamSEBTerrainShading.cmake: no ${RRTMGP_ROOT}/${path}; "
                                    "check out the RRTMGP submodule")
            endif()
            file(CREATE_LINK "${RRTMGP_ROOT}/${path}" "${WORKING_DIRECTORY}/${leg}/radiation_data/${fname}"
                 SYMBOLIC RESULT link_result)
            if(NOT link_result STREQUAL "0")
                message(FATAL_ERROR "RunTwoStreamSEBTerrainShading.cmake: cannot link ${fname}: ${link_result}")
            endif()
        endforeach()
    endforeach()
    set(rvars "erf.plot2d_vars_1=seb_t_sfc seb_sw_net seb_sw_down seb_albedo topographic_shadow surface_direct_factor unshaded_sw_flux_dn surface_sw_flux_dn")
    run_in(rrtmgp_on simulation.log ${RRTMGP_INPUT} 1 ${both} "${rvars}")
    run_in(rrtmgp_off simulation.log ${RRTMGP_INPUT} 1)
    check(rrtmgp --on "${WORKING_DIRECTORY}/rrtmgp_on" --off "${WORKING_DIRECTORY}/rrtmgp_off")

    # RRTMGP at steps 0 and 3: the ground holds the corrected shortwave between the calls,
    # and a restart from the checkpoint of step 3, whose next step calls RRTMGP, continues
    # the run unchanged. (A restart between two calls calls RRTMGP at its first step, since
    # the correction's raw forcing is not checkpointed, as with a land model: see
    # Radiation.rst, "Update timing".)
    set(held ${both} "${rvars}" erf.rad_freq_in_steps=3)
    run_in(rrtmgp_held simulation.log ${RRTMGP_INPUT} 4 ${held})
    check(held --on "${WORKING_DIRECTORY}/rrtmgp_held" --steps 4)
    run_in(rrtmgp_restart checkpoint.log ${RRTMGP_INPUT} 3 ${held} erf.check_int=3)
    run_in(rrtmgp_restart restart.log ${RRTMGP_INPUT} 4 ${held} erf.restart=chk00003)
    execute_process(
        COMMAND ${FCOMPARE} --abort_if_not_all_found
                "${WORKING_DIRECTORY}/rrtmgp_held/plt2d00004" "${WORKING_DIRECTORY}/rrtmgp_restart/plt2d00004"
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_FILE "${WORKING_DIRECTORY}/rrtmgp_restart/fcompare.log"
        ERROR_FILE "${WORKING_DIRECTORY}/rrtmgp_restart/fcompare.log"
        RESULT_VARIABLE fcompare_result)
    if(NOT fcompare_result EQUAL 0)
        file(READ "${WORKING_DIRECTORY}/rrtmgp_restart/fcompare.log" fcompare_output)
        message(FATAL_ERROR "RunTwoStreamSEBTerrainShading.cmake: the restarted RRTMGP run "
                            "differs from the straight run's:\n${fcompare_output}")
    endif()
    message("RunTwoStreamSEBTerrainShading.cmake: RRTMGP restart: plt2d00004 equal")
endif()
