# Run the TwoStream_SEBSnow deck (the force-restore snow layer, ERF_ForceRestoreSnow.H) and
# check the legs with test_files/TwoStream_SEBSnow/check_two_stream_seb_snow.py:
#   bare       the deck without its erf.radiation.seb_snow_* lines: the surface without snow;
#   no_snow    the snow layer on with no snow and no frozen precipitation (Kessler has none):
#              its last 2D plotfile equals the bare leg's (fcompare);
#   melt       the deck as it is, a 50 kg/m^2 snowpack under a warm sky: the surface stays at
#              273.16 K, the snow budget closes per cell, the sublimation is the covered
#              fraction of the evaporation and the absorbed shortwave is that of the albedo
#              with snow;
#   full_melt  1 kg/m^2 of snow with the snow albedo set to the ground's: it melts in the
#              first step, which leaves the surface colder than the bare leg's by
#              L_f (melt + sublimation) / C_s and the soil wetter by the snow's water;
#   restart    the melt leg checkpointed half-way and restarted: its last 2D plotfile equals
#              the melt leg's (the snow and its totals are checkpointed);
#   two_level  the melt leg on two levels, the second made over part of the domain half-way
#              through: the melting point and the budget hold on every cell of the finest data.
#   veg        the melt leg under vegetation (erf.radiation.seb_vegetation_type): the checks of
#              the melt leg hold, with the snow albedo blended onto the column's snow-free
#              albedo (the snow covers the canopy);
#   rough      the melt leg with erf.radiation.seb_snow_roughness: the surface layer's
#              roughness length is that of the snow at the start of each step, and the
#              friction velocity is below the melt leg's (the old against the new);
#   rough_restart    the rough leg checkpointed half-way and restarted: its last 2D plotfile
#                    equals the rough leg's (the roughness is formed again from the snow);
#   rough_two_level  the rough leg on the two levels of two_level: the roughness length on
#                    every cell of the finest data.
#   ageing     the melt leg with erf.radiation.seb_snow_ageing_enable (Douville et al. 1995,
#              Sec. 2.2): the density, the albedo, the melt, the absorbed shortwave and the
#              ground heat flux follow their closed forms, and the surface is above 273.16 K
#              with snow on the ground (the old against the new);
#   ageing_restart    the ageing leg checkpointed half-way and restarted: its last 2D
#                     plotfile equals the ageing leg's (density and albedo are
#                     checkpointed; no snow falls here, so the snowfall since the last
#                     refresh is covered by the unit test);
#   ageing_step_warning  two steps of the ageing leg with a restore timescale of 5 s: the
#                     warning of the step is printed once (and not in the ageing leg);
#   ageing_veg        the veg leg with the ageing, a vegetation fraction of 0.6 and the deep
#                     reservoir (erf.radiation.seb_deep_prognostic_enable): the same closed
#                     forms with the vegetation fraction of the column;
#   ageing_two_level  the ageing leg on the two levels of two_level: the density and the
#                     albedo on every cell of the finest data equal the ageing leg's.
#   canopy     the ageing_veg leg with erf.radiation.seb_snow_canopy_masking (Douville et al.
#              1995, Eqs. 20-23): the albedo, the ground heat flux and the melt follow their
#              closed forms with the apparent vegetation fraction, and T_deep relaxes
#              toward T_s (NP89 Eq. 6). The deep soil starts at 300 K, a stress case: the
#              snow temperature of Eq. 23 is then warmer than the surface, the first step
#              melts at Eq. 24 and later steps take all the heat above 273.16 K (the old
#              against the new);
#   canopy_cold       the canopy leg with the deep soil starting at 273.16 K: the snow
#                     temperature of Eq. 23 sets the melt in every step;
#   canopy_restart    the canopy_cold leg checkpointed half-way and restarted: its last 2D
#                     plotfile equals the canopy_cold leg's (the apparent fraction is formed
#                     again from the snow).
# -DX= defines X as empty, so test for a value, not for DEFINED
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FEXTRACT FCOMPARE PYTHON_EXE CHECKER
            STEPS DT)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunTwoStreamSEBSnow.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunTwoStreamSEBSnow.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSnow.cmake: ERF executable")
erf_resolve_executable(FEXTRACT "${FEXTRACT}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSnow.cmake: fextract")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunTwoStreamSEBSnow.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunTwoStreamSEBSnow.cmake")

get_filename_component(input_dir "${INPUT}" DIRECTORY)

# The values the checker's closed forms use. The first four are the deck's; the ground albedo,
# the moisture layer depth and the restoring timescale are given to every leg, so that the
# checker does not rest on their defaults.
set(SWE0 50.0)
set(W_CRN 10.0)
set(ALBEDO_SNOW 0.70)
set(C_S 2.0e4)
set(ALBEDO_GROUND 0.3)
set(D_S 0.1)
set(TAU 86400.0)
set(FULL_MELT_SWE0 1.0)
# The deck's erf.most.z0, and the snow roughness length the rough legs are given.
set(Z0 0.1)
set(Z0N 0.002)
# The snow density the ageing legs start from, and W_1 of the snow fraction p_nc.
set(RHO0 200.0)
set(W_1 70.0)
# The canopy legs: Z0MVT of grassland, MODIS category 10 (ERF_NoahMPVegetationTable.H), and
# the starting deep temperature of canopy_cold.
set(CANOPY_Z0 0.12)
set(CANOPY_T_DEEP 273.16)
set(common
    erf.radiation.surface_albedo_sw=${ALBEDO_GROUND}
    erf.radiation.seb_moisture_layer_depth_m=${D_S}
    erf.radiation.seb_restore_timescale_s=${TAU})
set(bare_vars "seb_t_sfc seb_q_sfc seb_lh seb_sw_net seb_rain_total seb_runoff_total precip_rain_accum seb_ground_heat_flux seb_t_deep")

# The deck without its snow inputs (an input cannot be taken away on the command line).
file(STRINGS "${INPUT}" deck_lines)
set(bare_deck "${WORKING_DIRECTORY}/TwoStream_SEBSnow_bare.i")
file(WRITE "${bare_deck}" "")
foreach(line IN LISTS deck_lines)
    if(NOT line MATCHES "^erf\\.radiation\\.seb_snow_")
        file(APPEND "${bare_deck}" "${line}\n")
    endif()
endforeach()

# Run DECK in WORKING_DIRECTORY/<name>, writing <log>; FRESH empties the directory first.
# Extra inputs after steps.
function(run_in name log fresh deck steps)
    set(dir "${WORKING_DIRECTORY}/${name}")
    if(fresh)
        file(REMOVE_RECURSE "${dir}")
        file(MAKE_DIRECTORY "${dir}")
    endif()
    file(COPY "${input_dir}/input_sounding" DESTINATION "${dir}")
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${deck}
                max_step=${steps} erf.fixed_dt=${DT}
                ${common}
                ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/${log}"
        ERROR_FILE "${dir}/${log}"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(NOT _result EQUAL 0)
        message(FATAL_ERROR "RunTwoStreamSEBSnow.cmake: the ${name} run failed: ${_result} (see ${dir}/${log})")
    endif()
endfunction()

function(same_last_plotfile name_a name_b log)
    string(LENGTH "${STEPS}" _len)
    math(EXPR _pad "5 - ${_len}")
    string(REPEAT "0" ${_pad} _zeros)
    set(last2d "plt2d${_zeros}${STEPS}")
    execute_process(
        COMMAND ${FCOMPARE} --abort_if_not_all_found
                "${WORKING_DIRECTORY}/${name_a}/${last2d}" "${WORKING_DIRECTORY}/${name_b}/${last2d}"
        WORKING_DIRECTORY "${WORKING_DIRECTORY}"
        OUTPUT_FILE "${log}"
        ERROR_FILE "${log}"
        RESULT_VARIABLE fcompare_result)
    if(NOT fcompare_result EQUAL 0)
        file(READ "${log}" fcompare_output)
        message(FATAL_ERROR "RunTwoStreamSEBSnow.cmake: ${last2d} of the ${name_b} leg differs "
                            "from the ${name_a} leg's:\n${fcompare_output}")
    endif()
endfunction()

run_in(bare simulation.log TRUE "${bare_deck}" ${STEPS} "erf.plot2d_vars_1=${bare_vars}")

# The snow layer on, with nothing in it: the same answers as without it.
run_in(no_snow simulation.log TRUE "${INPUT}" ${STEPS} "erf.plot2d_vars_1=${bare_vars}"
       erf.radiation.seb_snow_initial_swe_kg_m2=0.0)
same_last_plotfile(bare no_snow "${WORKING_DIRECTORY}/no_snow/fcompare.log")

run_in(melt simulation.log TRUE "${INPUT}" ${STEPS})

# The melt leg with the balance's upper bound of T_s just above the melting point. Under snow
# the bound waits for the melt, so the heat above it still melts snow: the same answers.
run_in(low_bound simulation.log TRUE "${INPUT}" ${STEPS}
       erf.radiation.seb_prognostic_t_max_k=274.0)
same_last_plotfile(melt low_bound "${WORKING_DIRECTORY}/low_bound/fcompare.log")

run_in(full_melt simulation.log TRUE "${INPUT}" ${STEPS}
       erf.radiation.seb_snow_initial_swe_kg_m2=${FULL_MELT_SWE0}
       erf.radiation.seb_snow_albedo=${ALBEDO_GROUND})

# The melt leg checkpointed half-way, then restarted from that checkpoint.
math(EXPR chk_step "${STEPS} / 2")
string(LENGTH "${chk_step}" _len)
math(EXPR _pad "5 - ${_len}")
string(REPEAT "0" ${_pad} _zeros)
set(chkfile "chk${_zeros}${chk_step}")
run_in(restart checkpoint.log TRUE "${INPUT}" ${chk_step} erf.check_int=${chk_step})
run_in(restart restart.log FALSE "${INPUT}" ${STEPS} erf.restart=${chkfile})
same_last_plotfile(melt restart "${WORKING_DIRECTORY}/restart/fcompare.log")

# The melt leg on two levels. Level 1 covers the middle half of x over the whole depth (the
# balance needs whole columns) and appears half-way through, with the regrid every step and
# no subcycling, so the finest data share the coarse step.
run_in(two_level simulation.log TRUE "${INPUT}" ${STEPS}
       "geometry.prob_extent=800 400 800" "amr.n_cell=8 4 16"
       amr.max_level=1 "amr.ref_ratio_vect=2 2 1" amr.n_error_buf=0 amr.blocking_factor=2
       amr.refine_whole_domain_dir=2 erf.refinement_indicators=patch erf.patch.max_level=1
       "erf.patch.in_box_lo=200.0 0.0" "erf.patch.in_box_hi=600.0 400.0"
       erf.patch.start_time=${chk_step}.5 erf.regrid_int=1 erf.dt_ref_ratio=1)

# The melt leg under a canopy: grassland (Noah-MP MODIS category 10) on a sandy loam, with
# the inputs a vegetation type needs.
# The soil type sets the porosity, so the deck's own porosity line is left out, and the soil
# water starts between the type's wilting point and field capacity.
set(veg_deck "${WORKING_DIRECTORY}/TwoStream_SEBSnow_veg.i")
file(WRITE "${veg_deck}" "")
foreach(line IN LISTS deck_lines)
    if(NOT line MATCHES "^erf\\.radiation\\.seb_soil_porosity")
        file(APPEND "${veg_deck}" "${line}\n")
    endif()
endforeach()
run_in(veg simulation.log TRUE "${veg_deck}" ${STEPS}
       erf.radiation.seb_vegetation_type=10 erf.radiation.seb_soil_type=3
       erf.radiation.seb_q_sfc_default=0.25 erf.radiation.seb_q_deep_default=0.25
       erf.radiation.seb_leaf_area_index=2.0
       erf.radiation.seb_surface_layer_uses_skin=true
       erf.radiation.seb_surface_layer_uses_moisture=true)

# The melt leg with the snow roughness length.
set(rough erf.radiation.seb_snow_roughness=true erf.radiation.seb_snow_roughness_length_m=${Z0N})
run_in(rough simulation.log TRUE "${INPUT}" ${STEPS} ${rough})
run_in(rough_restart checkpoint.log TRUE "${INPUT}" ${chk_step} erf.check_int=${chk_step} ${rough})
run_in(rough_restart restart.log FALSE "${INPUT}" ${STEPS} erf.restart=${chkfile} ${rough})
same_last_plotfile(rough rough_restart "${WORKING_DIRECTORY}/rough_restart/fcompare.log")
# The rough leg to half-way, then restarted without the snow roughness: the checkpoint's z0
# holds the blend, and the restart must put the snow-free roughness back.
run_in(rough_restart_off checkpoint.log TRUE "${INPUT}" ${chk_step} erf.check_int=${chk_step} ${rough})
run_in(rough_restart_off restart.log FALSE "${INPUT}" ${STEPS} erf.restart=${chkfile})
# The restart writes the plotfile of its first step again and keeps the first one under
# another name; the checker reads one plotfile per step.
file(GLOB old_plotfiles "${WORKING_DIRECTORY}/rough_restart_off/plt2d*.old.*")
if(old_plotfiles)
    file(REMOVE_RECURSE ${old_plotfiles})
endif()
run_in(rough_two_level simulation.log TRUE "${INPUT}" ${STEPS} ${rough}
       "geometry.prob_extent=800 400 800" "amr.n_cell=8 4 16"
       amr.max_level=1 "amr.ref_ratio_vect=2 2 1" amr.n_error_buf=0 amr.blocking_factor=2
       amr.refine_whole_domain_dir=2 erf.refinement_indicators=patch erf.patch.max_level=1
       "erf.patch.in_box_lo=200.0 0.0" "erf.patch.in_box_hi=600.0 400.0"
       erf.patch.start_time=${chk_step}.5 erf.regrid_int=1 erf.dt_ref_ratio=1)

# The melt leg with the density, the albedo and the heat capacity of the snow.
set(ageing erf.radiation.seb_snow_ageing_enable=true
           erf.radiation.seb_snow_initial_density_kg_m3=${RHO0}
           erf.radiation.seb_snow_thermal_swe_kg_m2=${W_1})
set(ageing_vars "seb_t_sfc seb_q_sfc seb_lh seb_sw_net seb_ground_heat_flux seb_t_deep seb_snow_swe seb_snowfall_total seb_snow_sublimation_total seb_snow_melt_total seb_snow_density seb_snow_albedo seb_albedo seb_veg_fraction")
run_in(ageing simulation.log TRUE "${INPUT}" ${STEPS} ${ageing} "erf.plot2d_vars_1=${ageing_vars}")
run_in(ageing_restart checkpoint.log TRUE "${INPUT}" ${chk_step} erf.check_int=${chk_step}
       ${ageing} "erf.plot2d_vars_1=${ageing_vars}")
run_in(ageing_restart restart.log FALSE "${INPUT}" ${STEPS} erf.restart=${chkfile}
       ${ageing} "erf.plot2d_vars_1=${ageing_vars}")
same_last_plotfile(ageing ageing_restart "${WORKING_DIRECTORY}/ageing_restart/fcompare.log")

# The warning of the step. The step of this deck is far below the estimate (65 s), so the
# ageing leg must not print it; with a restore timescale of 5 s the estimate is below the
# step (1 / (lambda / C + 2 pi / 5) < 0.8 s) and one step must print it once.
set(step_warning "WARNING: erf.radiation.seb_snow_ageing_enable: the level-0 step of")
file(READ "${WORKING_DIRECTORY}/ageing/simulation.log" ageing_log)
string(FIND "${ageing_log}" "${step_warning}" warned)
if(NOT warned EQUAL -1)
    message(FATAL_ERROR "RunTwoStreamSEBSnow.cmake: the ageing leg printed the step warning at a step of ${DT} s")
endif()
run_in(ageing_step_warning simulation.log TRUE "${INPUT}" 2 ${ageing}
       erf.radiation.seb_restore_timescale_s=5.0)
file(READ "${WORKING_DIRECTORY}/ageing_step_warning/simulation.log" warning_log)
string(REGEX MATCHALL "WARNING: erf.radiation.seb_snow_ageing_enable: the level-0 step of" warnings "${warning_log}")
list(LENGTH warnings n_warnings)
if(NOT n_warnings EQUAL 1)
    message(FATAL_ERROR "RunTwoStreamSEBSnow.cmake: the step warning was printed ${n_warnings} times in ageing_step_warning/simulation.log; expected once")
endif()
# A canopy over 0.6 of the column, so that the vegetation fraction acts in Eq. 16. The deep
# reservoir is on, as the canopy legs need it (T_deep is the T_p of DRM95 Eq. 23), so that
# ageing_veg and canopy differ only in erf.radiation.seb_snow_canopy_masking.
set(ageing_veg ${ageing}
           "erf.plot2d_vars_1=${ageing_vars}"
           erf.radiation.seb_vegetation_type=10 erf.radiation.seb_soil_type=3
           erf.radiation.seb_vegetation_fraction=0.6
           erf.radiation.seb_q_sfc_default=0.25 erf.radiation.seb_q_deep_default=0.25
           erf.radiation.seb_leaf_area_index=2.0
           erf.radiation.seb_surface_layer_uses_skin=true
           erf.radiation.seb_surface_layer_uses_moisture=true
           erf.radiation.seb_deep_prognostic_enable=true)
run_in(ageing_veg simulation.log TRUE "${veg_deck}" ${STEPS} ${ageing_veg})
# The canopy legs: the ageing_veg leg with the masking of the snow by the canopy.
set(canopy ${ageing_veg} erf.radiation.seb_snow_canopy_masking=true)
run_in(canopy simulation.log TRUE "${veg_deck}" ${STEPS} ${canopy})
run_in(canopy_cold simulation.log TRUE "${veg_deck}" ${STEPS} ${canopy}
       erf.radiation.seb_t_deep_default=${CANOPY_T_DEEP})
run_in(canopy_restart checkpoint.log TRUE "${veg_deck}" ${chk_step} erf.check_int=${chk_step}
       ${canopy} erf.radiation.seb_t_deep_default=${CANOPY_T_DEEP})
run_in(canopy_restart restart.log FALSE "${veg_deck}" ${STEPS} erf.restart=${chkfile}
       ${canopy} erf.radiation.seb_t_deep_default=${CANOPY_T_DEEP})
same_last_plotfile(canopy_cold canopy_restart "${WORKING_DIRECTORY}/canopy_restart/fcompare.log")
run_in(ageing_two_level simulation.log TRUE "${INPUT}" ${STEPS} ${ageing}
       "erf.plot2d_vars_1=${ageing_vars}"
       "geometry.prob_extent=800 400 800" "amr.n_cell=8 4 16"
       amr.max_level=1 "amr.ref_ratio_vect=2 2 1" amr.n_error_buf=0 amr.blocking_factor=2
       amr.refine_whole_domain_dir=2 erf.refinement_indicators=patch erf.patch.max_level=1
       "erf.patch.in_box_lo=200.0 0.0" "erf.patch.in_box_hi=600.0 400.0"
       erf.patch.start_time=${chk_step}.5 erf.regrid_int=1 erf.dt_ref_ratio=1)

execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --fextract "${FEXTRACT}"
            --melt-dir "${WORKING_DIRECTORY}/melt" --bare-dir "${WORKING_DIRECTORY}/bare"
            --full-melt-dir "${WORKING_DIRECTORY}/full_melt"
            --two-level-dir "${WORKING_DIRECTORY}/two_level"
            --veg-dir "${WORKING_DIRECTORY}/veg" --rough-dir "${WORKING_DIRECTORY}/rough"
            --rough-two-level-dir "${WORKING_DIRECTORY}/rough_two_level"
            --rough-restart-off-dir "${WORKING_DIRECTORY}/rough_restart_off"
            --ageing-dir "${WORKING_DIRECTORY}/ageing"
            --ageing-veg-dir "${WORKING_DIRECTORY}/ageing_veg"
            --ageing-two-level-dir "${WORKING_DIRECTORY}/ageing_two_level"
            --canopy-dir "${WORKING_DIRECTORY}/canopy"
            --canopy-cold-dir "${WORKING_DIRECTORY}/canopy_cold"
            --canopy-z0 ${CANOPY_Z0} --canopy-t-deep ${CANOPY_T_DEEP}
            --rho0 ${RHO0} --w-1 ${W_1}
            --z0 ${Z0} --z0n ${Z0N}
            --steps ${STEPS} --dt ${DT} --swe0 ${SWE0} --full-melt-swe0 ${FULL_MELT_SWE0}
            --w-crn ${W_CRN} --albedo-snow ${ALBEDO_SNOW} --albedo-ground ${ALBEDO_GROUND}
            --c-s ${C_S} --d-s ${D_S} --tau ${TAU}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${WORKING_DIRECTORY}/checker.log"
    ERROR_FILE "${WORKING_DIRECTORY}/checker.log"
    RESULT_VARIABLE check_result)
file(READ "${WORKING_DIRECTORY}/checker.log" check_output)
message("${check_output}")
if(NOT check_result EQUAL 0)
    message(FATAL_ERROR "RunTwoStreamSEBSnow.cmake: the checker failed: ${check_result}")
endif()
