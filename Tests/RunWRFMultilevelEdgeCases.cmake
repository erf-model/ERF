# End-to-end multilevel WRF nesting + Noah-MP edge-case regression suite:
#   - Issue 2: face-touching, corner-touching, and overlapping sibling rejections
#   - Issue 3: deep 3-level vertical refinement (2->2, 2->1, 1->2, 1->1, cropped, bad nz)
#   - Issue 4: multi-parent GRID_ID/PARENT_ID resolution, sibling reordering parity,
#              single child under 2nd sibling, 2 children under 1 parent, bad PARENT_ID
#   - Issue 5: narrow 1-parent-cell horizontal gap (2 & 4 ranks with grid_eff=0.8),
#              coincident delayed first activation, early staggered-start rejection
#   - wrflowinp multi-nest error check
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE BASE_INPUT NAMELIST WORKING_DIRECTORY LAND_DIR FCOMPARE
            PYTHON_EXE GENERATOR CHECKER READER_DIR)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunWRFMultilevelEdgeCases.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunWRFMultilevelEdgeCases.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunWRFMultilevelEdgeCases.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunWRFMultilevelEdgeCases.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunWRFMultilevelEdgeCases.cmake")
erf_mpi_launcher_command(launch_one
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS 1
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunWRFMultilevelEdgeCases.cmake (1 rank)")
set(NRANKS_WIDE 4)
if("${MPIEXEC}" STREQUAL "")
    set(NRANKS_WIDE 1)
endif()
erf_mpi_launcher_command(launch_wide
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS_WIDE}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunWRFMultilevelEdgeCases.cmake (4 ranks)")

get_filename_component(input_name "${BASE_INPUT}" NAME)

set(GEN_DIR "${WORKING_DIRECTORY}/generated_inputs")
file(REMOVE_RECURSE "${GEN_DIR}")
file(MAKE_DIRECTORY "${GEN_DIR}")
execute_process(
    COMMAND "${PYTHON_EXE}" "${GENERATOR}"
    WORKING_DIRECTORY "${GEN_DIR}"
    OUTPUT_FILE "${GEN_DIR}/generate.log"
    ERROR_FILE "${GEN_DIR}/generate.log"
    RESULT_VARIABLE gen_rc)
if(NOT gen_rc EQUAL 0)
    file(READ "${GEN_DIR}/generate.log" gen_out)
    message(FATAL_ERROR "RunWRFMultilevelEdgeCases.cmake: fixture generation failed (${gen_rc}):\n${gen_out}")
endif()

file(GLOB GEN_FILES "${GEN_DIR}/wrf*")

function(stage_case dir)
    file(REMOVE_RECURSE "${dir}")
    file(MAKE_DIRECTORY "${dir}")
    file(COPY "${BASE_INPUT}" "${NAMELIST}" "${LAND_DIR}/NoahmpTable.TBL" ${GEN_FILES}
         DESTINATION "${dir}")
endfunction()

function(run_expect_pass case_name launcher_var)
    set(dir "${WORKING_DIRECTORY}/${case_name}")
    stage_case("${dir}")
    execute_process(
        COMMAND ${${launcher_var}} ${TEST_EXE} ${input_name} ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/simulation.log"
        ERROR_FILE "${dir}/simulation.log"
        TIMEOUT 600
        RESULT_VARIABLE rc)
    if(NOT rc EQUAL 0)
        file(READ "${dir}/simulation.log" out)
        message(FATAL_ERROR "RunWRFMultilevelEdgeCases.cmake: ${case_name} failed (${rc}):\n${out}")
    endif()
endfunction()

function(run_expect_abort case_name expected_msg)
    set(dir "${WORKING_DIRECTORY}/${case_name}")
    stage_case("${dir}")
    execute_process(
        COMMAND ${launch} ${TEST_EXE} ${input_name} amrex.call_addr2line=0 ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/simulation.log"
        ERROR_FILE "${dir}/simulation.log"
        TIMEOUT 300
        RESULT_VARIABLE rc)
    file(READ "${dir}/simulation.log" out)
    if(rc EQUAL 0)
        message(FATAL_ERROR "RunWRFMultilevelEdgeCases.cmake: ${case_name} succeeded; expected abort with '${expected_msg}'")
    endif()
    string(FIND "${out}" "${expected_msg}" found)
    if(found EQUAL -1)
        message(FATAL_ERROR "RunWRFMultilevelEdgeCases.cmake: ${case_name} aborted (${rc}) without '${expected_msg}':\n${out}")
    endif()
    message("${case_name}: aborted cleanly with '${expected_msg}'")
endfunction()

function(check_case case_name check_id)
    set(dir "${WORKING_DIRECTORY}/${case_name}")
    execute_process(
        COMMAND "${PYTHON_EXE}" "${CHECKER}" --case "${check_id}"
                --run-dir "${dir}" --reader-dir "${READER_DIR}" ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/checker.log"
        ERROR_FILE "${dir}/checker.log"
        RESULT_VARIABLE rc)
    file(READ "${dir}/checker.log" out)
    message("${out}")
    if(NOT rc EQUAL 0)
        message(FATAL_ERROR "RunWRFMultilevelEdgeCases.cmake: checker failed on ${case_name} (${rc})")
    endif()
endfunction()

# === Issue 2: Reject touching (face & corner) and overlapping sibling WRF nests ===
run_expect_abort(face_touching_aborts "touch along a shared face"
    "erf.nc_init_file_1=wrfinput_d02 wrfinput_d03_face"
    erf.terrain_reconstruction=average max_step=0)
run_expect_abort(face_touching_reordered_aborts "touch along a shared face"
    "erf.nc_init_file_1=wrfinput_d03_face wrfinput_d02"
    erf.terrain_reconstruction=exact max_step=0)
run_expect_abort(corner_touching_aborts "touch at a shared corner node"
    "erf.nc_init_file_1=wrfinput_d02 wrfinput_d03_corner" max_step=0)
run_expect_abort(overlapping_aborts "overlap"
    "erf.nc_init_file_1=wrfinput_d02 wrfinput_d03_overlap" max_step=0)

# === Issue 3: Deep 3-level vertical refinement (2->2, 2->1, 1->2, 1->1, cropped, bad nz) ===
run_expect_pass(vert_2x2 launch
    max_step=1 erf.check_int=-1 erf.plot_int_1=1 amr.max_level=2
    "amr.ref_ratio_vect=2 2 2 2 2 2"
    "amr.max_grid_size_x=8 6 8" "amr.max_grid_size_y=8 6 8" "amr.max_grid_size_z=12 24 48"
    "erf.nc_init_file_1=wrfinput_d02" "erf.nc_init_file_2=wrfinput_d04_p2")
check_case(vert_2x2 vert_2x2)

run_expect_pass(vert_2x1 launch
    max_step=1 erf.check_int=-1 erf.plot_int_1=1 amr.max_level=2
    "amr.ref_ratio_vect=2 2 2 2 2 1"
    "amr.max_grid_size_x=8 6 8" "amr.max_grid_size_y=8 6 8" "amr.max_grid_size_z=12 24 24"
    "erf.nc_init_file_1=wrfinput_d02" "erf.nc_init_file_2=wrfinput_d04_p2")
check_case(vert_2x1 vert_2x1)

run_expect_pass(vert_1x2 launch
    max_step=1 erf.check_int=-1 erf.plot_int_1=1 amr.max_level=2
    "amr.ref_ratio_vect=2 2 1 2 2 2"
    "amr.max_grid_size_x=8 6 8" "amr.max_grid_size_y=8 6 8" "amr.max_grid_size_z=12 12 24"
    "erf.nc_init_file_1=wrfinput_d02" "erf.nc_init_file_2=wrfinput_d04_p2")
check_case(vert_1x2 vert_1x2)

run_expect_pass(vert_1x1 launch
    max_step=1 erf.check_int=-1 erf.plot_int_1=1 amr.max_level=2
    "amr.ref_ratio_vect=2 2 1 2 2 1"
    "amr.max_grid_size_x=8 6 8" "amr.max_grid_size_y=8 6 8" "amr.max_grid_size_z=12 12 12"
    "erf.nc_init_file_1=wrfinput_d02" "erf.nc_init_file_2=wrfinput_d04_p2")
check_case(vert_1x1 vert_1x1)

run_expect_pass(vert_cropped_2x2 launch
    max_step=1 erf.check_int=-1 erf.plot_int_1=1 amr.max_level=2
    "amr.ref_ratio_vect=2 2 2 2 2 2"
    amr.refine_whole_domain_dir=-1
    "amr.max_grid_size_x=8 6 8" "amr.max_grid_size_y=8 6 8" "amr.max_grid_size_z=12 24 48"
    erf.land_surface_model=None zlo.type=SlipWall
    erf.refinement_indicators=crop2 erf.crop2.max_level=2
    "erf.crop2.in_box_lo_indices=8 8 4" "erf.crop2.in_box_hi_indices=15 15 19"
    "erf.nc_init_file_1=wrfinput_d02" "erf.nc_init_file_2=wrfinput_d04_p2")
check_case(vert_cropped_2x2 vert_cropped_2x2)

run_expect_abort(vert_bad_nz_aborts "BOTTOM-TOP_GRID_DIMENSION"
    max_step=0 amr.max_level=2 "amr.ref_ratio_vect=2 2 2 2 2 2"
    "erf.nc_init_file_1=wrfinput_d02" "erf.nc_init_file_2=wrfinput_d04_bad_nz")

# === Issue 4: Multi-parent GRID_ID/PARENT_ID hierarchy resolution ===
run_expect_pass(multiparent_both launch
    max_step=2 erf.check_int=-1 erf.plot_int_1=2 amr.max_level=2
    "amr.ref_ratio_vect=2 2 1 2 2 1"
    "amr.max_grid_size_x=8 6 4" "amr.max_grid_size_y=8 6 4" "amr.max_grid_size_z=12 12 12"
    "erf.nc_init_file_1=wrfinput_d02 wrfinput_d03"
    "erf.nc_init_file_2=wrfinput_d04_p2 wrfinput_d05_p3")
check_case(multiparent_both multiparent_both)

run_expect_pass(multiparent_both_reordered launch
    max_step=2 erf.check_int=-1 erf.plot_int_1=2 amr.max_level=2
    "amr.ref_ratio_vect=2 2 1 2 2 1"
    "amr.max_grid_size_x=8 6 4" "amr.max_grid_size_y=8 6 4" "amr.max_grid_size_z=12 12 12"
    "erf.nc_init_file_1=wrfinput_d03 wrfinput_d02"
    "erf.nc_init_file_2=wrfinput_d05_p3 wrfinput_d04_p2")
check_case(multiparent_both_reordered multiparent_both_reordered)

execute_process(
    COMMAND ${launch_one} ${FCOMPARE} --abort_if_not_all_found -r 1e-12 --abs_tol 1e-12
            "${WORKING_DIRECTORY}/multiparent_both/plt00002"
            "${WORKING_DIRECTORY}/multiparent_both_reordered/plt00002"
    WORKING_DIRECTORY "${WORKING_DIRECTORY}/multiparent_both_reordered"
    OUTPUT_FILE "${WORKING_DIRECTORY}/multiparent_both_reordered/fcompare.log"
    ERROR_FILE "${WORKING_DIRECTORY}/multiparent_both_reordered/fcompare.log"
    RESULT_VARIABLE fc_rc)
file(READ "${WORKING_DIRECTORY}/multiparent_both_reordered/fcompare.log" fc_out)
message("${fc_out}")
if(NOT fc_rc EQUAL 0)
    message(FATAL_ERROR "RunWRFMultilevelEdgeCases.cmake: multiparent reordered fcompare failed (${fc_rc})")
endif()

run_expect_pass(multiparent_single_under_second launch
    max_step=2 erf.check_int=-1 erf.plot_int_1=2 amr.max_level=2
    "amr.ref_ratio_vect=2 2 1 2 2 1"
    "amr.max_grid_size_x=8 6 4" "amr.max_grid_size_y=8 6 4" "amr.max_grid_size_z=12 12 12"
    "erf.nc_init_file_1=wrfinput_d02 wrfinput_d03"
    "erf.nc_init_file_2=wrfinput_d05_p3")
check_case(multiparent_single_under_second multiparent_single_under_second)

run_expect_pass(two_children_one_parent launch
    max_step=2 erf.check_int=-1 erf.plot_int_1=2 amr.max_level=2
    "amr.ref_ratio_vect=2 2 1 2 2 1"
    "amr.max_grid_size_x=8 6 4" "amr.max_grid_size_y=8 6 4" "amr.max_grid_size_z=12 12 12"
    "erf.nc_init_file_1=wrfinput_d02"
    "erf.nc_init_file_2=wrfinput_d04_p2 wrfinput_d04b_p2")
check_case(two_children_one_parent two_children_one_parent)

run_expect_abort(bad_parent_id_single_aborts "PARENT_ID = 3"
    max_step=0 amr.max_level=2 "amr.ref_ratio_vect=2 2 1 2 2 1"
    "erf.nc_init_file_1=wrfinput_d02" "erf.nc_init_file_2=wrfinput_d04_bad_pid")

# === Issue 5: Narrow 1-parent-cell gap (2 & 4 ranks) & delayed sibling starts ===
run_expect_pass(narrow_gap_big_mgs launch
    max_step=2 erf.check_int=-1 erf.plot_int_1=2
    "amr.max_grid_size_x=8 32" "amr.max_grid_size_y=8 12" amr.grid_eff=0.8
    "erf.nc_init_file_1=wrfinput_d02 wrfinput_d03_narrow_gap")
check_case(narrow_gap_big_mgs narrow_gap)

# With unrestricted level-1 max_grid_size, each of these two siblings starts
# as one exact WRF nest box. Four ranks must split both nests without filling
# their one-parent-cell gap; Cell_H verifies the returned, not requested, layout.
run_expect_pass(narrow_gap_rank_aware_4ranks launch_wide
    max_step=2 erf.check_int=-1 erf.plot_int_1=2
    "amr.max_grid_size_x=8 32" "amr.max_grid_size_y=8 32" amr.grid_eff=0.8
    "erf.nc_init_file_1=wrfinput_d02 wrfinput_d03_narrow_gap")
check_case(narrow_gap_rank_aware_4ranks narrow_gap --expected-boxes 4)

run_expect_pass(narrow_gap_4ranks launch_wide
    max_step=2 erf.check_int=-1 erf.plot_int_1=2
    "amr.max_grid_size_x=8 6" "amr.max_grid_size_y=8 6" amr.grid_eff=0.8
    "erf.nc_init_file_1=wrfinput_d02 wrfinput_d03_narrow_gap")
check_case(narrow_gap_4ranks narrow_gap)

run_expect_pass(delayed_coincident launch
    max_step=4 erf.check_int=-1 erf.plot_int_1=4 erf.regrid_int=1
    "erf.nc_init_file_1=wrfinput_d02_delayed wrfinput_d03_delayed")
check_case(delayed_coincident delayed_coincident)

# The same unrestricted sibling layout must be split when it is first made at
# t = 10 s, rather than only at initial hierarchy construction.
run_expect_pass(delayed_coincident_rank_aware_4ranks launch_wide
    max_step=4 erf.check_int=-1 erf.plot_int_1=4 erf.regrid_int=1
    "amr.max_grid_size_x=8 32" "amr.max_grid_size_y=8 32"
    "erf.nc_init_file_1=wrfinput_d02_delayed wrfinput_d03_delayed")
check_case(delayed_coincident_rank_aware_4ranks delayed_coincident --expected-boxes 4)

run_expect_abort(delayed_staggered_aborts "Noah-MP does not support staggered start times for sibling WRF nests on level 1"
    max_step=4 erf.regrid_int=1
    "erf.nc_init_file_1=wrfinput_d02 wrfinput_d03_delayed")

# === Delayed child (12:00:20) of delayed parent (12:00:10): activation clock ===
run_expect_pass(delayed_child_of_delayed_parent launch
    max_step=5 erf.check_int=-1 erf.plot_int_1=1 erf.regrid_int=1
    amr.max_level=2 "amr.ref_ratio_vect=2 2 1 2 2 1"
    "amr.max_grid_size_x=8 6 8" "amr.max_grid_size_y=8 6 8" "amr.max_grid_size_z=12 12 12"
    "erf.fixed_dt=5.0" "erf.dt_ref_ratio=1 1"
    "erf.nc_init_file_1=wrfinput_d02_delayed"
    "erf.nc_init_file_2=wrfinput_d04_p2_delayed20")
check_case(delayed_child_of_delayed_parent delayed_child_of_delayed_parent)

run_expect_pass(delayed_child_of_delayed_parent_subcycle launch
    max_step=3 erf.check_int=-1 erf.plot_int_1=1 erf.regrid_int=1
    amr.max_level=2 "amr.ref_ratio_vect=2 2 1 2 2 1"
    "amr.max_grid_size_x=8 6 8" "amr.max_grid_size_y=8 6 8" "amr.max_grid_size_z=12 12 12"
    "erf.fixed_dt=10.0" "erf.dt_ref_ratio=2 2"
    "erf.nc_init_file_1=wrfinput_d02_delayed"
    "erf.nc_init_file_2=wrfinput_d04_p2_delayed20")
check_case(delayed_child_of_delayed_parent_subcycle delayed_child_of_delayed_parent_subcycle)

# === 4:1 WRF box splitting with TwoWay coupling (coarsenable fine boxes) ===
run_expect_pass(ratio4_twoway_max6 launch
    max_step=2 erf.check_int=-1 erf.plot_int_1=2
    amr.max_level=1 "amr.ref_ratio_vect=4 4 1" amr.blocking_factor=2
    erf.coupling_type=TwoWay
    "amr.max_grid_size_x=8 6" "amr.max_grid_size_y=8 6" "amr.max_grid_size_z=12 12"
    "erf.nc_init_file_1=wrfinput_d02_r4 wrfinput_d03_r4")
check_case(ratio4_twoway_max6 ratio4_twoway_max6)

run_expect_pass(ratio4_twoway_max8 launch
    max_step=2 erf.check_int=-1 erf.plot_int_1=2
    amr.max_level=1 "amr.ref_ratio_vect=4 4 1" amr.blocking_factor=2
    erf.coupling_type=TwoWay
    "amr.max_grid_size_x=8 8" "amr.max_grid_size_y=8 8" "amr.max_grid_size_z=12 12"
    "erf.nc_init_file_1=wrfinput_d02_r4 wrfinput_d03_r4")
check_case(ratio4_twoway_max8 ratio4_twoway_max8)

run_expect_abort(ratio4_mgs_too_small_aborts "is smaller than amr.ref_ratio"
    max_step=0 amr.max_level=1 "amr.ref_ratio_vect=4 4 1" amr.blocking_factor=2
    erf.coupling_type=TwoWay
    "amr.max_grid_size_x=8 2" "amr.max_grid_size_y=8 2" "amr.max_grid_size_z=12 12"
    "erf.nc_init_file_1=wrfinput_d02_r4 wrfinput_d03_r4")

# === Documented wrflowinp single-init-file-per-level limit ===
run_expect_abort(wrflow_multinest_limit "erf.nc_low_file_1 is only supported for a level with a single init file"
    max_step=0 erf.nc_low_file=wrflowinp_d01 erf.nc_low_file_1=wrflowinp_d02
    "erf.nc_init_file_1=wrfinput_d02 wrfinput_d03")
