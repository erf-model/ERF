# Run Tests/test_files/WRF_SiblingNests_NoahMP across four legs under MPI:
#
#   cold          4 steps from synthetic wrfinput_d01/d02/d03 (terrain_reconstruction=exact)
#                 with 2 disjoint sibling nests on level 1, writing lnd00000, chk00002,
#                 chk00004, and plt00004.
#   restart       restarts from cold/chk00002 to step 4; compares plt00004 via fcompare
#                 and checks bit-tight parity of chk00004/noahmp_restart/Level_{0,1_0,1_1}.nc.
#   avg_faces     same cold-start check with erf.terrain_reconstruction=average.
#   partial_chk   copies cold/chk00002 and deletes noahmp_restart/Level_1_1.nc; requires
#                 restart to abort cleanly (fail-closed) rather than silently skipping nest 1.
#
# Reuses Exec/RegTests/NoahMP_Ideal/NoahmpTable.TBL (LAND_DIR) so CheckNoahmpTableCopy.cmake
# stays authoritative.
include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY LAND_DIR FCOMPARE PYTHON_EXE
            GENERATOR CHECKER READER_DIR)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: ${arg} must be given and non-empty")
    endif()
endforeach()
if(NOT "${MPIEXEC}" STREQUAL "" AND "${MPIEXEC_NUMPROC_FLAG}" STREQUAL "")
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: MPIEXEC_NUMPROC_FLAG must be given with MPIEXEC")
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunWRFSiblingNestsNoahMP.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}"
    CONTEXT "RunWRFSiblingNestsNoahMP.cmake: fcompare")

erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunWRFSiblingNestsNoahMP.cmake")
erf_mpi_launcher_command(launch_one
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS 1
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunWRFSiblingNestsNoahMP.cmake (1 rank)")
set(NRANKS_WIDE 4)
if("${MPIEXEC}" STREQUAL "")
    set(NRANKS_WIDE 1)
endif()
erf_mpi_launcher_command(launch_wide
    LAUNCHER "${MPIEXEC}"
    NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS_WIDE}
    PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunWRFSiblingNestsNoahMP.cmake (4 ranks)")

get_filename_component(input_dir "${INPUT}" DIRECTORY)
get_filename_component(input_name "${INPUT}" NAME)

# Generate synthetic wrfinput_d01/d02/d03 once in a shared inputs staging directory.
set(GEN_DIR "${WORKING_DIRECTORY}/generated_inputs")
file(REMOVE_RECURSE "${GEN_DIR}")
file(MAKE_DIRECTORY "${GEN_DIR}")
execute_process(
    COMMAND "${PYTHON_EXE}" "${GENERATOR}"
    WORKING_DIRECTORY "${GEN_DIR}"
    OUTPUT_FILE "${GEN_DIR}/generate.log"
    ERROR_FILE "${GEN_DIR}/generate.log"
    RESULT_VARIABLE gen_result)
if(NOT gen_result EQUAL 0)
    file(READ "${GEN_DIR}/generate.log" gen_out)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: input generation failed (${gen_result}):\n${gen_out}")
endif()

function(stage_leg dir)
    file(REMOVE_RECURSE "${dir}")
    file(MAKE_DIRECTORY "${dir}")
    file(COPY "${INPUT}" "${input_dir}/namelist.erf" "${LAND_DIR}/NoahmpTable.TBL"
              "${GEN_DIR}/wrfinput_d01" "${GEN_DIR}/wrfinput_d02" "${GEN_DIR}/wrfinput_d03"
         DESTINATION "${dir}")
endfunction()

function(run_leg_with_launcher leg expect_success launcher_var)
    set(dir "${WORKING_DIRECTORY}/${leg}")
    execute_process(
        COMMAND ${${launcher_var}} ${TEST_EXE} ${input_name} ${ARGN}
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/simulation.log"
        ERROR_FILE "${dir}/simulation.log"
        TIMEOUT 600
        RESULT_VARIABLE _result)
    if(expect_success AND NOT _result EQUAL 0)
        file(READ "${dir}/simulation.log" _sim_out)
        message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: ${leg} run failed (${_result}); see ${dir}/simulation.log\n${_sim_out}")
    endif()
    set(run_result "${_result}" PARENT_SCOPE)
endfunction()

function(run_leg leg expect_success)
    run_leg_with_launcher(${leg} ${expect_success} launch ${ARGN})
    set(run_result "${run_result}" PARENT_SCOPE)
endfunction()

function(fcompare_plt leg plt_ref plt_cur)
    set(dir "${WORKING_DIRECTORY}/${leg}")
    execute_process(
        COMMAND ${launch_one} ${FCOMPARE} --abort_if_not_all_found -r 1e-12 --abs_tol 1e-12
                "${plt_ref}" "${plt_cur}"
        WORKING_DIRECTORY "${dir}"
        OUTPUT_FILE "${dir}/fcompare.log"
        ERROR_FILE "${dir}/fcompare.log"
        RESULT_VARIABLE fcompare_result)
    file(READ "${dir}/fcompare.log" fcompare_out)
    message("${fcompare_out}")
    if(NOT fcompare_result EQUAL 0)
        message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: fcompare failed on ${leg} (${fcompare_result})")
    endif()
endfunction()

# 1. Cold-start leg (erf.terrain_reconstruction = exact)
set(COLD_DIR "${WORKING_DIRECTORY}/cold")
stage_leg("${COLD_DIR}")
run_leg(cold TRUE)
execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --mode cold --run-dir "${COLD_DIR}"
            --reader-dir "${READER_DIR}"
    WORKING_DIRECTORY "${COLD_DIR}"
    OUTPUT_FILE "${COLD_DIR}/checker.log"
    ERROR_FILE "${COLD_DIR}/checker.log"
    RESULT_VARIABLE cold_check_result)
file(READ "${COLD_DIR}/checker.log" cold_check_out)
message("${cold_check_out}")
if(NOT cold_check_result EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: cold checker failed (${cold_check_result})")
endif()

# 2. Reordered cold-start leg (d03 d02): must match cold bit-for-bit
set(COLD_REORD_DIR "${WORKING_DIRECTORY}/cold_reordered")
stage_leg("${COLD_REORD_DIR}")
run_leg(cold_reordered TRUE "erf.nc_init_file_1=wrfinput_d03 wrfinput_d02")
fcompare_plt(cold_reordered "${COLD_DIR}/plt00004" "${COLD_REORD_DIR}/plt00004")
execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --mode cold --run-dir "${COLD_REORD_DIR}"
            --reader-dir "${READER_DIR}" --reordered
    WORKING_DIRECTORY "${COLD_REORD_DIR}"
    OUTPUT_FILE "${COLD_REORD_DIR}/checker.log"
    ERROR_FILE "${COLD_REORD_DIR}/checker.log"
    RESULT_VARIABLE rc)
file(READ "${COLD_REORD_DIR}/checker.log" out)
message("${out}")
if(NOT rc EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: cold_reordered checker failed (${rc})")
endif()
execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --mode compare_chk --cold-dir "${COLD_DIR}"
            --run-dir "${COLD_REORD_DIR}" --reordered --tol 1e-12
    WORKING_DIRECTORY "${COLD_REORD_DIR}"
    OUTPUT_FILE "${COLD_REORD_DIR}/chk_parity.log"
    ERROR_FILE "${COLD_REORD_DIR}/chk_parity.log"
    RESULT_VARIABLE rc)
file(READ "${COLD_REORD_DIR}/chk_parity.log" out)
message("${out}")
if(NOT rc EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: cold_reordered chk parity failed (${rc})")
endif()

# 3. Restart parity leg (unchanged order, 2 ranks) from cold/chk00002 -> step 4
set(RESTART_DIR "${WORKING_DIRECTORY}/restart")
stage_leg("${RESTART_DIR}")
file(COPY "${COLD_DIR}/chk00002" DESTINATION "${RESTART_DIR}")
run_leg(restart TRUE erf.restart=chk00002)
# Positive sanity check: verify the exact restore completion marker used by
# the negative preflight assertions below is actually emitted on a healthy restart.
file(READ "${RESTART_DIR}/simulation.log" restart_log)
string(FIND "${restart_log}" "Restored full NoahMP prognostic state" restart_marker_found)
if(restart_marker_found EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: restart log missing expected 'Restored full NoahMP prognostic state' marker")
endif()
fcompare_plt(restart "${COLD_DIR}/plt00004" "${RESTART_DIR}/plt00004")
execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --mode restart --cold-dir "${COLD_DIR}"
            --run-dir "${RESTART_DIR}" --tol 1e-12
    WORKING_DIRECTORY "${RESTART_DIR}"
    OUTPUT_FILE "${RESTART_DIR}/checker.log"
    ERROR_FILE "${RESTART_DIR}/checker.log"
    RESULT_VARIABLE restart_check_result)
file(READ "${RESTART_DIR}/checker.log" restart_check_out)
message("${restart_check_out}")
if(NOT restart_check_result EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: restart checker failed (${restart_check_result})")
endif()

# 4. Reordered equal-size pair restart (d03 d02) from cold/chk00002 -> step 4
set(RESTART_REORD_DIR "${WORKING_DIRECTORY}/restart_reordered")
stage_leg("${RESTART_REORD_DIR}")
file(COPY "${COLD_DIR}/chk00002" DESTINATION "${RESTART_REORD_DIR}")
run_leg(restart_reordered TRUE erf.restart=chk00002 "erf.nc_init_file_1=wrfinput_d03 wrfinput_d02")
fcompare_plt(restart_reordered "${COLD_DIR}/plt00004" "${RESTART_REORD_DIR}/plt00004")
execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --mode restart --cold-dir "${COLD_DIR}"
            --run-dir "${RESTART_REORD_DIR}" --reordered --tol 1e-12
    WORKING_DIRECTORY "${RESTART_REORD_DIR}"
    OUTPUT_FILE "${RESTART_REORD_DIR}/checker.log"
    ERROR_FILE "${RESTART_REORD_DIR}/checker.log"
    RESULT_VARIABLE rc)
file(READ "${RESTART_REORD_DIR}/checker.log" out)
message("${out}")
if(NOT rc EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: restart_reordered checker failed (${rc})")
endif()

# 5. 2 -> 4 rank restart from cold/chk00002 -> step 4
set(RESTART_4R_DIR "${WORKING_DIRECTORY}/restart_4ranks")
stage_leg("${RESTART_4R_DIR}")
file(COPY "${COLD_DIR}/chk00002" DESTINATION "${RESTART_4R_DIR}")
run_leg_with_launcher(restart_4ranks TRUE launch_wide erf.restart=chk00002)
fcompare_plt(restart_4ranks "${COLD_DIR}/plt00004" "${RESTART_4R_DIR}/plt00004")
execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --mode restart --cold-dir "${COLD_DIR}"
            --run-dir "${RESTART_4R_DIR}" --tol 1e-12
    WORKING_DIRECTORY "${RESTART_4R_DIR}"
    OUTPUT_FILE "${RESTART_4R_DIR}/checker.log"
    ERROR_FILE "${RESTART_4R_DIR}/checker.log"
    RESULT_VARIABLE rc)
file(READ "${RESTART_4R_DIR}/checker.log" out)
message("${out}")
if(NOT rc EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: restart_4ranks checker failed (${rc})")
endif()

# 6. Cold-start legs with erf.terrain_reconstruction = average (both file orders)
set(AVG_DIR "${WORKING_DIRECTORY}/avg_faces")
stage_leg("${AVG_DIR}")
run_leg(avg_faces TRUE erf.terrain_reconstruction=average)
execute_process(
    COMMAND "${PYTHON_EXE}" "${CHECKER}" --mode cold --run-dir "${AVG_DIR}"
            --reader-dir "${READER_DIR}" --avg-faces
    WORKING_DIRECTORY "${AVG_DIR}"
    OUTPUT_FILE "${AVG_DIR}/checker.log"
    ERROR_FILE "${AVG_DIR}/checker.log"
    RESULT_VARIABLE avg_check_result)
file(READ "${AVG_DIR}/checker.log" avg_check_out)
message("${avg_check_out}")
if(NOT avg_check_result EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: avg_faces checker failed (${avg_check_result})")
endif()

set(AVG_REORD_DIR "${WORKING_DIRECTORY}/avg_faces_reordered")
stage_leg("${AVG_REORD_DIR}")
run_leg(avg_faces_reordered TRUE erf.terrain_reconstruction=average "erf.nc_init_file_1=wrfinput_d03 wrfinput_d02")
fcompare_plt(avg_faces_reordered "${AVG_DIR}/plt00004" "${AVG_REORD_DIR}/plt00004")

# 7. Partial-checkpoint fail-closed leg: remove Level_1_1.nc
set(PARTIAL_DIR "${WORKING_DIRECTORY}/partial_chk")
stage_leg("${PARTIAL_DIR}")
file(COPY "${COLD_DIR}/chk00002" DESTINATION "${PARTIAL_DIR}")
file(REMOVE "${PARTIAL_DIR}/chk00002/noahmp_restart/Level_1_1.nc")
run_leg(partial_chk FALSE erf.restart=chk00002 amrex.call_addr2line=0)
file(READ "${PARTIAL_DIR}/simulation.log" partial_log)
set(expected_abort "Incomplete NoahMP restart checkpoint at level 1")
if(run_result EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: partial_chk restart succeeded; it must abort")
endif()
string(FIND "${partial_log}" "${expected_abort}" abort_found)
if(abort_found EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: partial_chk stopped (${run_result}) without '${expected_abort}' (see ${PARTIAL_DIR}/simulation.log)")
endif()
message("partial_chk: aborted cleanly with '${expected_abort}'")

# 8. Missing ALL siblings at level 1 while Level_0.nc remains: must abort
set(MISSING_ALL_DIR "${WORKING_DIRECTORY}/missing_all_lev1")
stage_leg("${MISSING_ALL_DIR}")
file(COPY "${COLD_DIR}/chk00002" DESTINATION "${MISSING_ALL_DIR}")
file(REMOVE "${MISSING_ALL_DIR}/chk00002/noahmp_restart/Level_1_0.nc"
            "${MISSING_ALL_DIR}/chk00002/noahmp_restart/Level_1_1.nc")
run_leg(missing_all_lev1 FALSE erf.restart=chk00002 amrex.call_addr2line=0)
file(READ "${MISSING_ALL_DIR}/simulation.log" missing_all_log)
if(run_result EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: missing_all_lev1 restart succeeded; it must abort")
endif()
string(FIND "${missing_all_log}" "${expected_abort}" abort_found)
if(abort_found EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: missing_all_lev1 stopped (${run_result}) without '${expected_abort}' (see ${MISSING_ALL_DIR}/simulation.log)")
endif()
message("missing_all_lev1: aborted cleanly with '${expected_abort}'")

# 9. Legacy positional multi-nest checkpoint (no Manifest): must abort safely
set(LEGACY_NOMAN_DIR "${WORKING_DIRECTORY}/legacy_no_manifest")
stage_leg("${LEGACY_NOMAN_DIR}")
file(COPY "${COLD_DIR}/chk00002" DESTINATION "${LEGACY_NOMAN_DIR}")
file(REMOVE "${LEGACY_NOMAN_DIR}/chk00002/noahmp_restart/Manifest")
run_leg(legacy_no_manifest FALSE erf.restart=chk00002 amrex.call_addr2line=0)
file(READ "${LEGACY_NOMAN_DIR}/simulation.log" legacy_noman_log)
set(expected_legacy_abort "Legacy positional NoahMP multi-nest checkpoint at level 1 lacks")
if(run_result EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: legacy_no_manifest succeeded; it must abort")
endif()
string(FIND "${legacy_noman_log}" "${expected_legacy_abort}" abort_found)
if(abort_found EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: legacy_no_manifest stopped (${run_result}) without '${expected_legacy_abort}' (see ${LEGACY_NOMAN_DIR}/simulation.log)")
endif()
message("legacy_no_manifest: aborted cleanly with '${expected_legacy_abort}'")

# 10. Legacy checkpoint without noahmp_restart/ directory at all: documented cold-init fallback
set(LEGACY_NODIR_DIR "${WORKING_DIRECTORY}/legacy_no_dir")
stage_leg("${LEGACY_NODIR_DIR}")
file(COPY "${COLD_DIR}/chk00002" DESTINATION "${LEGACY_NODIR_DIR}")
file(REMOVE_RECURSE "${LEGACY_NODIR_DIR}/chk00002/noahmp_restart")
run_leg(legacy_no_dir TRUE erf.restart=chk00002)
file(READ "${LEGACY_NODIR_DIR}/simulation.log" legacy_nodir_log)
set(expected_legacy_warn "Legacy checkpoint chk00002 has no noahmp_restart directory")
string(FIND "${legacy_nodir_log}" "${expected_legacy_warn}" warn_found)
if(warn_found EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: legacy_no_dir succeeded without warning '${expected_legacy_warn}'")
endif()
message("legacy_no_dir: completed cleanly with documented legacy fallback warning")

# 11. Swapped equal-sized on-disk payloads (Level_1_0.nc <-> Level_1_1.nc, Manifest unchanged):
#     must abort during pre-read validation BEFORE restoring Level 0.
set(SWAPPED_DISK_DIR "${WORKING_DIRECTORY}/swapped_on_disk")
stage_leg("${SWAPPED_DISK_DIR}")
file(COPY "${COLD_DIR}/chk00002" DESTINATION "${SWAPPED_DISK_DIR}")
file(RENAME "${SWAPPED_DISK_DIR}/chk00002/noahmp_restart/Level_1_0.nc"
            "${SWAPPED_DISK_DIR}/chk00002/noahmp_restart/Level_1_tmp.nc")
file(RENAME "${SWAPPED_DISK_DIR}/chk00002/noahmp_restart/Level_1_1.nc"
            "${SWAPPED_DISK_DIR}/chk00002/noahmp_restart/Level_1_0.nc")
file(RENAME "${SWAPPED_DISK_DIR}/chk00002/noahmp_restart/Level_1_tmp.nc"
            "${SWAPPED_DISK_DIR}/chk00002/noahmp_restart/Level_1_1.nc")
run_leg(swapped_on_disk FALSE erf.restart=chk00002 amrex.call_addr2line=0)
file(READ "${SWAPPED_DISK_DIR}/simulation.log" swapped_disk_log)
if(run_result EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: swapped_on_disk succeeded; it must abort")
endif()
string(FIND "${swapped_disk_log}" "swapped or mislabeled" swap_found)
if(swap_found EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: swapped_on_disk stopped (${run_result}) without 'swapped or mislabeled' (see ${SWAPPED_DISK_DIR}/simulation.log)")
endif()
string(FIND "${swapped_disk_log}" "Restored full NoahMP prognostic state" restore_started_swap)
if(NOT restore_started_swap EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: swapped_on_disk restored a level before preflight failed!")
endif()
message("swapped_on_disk: aborted cleanly before any level restore")

# 12. Mutated NetCDF NSOIL=99 on Level_1_0.nc while Manifest is unchanged:
#     must abort during pre-read validation BEFORE restoring Level 0.
set(BAD_NSOIL_DIR "${WORKING_DIRECTORY}/bad_nsoil_preflight")
stage_leg("${BAD_NSOIL_DIR}")
file(COPY "${COLD_DIR}/chk00002" DESTINATION "${BAD_NSOIL_DIR}")
execute_process(
    COMMAND "${PYTHON_EXE}" -c
            "import netCDF4 as nc, sys; ds = nc.Dataset(sys.argv[1], 'r+'); ds.NSOIL = 99; ds.close()"
            "${BAD_NSOIL_DIR}/chk00002/noahmp_restart/Level_1_0.nc"
    RESULT_VARIABLE mutate_rc)
if(NOT mutate_rc EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: failed to mutate NSOIL on Level_1_0.nc (${mutate_rc})")
endif()
run_leg(bad_nsoil_preflight FALSE erf.restart=chk00002 amrex.call_addr2line=0)
file(READ "${BAD_NSOIL_DIR}/simulation.log" bad_nsoil_log)
if(run_result EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: bad_nsoil_preflight succeeded; it must abort")
endif()
string(FIND "${bad_nsoil_log}" "NSOIL=99" nsoil_found)
if(nsoil_found EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: bad_nsoil_preflight stopped (${run_result}) without 'NSOIL=99' (see ${BAD_NSOIL_DIR}/simulation.log)")
endif()
string(FIND "${bad_nsoil_log}" "Restored full NoahMP prognostic state" restore_started_nsoil)
if(NOT restore_started_nsoil EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: bad_nsoil_preflight restored Level 0 before preflight failed on Level 1!")
endif()
message("bad_nsoil_preflight: aborted cleanly before any level restore")

# 13. Cropped WRF nest restart parity + pre-stamp d96c688ea V1 manifest compatibility:
#     d02 covers (2..13, 2..13) [3000..21000 m]; crop to (4..11, 4..11) [6000..18000 m].
set(CROP_COLD_DIR "${WORKING_DIRECTORY}/cropped_wrf_cold")
stage_leg("${CROP_COLD_DIR}")
run_leg(cropped_wrf_cold TRUE
    "erf.nc_init_file_1=wrfinput_d02"
    erf.refinement_indicators=crop1
    erf.crop1.max_level=1
    "erf.crop1.in_box_lo=6000.0 6000.0"
    "erf.crop1.in_box_hi=18000.0 18000.0")

# 13a. Current stamped cropped WRF checkpoint restarts bit-identically.
set(CROP_RST_DIR "${WORKING_DIRECTORY}/cropped_wrf_restart")
stage_leg("${CROP_RST_DIR}")
file(COPY "${CROP_COLD_DIR}/chk00002" DESTINATION "${CROP_RST_DIR}")
run_leg(cropped_wrf_restart TRUE
    erf.restart=chk00002
    "erf.nc_init_file_1=wrfinput_d02"
    erf.refinement_indicators=crop1
    erf.crop1.max_level=1
    "erf.crop1.in_box_lo=6000.0 6000.0"
    "erf.crop1.in_box_hi=18000.0 18000.0")
fcompare_plt(cropped_wrf_restart "${CROP_COLD_DIR}/plt00004" "${CROP_RST_DIR}/plt00004")

# 13b. Emulated pre-stamp d96c688ea V1 cropped WRF checkpoint (ERF_NEST_* attributes
#      removed and Manifest Level_1.nc footprint set to full setup file 2 2 13 13)
#      must restart bit-identically via the explicit compatibility path.
set(CROP_V1_DIR "${WORKING_DIRECTORY}/cropped_wrf_v1_compat")
stage_leg("${CROP_V1_DIR}")
file(COPY "${CROP_COLD_DIR}/chk00002" DESTINATION "${CROP_V1_DIR}")
execute_process(
    COMMAND "${PYTHON_EXE}" -c
            "import netCDF4 as nc, pathlib, sys
d = pathlib.Path(sys.argv[1])
for fn in ('Level_0.nc', 'Level_1.nc'):
    with nc.Dataset(d / fn, 'r+') as ds:
        for attr in list(ds.ncattrs()):
            if attr.startswith('ERF_NEST_'):
                ds.delncattr(attr)
mf = d / 'Manifest'
lines = []
for line in mf.read_text().splitlines():
    parts = line.split()
    if len(parts) == 16 and parts[0] == 'NEST' and parts[1] == '1':
        parts[4], parts[5], parts[6], parts[7] = '2', '2', '13', '13'
        line = ' '.join(parts)
    lines.append(line)
mf.write_text('\\n'.join(lines) + '\\n')"
            "${CROP_V1_DIR}/chk00002/noahmp_restart"
    RESULT_VARIABLE emul_rc)
if(NOT emul_rc EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: failed to emulate d96c688ea V1 checkpoint (${emul_rc})")
endif()
run_leg(cropped_wrf_v1_compat TRUE
    erf.restart=chk00002
    "erf.nc_init_file_1=wrfinput_d02"
    erf.refinement_indicators=crop1
    erf.crop1.max_level=1
    "erf.crop1.in_box_lo=6000.0 6000.0"
    "erf.crop1.in_box_hi=18000.0 18000.0")
file(READ "${CROP_V1_DIR}/simulation.log" crop_v1_log)
string(FIND "${crop_v1_log}" "legacy pre-stamp V1 full-footprint manifest" v1_compat_found)
if(v1_compat_found EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: cropped_wrf_v1_compat missing compatibility log marker")
endif()
fcompare_plt(cropped_wrf_v1_compat "${CROP_COLD_DIR}/plt00004" "${CROP_V1_DIR}/plt00004")

# 13c. Legacy V1 cropped checkpoint with an unpopulated/fill cell inside the saved
#      checkpoint's active crop must abort cleanly BEFORE restoring Level 0.
set(CROP_V1_BAD_DIR "${WORKING_DIRECTORY}/cropped_wrf_v1_unpopulated")
stage_leg("${CROP_V1_BAD_DIR}")
file(COPY "${CROP_V1_DIR}/chk00002" DESTINATION "${CROP_V1_BAD_DIR}")
execute_process(
    COMMAND "${PYTHON_EXE}" -c
            "import netCDF4 as nc, sys
with nc.Dataset(sys.argv[1], 'r+') as ds:
    ds.variables['TSK'][2, 2] = nc.default_fillvals['f8']"
            "${CROP_V1_BAD_DIR}/chk00002/noahmp_restart/Level_1.nc"
    RESULT_VARIABLE fill_rc)
if(NOT fill_rc EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: failed to inject fill value into Level_1.nc (${fill_rc})")
endif()
run_leg(cropped_wrf_v1_unpopulated FALSE
    erf.restart=chk00002
    "erf.nc_init_file_1=wrfinput_d02"
    erf.refinement_indicators=crop1
    erf.crop1.max_level=1
    "erf.crop1.in_box_lo=6000.0 6000.0"
    "erf.crop1.in_box_hi=18000.0 18000.0"
    amrex.call_addr2line=0)
file(READ "${CROP_V1_BAD_DIR}/simulation.log" crop_v1_bad_log)
if(run_result EQUAL 0)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: cropped_wrf_v1_unpopulated succeeded; it must abort")
endif()
string(FIND "${crop_v1_bad_log}" "unpopulated/fill cells" fill_abort_found)
if(fill_abort_found EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: cropped_wrf_v1_unpopulated stopped (${run_result}) without 'unpopulated/fill cells' (see ${CROP_V1_BAD_DIR}/simulation.log)")
endif()
string(FIND "${crop_v1_bad_log}" "Restored full NoahMP prognostic state" restore_started_v1_bad)
if(NOT restore_started_v1_bad EQUAL -1)
    message(FATAL_ERROR "RunWRFSiblingNestsNoahMP.cmake: cropped_wrf_v1_unpopulated restored Level 0 before preflight failed on Level 1!")
endif()
message("cropped_wrf_v1_unpopulated: aborted cleanly before any level restore")
