include("${CMAKE_CURRENT_LIST_DIR}/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/ResolveExecutable.cmake")

foreach(arg NRANKS TEST_EXE INPUT WORKING_DIRECTORY FEXTREMA HEIGHT_FILE)
    if("${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunImmersedBuildingRadiationSLM.cmake: ${arg} is required")
    endif()
endforeach()
if(NOT DEFINED RUNTIME_OPTIONS)
    set(RUNTIME_OPTIONS "")
endif()
if(NOT DEFINED ALLOW_ZERO_SHADOW_SW)
    set(ALLOW_ZERO_SHADOW_SW OFF)
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}"
    CONTEXT "RunImmersedBuildingRadiationSLM.cmake: ERF executable")
erf_resolve_executable(FEXTREMA "${FEXTREMA}" CONFIG "${CONFIG}"
    CONTEXT "RunImmersedBuildingRadiationSLM.cmake: fextrema")
erf_mpi_launcher_command(launch
    LAUNCHER "${MPIEXEC}" NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS ${NRANKS} PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunImmersedBuildingRadiationSLM.cmake")
erf_mpi_launcher_command(launch_one
    LAUNCHER "${MPIEXEC}" NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}"
    NRANKS 1 PREFLAGS "${MPIEXEC_PREFLAGS}"
    CONTEXT "RunImmersedBuildingRadiationSLM.cmake")

set(run_dir "${WORKING_DIRECTORY}/run")
file(REMOVE_RECURSE "${run_dir}")
file(COPY "${WORKING_DIRECTORY}/input_sounding" DESTINATION "${run_dir}")
configure_file("${HEIGHT_FILE}" "${run_dir}/building_heights.txt" COPYONLY)
if(DEFINED RRTMGP_ROOT AND NOT "${RRTMGP_ROOT}" STREQUAL "")
    file(MAKE_DIRECTORY "${run_dir}/radiation_data")
    foreach(name rrtmgp-data-sw-g224-2018-12-04.nc rrtmgp-data-lw-g256-2018-12-04.nc)
        file(CREATE_LINK "${RRTMGP_ROOT}/rrtmgp/data/${name}"
            "${run_dir}/radiation_data/${name}" SYMBOLIC RESULT link_result)
        if(NOT link_result STREQUAL "0")
            message(FATAL_ERROR "Cannot link RRTMGP data ${name}: ${link_result}")
        endif()
    endforeach()
    foreach(name rrtmgp-cloud-optics-coeffs-sw.nc rrtmgp-cloud-optics-coeffs-lw.nc)
        file(CREATE_LINK "${RRTMGP_ROOT}/extensions/cloud_optics/${name}"
            "${run_dir}/radiation_data/${name}" SYMBOLIC RESULT link_result)
        if(NOT link_result STREQUAL "0")
            message(FATAL_ERROR "Cannot link RRTMGP data ${name}: ${link_result}")
        endif()
    endforeach()
endif()

separate_arguments(runtime_options NATIVE_COMMAND "${RUNTIME_OPTIONS}")
execute_process(COMMAND ${launch} ${TEST_EXE} ${INPUT} ${runtime_options}
    WORKING_DIRECTORY "${run_dir}"
    OUTPUT_FILE "${run_dir}/simulation.log" ERROR_FILE "${run_dir}/simulation.log"
    TIMEOUT 300 RESULT_VARIABLE run_result)
if(NOT run_result EQUAL 0)
    message(FATAL_ERROR "Immersed-building radiation run failed (${run_result}); see ${run_dir}/simulation.log")
endif()

function(read_extrema plotfile variable out_min out_max)
    execute_process(COMMAND ${launch_one} ${FEXTREMA} -v "${variable}" "${plotfile}"
        OUTPUT_VARIABLE extrema ERROR_VARIABLE extrema_error RESULT_VARIABLE extrema_result)
    if(NOT extrema_result EQUAL 0 OR
       NOT extrema MATCHES "${variable}[ \t]+([-+0-9.eE]+)[ \t]+([-+0-9.eE]+)")
        message(FATAL_ERROR "Cannot read ${variable} from ${plotfile}: ${extrema}${extrema_error}")
    endif()
    set(${out_min} "${CMAKE_MATCH_1}" PARENT_SCOPE)
    set(${out_max} "${CMAKE_MATCH_2}" PARENT_SCOPE)
endfunction()

set(surface "${run_dir}/building00001")
read_extrema("${surface}" building_heights height_min height_max)
if(NOT height_min EQUAL 0 OR NOT height_max EQUAL 40)
    message(FATAL_ERROR "Expected building heights [0,40], found [${height_min},${height_max}]")
endif()
read_extrema("${surface}" building_shadow shadow_min shadow_max)
if(NOT shadow_min EQUAL 0 OR NOT shadow_max EQUAL 1)
    message(FATAL_ERROR "Building shadow is not binary and nontrivial: [${shadow_min},${shadow_max}]")
endif()
read_extrema("${surface}" terrain_direct_factor terrain_factor_min terrain_factor_max)
if(NOT terrain_factor_min EQUAL 1 OR NOT terrain_factor_max EQUAL 1)
    message(FATAL_ERROR "Flat terrain-only direct factor should be one: [${terrain_factor_min},${terrain_factor_max}]")
endif()
read_extrema("${surface}" building_direct_factor building_factor_min building_factor_max)
if(NOT building_factor_min EQUAL 0 OR NOT building_factor_max EQUAL 1)
    message(FATAL_ERROR "Building direct factor is not zero in shadow and one in sun: [${building_factor_min},${building_factor_max}]")
endif()
read_extrema("${surface}" surface_direct_factor surface_factor_min surface_factor_max)
if(NOT surface_factor_min EQUAL 0 OR NOT surface_factor_max EQUAL 1)
    message(FATAL_ERROR "Final direct factor is not zero in shadow and one in sun: [${surface_factor_min},${surface_factor_max}]")
endif()
read_extrema("${surface}" unshaded_sw_flux_dn raw_min raw_max)
read_extrema("${surface}" terrain_sw_flux_dn terrain_min terrain_max)
if(NOT terrain_min EQUAL raw_min OR NOT terrain_max EQUAL raw_max)
    message(FATAL_ERROR "Flat terrain-only shortwave differs from raw shortwave: raw [${raw_min},${raw_max}], terrain [${terrain_min},${terrain_max}]")
endif()
read_extrema("${surface}" building_sw_flux_dn corrected_min corrected_max)
read_extrema("${surface}" surface_sw_flux_dn surface_min surface_max)
if(NOT raw_min GREATER 0 OR NOT raw_min EQUAL raw_max)
    message(FATAL_ERROR "Expected positive uniform raw shortwave, found [${raw_min},${raw_max}]")
endif()
if((NOT ALLOW_ZERO_SHADOW_SW AND NOT corrected_min GREATER 0) OR
   (ALLOW_ZERO_SHADOW_SW AND corrected_min LESS 0) OR NOT corrected_min LESS raw_min OR
   NOT corrected_max EQUAL raw_max)
    message(FATAL_ERROR "Building shadow did not remove only part of broadband shortwave: raw [${raw_min},${raw_max}], corrected [${corrected_min},${corrected_max}]")
endif()
if(NOT surface_min EQUAL corrected_min OR NOT surface_max EQUAL corrected_max)
    message(FATAL_ERROR "Final surface shortwave differs from building-only shortwave on flat terrain: building [${corrected_min},${corrected_max}], surface [${surface_min},${surface_max}]")
endif()

set(lsm "${run_dir}/plt_lsm_00001")
foreach(variable SW_dw_dir_vis SW_dw_dir_nir)
    read_extrema("${lsm}" "${variable}" direct_min direct_max)
    if(NOT direct_min EQUAL 0 OR NOT direct_max GREATER 0)
        message(FATAL_ERROR "SLM ${variable} is not zero in shadow and positive in sun: [${direct_min},${direct_max}]")
    endif()
endforeach()
