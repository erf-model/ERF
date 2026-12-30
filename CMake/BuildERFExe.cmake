function(target_link_libraries_system target visibility)
  set(libs ${ARGN})
  foreach(lib ${libs})
    get_target_property(lib_include_dirs ${lib} INTERFACE_INCLUDE_DIRECTORIES)
    target_include_directories(${target} SYSTEM ${visibility} ${lib_include_dirs})
    target_link_libraries(${target} ${visibility} ${lib})
  endforeach(lib)
endfunction(target_link_libraries_system)

# Link library but only propagate include directories, not link options
function(target_link_libraries_includes_only target visibility lib)
  # Link the library (this target will use it)
  target_link_libraries(${target} PRIVATE ${lib})

  # But propagate includes with specified visibility
  get_target_property(lib_include_dirs ${lib} INTERFACE_INCLUDE_DIRECTORIES)
  if(lib_include_dirs)
    target_include_directories(${target} ${visibility} ${lib_include_dirs})
  endif()
endfunction()

function(erf_add_native_shoc_sources target)
  set(SRC_DIR ${PROJECT_SOURCE_DIR}/Source)

  target_sources(${target} PRIVATE
    ${SRC_DIR}/PBL/Shoc/ERF_ShocStructure.cpp
    ${SRC_DIR}/PBL/Shoc/ERF_ShocTKE.cpp
    ${SRC_DIR}/PBL/Shoc/ERF_ShocMoments.cpp
    ${SRC_DIR}/PBL/Shoc/ERF_ShocPDF.cpp
    ${SRC_DIR}/PBL/Shoc/ERF_ShocEnergyFixer.cpp
    ${SRC_DIR}/PBL/Shoc/ERF_ShocImplicit.cpp
    ${SRC_DIR}/PBL/Shoc/ERF_ShocDriver.cpp
    ${SRC_DIR}/PBL/Shoc/ERF_ShocPreprocess.cpp
    ${SRC_DIR}/PBL/Shoc/ERF_ShocDiagnostics.cpp
    ${SRC_DIR}/PBL/Shoc/ERF_ShocCoupling.cpp
  )

  target_include_directories(${target} PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/PBL/Shoc>)
endfunction()

function(build_erf_lib erf_lib_name)

  set(SRC_DIR ${PROJECT_SOURCE_DIR}/Source)
  set(BIN_DIR ${PROJECT_BINARY_DIR}/Source/${erf_lib_name})

  include(${PROJECT_SOURCE_DIR}/CMake/SetERFCompileFlags.cmake)
  set_erf_compile_flags(${erf_lib_name})

  target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_MOISTURE)

  # WDM6 literal precision. The Fortran parameters in ERF_module_mp_wdm6.F90
  # are written without kind suffixes, so as compiled today they carry float32
  # rounding. ON reproduces that in the native path; OFF uses true doubles and
  # is the correct pairing when the Fortran is built -fdefault-real-8.
  # See the LITERAL PRECISION CONTRACT comment in Source/Microphysics/WDM6/ERF_WDM6.H.
  #
  # Defaults ON because the Fortran is the oracle and is unmodified: matching it
  # is the parity-preserving choice. Turning this OFF without also setting
  # ERF_WDM6_FORTRAN_REAL8 puts the two paths back out of agreement. Verified to
  # close the G13e pidep divergence bit-for-bit, 14/14 quantities equal.
  option(ERF_WDM6_F32_LITERALS
         "Reproduce the Fortran unsuffixed-literal float32 rounding in native WDM6 constants" ON)
  if(ERF_WDM6_F32_LITERALS)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_WDM6_F32_LITERALS)
  endif()

  # Build the WDM6 Fortran with promoted default reals so its unsuffixed
  # literals evaluate in double. Scoped to the WDM6 sources only, so WSM6,
  # Morrison and SAM are untouched. The module declares every variable
  # real(kind=kind_phys) and the isohelper uses explicit real(c_double), so
  # this affects literals and nothing else.
  if(ERF_WDM6_FORTRAN_REAL8)
    set_source_files_properties(
      ${PROJECT_SOURCE_DIR}/Source/Microphysics/WDM6/ERF_module_mp_wdm6.F90
      ${PROJECT_SOURCE_DIR}/Source/Microphysics/WDM6/ERF_module_mp_wdm6_isohelper.F90
      PROPERTIES COMPILE_OPTIONS "-fdefault-real-8;-fdefault-double-8")
  endif()

  if(ERF_ENABLE_KOKKOS)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_KOKKOS)
    target_include_directories(${erf_lib_name} PUBLIC
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/PhysicsInterfaces>
                              )
  endif()

  if(ERF_ENABLE_MULTIBLOCK)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_MULTIBLOCK)
  endif()

  if(ERF_ENABLE_PARTICLES AND ERF_ENABLE_ML_UPHYS_DIAGNOSTICS)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_ML_UPHYS_DIAGNOSTICS)
  endif()

  if(ERF_ENABLE_PARTICLES)
    target_sources(${erf_lib_name} PRIVATE
                   ${SRC_DIR}/Particles/ERFPCEvolve.cpp
                   ${SRC_DIR}/Particles/ERFPCInitializations.cpp
                   ${SRC_DIR}/Particles/ERFPCUtils.cpp
                   ${SRC_DIR}/Particles/ERFTracers.cpp
                   ${SRC_DIR}/Particles/ERF_SDInitialization.cpp
                   ${SRC_DIR}/Particles/ERF_SuperDropletPCAddParticles.cpp
                   ${SRC_DIR}/Particles/ERF_SuperDropletPCAdvection.cpp
                   ${SRC_DIR}/Particles/ERF_SuperDropletPCBoundaries.cpp
                   ${SRC_DIR}/Particles/ERF_SuperDropletPCCoalescence.cpp
                   ${SRC_DIR}/Particles/ERF_SuperDropletPCDiagnostics.cpp
                   ${SRC_DIR}/Particles/ERF_SuperDropletPCInitializations.cpp
                   ${SRC_DIR}/Particles/ERF_SuperDropletPCMassChange.cpp
                   ${SRC_DIR}/Particles/ERF_SuperDropletPCRecycle.cpp
                   ${SRC_DIR}/Particles/ERF_SuperDropletPCUtils.cpp)
    target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Particles>)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_PARTICLES)
  endif()

  if(ERF_ENABLE_FFT)
    target_sources(${erf_lib_name} PRIVATE
                   ${SRC_DIR}/LinearSolvers/ERF_SolveWithFFT.cpp)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_FFT)
  endif()

  ########################## NETCDF ##################################
  if(ERF_ENABLE_NETCDF)
    target_sources(${erf_lib_name} PRIVATE
                   ${SRC_DIR}/Initialization/ERF_InitFromWRFInput.cpp
                   ${SRC_DIR}/Initialization/ERF_InitFromMetgrid.cpp
                   ${SRC_DIR}/Initialization/ERF_InitLandFromMetgrid.cpp
                   ${SRC_DIR}/Initialization/ERF_InitFromNCFile.cpp
                   ${SRC_DIR}/IO/ERF_NCInterface.cpp
                   ${SRC_DIR}/IO/ERF_NCPlotFile.cpp
                   ${SRC_DIR}/IO/ERF_ReadFromMetgrid.cpp
                   ${SRC_DIR}/IO/ERF_ReadFromWRFBdy.cpp
                   ${SRC_DIR}/IO/ERF_ReadFromWRFInput.cpp
                   ${SRC_DIR}/IO/ERF_ReadFromWRFLow.cpp)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_NETCDF)
  endif()

  ########################## NOAHMP ##################################
  if(ERF_ENABLE_NOAHMP)
    target_include_directories(${erf_lib_name} PUBLIC
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/LandSurfaceModel/Noah-MP>
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Submodules/Noah-MP/drivers/erf>)
    target_sources(${erf_lib_name} PRIVATE
                   ${SRC_DIR}/LandSurfaceModel/Noah-MP/ERF_NOAHMP_Init.cpp
                   ${SRC_DIR}/LandSurfaceModel/Noah-MP/ERF_NOAHMP_Advance.cpp
                   ${SRC_DIR}/LandSurfaceModel/Noah-MP/ERF_NOAHMP_Precip.cpp
                   ${SRC_DIR}/LandSurfaceModel/Noah-MP/ERF_NOAHMP_IO.cpp)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_NOAHMP)
    target_link_libraries_system(${erf_lib_name} PUBLIC NoahMP::noahmp)
    target_link_libraries(${erf_lib_name} PUBLIC Threads::Threads)
  endif()

  ########################### GPU defs for KOKKOS #################################
  if(ERF_ENABLE_CUDA)
      target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_CUDA)
  endif()
  if(ERF_ENABLE_HIP)
      target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_HIP)
  endif()
  if(ERF_ENABLE_SYCL)
      target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_SYCL)
  endif()

  ########################### RRTMGP #################################
  # RRTMGP radiation with its AMReX backend (erf.rrtmgp_backend = amrex), which uses
  # neither Kokkos nor the RRTMGP library, only netCDF to read the lookup tables
  if(ERF_ENABLE_NETCDF)
    target_sources(${erf_lib_name} PRIVATE
                   ${SRC_DIR}/Radiation/RRTMGP/ERF_Radiation.cpp
                   ${SRC_DIR}/Radiation/RRTMGP/ERF_RRTMGP_Backend.cpp
                   ${SRC_DIR}/Radiation/RRTMGP/ERF_RRTMGP_AMReXBackend.cpp
                   ${SRC_DIR}/Radiation/RRTMGP/ERF_RRTMGP_AMReXLoad.cpp
                  )
    target_include_directories(${erf_lib_name} PUBLIC
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Radiation/RRTMGP>
                              )
  endif()

  # Its Kokkos backend (erf.rrtmgp_backend = kokkos or both): the RRTMGP library
  if(ERF_ENABLE_RRTMGP)
    set(RRTMGP_ERF_SOURCES
        ${SRC_DIR}/Radiation/RRTMGP/ERF_RRTMGP_Interface.cpp
        ${SRC_DIR}/Radiation/RRTMGP/ERF_RRTMGP_KokkosBackend.cpp
        ${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/rrtmgp/mo_rrtmgp_util_reorder.cpp
        ${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/rrtmgp/kernels/mo_gas_optics_kernels.cpp
        ${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/rte/expand_and_transpose.cpp
        ${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/rte/kernels/mo_fluxes_broadband_kernels.cpp
        ${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/rte/kernels/mo_optical_props_kernels.cpp
        ${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/rte/kernels/mo_rte_solver_kernels.cpp
        ${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/examples/mo_load_coefficients.cpp
        ${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/examples/all-sky/mo_garand_atmos_io.cpp
        ${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/examples/all-sky/mo_load_cloud_coefficients.cpp
        ${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/extensions/fluxes_byband/mo_fluxes_byband_kernels.cpp
    )

    # RRTMGP is third-party code. Mark only its include directories as SYSTEM
    # so warnings from its headers do not leak into ordinary ERF translation
    # units that include ERF.H.
    target_include_directories(${erf_lib_name} SYSTEM PUBLIC
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp>
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/rrtmgp>
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/rrtmgp/kernels>
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/rte>
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/rte/kernels>
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/examples>
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/examples/all-sky>
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/extensions/cloud_optics>
                               $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Submodules/RRTMGP/cpp/extensions/fluxes_byband>
                              )
    target_sources(${erf_lib_name} PRIVATE
                   ${RRTMGP_ERF_SOURCES}
                  )
    set_source_files_properties(${RRTMGP_ERF_SOURCES}
      PROPERTIES COMPILE_OPTIONS
      "$<$<COMPILE_LANG_AND_ID:CXX,GNU,Clang,AppleClang>:-Wno-unused-local-typedefs>;$<$<COMPILE_LANG_AND_ID:CXX,Clang,AppleClang>:-Wno-c++11-narrowing>"
    )
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_RRTMGP)
    target_compile_definitions(${erf_lib_name} PUBLIC RRTMGP_ENABLE_KOKKOS)
  endif()

  erf_add_native_shoc_sources(${erf_lib_name})
  target_compile_definitions(${erf_lib_name} PUBLIC ERF_HAS_SHOC_FAMILY)

  # Shared Fortran support modules. module_libmassv and mp_radar exist as
  # byte-identical copies under WSM6 and WDM6, and module_model_constants under
  # Morrison and WDM6. Adding two copies to one target compiles the same module
  # twice, which races on the .mod output and duplicates the link symbols, so
  # each module is added exactly once here and left out of the per-scheme blocks
  # below. Which copy is picked is arbitrary; they are the same bytes.
  set(ERF_SHARED_FORT_SOURCES)
  if(ERF_ENABLE_WSM6_FORT OR ERF_ENABLE_WDM6_FORT)
    if(ERF_ENABLE_WSM6_FORT)
      set(_erf_massv_dir WSM6)
    else()
      set(_erf_massv_dir WDM6)
    endif()
    list(APPEND ERF_SHARED_FORT_SOURCES
         ${SRC_DIR}/Microphysics/${_erf_massv_dir}/ERF_module_libmassv.F90
         ${SRC_DIR}/Microphysics/${_erf_massv_dir}/ERF_mp_radar.F90
         )
  endif()
  if(ERF_ENABLE_MORR_FORT OR ERF_ENABLE_WDM6_FORT)
    if(ERF_ENABLE_MORR_FORT)
      set(_erf_const_dir Morrison)
    else()
      set(_erf_const_dir WDM6)
    endif()
    list(APPEND ERF_SHARED_FORT_SOURCES
         ${SRC_DIR}/Microphysics/${_erf_const_dir}/ERF_module_model_constants.F90
         )
  endif()
  if(ERF_SHARED_FORT_SOURCES)
    target_sources(${erf_lib_name} PRIVATE ${ERF_SHARED_FORT_SOURCES})
  endif()

  # Any Fortran in the build: the exit trap in main.cpp flushes the Fortran units
  # before it ends the process (ERF_FlushFortranUnits.F90).
  if(ERF_ENABLE_MORR_FORT OR ERF_ENABLE_WSM6_FORT OR ERF_ENABLE_WDM6_FORT OR ERF_ENABLE_NOAHMP)
    target_sources(${erf_lib_name} PRIVATE ${SRC_DIR}/Utils/ERF_FlushFortranUnits.F90)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_HAS_FORTRAN)
  endif()

  if(ERF_ENABLE_MORR_FORT)
  target_sources(${erf_lib_name}
     PRIVATE
       ${SRC_DIR}/Microphysics/Morrison/ERF_module_mp_morr_two_moment.F90
       ${SRC_DIR}/Microphysics/Morrison/ERF_module_mp_morr_two_moment_isohelper.F90
       )
  target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_MORR_FORT)
  endif()

  if(ERF_ENABLE_WSM6_FORT)
    target_sources(${erf_lib_name}
       PRIVATE
         ${SRC_DIR}/Microphysics/WSM6/ERF_module_mp_wsm6.F90
         ${SRC_DIR}/Microphysics/WSM6/ERF_module_mp_wsm6_isohelper.F90
         )
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_WSM6_FORT)
  endif()

  if(ERF_ENABLE_WDM6_FORT)
    target_sources(${erf_lib_name}
       PRIVATE
         ${SRC_DIR}/Microphysics/WDM6/ERF_module_mp_wdm6.F90
         ${SRC_DIR}/Microphysics/WDM6/ERF_module_mp_wdm6_isohelper.F90
         )
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_WDM6_FORT)
  endif()

  if(ERF_ENABLE_WINDFARM)
    target_sources(${erf_lib_name} PRIVATE
      ${SRC_DIR}/Initialization/ERF_InitWindFarm.cpp
      ${SRC_DIR}/WindFarmParametrization/ERF_WindFarm.cpp
      ${SRC_DIR}/WindFarmParametrization/Fitch/ERF_AdvanceFitch.cpp
      ${SRC_DIR}/WindFarmParametrization/EWP/ERF_AdvanceEWP.cpp
      ${SRC_DIR}/WindFarmParametrization/SimpleActuatorDisk/ERF_AdvanceSimpleAD.cpp
      ${SRC_DIR}/WindFarmParametrization/GeneralActuatorDisk/ERF_AdvanceGeneralAD.cpp
    )
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_WINDFARM)
  endif()

  if(ERF_ENABLE_FIRE OR ERF_ENABLE_FLOOD)
    # The surface-coupling layer the fire and the flood couplings share: the 2D
    # grid over one level, its maps to the columns, the engine registry, the
    # common inputs and start-up checks
    target_sources(${erf_lib_name} PRIVATE
      ${SRC_DIR}/SurfaceCoupling/ERF_SurfaceCouplingParams.cpp
      ${SRC_DIR}/SurfaceCoupling/ERF_SurfaceGrid.cpp
      ${SRC_DIR}/SurfaceCoupling/ERF_SurfacePrerequisites.cpp
    )
    target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/SurfaceCoupling>)
  endif()

  if(ERF_ENABLE_FIRE)
    # The fire coupling, atmosphere side, shared by every fire engine
    target_sources(${erf_lib_name} PRIVATE
      ${SRC_DIR}/FireCoupling/ERF_FireCoupler.cpp
      ${SRC_DIR}/FireCoupling/ERF_FireCouplingParams.cpp
      ${SRC_DIR}/FireCoupling/ERF_FireEngineRegistry.cpp
      ${SRC_DIR}/FireCoupling/ERF_FireGrid.cpp
      ${SRC_DIR}/FireCoupling/ERF_FirePrerequisites.cpp
      ${SRC_DIR}/FireCoupling/ERF_FireWindExtract.cpp
      ${SRC_DIR}/FireCoupling/ERF_FireSurfaceHeight.cpp
      ${SRC_DIR}/FireCoupling/ERF_FireSmokeEmission.cpp
    )
    target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/FireCoupling>)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_FIRE)

    # Fire engines live outside ERF, each in a directory that provides
    # ERFFireEngine.cmake defining erf_fire_engine_add(target). The function is
    # called right after its file is included, so every engine may use the same
    # name; ERF_FIRE_ENGINE_DIR holds the engine's directory during the call.
    foreach(_fire_dir IN LISTS ERF_FIRE_ENGINE_DIRS)
      get_filename_component(_fire_dir "${_fire_dir}" ABSOLUTE)
      if(NOT EXISTS "${_fire_dir}/ERFFireEngine.cmake")
        message(FATAL_ERROR "ERF_FIRE_ENGINE_DIRS: ${_fire_dir} has no ERFFireEngine.cmake")
      endif()
      set(ERF_FIRE_ENGINE_DIR "${_fire_dir}")
      # CMake keeps a function once it is defined, so a file that does not define
      # erf_fire_engine_add would call the one of the directory before it. This
      # definition, replaced by the file's own, stops the configure instead.
      function(erf_fire_engine_add target)
        message(FATAL_ERROR "${ERF_FIRE_ENGINE_DIR}/ERFFireEngine.cmake does not define erf_fire_engine_add(target)")
      endfunction()
      include("${_fire_dir}/ERFFireEngine.cmake")
      erf_fire_engine_add(${erf_lib_name})
      message(STATUS "ERF fire engine directory: ${_fire_dir}")
    endforeach()
  elseif(ERF_FIRE_ENGINE_DIRS)
    message(FATAL_ERROR "ERF_FIRE_ENGINE_DIRS is set but ERF_ENABLE_FIRE is OFF")
  endif()

  if(ERF_ENABLE_FLOOD)
    # The flood coupling, atmosphere side, shared by every flood engine
    target_sources(${erf_lib_name} PRIVATE
      ${SRC_DIR}/FloodCoupling/ERF_FloodCoupler.cpp
      ${SRC_DIR}/FloodCoupling/ERF_FloodCouplingParams.cpp
      ${SRC_DIR}/FloodCoupling/ERF_FloodEngineRegistry.cpp
      ${SRC_DIR}/FloodCoupling/ERF_FloodGrid.cpp
      ${SRC_DIR}/FloodCoupling/ERF_FloodPrerequisites.cpp
    )
    target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/FloodCoupling>)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_FLOOD)

    # Flood engines live outside ERF, each in a directory that provides
    # ERFFloodEngine.cmake defining erf_flood_engine_add(target), called right
    # after its file is included; ERF_FLOOD_ENGINE_DIR holds the engine's
    # directory during the call.
    foreach(_flood_dir IN LISTS ERF_FLOOD_ENGINE_DIRS)
      get_filename_component(_flood_dir "${_flood_dir}" ABSOLUTE)
      if(NOT EXISTS "${_flood_dir}/ERFFloodEngine.cmake")
        message(FATAL_ERROR "ERF_FLOOD_ENGINE_DIRS: ${_flood_dir} has no ERFFloodEngine.cmake")
      endif()
      set(ERF_FLOOD_ENGINE_DIR "${_flood_dir}")
      # A file that does not define erf_flood_engine_add would otherwise call
      # the one of the directory before it; this definition stops the configure.
      function(erf_flood_engine_add target)
        message(FATAL_ERROR "${ERF_FLOOD_ENGINE_DIR}/ERFFloodEngine.cmake does not define erf_flood_engine_add(target)")
      endfunction()
      include("${_flood_dir}/ERFFloodEngine.cmake")
      erf_flood_engine_add(${erf_lib_name})
      message(STATUS "ERF flood engine directory: ${_flood_dir}")
    endforeach()
  elseif(ERF_FLOOD_ENGINE_DIRS)
    message(FATAL_ERROR "ERF_FLOOD_ENGINE_DIRS is set but ERF_ENABLE_FLOOD is OFF")
  endif()

  if(ERF_ENABLE_DUST)
    # The dust scalars sit in the conserved state after the base scalar
    # (ERF_IndexDefines.H), so their number is fixed when ERF is compiled
    if(NOT ERF_NUM_DUST_SCALARS MATCHES "^[1-9][0-9]*$")
      message(FATAL_ERROR "ERF_NUM_DUST_SCALARS = '${ERF_NUM_DUST_SCALARS}' must be a positive integer")
    endif()
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_DUST ERF_NUM_DUST_SCALARS=${ERF_NUM_DUST_SCALARS})
    target_sources(${erf_lib_name} PRIVATE
      ${SRC_DIR}/DustCoupling/ERF_DustCoupling.cpp
      ${SRC_DIR}/DustCoupling/ERF_DustModelRegistry.cpp
    )
    target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${SRC_DIR}/DustCoupling>)

    # Dust models live outside ERF, each in a directory that provides
    # ERFDustModel.cmake defining erf_dust_model_add(target), as fire engines
    # do; ERF_DUST_MODEL_DIR holds the model's directory during the call.
    foreach(_dust_dir IN LISTS ERF_DUST_MODEL_DIRS)
      get_filename_component(_dust_dir "${_dust_dir}" ABSOLUTE)
      if(NOT EXISTS "${_dust_dir}/ERFDustModel.cmake")
        message(FATAL_ERROR "ERF_DUST_MODEL_DIRS: ${_dust_dir} has no ERFDustModel.cmake")
      endif()
      set(ERF_DUST_MODEL_DIR "${_dust_dir}")
      # As for the fire engines above: this definition, replaced by the file's own, stops the
      # configure when the file does not define erf_dust_model_add.
      function(erf_dust_model_add target)
        message(FATAL_ERROR "${ERF_DUST_MODEL_DIR}/ERFDustModel.cmake does not define erf_dust_model_add(target)")
      endfunction()
      include("${_dust_dir}/ERFDustModel.cmake")
      erf_dust_model_add(${erf_lib_name})
      message(STATUS "ERF dust model directory: ${_dust_dir}")
    endforeach()
  elseif(ERF_DUST_MODEL_DIRS)
    message(FATAL_ERROR "ERF_DUST_MODEL_DIRS is set but ERF_ENABLE_DUST is OFF")
  endif()

  if(ERF_ENABLE_MOVING_BODIES)
    # The actuator core: velocity sampling at points, Gaussian force spreading onto the
    # momentum sources, wake sampling lines and running statistics, for bodies in the flow.
    target_sources(${erf_lib_name} PRIVATE
      ${SRC_DIR}/MovingBodies/Core/ERF_ActuatorSampling.cpp
      ${SRC_DIR}/MovingBodies/Core/ERF_ActuatorSpreading.cpp
      ${SRC_DIR}/MovingBodies/Core/ERF_WakeLines.cpp
      ${SRC_DIR}/MovingBodies/Coupling/ERF_StructureModelRegistry.cpp
      ${SRC_DIR}/MovingBodies/Coupling/ERF_StructureCoupling.cpp
      ${SRC_DIR}/MovingBodies/Coupling/ERF_StructureCoarseSource.cpp
    )
    target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${SRC_DIR}/MovingBodies/Core>)
    target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${SRC_DIR}/MovingBodies/Coupling>)
    target_compile_definitions(${erf_lib_name} PUBLIC ERF_USE_MOVING_BODIES)

    # Structure models live outside ERF, each in a directory that provides
    # ERFStructureModel.cmake defining erf_structure_model_add(target), as the
    # fire engines do; ERF_STRUCTURE_MODEL_DIR holds the directory during the call.
    foreach(_structure_dir IN LISTS ERF_STRUCTURE_MODEL_DIRS)
      get_filename_component(_structure_dir "${_structure_dir}" ABSOLUTE)
      if(NOT EXISTS "${_structure_dir}/ERFStructureModel.cmake")
        message(FATAL_ERROR "ERF_STRUCTURE_MODEL_DIRS: ${_structure_dir} has no ERFStructureModel.cmake")
      endif()
      set(ERF_STRUCTURE_MODEL_DIR "${_structure_dir}")
      # As for the fire engines above: this definition, replaced by the file's own, stops the
      # configure when the file does not define erf_structure_model_add.
      function(erf_structure_model_add target)
        message(FATAL_ERROR "${ERF_STRUCTURE_MODEL_DIR}/ERFStructureModel.cmake does not define erf_structure_model_add(target)")
      endfunction()
      include("${_structure_dir}/ERFStructureModel.cmake")
      erf_structure_model_add(${erf_lib_name})
      message(STATUS "ERF structure model directory: ${_structure_dir}")
    endforeach()
  elseif(ERF_STRUCTURE_MODEL_DIRS)
    message(FATAL_ERROR "ERF_STRUCTURE_MODEL_DIRS is set but ERF_ENABLE_MOVING_BODIES is OFF")
  endif()

  if(ERF_BUILD_LIBRARY_ONLY)
    # In library-only superbuild mode, archive extraction + weak amrex_probinit
    # requires a forced reference path (see ERF.cpp/ERF_Prob.cpp link anchor).
    # Avoid cross-library symbol collisions when ERF and REMORA both enable
    # their NetCDF helper layers inside one parent executable.
    target_compile_definitions(${erf_lib_name} PRIVATE
                   ERF_REMORA_FORCE_PROBINIT_LINK=1
                   amrex_probinit=erf_probinit
                   ncutils=erf_ncutils)
    target_compile_definitions(${erf_lib_name} PRIVATE
                   Problem=ERFProblem
                   ProblemBase=ERFProblemBase
                   SolverChoice=ERFSolverChoice)
    target_sources(${erf_lib_name} PRIVATE
                   ${PROJECT_SOURCE_DIR}/Exec/ERF_Prob.cpp)
  endif()

  # The ERF side of the coupling to an ocean model, which a driver (COASTER) runs.
  # Compiled in every build, as in GNU make: timeStep calls into it, and it does
  # nothing unless a driver supplies coupled fields.
  target_sources(${erf_lib_name} PRIVATE
                 ${SRC_DIR}/Coupling/ERF_to_REMORA.cpp)

  target_sources(${erf_lib_name}
     PRIVATE
       ${SRC_DIR}/ERF_Derive.cpp
       ${SRC_DIR}/ERF.cpp
       ${SRC_DIR}/DataStructs/ERF_DataStruct.cpp
       ${SRC_DIR}/ERF_Constructors.cpp
       ${SRC_DIR}/ERF_Diagnostics.cpp
       ${SRC_DIR}/ERF_MakeNewArrays.cpp
       ${SRC_DIR}/ERF_MakeNewLevel.cpp
       ${SRC_DIR}/Advection/ERF_AdvectionSrcForMom.cpp
       ${SRC_DIR}/Advection/ERF_AdvectionSrcForMom_ConstantDz.cpp
       ${SRC_DIR}/Advection/ERF_AdvectionSrcForMom_StretchedDz.cpp
       ${SRC_DIR}/Advection/ERF_AdvectionSrcForMom_EB.cpp
       ${SRC_DIR}/Advection/ERF_AdvectionSrcForMom_TF.cpp
       ${SRC_DIR}/Advection/ERF_AdvectionSrcForState.cpp
       ${SRC_DIR}/Advection/ERF_AdvectionSrcForOpenBC.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_SurfaceLayer.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_SurfaceModel.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_MOSTAverage.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_BoundaryConditionsCons.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_BoundaryConditionsXvel.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_BoundaryConditionsYvel.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_BoundaryConditionsZvel.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_BoundaryConditionsBaseState.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_BoundaryConditionsBndryReg.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_BoundaryConditionsRealbdy.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_FillPatch.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_FillCoarsePatch.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_FillIntermediatePatch.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_FillBdyCCVels.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_FillPatcher.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_PhysBCFunct.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_BoundaryConditionsInflowProfile.cpp
       ${SRC_DIR}/BoundaryConditions/ERF_InflowProfile.cpp
       ${SRC_DIR}/Coupling/ERF_WaveCoupling.cpp
       ${SRC_DIR}/DataStructs/ERF_RadStruct.cpp
       ${SRC_DIR}/Diffusion/ERF_DiffusionSrcForMom.cpp
       ${SRC_DIR}/Diffusion/ERF_DiffusionSrcForMom_EB.cpp
       ${SRC_DIR}/Diffusion/ERF_DiffusionSrcForState_N.cpp
       ${SRC_DIR}/Diffusion/ERF_AdvDiffSrcForState_N.cpp
       ${SRC_DIR}/Diffusion/ERF_DiffusionSrcForState_S.cpp
       ${SRC_DIR}/Diffusion/ERF_DiffusionSrcForState_T.cpp
       ${SRC_DIR}/Diffusion/ERF_DiffusionSrcForState_EB.cpp
       ${SRC_DIR}/Diffusion/ERF_ImplicitDiff_N.cpp
       ${SRC_DIR}/Diffusion/ERF_ImplicitDiff_S.cpp
       ${SRC_DIR}/Diffusion/ERF_ImplicitDiff_T.cpp
       ${SRC_DIR}/Diffusion/ERF_ComputeStress_EB.cpp
       ${SRC_DIR}/Diffusion/ERF_ComputeStress_N.cpp
       ${SRC_DIR}/Diffusion/ERF_ComputeStress_S.cpp
       ${SRC_DIR}/Diffusion/ERF_ComputeStress_T.cpp
       ${SRC_DIR}/Diffusion/ERF_ComputeStrain_EB.cpp
       ${SRC_DIR}/Diffusion/ERF_ComputeStrain_N.cpp
       ${SRC_DIR}/Diffusion/ERF_ComputeStrain_S.cpp
       ${SRC_DIR}/Diffusion/ERF_ComputeStrain_T.cpp
       ${SRC_DIR}/Diffusion/ERF_ComputeTurbulentViscosity.cpp
       ${SRC_DIR}/DataStructs/ERF_TurbStruct.cpp
       ${SRC_DIR}/EB/ERF_EBAdvectionSrcForState.cpp
       ${SRC_DIR}/EB/ERF_EBAux.cpp
       ${SRC_DIR}/EB/ERF_EB.cpp
       ${SRC_DIR}/EB/ERF_EBCutCell.cpp
       ${SRC_DIR}/EB/ERF_EBInit.cpp
       ${SRC_DIR}/EB/ERF_EBRedistribute.cpp
       ${SRC_DIR}/Initialization/ERF_InitBCs.cpp
       ${SRC_DIR}/Initialization/ERF_WRFSurfaceFields.cpp
       ${SRC_DIR}/Initialization/ERF_InitCustomPertState.cpp
       ${SRC_DIR}/Initialization/ERF_InitCustomTerrain.cpp
       ${SRC_DIR}/Initialization/ERF_InitFromCustomBinary.cpp
       ${SRC_DIR}/Initialization/ERF_InitFromHSE.cpp
       ${SRC_DIR}/Initialization/ERF_InitFromInputSounding.cpp
       ${SRC_DIR}/Initialization/ERF_InitGeowind.cpp
       ${SRC_DIR}/Initialization/ERF_InitRayleigh.cpp
       ${SRC_DIR}/Initialization/ERF_RebuildBaseState.cpp
       ${SRC_DIR}/Initialization/ERF_NestedBaseState.cpp
       ${SRC_DIR}/Initialization/ERF_InitSponge.cpp
       ${SRC_DIR}/Initialization/ERF_Init1D.cpp
       ${SRC_DIR}/Initialization/ERF_InitTurbPert.cpp
       ${SRC_DIR}/DataStructs/ERF_TurbPertStruct.cpp
       ${SRC_DIR}/Initialization/ERF_InitImmersedForcing.cpp
       ${SRC_DIR}/Initialization/ERF_InitForEnsemble.cpp
       ${SRC_DIR}/IO/ERF_Checkpoint.cpp
       ${SRC_DIR}/IO/ERF_Provenance.cpp
       ${SRC_DIR}/IO/ERF_ReadBndryPlanes.cpp
       ${SRC_DIR}/IO/ERF_WriteBndryPlanes.cpp
       ${SRC_DIR}/IO/ERF_TrackerOutput.cpp
       ${SRC_DIR}/IO/ERF_Write1DProfiles.cpp
       ${SRC_DIR}/IO/ERF_Write1DProfiles_stag.cpp
       ${SRC_DIR}/IO/ERF_WriteScalarProfiles.cpp
       ${SRC_DIR}/IO/ERF_Plotfile.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2DCatalog.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2D.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2DFill.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2DMetadata.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2DCloudOptics.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2DCloudyPBL.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2DWaterPath.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2DPrecip.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2DSampledField.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2DSampledLevel.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2DInterpolator.cpp
       ${SRC_DIR}/IO/ERF_Plotfile2DUtils.cpp
       ${SRC_DIR}/IO/ERF_SampleData.cpp
       ${SRC_DIR}/IO/ERF_StationSampler.cpp
       ${SRC_DIR}/Diagnostics/ERF_NearSurfaceDiagnostics.cpp
       ${SRC_DIR}/Diagnostics/ERF_SeaLevelPressure.cpp
       ${SRC_DIR}/IO/ERF_WriteSubvolume.cpp
       ${SRC_DIR}/IO/ERF_WriteJobInfo.cpp
       ${SRC_DIR}/IO/ERF_BuildDescription.cpp
       ${SRC_DIR}/IO/ERF_InputPreflight.cpp
       ${SRC_DIR}/IO/ERF_NoahMPGitHash.cpp
       ${SRC_DIR}/IO/ERF_SourceCommit.cpp
       ${SRC_DIR}/IO/ERF_ConsoleIO.cpp
       ${SRC_DIR}/IO/ERF_ReadFromERFBdy.cpp
       ${SRC_DIR}/IO/ERF_WriteERFBdy.cpp
       ${SRC_DIR}/LinearSolvers/ERF_CoarseFineFaces.cpp
       ${SRC_DIR}/LinearSolvers/ERF_PoissonSolve.cpp
       ${SRC_DIR}/LinearSolvers/ERF_PoissonSolve_tb.cpp
       ${SRC_DIR}/LinearSolvers/ERF_PoissonWallDist.cpp
       ${SRC_DIR}/LinearSolvers/ERF_ComputeDivergence.cpp
       ${SRC_DIR}/LinearSolvers/ERF_FillZeroAreaFaceFluxes.cpp
       ${SRC_DIR}/LinearSolvers/ERF_ImposeBCsOnPhi.cpp
       ${SRC_DIR}/LinearSolvers/ERF_ImmersedPoisson.cpp
       ${SRC_DIR}/LinearSolvers/ERF_ImmersedProjection.cpp
       ${SRC_DIR}/LinearSolvers/ERF_SolveWithEBMLMG.cpp
       ${SRC_DIR}/LinearSolvers/ERF_SolveWithGMRES.cpp
       ${SRC_DIR}/LinearSolvers/ERF_SolveWithTerrainMLMG.cpp
       ${SRC_DIR}/LinearSolvers/ERF_SolveWithMLMG.cpp
       ${SRC_DIR}/LinearSolvers/ERF_TerrainPoisson.cpp
       ${SRC_DIR}/Microphysics/ERF_MicrophysicsColumns.cpp
       ${SRC_DIR}/Microphysics/Morrison/ERF_InitMorrison.cpp
       ${SRC_DIR}/Microphysics/Morrison/ERF_AdvanceMorrison.cpp
       ${SRC_DIR}/Microphysics/Morrison/ERF_UpdateMorrison.cpp
       ${SRC_DIR}/Microphysics/Morrison/ERF_Morrison_Plot.cpp
       ${SRC_DIR}/Microphysics/WSM6/ERF_InitWSM6.cpp
       ${SRC_DIR}/Microphysics/WSM6/ERF_AdvanceWSM6.cpp
       ${SRC_DIR}/Microphysics/WSM6/ERF_UpdateWSM6.cpp
       ${SRC_DIR}/Microphysics/WDM6/ERF_InitWDM6.cpp
       ${SRC_DIR}/Microphysics/WDM6/ERF_AdvanceWDM6.cpp
       ${SRC_DIR}/Microphysics/WDM6/ERF_UpdateWDM6.cpp
       ${SRC_DIR}/Microphysics/SAM/ERF_InitSAM.cpp
       ${SRC_DIR}/Microphysics/SAM/ERF_CloudSAM.cpp
       ${SRC_DIR}/Microphysics/SAM/ERF_IceFall.cpp
       ${SRC_DIR}/Microphysics/SAM/ERF_Precip.cpp
       ${SRC_DIR}/Microphysics/SAM/ERF_PrecipFall.cpp
       ${SRC_DIR}/Microphysics/SAM/ERF_UpdateSAM.cpp
       ${SRC_DIR}/Microphysics/Kessler/ERF_InitKessler.cpp
       ${SRC_DIR}/Microphysics/Kessler/ERF_Kessler.cpp
       ${SRC_DIR}/Microphysics/Kessler/ERF_UpdateKessler.cpp
       ${SRC_DIR}/Microphysics/SatAdj/ERF_InitSatAdj.cpp
       ${SRC_DIR}/Microphysics/SatAdj/ERF_SatAdj.cpp
       ${SRC_DIR}/Microphysics/SatAdj/ERF_UpdateSatAdj.cpp
       ${SRC_DIR}/AuxiliaryState/ERF_AuxiliaryProjection.cpp
       ${SRC_DIR}/AuxiliaryState/ERF_AuxiliaryMappedTransport.cpp
       ${SRC_DIR}/AuxiliaryState/ERF_AuxiliaryStage.cpp
       ${SRC_DIR}/AuxiliaryState/ERF_AuxiliaryInertTracer.cpp
       ${SRC_DIR}/AuxiliaryState/ERF_AuxiliaryDiffusion.cpp
       ${SRC_DIR}/MoistureTags/ERF_MoistureTags.cpp
       ${SRC_DIR}/MoistureTags/ERF_MoistureTagInterp.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SpectralGrid.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMLayout.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMConstraintGroups.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMBulkProjection.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMStateManager.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMOwnership.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMRestart.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMRemapping.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMTransport.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMAMRTransfer.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMAMRFluxRegister.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMAMRCoupling.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMPhysicalBoundary.cpp
       ${SRC_DIR}/Microphysics/SBM/ERF_SBMParticleMixing.cpp
       ${SRC_DIR}/Microphysics/SuperDropletsMoist/ERF_SuperDropletsMoistAdvance.cpp
      ${SRC_DIR}/Microphysics/SuperDropletsMoist/ERF_SuperDropletsMoistProbes.cpp
       ${SRC_DIR}/Microphysics/SuperDropletsMoist/ERF_SuperDropletsMoistInit.cpp
       ${SRC_DIR}/Microphysics/SuperDropletsMoist/ERF_SuperDropletsMoistPhaseChange.cpp
       ${SRC_DIR}/Microphysics/SuperDropletsMoist/ERF_SuperDropletsMoistUtils.cpp
       ${SRC_DIR}/MaterialProperties/ERF_MaterialProperties.cpp
       ${SRC_DIR}/PBL/ERF_ComputeDiffusivityMYJ.cpp
       ${SRC_DIR}/PBL/ERF_ComputeDiffusivityMYNN25.cpp
       ${SRC_DIR}/PBL/MYNNEDMF/ERF_MYNNEDMFCoupling.cpp
       ${SRC_DIR}/PBL/ERF_ComputeDiffusivityYSU.cpp
       ${SRC_DIR}/PBL/ERF_ComputeDiffusivityMRF.cpp
       ${SRC_DIR}/Radiation/ERF_TopographicShading.cpp
       ${SRC_DIR}/Radiation/TwoStream/ERF_RadiationDiagnostics.cpp
       ${SRC_DIR}/Radiation/TwoStream/ERF_TwoStreamRadiation.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_ForceRestoreLand.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_ForceRestoreRRTMGP.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_SEBTurbulentFlux.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_SEBSkinInit.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_SEBSoilInit.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_SEBSurfaceAlbedo.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_SEBSurfaceMaps.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_SEBTypeMaps.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_ForceRestoreHydrologyState.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_ForceRestorePrecipRate.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_ForceRestoreSnowState.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_ForceRestoreSoilIceState.cpp
       ${SRC_DIR}/LandSurfaceModel/ForceRestore/ERF_ForceRestoreCanopyWaterState.cpp
       ${SRC_DIR}/Refinement/ERF_Tagging.cpp
       ${SRC_DIR}/Refinement/ERF_RefineBox.cpp
       ${SRC_DIR}/Refinement/ERF_RefineHurricane.cpp
       ${SRC_DIR}/SourceTerms/ERF_ApplySpongeZoneBCs.cpp
       ${SRC_DIR}/SourceTerms/ERF_ApplySpongeZoneBCs_ReadFromFile.cpp
       ${SRC_DIR}/SourceTerms/ERF_ApplyBndryForcing_Forecast.cpp
       ${SRC_DIR}/SourceTerms/ERF_MakeBuoyancy.cpp
       ${SRC_DIR}/SourceTerms/ERF_AddMoistNudgingTerms.cpp
       ${SRC_DIR}/SourceTerms/ERF_AddThinBodySources.cpp
       ${SRC_DIR}/SourceTerms/ERF_MakeGradP.cpp
       ${SRC_DIR}/SourceTerms/ERF_MakeMomSources.cpp
       ${SRC_DIR}/SourceTerms/ERF_MakeSources.cpp
       ${SRC_DIR}/SourceTerms/ERF_NumericalDiffusion.cpp
       ${SRC_DIR}/SourceTerms/ERF_ImmersedForcing.cpp
       ${SRC_DIR}/ObsNudging/ERF_ObsNudging.cpp
       ${SRC_DIR}/ObsNudging/ERF_ObsNudgingSeries.cpp
       ${SRC_DIR}/ImmersedBoundarySEB/ERF_IBFaceSet.cpp
       ${SRC_DIR}/ImmersedBoundarySEB/ERF_IBSEB.cpp
       ${SRC_DIR}/ImmersedBoundarySEB/ERF_IBSEBMaterials.cpp
       ${SRC_DIR}/SourceTerms/ERF_ForestDrag.cpp
       ${SRC_DIR}/TimeIntegration/ERF_ComputeTimestep.cpp
       ${SRC_DIR}/TimeIntegration/ERF_Advance.cpp
       ${SRC_DIR}/TimeIntegration/ERF_TimeStep.cpp
       ${SRC_DIR}/TimeIntegration/ERF_AdvanceDycore.cpp
       ${SRC_DIR}/TimeIntegration/ERF_AdvanceMicrophysics.cpp
       ${SRC_DIR}/TimeIntegration/ERF_AdvanceLSM.cpp
       ${SRC_DIR}/TimeIntegration/ERF_AdvanceUrban.cpp
       ${SRC_DIR}/TimeIntegration/ERF_AdvanceRadiation.cpp
       ${SRC_DIR}/TimeIntegration/ERF_MakeFastCoeffs.cpp
       ${SRC_DIR}/TimeIntegration/ERF_MakeTauTerms.cpp
       ${SRC_DIR}/TimeIntegration/ERF_ImplicitReflux.cpp
       ${SRC_DIR}/TimeIntegration/ERF_SlowRhsPre.cpp
       ${SRC_DIR}/TimeIntegration/ERF_SlowRhsPost.cpp
       ${SRC_DIR}/TimeIntegration/ERF_Substep_NS.cpp
       ${SRC_DIR}/TimeIntegration/ERF_CFFluxHistory.cpp
       ${SRC_DIR}/TimeIntegration/ERF_CFFineMomentum.cpp
       ${SRC_DIR}/TimeIntegration/ERF_Substep_T.cpp
       ${SRC_DIR}/TimeIntegration/ERF_SubstepVerlet.cpp
       ${SRC_DIR}/TimeIntegration/ERF_Substep_MT.cpp
       ${SRC_DIR}/Utils/ERF_AverageDown.cpp
       ${SRC_DIR}/Utils/ERF_ChopGrids.cpp
       ${SRC_DIR}/Utils/ERF_ColumnBands.cpp
       ${SRC_DIR}/Utils/ERF_LatLonMap.cpp
       ${SRC_DIR}/Utils/ERF_SurfacePressure.cpp
       ${SRC_DIR}/Utils/ERF_TerrainSurfaceSlab.cpp
       ${SRC_DIR}/Utils/ERF_TerrainFileChecks.cpp
       ${SRC_DIR}/Utils/ERF_ConvertForProjection.cpp
       ${SRC_DIR}/Utils/ERF_EnforceConstraintOnBdy.cpp
       ${SRC_DIR}/Utils/ERF_HurricaneDiagnostics.cpp
       ${SRC_DIR}/Utils/ERF_InitZLevels.cpp
       ${SRC_DIR}/Utils/ERF_MakeSubdomains.cpp
       ${SRC_DIR}/Utils/ERF_MomentumToVelocity.cpp
       ${SRC_DIR}/Utils/ERF_Rebalance.cpp
       ${SRC_DIR}/Utils/ERF_TerrainMetrics.cpp
       ${SRC_DIR}/Utils/ERF_VelocityToMomentum.cpp
       ${SRC_DIR}/Utils/ERF_InteriorGhostCells.cpp
       ${SRC_DIR}/Utils/ERF_PlanarBoundary.cpp
       ${SRC_DIR}/Utils/ERF_ThinBodyWallDist.cpp
       ${SRC_DIR}/Utils/ERF_TimeAvgVel.cpp
       ${SRC_DIR}/Utils/ERF_Utils.cpp
       ${SRC_DIR}/Utils/ERF_VolWgtSum.cpp
       ${SRC_DIR}/Utils/ERF_WeatherDataInterpolation.cpp
       ${SRC_DIR}/Utils/ERF_SurfaceDataInterpolation.cpp
       ${SRC_DIR}/WindFarmParametrization/Fitch/ERF_AdvanceFitch.cpp
       ${SRC_DIR}/WindFarmParametrization/EWP/ERF_AdvanceEWP.cpp
       ${SRC_DIR}/WindFarmParametrization/SimpleActuatorDisk/ERF_AdvanceSimpleAD.cpp
       ${SRC_DIR}/WindFarmParametrization/GeneralActuatorDisk/ERF_AdvanceGeneralAD.cpp
       ${SRC_DIR}/LandSurfaceModel/SLM/ERF_SLM.cpp
       ${SRC_DIR}/LandSurfaceModel/SLM/ERF_SLM_IO.cpp
       ${SRC_DIR}/Radiation/Simple/ERF_RadiationSimple.cpp
  )

  include(AMReXBuildInfo)
  generate_buildinfo(${erf_lib_name} ${PROJECT_SOURCE_DIR})

  # A source tree with no .git (a source tarball, as container builds use) leaves
  # the ERF hash slot above empty, so job_info would name no ERF commit. The
  # builder can give it here; it is compiled into ERF_SourceCommit.cpp alone, as
  # the Noah-MP hash below is, and job_info writes it only when git describe
  # found nothing. The value is used for this configure only and then dropped from
  # the cache: a newer tarball unpacked into the same tree and reconfigured without
  # it then names no commit, rather than the old one.
  set(ERF_SOURCE_COMMIT "" CACHE STRING "ERF commit of a source tree without .git, for job_info")
  set(erf_source_commit "${ERF_SOURCE_COMMIT}")
  unset(ERF_SOURCE_COMMIT CACHE)
  if(erf_source_commit)
    message(STATUS "ERF source commit for job_info: ${erf_source_commit} (give -DERF_SOURCE_COMMIT again on every configure)")
  endif()
  set_source_files_properties(${SRC_DIR}/IO/ERF_SourceCommit.cpp PROPERTIES
    COMPILE_DEFINITIONS "ERF_SOURCE_COMMIT=\"${erf_source_commit}\"")

  # AMReX's generate_buildinfo() hard-codes exactly two hash slots (the app and
  # AMReX), so the Noah-MP hash is captured here instead and compiled into
  # ERF_NoahMPGitHash.cpp alone -- scoping the definition to that one file keeps
  # a dirty Noah-MP working tree from rebuilding all of ERF. Like the other two
  # hashes under CMake, this is read at configure time, so it refreshes on the
  # next cmake run. NOAHMP_HOME is NOT used here: under CMake it points at
  # Submodules/Noah-MP/drivers/erf, while git describe needs the submodule root.
  if(ERF_ENABLE_NOAHMP)
    find_package(Git QUIET)
    set(ERF_NOAHMP_HASH "")
    if(GIT_FOUND AND EXISTS ${PROJECT_SOURCE_DIR}/Submodules/Noah-MP/.git)
      execute_process(
        COMMAND ${GIT_EXECUTABLE} describe --abbrev=12 --dirty --always --tags
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/Submodules/Noah-MP
        OUTPUT_VARIABLE ERF_NOAHMP_HASH
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET)
    endif()
    set_source_files_properties(${SRC_DIR}/IO/ERF_NoahMPGitHash.cpp PROPERTIES
      COMPILE_DEFINITIONS "ERF_NOAHMP_GIT_HASH=\"${ERF_NOAHMP_HASH}\"")
  endif()

  if(AMREX_C_SCRIPTS_DIR)
    target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${AMREX_C_SCRIPTS_DIR}>)
  elseif(ERF_USE_INTERNAL_AMREX)
    target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${AMREX_SUBMOD_LOCATION}/Tools/C_scripts>)
  endif()

  if(ERF_ENABLE_NETCDF)
    if(NETCDF_FOUND)
      target_link_libraries(${erf_lib_name} PUBLIC ${NETCDF_LINK_LIBRARIES})
      target_include_directories(${erf_lib_name} PUBLIC ${NETCDF_INCLUDE_DIRS})
    endif()
  endif()

  if(ERF_ENABLE_KOKKOS)
    target_link_libraries(${erf_lib_name} PUBLIC Kokkos::kokkos)
  endif()

  if(ERF_ENABLE_MPI)
    target_link_libraries(${erf_lib_name} PUBLIC $<$<BOOL:${MPI_CXX_FOUND}>:MPI::MPI_CXX>)
    if(ERF_ENABLE_MORR_FORT OR ERF_ENABLE_WSM6_FORT OR ERF_ENABLE_WDM6_FORT OR ERF_ENABLE_NOAHMP)
      target_link_libraries(${erf_lib_name} PUBLIC $<$<BOOL:${MPI_CXX_FOUND}>:MPI::MPI_Fortran>)
    endif()
  endif()

  # Workaround for gcc-8 where std::filesystem is in libstdc++fs. Starting with
  # gcc-9 std::filesystem is part of libstdc++.
  target_link_libraries(${erf_lib_name} PUBLIC $<$<AND:$<CXX_COMPILER_ID:GNU>,$<VERSION_LESS:$<CXX_COMPILER_VERSION>,9.0>>:stdc++fs>)

  #ERF include directories
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Advection>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/BoundaryConditions>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/DataStructs>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Diffusion>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/EB>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Initialization>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/IO>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/LinearSolvers>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/PBL>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/PBL/MYNNEDMF>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Refinement>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Radiation/TwoStream>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/SourceTerms>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/ImmersedBoundarySEB>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/ObsNudging>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/TimeIntegration>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Utils>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/MaterialProperties>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Microphysics>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Microphysics/Null>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Microphysics/SAM>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Microphysics/Kessler>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Microphysics/Morrison>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Microphysics/WSM6>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Microphysics/WDM6>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Microphysics/SatAdj>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Microphysics/SuperDropletsMoist>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Microphysics/MoistNoCondensation>)  
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/AuxiliaryState>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/MoistureTags>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Microphysics/SBM>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/WindFarmParametrization>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/WindFarmParametrization/Null>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/WindFarmParametrization/Fitch>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/WindFarmParametrization/EWP>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/WindFarmParametrization/SimpleActuatorDisk>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/WindFarmParametrization/GeneralActuatorDisk>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/LandSurfaceModel>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/LandSurfaceModel/Null>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/LandSurfaceModel/SLM>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/LandSurfaceModel/ForceRestore>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/UrbanModel>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/UrbanModel/Null>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Radiation>)
  target_include_directories(${erf_lib_name} PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/Source/Radiation/Simple>)

  #Link to amrex library
  target_link_libraries_system(${erf_lib_name} PUBLIC AMReX::amrex)
  if(ERF_ENABLE_CUDA)
    set(pctargets "${erf_lib_name}")
    foreach(tgt IN LISTS pctargets)
      get_target_property(ERF_SOURCES ${tgt} SOURCES)
      list(FILTER ERF_SOURCES INCLUDE REGEX "\\.cpp")
      set_source_files_properties(${ERF_SOURCES} PROPERTIES LANGUAGE CUDA)
      message(STATUS "setting cuda for ${ERF_SOURCES}")
    endforeach()
    set_target_properties(
    ${erf_lib_name} PROPERTIES
    LANGUAGE CUDA
    CUDA_SEPARABLE_COMPILATION ON
    CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  endif()

  #Define what we want to be installed during a make install
  install(TARGETS ${erf_lib_name}
          RUNTIME DESTINATION bin
          ARCHIVE DESTINATION lib
          LIBRARY DESTINATION lib)

endfunction(build_erf_lib)

# Make an executable target an ERF executable: ERF's main.cpp (unless NO_ERF_MAIN), the
# ERF library, ERF's compile flags and the GPU settings. ERF's own folders are named by
# ERF_SOURCE_DIR (a cache entry of project(ERF)), so a parent project that adds ERF with
# add_subdirectory can call it on its own targets, as erf_setup_executable(<target>).
function(build_erf_exe erf_exe_name)

  set(options NO_ERF_MAIN)
  cmake_parse_arguments(BUILD_ERF_EXE "${options}" "" "" ${ARGN})

  set(SRC_DIR ${ERF_SOURCE_DIR}/Source)
  if(NOT DEFINED erf_lib_name)
    set(erf_lib_name erf_srclib)   # the library Exec/CMakeLists.txt builds (ERF::erf)
  endif()

  if(NOT BUILD_ERF_EXE_NO_ERF_MAIN)
    target_sources(${erf_exe_name}
       PRIVATE
         ${SRC_DIR}/main.cpp
    )
  endif()

  target_link_libraries(${erf_exe_name} PUBLIC ${erf_lib_name})
  include(${ERF_SOURCE_DIR}/CMake/SetERFCompileFlags.cmake)
  set_erf_compile_flags(${erf_exe_name})

  if(ERF_ENABLE_KOKKOS)
    # Link privately to avoid duplicate link flags, but propagate includes
    target_link_libraries(${erf_exe_name} PRIVATE Kokkos::kokkos)

    # Manually propagate include directories (but not link options)
    get_target_property(inc_dirs Kokkos::kokkos INTERFACE_INCLUDE_DIRECTORIES)
    if(inc_dirs)
        target_include_directories(${erf_exe_name} PUBLIC ${inc_dirs})
    endif()
  endif()

  # Remove duplicate HIP link flags from executable
  if(ERF_ENABLE_HIP AND ERF_ENABLE_KOKKOS)
      get_target_property(exe_link_opts ${erf_exe_name} LINK_OPTIONS)
      if(exe_link_opts)
          # Deduplicate by converting to list and back
          list(REMOVE_DUPLICATES exe_link_opts)

          # Keep only one --hip-link and one --offload-arch
          set(filtered "")
          set(seen_hip FALSE)
          set(seen_offload FALSE)
          foreach(opt IN LISTS exe_link_opts)
              if(opt STREQUAL "--hip-link")
                  if(NOT seen_hip)
                      list(APPEND filtered ${opt})
                      set(seen_hip TRUE)
                  endif()
              elseif(opt MATCHES "^--offload-arch=")
                  if(NOT seen_offload)
                      list(APPEND filtered ${opt})
                      set(seen_offload TRUE)
                  endif()
              else()
                  list(APPEND filtered ${opt})
              endif()
          endforeach()
          set_target_properties(${erf_exe_name} PROPERTIES LINK_OPTIONS "${filtered}")
       endif()
  endif()

  if(ERF_ENABLE_CUDA)
    set(pctargets "${erf_exe_name}")
    foreach(tgt IN LISTS pctargets)
      get_target_property(ERF_SOURCES ${tgt} SOURCES)
      list(FILTER ERF_SOURCES INCLUDE REGEX "\\.cpp")
      set_source_files_properties(${ERF_SOURCES} PROPERTIES LANGUAGE CUDA)
      message(STATUS "setting cuda for ${ERF_SOURCES}")
    endforeach()
    set_target_properties(
    ${erf_exe_name} PROPERTIES
    LANGUAGE CUDA
    CUDA_SEPARABLE_COMPILATION ON
    CUDA_RESOLVE_DEVICE_SYMBOLS ON)
  endif()

  install(TARGETS ${erf_exe_name}
          RUNTIME DESTINATION bin
          ARCHIVE DESTINATION lib
          LIBRARY DESTINATION lib)

endfunction()

# The name a parent project uses, the way ERF uses AMReX: ERF is a library (ERF::erf) and
# the parent builds its own executables with its own sources and problem file, e.g.
#
#   add_subdirectory(Submodules/ERF ERF EXCLUDE_FROM_ALL)
#   add_executable(my_model my_model.cpp ERF_Prob.cpp)
#   erf_setup_executable(my_model)
#
# NO_ERF_MAIN leaves out ERF's main.cpp (a GoogleTest executable, for example).
function(erf_setup_executable target)
  build_erf_exe(${target} ${ARGN})
endfunction()
