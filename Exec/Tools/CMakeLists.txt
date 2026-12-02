if(ERF_ENABLE_NETCDF)
    # PlotFile-NetCDF converter
    set(tool_exe erf_plt_to_nc)
    add_executable(${tool_exe}
        ${PROJECT_SOURCE_DIR}/Source/Tools/ERF_PlotfileToNetCDF.cpp
        ${PROJECT_SOURCE_DIR}/Source/IO/ERF_NCPlotFile.cpp
        ${PROJECT_SOURCE_DIR}/Source/IO/ERF_NCInterface.cpp
    )

    target_include_directories(${tool_exe}
        PRIVATE
        ${PROJECT_SOURCE_DIR}/Source/Tools
        ${PROJECT_SOURCE_DIR}/Source/IO
        # ERF_NCPlotFile.{H,cpp} need ERF_Constants.H and ERF_DataStruct.H
        # (and the structs the latter pulls in)
        ${PROJECT_SOURCE_DIR}/Source
        ${PROJECT_SOURCE_DIR}/Source/DataStructs
        # ERF_DataStruct.H pulls in ERF_RadStruct.H, which includes
        # ERF_NoahMPSoilTable.H, ERF_NoahMPVegetationTable.H and
        # ERF_SimplifiedSEB.H (Source/LandSurfaceModel/ForceRestore) and,
        # through the last, ERF_MicrophysicsConstants.H
        ${PROJECT_SOURCE_DIR}/Source/LandSurfaceModel/ForceRestore
        ${PROJECT_SOURCE_DIR}/Source/Microphysics
        ${PROJECT_SOURCE_DIR}/Source/PBL
        ${PROJECT_SOURCE_DIR}/Source/Utils
        # ERF_TurbStruct.H checks erf.Rt_min against the bounds in ERF_RANSClosure.H
        ${PROJECT_SOURCE_DIR}/Source/Diffusion
        # ERF_DataStruct.H includes ERF_MOSTUtils.H (since #4973)
        ${PROJECT_SOURCE_DIR}/Source/BoundaryConditions
        ${AMREX_SUBMOD_LOCATION}/Src/Base
        ${AMREX_SUBMOD_LOCATION}/Src/EB
        ${AMREX_SUBMOD_LOCATION}/Src/Extern/HDF5
        ${AMReX_BINARY_DIR}
        ${NETCDF_INCLUDE_DIRS}
    )

    # ERF_NCInterface.H and the writeNCPlotFile definition are both behind this
    target_compile_definitions(${tool_exe} PRIVATE ERF_USE_NETCDF)

    target_link_libraries(${tool_exe}
        PUBLIC
        AMReX::amrex
        ${NETCDF_LINK_LIBRARIES}
    )
    if(ERF_ENABLE_MPI)
        target_link_libraries(${tool_exe} PUBLIC $<$<BOOL:${MPI_CXX_FOUND}>:MPI::MPI_CXX>)
    endif()

    # With a CUDA AMReX the headers need nvcc: the same source-language setup
    # BuildERFExe.cmake gives the ERF library
    if(ERF_ENABLE_CUDA)
        get_target_property(tool_sources ${tool_exe} SOURCES)
        list(FILTER tool_sources INCLUDE REGEX "\\.cpp")
        set_source_files_properties(${tool_sources} PROPERTIES LANGUAGE CUDA)
        set_target_properties(${tool_exe} PROPERTIES
            LANGUAGE CUDA
            CUDA_SEPARABLE_COMPILATION ON
            CUDA_RESOLVE_DEVICE_SYMBOLS ON)
    endif()

    include(${PROJECT_SOURCE_DIR}/CMake/SetERFCompileFlags.cmake)
    set_erf_compile_flags(${tool_exe})

    target_compile_features(${tool_exe} PRIVATE cxx_std_17)

    install(TARGETS ${tool_exe}
        RUNTIME DESTINATION bin
    )

else()
    message(WARNING "${tool_exe} was not compiled because ERF_ENABLE_NETCDF was not set")
endif() # ERF_ENABLE_NETCDF
