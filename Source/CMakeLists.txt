# The solver is a library so the executable and the unit tests link the
# same compiled code.
set(STEER_SOURCES
    Inputs.cpp
    Nests.cpp
    AblSetup.cpp
    State.cpp
    StateIO.cpp
    Reductions.cpp
    SteadyCriterion.cpp
    Sha256.cpp
    Reference.cpp
    ZLevels.cpp
    TerrainSurface.cpp
    SmoothSurface.cpp
    Mesh.cpp
    MeshHierarchy.cpp
    Poisson.cpp
    Vapour.cpp
    ConvectiveLength.cpp
    WallDistance.cpp
    CVFluxes.cpp
    Convection.cpp
    Diffusion.cpp
    ImplicitOperator.cpp
    ImmersedLeeTurn.cpp
    ImmersedStrain.cpp
    LogShear.cpp
    HybridTerrain.cpp
    ImmersedTerrain.cpp
    SlopeWind.cpp
    MassFlux.cpp
    Forcing.cpp
    Residual.cpp
    TimeDriver.cpp
    TimeTerm.cpp
    UnsteadyOutput.cpp
    SurfaceLayer.cpp
    SurfaceRoughness.cpp
    GroundHeatFlux.cpp
    BuildingForcing.cpp
    BuildingLoads.cpp
    BuildingTheta.cpp
    BuildingTke.cpp
    Buildings.cpp
    BuildingsSurface.cpp
    Canopy.cpp
    CanopyDrag.cpp
    CanopyHeat.cpp
    CanopyTke.cpp
    InflowProfile.cpp
    InflowColumn.cpp
    BoundaryConditions.cpp
    BoundaryDamping.cpp
    BoundaryInputs.cpp
    Closure.cpp
    ClosureWake.cpp
    HybridConvection.cpp
    ColumnCooling.cpp
    ColumnGuess.cpp
    ColumnSponge.cpp
    ColumnSurface.cpp
    Initializer.cpp
    PseudoTime.cpp
    Driver.cpp
    Predictor.cpp
    LineSweeps.cpp
    Sequencing.cpp
    Simplec.cpp
    NestBuildings.cpp
    PvArray.cpp
    PressureGradientField.cpp
    RayleighColumn.cpp
    MastRelaxation.cpp
    PvForcing.cpp
    PvHeat.cpp
    PvLoads.cpp
    PvPorous.cpp
    PvTableWind.cpp
    JointRecord.cpp
    JointRun.cpp
    NestDefect.cpp
    NestFaceFlux.cpp
    NestRelax.cpp
    NestInject.cpp
    NestFaces.cpp
    NestParent.cpp
    Transfer.cpp
    Newton.cpp
    NewtonPreconditioner.cpp
    Continuation.cpp
    Smoothness.cpp
    NewtonStage.cpp
    TurbulenceOutput.cpp
    App.cpp
    Run.cpp
    # Copied from ERF (extern_erf/EXTRACTED.md)
    ${PROJECT_SOURCE_DIR}/extern_erf/ERF_TerrainMetrics.cpp
    ${PROJECT_SOURCE_DIR}/extern_erf/ERF_ChopGrids.cpp
    ${PROJECT_SOURCE_DIR}/extern_erf/ERF_TerrainPoisson.cpp
)

add_library(steer_core STATIC ${STEER_SOURCES})
# extern_erf/ holds the copied ERF files; erf_shims/ the small headers that
# stand in for ERF headers they include but STEER does not copy.
target_include_directories(steer_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}
                           ${PROJECT_SOURCE_DIR}/extern_erf ${CMAKE_CURRENT_SOURCE_DIR}/erf_shims)
target_link_libraries(steer_core PUBLIC AMReX::amrex)
# The copied TerrainPoisson files compile only under ERF_USE_FFT.
target_compile_definitions(steer_core PUBLIC ERF_USE_FFT)

# Intel's compilers default to a fast floating-point model that may reorder
# sums; the deterministic reductions need the source order kept.
if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
    target_compile_options(steer_core PUBLIC -fp-model=precise)
endif()

add_executable(steer main.cpp)
target_link_libraries(steer PRIVATE steer_core)

# Builds and verifies ERF reference archives.
add_executable(steer_refavg RefAvgTool.cpp)
target_link_libraries(steer_refavg PRIVATE steer_core)

if(STEER_GPU_BACKEND STREQUAL "CUDA")
    include(AMReXTargetHelpers)
    setup_target_for_cuda_compilation(steer_core)
    setup_target_for_cuda_compilation(steer)
    setup_target_for_cuda_compilation(steer_refavg)
endif()
