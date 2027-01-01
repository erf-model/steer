# ---------------------------------------------------------------------------
# Tests. Labels:
#   unit        GoogleTest and script self-tests, seconds, every commit
#   regression  whole-application runs
#   smoke       the regression runs CI does on every pull request
# Every test runs in its own directory under <build>/Tests/run/<name>, so
# tests can run in parallel and nothing is written into the source tree.
# ---------------------------------------------------------------------------

# --- GoogleTest (submodule) -------------------------------------------------
set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
# MSVC: GoogleTest would link the static runtime (/MT) and AMReX the DLL one
# (/MD); the mismatch fails at link time.
set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
add_subdirectory(${PROJECT_SOURCE_DIR}/external/googletest
                 ${CMAKE_BINARY_DIR}/external/googletest EXCLUDE_FROM_ALL)

add_executable(unit_tests
    Unit_Tests/main.cpp
    Unit_Tests/test_Inputs.cpp
    Unit_Tests/test_AblSetup.cpp
    Unit_Tests/test_InflowColumn.cpp
    Unit_Tests/test_IO.cpp
    Unit_Tests/test_Reductions.cpp
    Unit_Tests/test_SteadyCriterion.cpp
    Unit_Tests/test_Sha256.cpp
    Unit_Tests/test_Reference.cpp
    Unit_Tests/test_Mesh.cpp
    Unit_Tests/test_MeshHierarchy.cpp
    Unit_Tests/test_Poisson.cpp
    Unit_Tests/test_PoissonB.cpp
    Unit_Tests/test_PoissonFaces.cpp
    Unit_Tests/test_WallDistance.cpp
    Unit_Tests/test_Convection.cpp
    Unit_Tests/test_Diffusion.cpp
    Unit_Tests/test_ImplicitOperator.cpp
    Unit_Tests/test_MassFlux.cpp
    Unit_Tests/test_Residual.cpp
    Unit_Tests/test_TimeDriver.cpp
    Unit_Tests/test_UnsteadyOutput.cpp
    Unit_Tests/test_TimeTerm.cpp
    Unit_Tests/test_ResidualWorkspace.cpp
    Unit_Tests/test_SurfaceLayer.cpp
    Unit_Tests/test_SurfaceTemperature.cpp
    Unit_Tests/test_SurfaceRoughness.cpp
    Unit_Tests/test_BuildingForcing.cpp
    Unit_Tests/test_ImmersedTerrain.cpp
    Unit_Tests/test_ImmersedSurface.cpp
    Unit_Tests/test_ImmersedLeeTurn.cpp
    Unit_Tests/test_HybridTerrain.cpp
    Unit_Tests/test_BuildingLoads.cpp
    Unit_Tests/test_BuildingTheta.cpp
    Unit_Tests/test_BuildingTke.cpp
    Unit_Tests/test_Buildings.cpp
    Unit_Tests/test_PvArray.cpp
    Unit_Tests/test_PressureGradientField.cpp
    Unit_Tests/test_PvForcing.cpp
    Unit_Tests/test_PvHeat.cpp
    Unit_Tests/test_PvPorous.cpp
    Unit_Tests/test_PvTableWind.cpp
    Unit_Tests/test_GroundHeatFlux.cpp
    Unit_Tests/test_Vapour.cpp
    Unit_Tests/test_Canopy.cpp
    Unit_Tests/test_CanopyDrag.cpp
    Unit_Tests/test_CanopyHeat.cpp
    Unit_Tests/test_CanopyTke.cpp
    Unit_Tests/test_BoundaryConditions.cpp
    Unit_Tests/test_MassInflowOutflow.cpp
    Unit_Tests/test_Closure.cpp
    Unit_Tests/test_Initializer.cpp
    Unit_Tests/test_SlopeWind.cpp
    Unit_Tests/test_ColumnStability.cpp
    Unit_Tests/test_ColumnMarching.cpp
    Unit_Tests/test_ColumnCooling.cpp
    Unit_Tests/test_ColumnFixedLength.cpp
    Unit_Tests/test_ColumnStopTheta.cpp
    Unit_Tests/test_ColumnSponge.cpp
    Unit_Tests/test_LongTail.cpp
    Unit_Tests/test_ConvectiveLength.cpp
    Unit_Tests/test_ColumnCanopy.cpp
    Unit_Tests/test_StabilityFunctions.cpp
    Unit_Tests/test_Driver.cpp
    Unit_Tests/test_Predictor.cpp
    Unit_Tests/test_LineSweeps.cpp
    Unit_Tests/test_Simplec.cpp
    Unit_Tests/test_Newton.cpp
    Unit_Tests/test_NewtonCoverage.cpp
    Unit_Tests/test_Continuation.cpp
    Unit_Tests/test_NewtonPreconditioner.cpp
    Unit_Tests/test_Terrain.cpp
    Unit_Tests/test_JointRecord.cpp
    Unit_Tests/test_JointRun.cpp
    Unit_Tests/test_NestBuildings.cpp
    Unit_Tests/test_NestDefect.cpp
    Unit_Tests/test_NestFaceFlux.cpp
    Unit_Tests/test_NestRelax.cpp
    Unit_Tests/test_NestRelaxConsistent.cpp
    Unit_Tests/test_NestInject.cpp
    Unit_Tests/test_NestFaces.cpp
    Unit_Tests/test_NestParent.cpp
    Unit_Tests/test_RayleighColumn.cpp
    Unit_Tests/test_MastRelaxation.cpp
    Unit_Tests/test_Nests.cpp
    Unit_Tests/test_Transfer.cpp
    Unit_Tests/test_Sequencing.cpp
    Unit_Tests/test_Smoothness.cpp
    Unit_Tests/test_NewtonStage.cpp
    Unit_Tests/test_LeeWake.cpp
    Unit_Tests/test_FrozenTheta.cpp
)
target_include_directories(unit_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/Unit_Tests)
target_link_libraries(unit_tests PRIVATE steer_core GTest::gtest)
# Gold files (Tests/Unit_Tests/Gold) are read from the source tree.
target_compile_definitions(unit_tests PRIVATE STEER_SOURCE_DIR="${PROJECT_SOURCE_DIR}")

# The projection tests project a fixed wind with the Poisson layer: a
# test-only tool.
add_executable(poisson_projection Supporting_Files/Tools/poisson_projection.cpp)
target_link_libraries(poisson_projection PRIVATE steer_core)
# The Tucker wall distance test (rt_walldist_hill2d): another test-only tool.
add_executable(wall_distance Supporting_Files/Tools/wall_distance.cpp)
target_link_libraries(wall_distance PRIVATE steer_core)
add_executable(boundary_fluxes Supporting_Files/Tools/boundary_fluxes.cpp)
target_link_libraries(boundary_fluxes PRIVATE steer_core)
# The full residual of the equilibrium log-law column with the closure.
add_executable(closure_column Supporting_Files/Tools/closure_column.cpp)
target_link_libraries(closure_column PRIVATE steer_core)
if(STEER_GPU_BACKEND STREQUAL "CUDA")
    setup_target_for_cuda_compilation(unit_tests)
    setup_target_for_cuda_compilation(poisson_projection)
    setup_target_for_cuda_compilation(wall_distance)
    setup_target_for_cuda_compilation(boundary_fluxes)
    setup_target_for_cuda_compilation(closure_column)
endif()

# --- How to launch on N ranks -------------------------------------------------
if(STEER_MPI)
    find_package(MPI REQUIRED COMPONENTS CXX)
    separate_arguments(_extra_mpiexec UNIX_COMMAND "${STEER_MPIEXEC_PREFLAGS}")
endif()

# Runtime flags of the GPU CI, used on the CPU: no arena preallocation,
# signalling-NaN fills, and a trap on invalid operations.
# A misspelt amrex.* flag would otherwise only print a warning at the end, and
# the check it was meant to switch on would be silently off.
set(STEER_TEST_AMREX_FLAGS
    amrex.the_arena_init_size=0 amrex.init_snan=1 amrex.fpe_trap_invalid=1
    amrex.abort_on_unused_inputs=1)

# steer_add_test(NAME <name> NP <n> LABELS <labels...> COMMAND <exe> <args...>
#                    [FIXTURES_SETUP f] [FIXTURES_REQUIRED f] [RUN_DIR dir])
# In a serial build every test runs on one process.
function(steer_add_test)
    cmake_parse_arguments(T "" "NAME;NP;FIXTURES_SETUP;RUN_DIR"
                          "LABELS;COMMAND;PREFIX;FIXTURES_REQUIRED" ${ARGN})
    if(NOT T_NP)
        set(T_NP 1)
    endif()
    if(NOT STEER_MPI)
        set(T_NP 1)
    endif()
    if(NOT T_RUN_DIR)
        set(T_RUN_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/${T_NAME})
    endif()
    file(MAKE_DIRECTORY ${T_RUN_DIR})

    set(launch "")
    if(STEER_MPI)
        set(launch ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${T_NP}
                   ${MPIEXEC_PREFLAGS} ${_extra_mpiexec})
    endif()
    add_test(NAME ${T_NAME} COMMAND ${T_PREFIX} ${launch} ${T_COMMAND}
             WORKING_DIRECTORY ${T_RUN_DIR})
    set_tests_properties(${T_NAME} PROPERTIES LABELS "${T_LABELS}" PROCESSORS ${T_NP})
    if(T_FIXTURES_SETUP)
        set_tests_properties(${T_NAME} PROPERTIES FIXTURES_SETUP ${T_FIXTURES_SETUP})
    endif()
    if(T_FIXTURES_REQUIRED)
        # Quoted: a list of fixtures ("a;b") must stay one argument.
        set_tests_properties(${T_NAME} PROPERTIES FIXTURES_REQUIRED "${T_FIXTURES_REQUIRED}")
    endif()
endfunction()

# One folder per case (see Tests/README.md): its decks, check script and golds.
set(SMOKE_CASE          ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Smoke_Restart)
set(VALIDATION_CASE     ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Input_Validation)
set(ABL_SETUP_CASE      ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Abl_Setup)
set(CANOPY_CASE         ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Canopy_Field)
set(REFAVG_CASE         ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Reference_Archive)
set(KESTREL_CASE        ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Kestrel_Dryrun)
set(CASE_SETUP_CASE     ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Case_Setup)
set(LIBRARY_HILL_CASE   ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Library_Hill)
set(LIBRARY_ENSEMBLE_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Library_Ensemble)
set(MESH_CASE           ${CMAKE_CURRENT_SOURCE_DIR}/Discretization/Terrain_Mesh)
set(HIERARCHY_CASE      ${CMAKE_CURRENT_SOURCE_DIR}/Discretization/Grid_Hierarchy)
set(BC_CASE             ${CMAKE_CURRENT_SOURCE_DIR}/Discretization/Boundary_Fluxes)
set(CLOSURE_CASE        ${CMAKE_CURRENT_SOURCE_DIR}/Discretization/Closure_Column)
set(POISSON_CASE        ${CMAKE_CURRENT_SOURCE_DIR}/Discretization/Poisson_Askervein)
set(WALLDIST_CASE       ${CMAKE_CURRENT_SOURCE_DIR}/Discretization/Wall_Distance)
set(INIT_CASE           ${CMAKE_CURRENT_SOURCE_DIR}/Initialization/Mass_Consistent_Askervein)
set(BUMP_CASE           ${CMAKE_CURRENT_SOURCE_DIR}/Initialization/Bump_Speedup_Trend)
set(NEST_CASE           ${CMAKE_CURRENT_SOURCE_DIR}/Initialization/Nest_Patch_Hill)
set(NEST_FACES_CASE     ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Nest_Faces)
set(NEST_VALID_CASE     ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Nest_Validation)
set(NEST_SHAPES_CASE    ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Nest_Shapes)
set(ASKERVEIN_NEST_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Real_Terrain/Askervein_Nest)
set(COLUMN_CASE         ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Neutral_Column)
set(FLAT_CASE           ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Neutral_ABL_Flat)
set(IMMERSED_COLUMN_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Immersed_Column)
set(IMMERSED_RIDGE_CASE  ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Immersed_Ridge_2D)
set(THIN_CELL_CASE      ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Thin_Cell_Flat)
set(CANOPY_DRAG_CASE    ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Canopy_Drag)
set(ESCARPMENT_CASE     ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Forested_Escarpment)
set(STEEP_RIDGE_CASE    ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Steep_Ridge_Thin_Cell)
set(AR_CASE             ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Aspect_Ratio_Hill_2D)
set(OUTFLOW_CASE        ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Outflow_Steep_Terrain)
set(HILL2D_CASE         ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Neutral_Hill_2D)
set(HILL3D_CASE         ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Neutral_Hill_3D)
set(HILL3D_NEUTRAL_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Truly_Neutral_Hill_3D)
set(ASKERVEIN_CASE      ${CMAKE_CURRENT_SOURCE_DIR}/Real_Terrain/Askervein)
set(CNBL_CASE           ${CMAKE_CURRENT_SOURCE_DIR}/Real_Terrain/Askervein_CNBL)
set(ASKERVEIN_210_CASE  ${CMAKE_CURRENT_SOURCE_DIR}/Real_Terrain/Askervein_210)
set(SITES_128M_CASE     ${CMAKE_CURRENT_SOURCE_DIR}/Real_Terrain/Sites_128m)
set(SUPPORT             ${CMAKE_CURRENT_SOURCE_DIR}/Supporting_Files)

# fcompare is built with the AMReX submodule; with an installed AMReX, look
# for its amrex_fcompare executable.
if(TARGET fcompare)
    set(FCOMPARE $<TARGET_FILE:fcompare>)
else()
    find_program(FCOMPARE amrex_fcompare REQUIRED
                 HINTS ${AMReX_ROOT}/bin ${AMReX_DIR}/../../../bin)
endif()
set(EXPECT_ABORT ${Python3_EXECUTABLE} ${SUPPORT}/expect_abort.py)
# Checks that read plotfiles or arrays with numpy are registered only when Python has it (the configure says so).
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy"
                RESULT_VARIABLE _steer_numpy OUTPUT_QUIET ERROR_QUIET)
if(_steer_numpy EQUAL 0)
    set(STEER_PYTHON_NUMPY ON)
else()
    set(STEER_PYTHON_NUMPY OFF)
    message(STATUS "STEER: numpy not found for ${Python3_EXECUTABLE}; rt_nests_two_way, rt_nests_relax, "
                   "rt_nests_feedback_flux, rt_nests_inject, rt_nests_relax_consistent, rt_nests_flat_abl_*, "
                   "rt_immersed_open_faces, rt_immersed_open_faces_*, rt_immersed_roughness_step, "
                   "rt_immersed_canopy_*, rt_immersed_askervein_coarse, rt_bolund_files_converter and "
                   "speed_difference_selftest are not registered")
endif()

# --- Unit tests on 1, 2 and 4 ranks -------------------------------------------
if(STEER_MPI)
    set(_unit_nps 1 2 4)
else()
    set(_unit_nps 1)
endif()
foreach(np IN LISTS _unit_nps)
    steer_add_test(NAME unit_np${np} NP ${np} LABELS unit
                  COMMAND $<TARGET_FILE:unit_tests> ${STEER_TEST_AMREX_FLAGS})
endforeach()

# The same suite with tiling off (one tile per box, as on a GPU).
steer_add_test(NAME unit_notiling NP 2 LABELS unit
              COMMAND $<TARGET_FILE:unit_tests> ${STEER_TEST_AMREX_FLAGS}
                      "fabarray.mfiter_tile_size=1024 1024 1024")

# --- Smoke run, then restart onto another layout and rank count ---------------
set(SMOKE_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/smoke)
# Start from an empty directory: a rerun would otherwise rename the previous
# outputs to *.old.NNNN and pile them up.
add_test(NAME smoke_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${SMOKE_DIR})
set_tests_properties(smoke_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP smoke_clean)
steer_add_test(NAME smoke_run NP 2 LABELS "regression;smoke" RUN_DIR ${SMOKE_DIR}
              FIXTURES_REQUIRED smoke_clean FIXTURES_SETUP smoke
              COMMAND $<TARGET_FILE:steer> ${SMOKE_CASE}/inputs_smoke
                      ${STEER_TEST_AMREX_FLAGS})
# The smoke state is mostly zeros, so the plotfile comparison below cannot
# tell a restart from a fresh start; the log line can.
steer_add_test(NAME smoke_restart NP 3 LABELS "regression;smoke" RUN_DIR ${SMOKE_DIR}
              FIXTURES_REQUIRED smoke FIXTURES_SETUP smoke_restart
              PREFIX ${EXPECT_ABORT} --success
                     "restarted from smoke_chk00000 at step 0" --
              COMMAND $<TARGET_FILE:steer> ${SMOKE_CASE}/inputs_restart
                      ${STEER_TEST_AMREX_FLAGS})
# Bitwise: fcompare's default tolerances are zero. The restart used another
# box layout, hence --allow_diff_grids.
steer_add_test(NAME smoke_restart_matches NP 1 LABELS "regression;smoke" RUN_DIR ${SMOKE_DIR}
              FIXTURES_REQUIRED smoke_restart
              COMMAND ${FCOMPARE} --allow_diff_grids smoke_plt00000 restart_plt00000)

# --- init.slope_wind_file (SlopeWind.H) ---------------------------------------
# The refusals that need the whole deck, and a checkpoint that already holds a slope wind: the first run writes one
# (its log names the layer), a run that adds another aborts, a plain copy of it keeps the record.
set(SLOPE_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/slope_wind_file)
set(SLOPE_DECK ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Slope_Wind/inputs_slope_wind_file)
set(SLOPE_BC bc.xlo=inflow bc.xhi=outflow bc.ylo=slip_wall bc.yhi=slip_wall bc.zlo=surface_layer bc.zhi=slip_wall
             bc.surface_z0=0.05 bc.inflow_ustar=0.3 bc.inflow_z0=0.05)
add_test(NAME slope_wind_file_make
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, struct, sys; d = sys.argv[1]; shutil.rmtree(d, ignore_errors=True); os.makedirs(d); [open(os.path.join(d, n), 'wb').write(struct.pack('<2i', nx, 8) + struct.pack('<%dd' % (24 * nx), *([20.0] * (8 * nx) + [1.0] * (16 * nx)))) for n, nx in (('slope.bin', 16), ('other.bin', 15))]"
                 ${SLOPE_DIR})
set_tests_properties(slope_wind_file_make PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP slope_file)
steer_add_test(NAME slope_wind_file_first_guess NP 2 LABELS "regression;smoke" RUN_DIR ${SLOPE_DIR}
              FIXTURES_REQUIRED slope_file FIXTURES_SETUP slope_chk
              PREFIX ${EXPECT_ABORT} --success
                     "init\\.slope_wind_file = slope\\.bin: a layer in 128 of 128 columns, up to 20 m deep and 1\\.414 m/s \\(horizontal\\), added to the first guess" --
              COMMAND $<TARGET_FILE:steer> ${SLOPE_DECK} ${SLOPE_BC} init.first_guess=profile init.slope_wind_file=slope.bin
                      io.plot_file=a_plt io.chk_file=a_chk ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME slope_wind_file_copy NP 1 LABELS "regression;smoke" RUN_DIR ${SLOPE_DIR}
              FIXTURES_REQUIRED slope_chk FIXTURES_SETUP slope_copy
              COMMAND $<TARGET_FILE:steer> ${SLOPE_DECK} io.restart=a_chk00000 io.plot_file=b_plt io.chk_file=b_chk
                      ${STEER_TEST_AMREX_FLAGS})
foreach(chk IN ITEMS a b)
    steer_add_test(NAME abort_slope_wind_file_twice_${chk} NP 1 LABELS "regression;smoke" RUN_DIR ${SLOPE_DIR}
                  FIXTURES_REQUIRED "slope_chk;slope_copy"
                  PREFIX ${EXPECT_ABORT} "io\\.restart = ${chk}_chk00000 already holds a slope wind" --
                  COMMAND $<TARGET_FILE:steer> ${SLOPE_DECK} ${SLOPE_BC} io.restart=${chk}_chk00000 init.slope_wind_file=slope.bin
                          io.plot_file=x_plt io.chk_file=x_chk ${STEER_TEST_AMREX_FLAGS})
endforeach()
# A solve or a patch must start from the wind without the layer.
steer_add_test(NAME abort_slope_wind_file_then_solve NP 1 LABELS "regression;smoke" RUN_DIR ${SLOPE_DIR}
              FIXTURES_REQUIRED slope_chk
              PREFIX ${EXPECT_ABORT} "io\\.restart = a_chk00000 holds a slope wind \\(init\\.slope_wind_file\\), which a solve would remove" --
              COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Pressure_Gradient_File/inputs_pressure_gradient_file
                      io.restart=a_chk00000 bc.inflow_profile=log_law io.plot_file=x_plt io.chk_file=x_chk ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_slope_wind_file_nest_parent NP 1 LABELS "regression;smoke" RUN_DIR ${SLOPE_DIR}
              FIXTURES_REQUIRED slope_chk
              PREFIX ${EXPECT_ABORT} "bc\\.nest_parent = a_chk00000 holds a slope wind" --
              COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Slope_Wind/inputs_nest_parent
                      io.plot_file=x_plt io.chk_file=x_chk ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_slope_wind_file_shape NP 1 LABELS "regression;smoke" RUN_DIR ${SLOPE_DIR}
              FIXTURES_REQUIRED slope_file
              PREFIX ${EXPECT_ABORT} "init\\.slope_wind_file = other\\.bin is for 15 x 8 columns; the mesh has 16 x 8" --
              COMMAND $<TARGET_FILE:steer> ${SLOPE_DECK} ${SLOPE_BC} init.first_guess=profile init.slope_wind_file=other.bin
                      io.plot_file=x_plt io.chk_file=x_chk ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_slope_wind_file_no_wind NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "init\\.slope_wind_file has no effect without a wind to add to" --
              COMMAND $<TARGET_FILE:steer> ${SLOPE_DECK} init.slope_wind_file=slope.bin
                      io.plot_file=x_plt io.chk_file=x_chk ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_slope_wind_file_solve NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "init\\.slope_wind_file needs steady\\.stage = none" --
              COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Pressure_Gradient_File/inputs_pressure_gradient_file
                      init.first_guess=profile bc.inflow_profile=log_law init.slope_wind_file=slope.bin
                      io.plot_file=x_plt io.chk_file=x_chk ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_slope_wind_file_column_inflow NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "init\\.slope_wind_file on a restart takes only the types of the lateral faces" --
              COMMAND $<TARGET_FILE:steer> ${SLOPE_DECK} ${SLOPE_BC} io.restart=no_chk init.slope_wind_file=slope.bin
                      bc.inflow_profile=column io.plot_file=x_plt io.chk_file=x_chk ${STEER_TEST_AMREX_FLAGS})

# --- forcing.pressure_gradient_file (PressureGradientField.H) -----------------
# A file with one force in every cell gives the constant force's plotfile to the last bit (fcompare's default
# tolerances are zero; both runs on two ranks, since the pressure solve's sums depend on the rank count); the log
# names the file; a file of another mesh, a missing file and the refusals abort.
set(PGF_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Pressure_Gradient_File)
set(PGF_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/pressure_gradient_file)
set(PGF_DECK ${PGF_CASE}/inputs_pressure_gradient_file init.first_guess=profile bc.inflow_profile=log_law)
add_test(NAME pressure_gradient_file_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${PGF_DIR})
set_tests_properties(pressure_gradient_file_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP pgf_clean)
add_test(NAME pressure_gradient_file_make
         COMMAND ${Python3_EXECUTABLE} -c
                 "import subprocess, sys; s = sys.argv[1]; [subprocess.check_call([sys.executable, s] + a.split()) for a in sys.argv[2:]]"
                 ${PGF_CASE}/make_pressure_gradient_file.py "8 8 16 1.225e-4 -0.4e-4 pg.bin" "8 8 15 1.225e-4 -0.4e-4 pg_other.bin"
         WORKING_DIRECTORY ${PGF_DIR})
set_tests_properties(pressure_gradient_file_make PROPERTIES LABELS "regression;smoke" FIXTURES_REQUIRED pgf_clean
                     FIXTURES_SETUP pgf_file)
steer_add_test(NAME pressure_gradient_file_constant NP 2 LABELS "regression;smoke" RUN_DIR ${PGF_DIR}
              FIXTURES_REQUIRED pgf_clean FIXTURES_SETUP pgf_constant
              COMMAND $<TARGET_FILE:steer> ${PGF_DECK}
                      "forcing.pressure_gradient=1.225e-4 -0.4e-4 0." io.plot_file=constant_plt io.chk_file=constant_chk
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pressure_gradient_file_run NP 2 LABELS "regression;smoke" RUN_DIR ${PGF_DIR}
              FIXTURES_REQUIRED pgf_file FIXTURES_SETUP pgf_run
              PREFIX ${EXPECT_ABORT} --success
                     "forcing\\.pressure_gradient_file = pg\\.bin: F_x 0\\.0001225 to 0\\.0001225, F_y -4e-05 to -4e-05 m/s2" --
              COMMAND $<TARGET_FILE:steer> ${PGF_DECK}
                      forcing.pressure_gradient_file=pg.bin io.plot_file=pgf_plt io.chk_file=pgf_chk ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pressure_gradient_file_matches_constant NP 1 LABELS "regression;smoke" RUN_DIR ${PGF_DIR}
              FIXTURES_REQUIRED "pgf_constant;pgf_run"
              COMMAND ${FCOMPARE} constant_plt00025 pgf_plt00025)
steer_add_test(NAME abort_pressure_gradient_file_shape NP 1 LABELS "regression;smoke" RUN_DIR ${PGF_DIR}
              FIXTURES_REQUIRED pgf_file
              PREFIX ${EXPECT_ABORT}
                     "forcing\\.pressure_gradient_file = pg_other\\.bin is for 8 x 8 x 15 cells; the mesh has 8 x 8 x 16" --
              COMMAND $<TARGET_FILE:steer> ${PGF_DECK}
                      forcing.pressure_gradient_file=pg_other.bin io.plot_file=shape_plt io.chk_file=shape_chk
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pressure_gradient_file_missing NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "forcing\\.pressure_gradient_file = no_such_file\\.bin cannot be opened" --
              COMMAND $<TARGET_FILE:steer> ${PGF_DECK} io.plot_file=x_plt io.chk_file=x_chk
                      forcing.pressure_gradient_file=no_such_file.bin ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pressure_gradient_file_hierarchy NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "forcing\\.pressure_gradient_file needs mesh\\.hierarchy_levels = 1" --
              COMMAND $<TARGET_FILE:steer> ${PGF_DECK} io.plot_file=x_plt io.chk_file=x_chk
                      forcing.pressure_gradient_file=pg.bin mesh.hierarchy_levels=2 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pressure_gradient_file_column_guess NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "forcing\\.pressure_gradient_file is not supported with init\\.first_guess = column" --
              COMMAND $<TARGET_FILE:steer> ${PGF_CASE}/inputs_pressure_gradient_file bc.inflow_profile=log_law
                      forcing.pressure_gradient_file=pg.bin init.first_guess=column io.plot_file=x_plt io.chk_file=x_chk ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pressure_gradient_file_nests NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "forcing\\.pressure_gradient_file is not supported with nest\\.names" --
              COMMAND $<TARGET_FILE:steer> ${PGF_DECK} io.plot_file=x_plt io.chk_file=x_chk
                      forcing.pressure_gradient_file=pg.bin nest.names=a "nest.a.lo=320 320" "nest.a.hi=960 960"
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pressure_gradient_file_column_inflow NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "forcing\\.pressure_gradient_file is not supported with bc\\.inflow_profile = column" --
              COMMAND $<TARGET_FILE:steer> ${PGF_CASE}/inputs_pressure_gradient_file init.first_guess=profile
                      io.plot_file=x_plt io.chk_file=x_chk forcing.pressure_gradient_file=pg.bin bc.inflow_profile=column
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pressure_gradient_file_buildings NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "forcing\\.pressure_gradient_file is not supported with buildings\\.type yet" --
              COMMAND $<TARGET_FILE:steer> ${PGF_DECK} io.plot_file=x_plt io.chk_file=x_chk
                      forcing.pressure_gradient_file=pg.bin buildings.type=immersed_forcing
                      buildings.file=${BUILDING_CUBE_CASE}/cube.txt ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pressure_gradient_file_abl_drive NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "forcing\\.pressure_gradient_file is not supported with abl\\.drive" --
              COMMAND $<TARGET_FILE:steer> ${PGF_DECK} io.plot_file=x_plt io.chk_file=x_chk
                      forcing.pressure_gradient_file=pg.bin abl.drive=pressure_driven ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pressure_gradient_file_immersed NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "forcing\\.pressure_gradient_file is not supported with an immersed ground yet" --
              COMMAND $<TARGET_FILE:steer> ${PGF_DECK} io.plot_file=x_plt io.chk_file=x_chk
                      forcing.pressure_gradient_file=pg.bin terrain.representation=immersed_forcing ${STEER_TEST_AMREX_FLAGS})

# --- The building geometry (Buildings.H): plotfile, restart, refusals --------
set(BUILDINGS_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Building_Field)
set(BUILDINGS_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/buildings)
add_test(NAME buildings_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDINGS_DIR})
set_tests_properties(buildings_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP buildings_clean)
steer_add_test(NAME buildings_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDINGS_DIR}
              FIXTURES_REQUIRED buildings_clean FIXTURES_SETUP buildings
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      ${STEER_TEST_AMREX_FLAGS})
# Every column's integral of building_beta is the height map's mean over the column.
steer_add_test(NAME buildings_column_volume NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDINGS_DIR}
              FIXTURES_REQUIRED buildings
              COMMAND ${Python3_EXECUTABLE} ${BUILDINGS_CASE}/check_buildings.py buildings_plt00000
                      ${BUILDINGS_CASE}/building_map.txt)
steer_add_test(NAME buildings_check_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDINGS_DIR}
              FIXTURES_REQUIRED buildings
              COMMAND ${Python3_EXECUTABLE} ${BUILDINGS_CASE}/check_buildings.py buildings_plt00000
                      ${BUILDINGS_CASE}/building_map_changed.txt)
set_tests_properties(buildings_check_detects_change PROPERTIES WILL_FAIL TRUE)
steer_add_test(NAME buildings_restart NP 3 LABELS "regression;smoke" RUN_DIR ${BUILDINGS_DIR}
              FIXTURES_REQUIRED buildings FIXTURES_SETUP buildings_restart
              PREFIX ${EXPECT_ABORT} --success "restarted from buildings_chk00000 at step 0" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_restart buildings.file=${BUILDINGS_CASE}/building_map.txt
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME buildings_restart_matches NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDINGS_DIR}
              FIXTURES_REQUIRED buildings_restart
              COMMAND ${FCOMPARE} --allow_diff_grids buildings_plt00000 buildings_restart_plt00000)
steer_add_test(NAME abort_buildings_restart_changed NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDINGS_DIR}
              FIXTURES_REQUIRED buildings
              PREFIX ${EXPECT_ABORT} "io\\.restart = buildings_chk00000: the buildings inputs differ from the checkpoint's" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_restart buildings.file=${BUILDINGS_CASE}/building_map_changed.txt
                      io.write_plotfile=0 ${STEER_TEST_AMREX_FLAGS})
# A checkpoint written with theta's building terms (the default) does not continue without them.
steer_add_test(NAME abort_buildings_restart_theta NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDINGS_DIR}
              FIXTURES_REQUIRED buildings
              PREFIX ${EXPECT_ABORT} "io\\.restart = buildings_chk00000: the buildings inputs differ from the checkpoint's"
                     "one from before theta had building terms with buildings\\.theta_mode = none" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_restart buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.theta_mode=none ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_restart_none NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDINGS_DIR}
              FIXTURES_REQUIRED buildings
              PREFIX ${EXPECT_ABORT} "the checkpoint was written with buildings; give the run's buildings\\.\\* inputs" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_restart_none ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "buildings\\.file is required with buildings\\.type = immersed_forcing"
                     "buildings\\.format must be erf or xyz \\(got csv\\)"
                     "buildings\\.small_volfrac must be in .0, 0\\.5\\)"
                     "buildings\\.height.*not an input of namespace 'buildings'" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.format=csv buildings.small_volfrac=0.5
                      buildings.height=3 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_type NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "buildings\\.type must be none or immersed_forcing \\(got foo\\)"
                     "buildings\\.small_volfrac = abc is not a number"
                     "buildings\\.file is given more than once" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_restart_none buildings.type=foo buildings.small_volfrac=abc
                      buildings.file=a buildings.file=b ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_wall_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "buildings\\.z0 must be finite and > 0"
                     "buildings\\.wall_form must be fraction_stress, roof_stress or drag \\(got foo\\)"
                     "buildings\\.wall_tke must be on or off \\(got maybe\\)"
                     "buildings\\.wall_speed must be open_faces or all_faces \\(got some\\)" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.z0=0 buildings.wall_form=foo buildings.wall_tke=maybe buildings.wall_speed=some
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_wall_k_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "buildings\\.wall_k_bound must be none or impinging \\(got upwind\\)"
                     "buildings\\.wall_k_speed must be law or cell_mean \\(got rms\\)" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.wall_k_bound=upwind buildings.wall_k_speed=rms ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_wall_k_no_tke NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "buildings\\.wall_k_bound has no effect without buildings\\.wall_tke = on"
                     "buildings\\.wall_k_speed has no effect without buildings\\.wall_tke = on" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.wall_tke=off buildings.wall_k_bound=impinging buildings.wall_k_speed=cell_mean
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_wall_k_speed_all_faces NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.wall_k_speed = cell_mean needs buildings\\.wall_speed = open_faces" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.wall_speed=all_faces buildings.wall_k_speed=cell_mean ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_theta_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.theta_mode must be none, ambient or fixed \\(got warm\\)"
                     "buildings\\.theta_surface = hot is not a number" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.theta_mode=warm buildings.theta_surface=hot ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_theta_surface NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.theta_surface must be finite and > 0" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.theta_mode=fixed buildings.theta_surface=-3 ${STEER_TEST_AMREX_FLAGS})
# The refusals of steady.stage = unsteady (TimeDriver.H, App.cpp), on the
# unsteady 2-D hill deck (Canonical_RANS/Unsteady_Hill_2D) and the steady one.
set(UNSTEADY_DECK ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Unsteady_Hill_2D/inputs_unsteady_hill2d)
steer_add_test(NAME abort_unsteady_stop_time_missing NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "unsteady\\.stop_time is required with steady\\.stage = unsteady" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.dt=60 io.write_checkpoint=0 init.first_guess=profile
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_unsteady_dt_and_cfl NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "unsteady\\.dt and unsteady\\.cfl > 0 are exclusive" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.stop_time=600 unsteady.dt=60 unsteady.cfl=0.5
                      io.write_checkpoint=0 init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
# The outputs' inputs (UnsteadyOutput.H): their ranges, the
# intervals without their output, the probe file.
steer_add_test(NAME abort_unsteady_output_ranges NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "unsteady\\.average_start = 700: must be finite, >= 0 and < unsteady\\.stop_time"
                     "unsteady\\.plot_interval = -1: must be >= 0" "unsteady\\.checkpoint_interval = -2: must be >= 0" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.stop_time=600 unsteady.dt=60 unsteady.average_start=700
                      unsteady.plot_interval=-1 unsteady.checkpoint_interval=-2 init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_unsteady_interval_needs_output NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "unsteady\\.checkpoint_interval > 0 needs io\\.write_checkpoint = 1"
                     "unsteady\\.plot_interval > 0 needs io\\.write_plotfile = 1" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.stop_time=600 unsteady.dt=60 unsteady.checkpoint_interval=2
                      unsteady.plot_interval=2 io.write_checkpoint=0 io.write_plotfile=0 init.first_guess=profile
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_unsteady_probes_missing NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "unsteady\\.probes_file = no_such_probes\\.txt: no such file" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.stop_time=600 unsteady.dt=60 io.write_checkpoint=0
                      unsteady.probes_file=no_such_probes.txt init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_unsteady_probe_outside NP 2 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "probe 2 \\(3000, 20, 50\\): x is outside the domain \\[-2560, 2560\\]" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.stop_time=600 unsteady.dt=60 io.write_checkpoint=0
                      unsteady.probes_file=${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Unsteady_Hill_2D/probes_outside_hill2d.txt
                      init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_unsteady_steady_stop_keys NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.max_iterations has no effect with steady\\.stage = unsteady"
                     "steady\\.sequencing = 1 is not supported with steady\\.stage = unsteady" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.stop_time=600 unsteady.dt=60 io.write_checkpoint=0
                      steady.max_iterations=10 steady.sequencing=1 init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_unsteady_hybrid NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "convection\\.hybrid_sigma_max is not supported with steady\\.stage = unsteady" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.stop_time=600 unsteady.dt=60 io.write_checkpoint=0
                      convection.hybrid_sigma_max=0.5 convection.hybrid_height=200 turb.realizability=1 init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_unsteady_key_without_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "unsteady\\.dt has no effect without steady\\.stage = unsteady" --
              COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Neutral_Hill_2D/inputs_steady_hill2d_restart
                      unsteady.dt=60 steady.max_iterations=1 init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
# steady.probes_file: the unsteady stage has its own key, and a missing file is named.
steer_add_test(NAME abort_steady_probes_with_unsteady NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.probes_file has no effect with steady\\.stage = unsteady" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.stop_time=600 unsteady.dt=60 io.write_checkpoint=0
                      steady.probes_file=${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Unsteady_Hill_2D/probes_hill2d.txt
                      init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_steady_plot_interval_unsteady NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.plot_interval has no effect with steady\\.stage = unsteady" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.stop_time=600 unsteady.dt=60 io.write_checkpoint=0
                      steady.plot_interval=5 init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_steady_probes_missing NP 2 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.probes_file = no_such_probes\\.txt: no such file" --
              COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Neutral_Hill_2D/inputs_steady_hill2d_restart
                      steady.probes_file=no_such_probes.txt steady.max_iterations=1 init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_steady_probes_empty NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.probes_file must name a file" --
              COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Neutral_Hill_2D/inputs_steady_hill2d_restart
                      "steady.probes_file=\"\"" steady.max_iterations=1 init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_theta_surface_missing NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.theta_surface is required with buildings\\.theta_mode = fixed" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.theta_mode=fixed ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_theta_surface_unused NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.theta_surface has no effect without buildings\\.theta_mode = fixed" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.theta_surface=305 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_theta_form NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.theta_mode = ambient needs buildings\\.wall_form = fraction_stress" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.wall_form=roof_stress buildings.theta_mode=ambient ${STEER_TEST_AMREX_FLAGS})
# The defaults that follow buildings.wall_form, as the log gives them.
foreach(form fraction_stress roof_stress drag)
    if(form STREQUAL "fraction_stress")
        set(_want "buildings\\.wall_form = fraction_stress, buildings\\.wall_speed = open_faces, buildings\\.wall_tke = on, buildings\\.wall_k_bound = none, buildings\\.wall_k_speed = law, buildings\\.theta_mode = ambient")
    elseif(form STREQUAL "roof_stress")
        set(_want "buildings\\.wall_form = roof_stress, buildings\\.wall_speed = all_faces, buildings\\.wall_tke = off, buildings\\.theta_mode = none")
    else()
        set(_want "buildings\\.wall_form = drag, buildings\\.wall_tke = off, buildings\\.theta_mode = none")
    endif()
    set(_dir ${CMAKE_CURRENT_BINARY_DIR}/run/buildings_defaults_${form})
    add_test(NAME buildings_defaults_${form}_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                     ${_dir})
    set_tests_properties(buildings_defaults_${form}_clean PROPERTIES LABELS "regression;smoke"
                         FIXTURES_SETUP buildings_defaults_${form}_clean)
    steer_add_test(NAME buildings_defaults_${form} NP 1 LABELS "regression;smoke" RUN_DIR ${_dir}
                  FIXTURES_REQUIRED buildings_defaults_${form}_clean
                  PREFIX ${EXPECT_ABORT} --success "${_want}" --
                  COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                          buildings.wall_form=${form} ${STEER_TEST_AMREX_FLAGS})
endforeach()
steer_add_test(NAME abort_buildings_wall_tke_form NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.wall_tke = on needs buildings\\.wall_form = fraction_stress" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.wall_form=roof_stress buildings.wall_tke=on ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_z0_with_drag NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.z0 has no effect with buildings\\.wall_form = drag"
                     "buildings\\.wall_speed has no effect with buildings\\.wall_form = drag" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.z0=1 buildings.wall_form=drag buildings.wall_speed=all_faces ${STEER_TEST_AMREX_FLAGS})

# --- PV panel geometry (PvArray.H): plotfile, file layout, refusals -----------
set(PV_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/PV_Geometry)
set(PV_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/pv_geometry)
add_test(NAME pv_geometry_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${PV_DIR})
set_tests_properties(pv_geometry_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP pv_geometry_clean)
steer_add_test(NAME pv_geometry_rows NP 2 LABELS "regression;smoke" RUN_DIR ${PV_DIR}
              FIXTURES_REQUIRED pv_geometry_clean FIXTURES_SETUP pv_geometry_rows
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows ${STEER_TEST_AMREX_FLAGS})
# The cells hold the tables' area, and each column under a table has one blocked z-face at the table's height.
steer_add_test(NAME pv_geometry_check NP 1 LABELS "regression;smoke" RUN_DIR ${PV_DIR}
              FIXTURES_REQUIRED pv_geometry_rows
              COMMAND ${Python3_EXECUTABLE} ${PV_CASE}/check_pv.py pv_rows_plt00000 ${PV_CASE}/pv_tables.txt)
steer_add_test(NAME pv_geometry_check_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${PV_DIR}
              FIXTURES_REQUIRED pv_geometry_rows
              COMMAND ${Python3_EXECUTABLE} ${PV_CASE}/check_pv.py pv_rows_plt00000 ${PV_CASE}/pv_tables_changed.txt)
set_tests_properties(pv_geometry_check_detects_change PROPERTIES WILL_FAIL TRUE)
# The same tables from pv.file, on another box layout and rank count: the same plotfile.
steer_add_test(NAME pv_geometry_file NP 3 LABELS "regression;smoke" RUN_DIR ${PV_DIR}
              FIXTURES_REQUIRED pv_geometry_clean FIXTURES_SETUP pv_geometry_file
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_file pv.file=${PV_CASE}/pv_tables.txt ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_geometry_file_matches NP 1 LABELS "regression;smoke" RUN_DIR ${PV_DIR}
              FIXTURES_REQUIRED "pv_geometry_rows;pv_geometry_file"
              COMMAND ${FCOMPARE} --allow_diff_grids pv_rows_plt00000 pv_file_plt00000)
# Trackers: the clearance is pv.axis_height - pv.chord / 2 sin(pv.tracker_angle), checked from the table file.
steer_add_test(NAME pv_geometry_tracker NP 2 LABELS "regression;smoke" RUN_DIR ${PV_DIR}
              FIXTURES_REQUIRED pv_geometry_clean FIXTURES_SETUP pv_geometry_tracker
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_tracker ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_geometry_tracker_check NP 1 LABELS "regression;smoke" RUN_DIR ${PV_DIR}
              FIXTURES_REQUIRED pv_geometry_tracker
              COMMAND ${Python3_EXECUTABLE} ${PV_CASE}/check_pv.py pv_tracker_plt00000 ${PV_CASE}/pv_tables_tracker.txt)
# The panels' wall law and loads act in a solve only.
steer_add_test(NAME abort_pv_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.z0 has no effect without steady\\.stage"
                     "pv\\.force_file has no effect without steady\\.stage" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows pv.z0=1.e-3 pv.force_file=loads.csv ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "pv\\.tilt has no effect with pv\\.mount = tracker"
                     "pv\\.clearance has no effect with pv\\.mount = tracker"
                     "pv\\.tracker_angle is required with pv\\.mount = tracker"
                     "pv\\.axis_height must be finite and above the panels' low edge.*got -1"
                     "pv\\.tilts.*not an input of namespace 'pv'" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows pv.mount=tracker pv.axis_height=-1 pv.tilts=3
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_file_line NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv_tables_bad\\.txt, line 2: needs 7 numbers" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_file pv.file=${PV_CASE}/pv_tables_bad.txt ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_immersed NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.type = panels is not supported with terrain\\.representation = immersed_forcing" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows terrain.representation=immersed_forcing ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_unsupported NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "pv\\.type = panels is not supported with terrain\\.representation = hybrid"
                     "pv\\.type = panels needs mesh\\.hierarchy_levels = 1"
                     "pv\\.type = panels needs io\\.write_plotfile = 1"
                     "nest\\.names is not supported with pv\\.type" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows terrain.representation=hybrid mesh.hierarchy_levels=2
                      io.write_plotfile=0 nest.names=a "nest.a.lo=8 8" "nest.a.hi=24 24" ${STEER_TEST_AMREX_FLAGS})

# --- PV panels acting on momentum (PvForcing.H, PvLoads.H) -------------------------
set(PVF_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/PV_Array_Flow)
set(PVF_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/pv_flow)
add_test(NAME pv_flow_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${PVF_DIR})
set_tests_properties(pv_flow_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP pv_flow_clean)
# Force balance: periodic, slip ground and lid, a pressure gradient F along x; at the steady state the tables' load
# along x is F times the domain's volume, 1.e-3 x 2304 m^3.
steer_add_test(NAME pv_flow_balance NP 2 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_clean FIXTURES_SETUP pv_flow_balance
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_balance pv.tilt=25 steady.max_iterations=3000 init.first_guess=profile
                      pv.force_file=pv_balance.csv io.plot_file=pv_balance_plt io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_flow_balance_check NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_balance
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_pv_flow.py balance pv_balance.csv 2.304)
steer_add_test(NAME pv_flow_balance_check_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_balance
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_pv_flow.py balance pv_balance.csv 2.31)
set_tests_properties(pv_flow_balance_check_detects_change PROPERTIES WILL_FAIL TRUE)
# The rows are the same under the periodic shift in y (the panels' low edge off the centroid lines): equal loads.
steer_add_test(NAME pv_flow_balance_mirror NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_balance
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_pv_flow.py mirror pv_balance.csv)
# A restart keeps the panels: a checkpoint after 5 iterations, then a restart with another pv.tilt is refused; one
# with another pv.z0 and pv.force_file runs.
steer_add_test(NAME pv_flow_restart_chk NP 2 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_clean FIXTURES_SETUP pv_flow_restart_chk
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_balance pv.tilt=25 steady.max_iterations=5 init.first_guess=profile io.write_checkpoint=1
                      io.chk_file=pv_restart_chk io.plot_file=pv_restart_plt pv.force_file=pv_restart.csv ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_restart_changed NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_restart_chk
              PREFIX ${EXPECT_ABORT} "the pv inputs differ from the checkpoint's" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_balance io.restart=pv_restart_chk00005 pv.tilt=26
                      steady.max_iterations=10 io.write_checkpoint=0 io.plot_file=pv_restart2_plt pv.force_file=pv_restart2.csv ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_flow_restart_same NP 2 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_restart_chk
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_balance pv.tilt=25 io.restart=pv_restart_chk00005 steady.max_iterations=10 pv.z0=1.e-3
                      io.write_checkpoint=0 io.plot_file=pv_restart3_plt pv.force_file=pv_restart3.csv ${STEER_TEST_AMREX_FLAGS})
# Rows in a log-law wind with inflow and outflow faces: the tables of one row (the same x, rows across a periodic y)
# carry the same load.
steer_add_test(NAME pv_flow_rows NP 4 LABELS "regression" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_clean FIXTURES_SETUP pv_flow_rows
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_rows ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_flow_rows_check NP 1 LABELS "regression" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_rows
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_pv_flow.py mirror pv_loads.csv)
# A pinned load of this deck: the front table's lift, which moves by 2.4e-3 between pv.z0 = 1.e-4 and 1.e-3.
steer_add_test(NAME pv_flow_rows_value NP 1 LABELS "regression" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_rows
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_pv_flow.py value pv_loads.csv 5 Fz -48.1809527 --rtol 2e-4)
# The panels' heat (PvHeat.H) on one row in a log-law wind. Without buoyancy and longwave each table's heat into the
# air is the absorbed light, (0.9 - 0.2) x 800 W/m^2 x 15.4 m^2 = 8624 W.
steer_add_test(NAME pv_flow_heat_absorbed NP 2 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_clean FIXTURES_SETUP pv_flow_heat_absorbed
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat forcing.gravity=0 pv.theta_mode=energy_balance pv.poa_irradiance=800
                      pv.absorptance=0.9 pv.efficiency=0.2 pv.emissivity=0 pv.force_file=pv_heat_absorbed.csv ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_flow_heat_absorbed_check NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_heat_absorbed
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_pv_flow.py heat pv_heat_absorbed.csv 8624)
steer_add_test(NAME pv_flow_heat_absorbed_check_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_heat_absorbed
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_pv_flow.py heat pv_heat_absorbed.csv 8600)
set_tests_properties(pv_flow_heat_absorbed_check_detects_change PROPERTIES WILL_FAIL TRUE)
# With buoyancy and longwave: a pinned panel temperature of this deck (the two tables agree).
steer_add_test(NAME pv_flow_heat_buoyant NP 2 LABELS "regression" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_clean FIXTURES_SETUP pv_flow_heat_buoyant
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat forcing.gravity=9.81 pv.theta_mode=energy_balance pv.poa_irradiance=800
                      pv.absorptance=0.9 pv.efficiency=0.2 pv.emissivity=0.85 pv.force_file=pv_heat_buoyant.csv ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_flow_heat_buoyant_value NP 1 LABELS "regression" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_heat_buoyant
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_pv_flow.py value pv_heat_buoyant.csv 1 theta_panel 322.2187726 --rtol 1e-6)
steer_add_test(NAME pv_flow_heat_buoyant_mirror NP 1 LABELS "regression" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_heat_buoyant
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_pv_flow.py mirror pv_heat_buoyant.csv --rtol 1e-6)
# The heat inputs: refused without a stage and with frozen theta, and their range checks.
steer_add_test(NAME abort_pv_heat_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "pv\\.theta_panel is required with pv\\.theta_mode = fixed"
                     "pv\\.poa_irradiance has no effect unless pv\\.theta_mode = energy_balance"
                     "pv\\.air_density must be finite, >= 0\\.3 and <= 1\\.5 kg/m\\^3" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat pv.theta_mode=fixed pv.poa_irradiance=800 pv.air_density=2
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_heat_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.theta_mode has no effect without steady\\.stage" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows pv.theta_mode=ambient ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_heat_frozen NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.theta_mode = ambient has no effect with simplec\\.theta = frozen" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat pv.theta_mode=ambient simplec.theta=frozen ${STEER_TEST_AMREX_FLAGS})
# The solve's refusals with panels.
steer_add_test(NAME abort_pv_stage_options NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "pv\\.type = panels is not supported with steady\\.stage = simplec_newton"
                     "pv\\.type = panels needs z-line sweeps"
                     "solver\\.poisson_backend = mlmg cannot solve with pv\\.type = panels" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows steady.stage=simplec_newton steady.sweep=lusgs
                      solver.poisson_backend=mlmg ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_with_buildings NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.type = panels is not supported with buildings\\.type" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows steady.stage=simplec buildings.type=immersed_forcing
                      buildings.file=${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Building_Cube/cube.txt ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_heat_balance_unsteady NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.theta_mode = energy_balance is not supported with steady\\.stage = unsteady" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows steady.stage=unsteady unsteady.dt=0.1 unsteady.stop_time=1
                      pv.theta_mode=energy_balance pv.poa_irradiance=800 pv.absorptance=0.9 pv.efficiency=0.2 pv.emissivity=0.85
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_force_file_unsteady NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.force_file is not supported with steady\\.stage = unsteady" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows steady.stage=unsteady unsteady.dt=0.1 unsteady.stop_time=1
                      pv.force_file=loads.csv ${STEER_TEST_AMREX_FLAGS})
# The ground's heat flux under the tables' shadow (GroundHeatFlux.H) on the heat deck's row, theta passive
# (forcing.gravity = 0): sunlit 0.1 K m/s, shaded 0.02 K m/s, the sun in the west at zenith 30 deg. The shaded area
# is 2 x 7.7 m x 2 m x cos(30 - 25) / cos 30 = 35.42944 m^2, its centroid the tables' x moved east by their centre
# height times tan 30: 15 + 0.97262 x 0.57735 = 15.56154 m.
set(PVF_SHADOW forcing.gravity=0 bc.surface_stability=heat_flux bc.surface_heat_flux=0.1)
# The shaded share is stored as Real: a single-precision build checks the area and the pinned theta at 1e-5.
if(STEER_PRECISION STREQUAL "SINGLE")
    set(PVF_SHADOW_RTOL --rtol 1e-5)
else()
    set(PVF_SHADOW_RTOL "")
endif()
steer_add_test(NAME pv_flow_shadow NP 2 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_clean FIXTURES_SETUP pv_flow_shadow
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${PVF_SHADOW} pv.sun_zenith=30 pv.sun_azimuth=270
                      pv.shaded_heat_flux=0.02 io.turb_plot_file=pv_shadow_turb ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_flow_shadow_area NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_shadow
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_ground_shadow.py shade pv_shadow_turb --qsun 0.1 --qshade 0.02
                      --area 35.42944187 --xc 15.56154 ${PVF_SHADOW_RTOL})
steer_add_test(NAME pv_flow_shadow_area_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_shadow
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_ground_shadow.py shade pv_shadow_turb --qsun 0.1 --qshade 0.02
                      --area 35.42944187 --xc 14.43846 ${PVF_SHADOW_RTOL})
set_tests_properties(pv_flow_shadow_area_detects_change PROPERTIES WILL_FAIL TRUE)
# A pinned number of this deck: the first layer's mean theta.
steer_add_test(NAME pv_flow_shadow_value NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_shadow
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_ground_shadow.py value pv_shadow_turb --theta 301.540700859
                      ${PVF_SHADOW_RTOL})
# The same map from a file (bc.surface_heat_flux_file): the shadow run's flux written as points at the cell centres,
# read with terrain.idw_neighbors = 1, gives the shadow run's answer at every cell.
steer_add_test(NAME pv_flow_shadow_xyz NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_shadow FIXTURES_SETUP pv_flow_shadow_xyz
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_ground_shadow.py xyz pv_shadow_turb --out pv_shadow_q.xyz)
steer_add_test(NAME pv_flow_heat_flux_file NP 2 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_shadow_xyz FIXTURES_SETUP pv_flow_heat_flux_file
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${PVF_SHADOW} bc.surface_heat_flux_file=pv_shadow_q.xyz
                      terrain.idw_neighbors=1 io.turb_plot_file=pv_file_turb ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_flow_heat_flux_file_same NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED "pv_flow_heat_flux_file;pv_flow_shadow"
              COMMAND ${Python3_EXECUTABLE} ${PVF_CASE}/check_ground_shadow.py same pv_file_turb --other pv_shadow_turb)
# The shadow's and the file's refusals.
steer_add_test(NAME abort_pv_shadow_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "pv\\.sun_zenith must be in \\[0, 85\\] deg"
                     "pv\\.sun_azimuth is required with any of pv\\.sun_zenith"
                     "pv\\.shaded_heat_flux is required with any of pv\\.sun_zenith" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${PVF_SHADOW} pv.sun_zenith=86 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_shadow_ranges NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "pv\\.sun_azimuth must be in .0, 360. deg"
                     "pv\\.shaded_heat_flux must be finite with \\|q\\| <= 1 K m/s" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${PVF_SHADOW} pv.sun_zenith=30 pv.sun_azimuth=360
                      pv.shaded_heat_flux=1.5 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_shadow_neutral NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.sun_zenith needs bc\\.zlo = surface_layer and bc\\.surface_stability = heat_flux" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat pv.sun_zenith=30 pv.sun_azimuth=270 pv.shaded_heat_flux=0.02
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_shadow_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.sun_zenith has no effect without steady\\.stage" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows pv.sun_zenith=30 pv.sun_azimuth=270 pv.shaded_heat_flux=0.02
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_shadow_with_file NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.sun_zenith and bc\\.surface_heat_flux_file cannot both be given" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${PVF_SHADOW} pv.sun_zenith=30 pv.sun_azimuth=270
                      pv.shaded_heat_flux=0.02 bc.surface_heat_flux_file=${PVF_CASE}/inputs_heat ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_heat_flux_file_neutral NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_heat_flux_file is set but the stability is neutral" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat bc.surface_heat_flux_file=${PVF_CASE}/inputs_heat
                      ${STEER_TEST_AMREX_FLAGS})
# The file without a stage: a profile first guess reads the bc namespace on the geometry deck.
steer_add_test(NAME abort_heat_flux_file_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_heat_flux_file has no effect without steady\\.stage" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows init.first_guess=profile bc.zlo=surface_layer
                      bc.surface_stability=heat_flux bc.surface_heat_flux_file=${PV_CASE}/inputs_rows ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_heat_flux_file_nests NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_heat_flux_file is not supported with nests yet" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${PVF_SHADOW} bc.surface_heat_flux_file=${PVF_CASE}/inputs_heat
                      nest.names=a "nest.a.lo=8 4" "nest.a.hi=24 12" ${STEER_TEST_AMREX_FLAGS})
# bc.surface_stability = obukhov_length (Canonical_RANS/Surface_Obukhov_Length): with 1/L given, u* and the ground's
# flux of every column in closed form from the first cell's wind, for one value and for a map (stable upstream,
# unstable downstream); the check fails for another 1/L. The script reads the plotfile without numpy.
set(OBK_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Surface_Obukhov_Length)
set(OBK_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/surface_obukhov)
add_test(NAME surface_obukhov_clean
         COMMAND ${CMAKE_COMMAND} -E rm -rf ${OBK_DIR})
add_test(NAME surface_obukhov_dir
         COMMAND ${CMAKE_COMMAND} -E make_directory ${OBK_DIR})
set_tests_properties(surface_obukhov_clean PROPERTIES FIXTURES_SETUP surface_obukhov_cleaned LABELS "regression;smoke")
set_tests_properties(surface_obukhov_dir PROPERTIES FIXTURES_REQUIRED surface_obukhov_cleaned
                     FIXTURES_SETUP surface_obukhov_clean LABELS "regression;smoke")
if(STEER_PRECISION STREQUAL "SINGLE")
    set(OBK_RTOL --rtol 1e-4)
else()
    set(OBK_RTOL "")
endif()
steer_add_test(NAME surface_obukhov_length NP 2 LABELS "regression;smoke" RUN_DIR ${OBK_DIR}
              FIXTURES_REQUIRED surface_obukhov_clean FIXTURES_SETUP surface_obukhov_length
              COMMAND $<TARGET_FILE:steer> ${OBK_CASE}/inputs_obukhov bc.surface_inv_obukhov_length=0.02
                      io.turb_plot_file=obk_turb io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME surface_obukhov_length_check NP 1 LABELS "regression;smoke" RUN_DIR ${OBK_DIR}
              FIXTURES_REQUIRED surface_obukhov_length
              COMMAND ${Python3_EXECUTABLE} ${OBK_CASE}/check_obukhov.py check obk_turb --z0 0.03 --inv-l 0.02 ${OBK_RTOL})
steer_add_test(NAME surface_obukhov_length_check_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${OBK_DIR}
              FIXTURES_REQUIRED surface_obukhov_length
              PREFIX ${EXPECT_ABORT} "largest relative difference" "FAIL" --
              COMMAND ${Python3_EXECUTABLE} ${OBK_CASE}/check_obukhov.py check obk_turb --z0 0.03 --inv-l 0.021 ${OBK_RTOL})
steer_add_test(NAME surface_obukhov_length_points NP 1 LABELS "regression;smoke" RUN_DIR ${OBK_DIR}
              FIXTURES_REQUIRED surface_obukhov_clean FIXTURES_SETUP surface_obukhov_points
              COMMAND ${Python3_EXECUTABLE} ${OBK_CASE}/check_obukhov.py map obk_inv_l.xyl --slope -0.0005 --offset 0.03)
steer_add_test(NAME surface_obukhov_length_map NP 2 LABELS "regression;smoke" RUN_DIR ${OBK_DIR}
              FIXTURES_REQUIRED surface_obukhov_points FIXTURES_SETUP surface_obukhov_length_map
              COMMAND $<TARGET_FILE:steer> ${OBK_CASE}/inputs_obukhov bc.surface_inv_obukhov_length_file=obk_inv_l.xyl
                      terrain.idw_neighbors=1 io.turb_plot_file=obm_turb io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME surface_obukhov_length_map_check NP 1 LABELS "regression;smoke" RUN_DIR ${OBK_DIR}
              FIXTURES_REQUIRED surface_obukhov_length_map
              COMMAND ${Python3_EXECUTABLE} ${OBK_CASE}/check_obukhov.py check obm_turb --z0 0.03 --slope -0.0005
                      --offset 0.03 ${OBK_RTOL})
steer_add_test(NAME surface_obukhov_length_map_check_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${OBK_DIR}
              FIXTURES_REQUIRED surface_obukhov_length_map
              PREFIX ${EXPECT_ABORT} "largest relative difference" "FAIL" --
              COMMAND ${Python3_EXECUTABLE} ${OBK_CASE}/check_obukhov.py check obm_turb --z0 0.03 --slope -0.0005
                      --offset 0.031 ${OBK_RTOL})
# Its refusals.
steer_add_test(NAME abort_obukhov_column NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "init\\.first_guess = column with a stratified column .* is not supported with bc\\.surface_stability = obukhov_length" --
              COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Column_Inflow/inputs_column
                      bc.surface_stability=obukhov_length bc.surface_inv_obukhov_length=0.01 init.column_stability=mol
                      init.column_mol=200 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_obukhov_gravity NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_stability = obukhov_length needs forcing\\.gravity > 0" --
              COMMAND $<TARGET_FILE:steer> ${OBK_CASE}/inputs_obukhov bc.surface_inv_obukhov_length=0.02 forcing.gravity=0
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_obukhov_shadow NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.sun_zenith is not supported with bc\\.surface_stability = obukhov_length" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat bc.surface_stability=obukhov_length
                      bc.surface_inv_obukhov_length=0.02 pv.sun_zenith=30 pv.sun_azimuth=270 pv.shaded_heat_flux=0.02
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_obukhov_flux_file NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_heat_flux_file has no effect with bc\\.surface_stability = obukhov_length" --
              COMMAND $<TARGET_FILE:steer> ${OBK_CASE}/inputs_obukhov bc.surface_inv_obukhov_length=0.02
                      bc.surface_heat_flux_file=${OBK_CASE}/inputs_obukhov ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_obukhov_convective NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.convective with bc\\.surface_stability = obukhov_length needs bc\\.surface_heat_flux_file" --
              COMMAND $<TARGET_FILE:steer> ${OBK_CASE}/inputs_obukhov bc.surface_inv_obukhov_length=-0.02
                      simplec.theta=frozen turb.convective=zi_balance turb.convective_zi_file=${OBK_CASE}/inputs_obukhov
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_obukhov_file_nests NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_inv_obukhov_length_file is not supported with nests yet" --
              COMMAND $<TARGET_FILE:steer> ${OBK_CASE}/inputs_obukhov bc.surface_inv_obukhov_length_file=${OBK_CASE}/inputs_obukhov
                      nest.names=a "nest.a.lo=40 20" "nest.a.hi=80 60" io.write_checkpoint=1 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_obukhov_file_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_inv_obukhov_length_file has no effect without steady\\.stage" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows init.first_guess=profile bc.zlo=surface_layer
                      bc.surface_stability=obukhov_length bc.surface_inv_obukhov_length_file=${PV_CASE}/inputs_rows
                      ${STEER_TEST_AMREX_FLAGS})
# bc.surface_stability = surface_temperature (Canonical_RANS/Surface_Temperature): with the ground's temperature given,
# u* and the ground's flux of every column from the first cell's wind and theta through the bulk Richardson number, for
# one value and for a map (a colder ground upstream, a warmer one downstream); the check fails for another temperature.
set(SKT_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Surface_Temperature)
set(SKT_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/surface_temperature)
add_test(NAME surface_temperature_clean
         COMMAND ${CMAKE_COMMAND} -E rm -rf ${SKT_DIR})
add_test(NAME surface_temperature_dir
         COMMAND ${CMAKE_COMMAND} -E make_directory ${SKT_DIR})
set_tests_properties(surface_temperature_clean PROPERTIES FIXTURES_SETUP surface_temperature_cleaned LABELS "regression;smoke")
set_tests_properties(surface_temperature_dir PROPERTIES FIXTURES_REQUIRED surface_temperature_cleaned
                     FIXTURES_SETUP surface_temperature_clean LABELS "regression;smoke")
if(STEER_PRECISION STREQUAL "SINGLE")
    set(SKT_RTOL --rtol 1e-3)
else()
    set(SKT_RTOL "")
endif()
steer_add_test(NAME surface_temperature NP 2 LABELS "regression;smoke" RUN_DIR ${SKT_DIR}
              FIXTURES_REQUIRED surface_temperature_clean FIXTURES_SETUP surface_temperature
              COMMAND $<TARGET_FILE:steer> ${SKT_CASE}/inputs_temperature bc.surface_temperature=299.5
                      io.turb_plot_file=skt_turb io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME surface_temperature_check NP 1 LABELS "regression;smoke" RUN_DIR ${SKT_DIR}
              FIXTURES_REQUIRED surface_temperature
              COMMAND ${Python3_EXECUTABLE} ${SKT_CASE}/check_temperature.py check skt_turb --z0 0.03 --theta-s 299.5 ${SKT_RTOL})
steer_add_test(NAME surface_temperature_check_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${SKT_DIR}
              FIXTURES_REQUIRED surface_temperature
              PREFIX ${EXPECT_ABORT} "largest relative difference" "FAIL" --
              COMMAND ${Python3_EXECUTABLE} ${SKT_CASE}/check_temperature.py check skt_turb --z0 0.03 --theta-s 299.45 ${SKT_RTOL})
steer_add_test(NAME surface_temperature_points NP 1 LABELS "regression;smoke" RUN_DIR ${SKT_DIR}
              FIXTURES_REQUIRED surface_temperature_clean FIXTURES_SETUP surface_temperature_points
              COMMAND ${Python3_EXECUTABLE} ${SKT_CASE}/check_temperature.py map skt_theta_s.xyt --slope 0.02 --offset 299.0)
steer_add_test(NAME surface_temperature_map NP 2 LABELS "regression;smoke" RUN_DIR ${SKT_DIR}
              FIXTURES_REQUIRED surface_temperature_points FIXTURES_SETUP surface_temperature_map
              COMMAND $<TARGET_FILE:steer> ${SKT_CASE}/inputs_temperature bc.surface_temperature_file=skt_theta_s.xyt
                      terrain.idw_neighbors=1 io.turb_plot_file=skm_turb io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME surface_temperature_map_check NP 1 LABELS "regression;smoke" RUN_DIR ${SKT_DIR}
              FIXTURES_REQUIRED surface_temperature_map
              COMMAND ${Python3_EXECUTABLE} ${SKT_CASE}/check_temperature.py check skm_turb --z0 0.03 --slope 0.02
                      --offset 299.0 ${SKT_RTOL})
steer_add_test(NAME surface_temperature_map_check_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${SKT_DIR}
              FIXTURES_REQUIRED surface_temperature_map
              PREFIX ${EXPECT_ABORT} "largest relative difference" "FAIL" --
              COMMAND ${Python3_EXECUTABLE} ${SKT_CASE}/check_temperature.py check skm_turb --z0 0.03 --slope 0.02
                      --offset 299.05 ${SKT_RTOL})
# Its refusals.
steer_add_test(NAME abort_temperature_column NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "init\\.first_guess = column with a stratified column .* is not supported with bc\\.surface_stability = surface_temperature" --
              COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Column_Inflow/inputs_column
                      bc.surface_stability=surface_temperature bc.surface_temperature=299 init.column_stability=mol
                      init.column_mol=200 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_temperature_gravity NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_stability = surface_temperature needs forcing\\.gravity > 0" --
              COMMAND $<TARGET_FILE:steer> ${SKT_CASE}/inputs_temperature bc.surface_temperature=299 forcing.gravity=0
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_temperature_shadow NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.sun_zenith is not supported with bc\\.surface_stability = surface_temperature" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat bc.surface_stability=surface_temperature
                      bc.surface_temperature=299 pv.sun_zenith=30 pv.sun_azimuth=270 pv.shaded_heat_flux=0.02
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_temperature_flux_file NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_heat_flux_file has no effect with bc\\.surface_stability = surface_temperature" --
              COMMAND $<TARGET_FILE:steer> ${SKT_CASE}/inputs_temperature bc.surface_temperature=299
                      bc.surface_heat_flux_file=${SKT_CASE}/inputs_temperature ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_temperature_convective NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.convective with bc\\.surface_stability = surface_temperature needs bc\\.surface_heat_flux_file" --
              COMMAND $<TARGET_FILE:steer> ${SKT_CASE}/inputs_temperature bc.surface_temperature=301
                      simplec.theta=frozen turb.convective=zi_balance turb.convective_zi_file=${SKT_CASE}/inputs_temperature
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_temperature_file_nests NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_temperature_file is not supported with nests yet" --
              COMMAND $<TARGET_FILE:steer> ${SKT_CASE}/inputs_temperature bc.surface_temperature_file=${SKT_CASE}/inputs_temperature
                      nest.names=a "nest.a.lo=40 20" "nest.a.hi=80 60" io.write_checkpoint=1 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_temperature_file_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_temperature_file has no effect without steady\\.stage" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows init.first_guess=profile bc.zlo=surface_layer
                      bc.surface_stability=surface_temperature bc.surface_temperature_file=${PV_CASE}/inputs_rows
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_temperature_range NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_temperature = 120.*must be from 150 to 400 K" --
              COMMAND $<TARGET_FILE:steer> ${SKT_CASE}/inputs_temperature bc.surface_temperature=120 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME surface_temperature_cold_points NP 1 LABELS "regression;smoke" RUN_DIR ${SKT_DIR}
              FIXTURES_REQUIRED surface_temperature_clean FIXTURES_SETUP surface_temperature_cold_points
              COMMAND ${Python3_EXECUTABLE} ${SKT_CASE}/check_temperature.py map skt_cold.xyt --slope 1.0 --offset 100.0)
steer_add_test(NAME abort_temperature_file_range NP 1 LABELS "regression;smoke" RUN_DIR ${SKT_DIR}
              FIXTURES_REQUIRED surface_temperature_cold_points
              PREFIX ${EXPECT_ABORT} "bc\\.surface_temperature_file = skt_cold\\.xyt:" "points have theta_s below 150 K" --
              COMMAND $<TARGET_FILE:steer> ${SKT_CASE}/inputs_temperature bc.surface_temperature_file=skt_cold.xyt
                      terrain.idw_neighbors=1 io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
# A column first guess with init.column_stability = mol (the 3-D run would take the column's flux): the file and the
# shadow are refused, on the column deck of Column_Inflow.
set(GHF_COLUMN ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Column_Inflow/inputs_column bc.surface_stability=heat_flux
               init.column_stability=mol init.column_mol=-200)
steer_add_test(NAME abort_heat_flux_file_column_mol NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_heat_flux_file is not supported with init\\.column_stability = mol" --
              COMMAND $<TARGET_FILE:steer> ${GHF_COLUMN} bc.surface_heat_flux_file=${PV_CASE}/inputs_rows
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_shadow_column_mol NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.sun_zenith is not supported with init\\.column_stability = mol" --
              COMMAND $<TARGET_FILE:steer> ${GHF_COLUMN} pv.type=panels pv.rows=1 pv.chord=2 pv.table_length=10
                      "pv.center=200 200" pv.tilt=25 pv.clearance=0.5 pv.sun_zenith=30 pv.sun_azimuth=270
                      pv.shaded_heat_flux=0.02 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_heat_flux_file_missing NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_heat_flux_file = no_such_file\\.xyz: cannot be read" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${PVF_SHADOW} bc.surface_heat_flux_file=no_such_file.xyz
                      ${STEER_TEST_AMREX_FLAGS})

# --- mast.* (MastRelaxation.H) ------------------------------------------------
# A laminar column driven by the relaxation towards one mast, against its closed form; the refusals.
set(MAST_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Mast_Column)
set(MAST_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/mast_column)
set(MAST_DECK ${MAST_CASE}/inputs_mast_column)
set(MAST_FILE mast.profile_files=${MAST_CASE}/mast.txt)
set(MAST_CHECK ${Python3_EXECUTABLE} ${MAST_CASE}/check_mast_column.py)
add_test(NAME mast_column_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${MAST_DIR})
set_tests_properties(mast_column_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP mast_clean)
steer_add_test(NAME mast_column NP 2 LABELS "regression;smoke" RUN_DIR ${MAST_DIR}
              FIXTURES_REQUIRED mast_clean FIXTURES_SETUP mast_column
              COMMAND $<TARGET_FILE:steer> ${MAST_DECK} ${MAST_FILE} io.plot_file=mast_plt io.write_checkpoint=0
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME mast_column_profile NP 1 LABELS "regression;smoke" RUN_DIR ${MAST_DIR}
              FIXTURES_REQUIRED mast_column COMMAND ${MAST_CHECK} mast_plt)
steer_add_test(NAME mast_column_profile_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${MAST_DIR}
              FIXTURES_REQUIRED mast_column COMMAND ${MAST_CHECK} mast_plt --time-scale 103)
set_tests_properties(mast_column_profile_detects_change PROPERTIES WILL_FAIL TRUE)
function(mast_abort name message deck)
    steer_add_test(NAME abort_mast_${name} NP 1 LABELS "regression;smoke" PREFIX ${EXPECT_ABORT} ${message} --
                  COMMAND $<TARGET_FILE:steer> ${deck} io.plot_file=x_plt io.chk_file=x_chk ${ARGN} ${STEER_TEST_AMREX_FLAGS})
endfunction()
set(MAST_SMOKE ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Smoke_Restart/inputs_smoke)   # no stage
mast_abort(file_missing "mast\\.profile_files: no_such\\.txt: no such file" ${MAST_DECK} mast.profile_files=no_such.txt)
mast_abort(station_outside "far\\.txt: the station is outside the domain" ${MAST_DECK}
           mast.profile_files=${MAST_CASE}/far.txt)
mast_abort(no_reach "high\\.txt: the station reaches no point of the mesh" ${MAST_DECK}
           mast.profile_files=${MAST_CASE}/high.txt)
mast_abort(no_files "mast\\.time_scale has no effect without mast\\.profile_files" ${MAST_DECK})
mast_abort(no_stage "mast\\.profile_files has no effect with steady\\.stage = none" ${MAST_SMOKE} ${MAST_FILE})
mast_abort(ranges "mast\\.time_scale = 0\\.5: must be from 1 to 1e\\+06" ${MAST_SMOKE} ${MAST_FILE} mast.time_scale=0.5)
mast_abort(unsteady "mast\\.profile_files is not supported with steady\\.stage = unsteady" ${UNSTEADY_DECK} ${MAST_FILE}
           unsteady.stop_time=600 unsteady.dt=60 init.first_guess=profile)
mast_abort(nests "mast\\.profile_files is not supported with nest\\.names" ${MAST_DECK} ${MAST_FILE}
           nest.names=a "nest.a.lo=100 100" "nest.a.hi=300 300")
mast_abort(hybrid "mast\\.profile_files is not supported with terrain\\.representation = hybrid" ${MAST_DECK} ${MAST_FILE}
           terrain.representation=hybrid)

# --- Water vapour (Vapour.H) ------------------------------------------------------
# A passive q_v solved after the flow's iterations: the constant-flux plate of Canonical_RANS/Vapour_Plate against its
# closed form, a flux map, a restart, and the PV row's shadow split with a transpiring patch.
set(VAP_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Vapour_Plate)
set(VAP_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/vapour)
set(VAP_CHECK ${Python3_EXECUTABLE} ${VAP_CASE}/check_vapour.py)
set(VAP_PLATE ${VAP_CASE}/inputs_plate bc.inflow_file=${VAP_CASE}/inflow_uniform.txt)
set(VAP_E vapour.ground_flux=1.e-5)
set(VAP_NEW init.first_guess=profile steady.max_iterations=200)
# The fluxes are stored as Real: a single-precision build checks the totals at 1e-5 and the budget's closure at 1e-3.
if(STEER_PRECISION STREQUAL "SINGLE")
    set(VAP_RTOL --rtol 1e-5 --closure 1e-3)
    set(VAP_ATOL --atol 1e-6)
else()
    set(VAP_RTOL "")
    set(VAP_ATOL --atol 1e-9)
endif()
add_test(NAME vapour_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${VAP_DIR})
set_tests_properties(vapour_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP vapour_clean)
steer_add_test(NAME vapour_plate NP 2 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_clean FIXTURES_SETUP vapour_plate
              COMMAND $<TARGET_FILE:steer> ${VAP_PLATE} ${VAP_E} ${VAP_NEW} io.plot_file=vapour_plate_plt
                      io.write_checkpoint=0 vapour.budget_file=vapour_plate.csv ${STEER_TEST_AMREX_FLAGS})
# q_v against (2 E / K) s ierfc(z / 2s) and the carried vapour against E x.
steer_add_test(NAME vapour_plate_profile NP 1 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_plate
              COMMAND ${VAP_CHECK} plate vapour_plate_plt --flux 1e-5 --diffusivity 0.01 --wind 1 --inflow 0.005)
steer_add_test(NAME vapour_plate_profile_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_plate
              COMMAND ${VAP_CHECK} plate vapour_plate_plt --flux 1.02e-5 --diffusivity 0.01 --wind 1 --inflow 0.005)
set_tests_properties(vapour_plate_profile_detects_change PROPERTIES WILL_FAIL TRUE)
# The ground gives E times its area, 1e-5 x 8 m x 0.1 m, and the outflow carries it.
steer_add_test(NAME vapour_plate_budget NP 1 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_plate
              COMMAND ${VAP_CHECK} budget vapour_plate.csv --ground 8e-6 ${VAP_RTOL})
steer_add_test(NAME vapour_plate_budget_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_plate
              COMMAND ${VAP_CHECK} budget vapour_plate.csv --ground 8.001e-6 ${VAP_RTOL})
set_tests_properties(vapour_plate_budget_detects_change PROPERTIES WILL_FAIL TRUE)
# A flux map (vapour.ground_flux_file): E = 2e-5 (x / 8 m)^2 at the cell centres, read with one neighbour. The
# ground's total is the sum over the cells, 5.333125e-6.
steer_add_test(NAME vapour_plate_map NP 3 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_clean FIXTURES_SETUP vapour_plate_map
              COMMAND $<TARGET_FILE:steer> ${VAP_PLATE} ${VAP_NEW} io.plot_file=vapour_map_plt
                      io.write_checkpoint=0 vapour.budget_file=vapour_map.csv
                      vapour.ground_flux_file=${VAP_CASE}/ground_flux_ramp.txt terrain.idw_neighbors=1
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME vapour_plate_map_budget NP 1 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_plate_map
              COMMAND ${VAP_CHECK} budget vapour_map.csv --ground 5.333125e-6 ${VAP_RTOL})
# A restart: a checkpoint after 20 iterations (the flow not yet declared steady) holds q_v and its residual's
# reference; the restarted run starts q_v from it and ends on the uninterrupted run's field.
steer_add_test(NAME vapour_plate_chk NP 2 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_clean FIXTURES_SETUP vapour_plate_chk
              COMMAND $<TARGET_FILE:steer> ${VAP_PLATE} ${VAP_E} init.first_guess=profile steady.max_iterations=20
                      io.plot_file=vapour_first_plt io.chk_file=vapour_chk vapour.budget_file=vapour_first.csv
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME vapour_plate_restart NP 3 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_plate_chk FIXTURES_SETUP vapour_plate_restart
              PREFIX ${EXPECT_ABORT} --success "vapour: .*it starts from the checkpoint's q_v" --
              COMMAND $<TARGET_FILE:steer> ${VAP_PLATE} ${VAP_E} steady.max_iterations=200 io.restart=vapour_chk00020
                      io.plot_file=vapour_restart_plt
                      io.write_checkpoint=0 vapour.budget_file=vapour_restart.csv ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME vapour_plate_restart_same NP 1 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED "vapour_plate_restart;vapour_plate"
              COMMAND ${VAP_CHECK} same vapour_restart_plt --other vapour_plate_plt ${VAP_ATOL})
steer_add_test(NAME vapour_plate_restart_budget NP 1 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_plate_restart
              COMMAND ${VAP_CHECK} budget vapour_restart.csv --ground 8e-6 ${VAP_RTOL})
# A restart with a ground flux 1000 times smaller: the solve is measured against the new flux, and its budget closes.
# Double precision only: in single precision that flux adds less to q_v than the solve can resolve.
if(NOT STEER_PRECISION STREQUAL "SINGLE")
steer_add_test(NAME vapour_plate_restart_flux NP 2 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_plate_chk FIXTURES_SETUP vapour_plate_restart_flux
              COMMAND $<TARGET_FILE:steer> ${VAP_PLATE} vapour.ground_flux=1.e-8 steady.max_iterations=200
                      io.restart=vapour_chk00020 io.plot_file=vapour_flux_plt io.write_checkpoint=0
                      vapour.budget_file=vapour_flux.csv ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME vapour_plate_restart_flux_budget NP 1 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_plate_restart_flux
              COMMAND ${VAP_CHECK} budget vapour_flux.csv --ground 8e-9 ${VAP_RTOL})
endif()
# vapour.max_iterations reached: a warning, and converged = 0 in the budget file.
steer_add_test(NAME vapour_plate_limit NP 2 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_clean FIXTURES_SETUP vapour_plate_limit
              PREFIX ${EXPECT_ABORT} --success "vapour: warning: q_v did not reach vapour.tolerance = 1e-08 in vapour.max_iterations = 5" --
              COMMAND $<TARGET_FILE:steer> ${VAP_PLATE} ${VAP_E} ${VAP_NEW} io.plot_file=vapour_limit_plt io.write_checkpoint=0
                      vapour.budget_file=vapour_limit.csv vapour.max_iterations=5 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME vapour_plate_limit_value NP 1 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_plate_limit
              COMMAND ${VAP_CHECK} value vapour_limit.csv converged 0)
# The PV row of PV_Array_Flow/inputs_vapour: the sunlit ground gives 1e-4, the shaded 2e-5 kg/kg m/s, so the
# ground's total is 1e-4 x (640 - 35.42944187) + 2e-5 x 35.42944187 = 6.116564465e-2 kg/kg m^3/s; the grass patch
# transpires (its rate formula is pinned in the unit tests; the total here is this deck's pinned number).
steer_add_test(NAME pv_flow_vapour NP 2 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED vapour_clean FIXTURES_SETUP pv_flow_vapour
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_vapour canopy.file=${PVF_CASE}/grass_patch.txt
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_flow_vapour_budget NP 1 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED pv_flow_vapour
              COMMAND ${VAP_CHECK} budget pv_vapour.csv --ground 6.116564465e-2 --transpiration 5.966601590e-4
                      --transpiration-rtol 1e-4 ${VAP_RTOL})
steer_add_test(NAME pv_flow_vapour_budget_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${VAP_DIR}
              FIXTURES_REQUIRED pv_flow_vapour
              COMMAND ${VAP_CHECK} budget pv_vapour.csv --ground 6.4e-2 --transpiration 5.966601590e-4
                      --transpiration-rtol 1e-4 ${VAP_RTOL})
set_tests_properties(pv_flow_vapour_budget_detects_change PROPERTIES WILL_FAIL TRUE)
# PV_Array_Sweep: the small-domain array sweep (Tests/Canonical_RANS/PV_Array_Sweep/README.md). The scripts'
# self-tests pin closed forms: the table's arithmetic on made-up fields, the fits on exact power laws. The stored
# relationships are refitted from the stored table. The base case's deck runs 30 iterations on 3 and on 2 ranks and
# gives the same table row (a deck check: the keys are accepted and the outputs read; 30 iterations are not a
# steady state). The nightly tests run the base case to its steady state on 1, 2 and 4 ranks: the same row, and
# the stored table's base row.
set(PVS_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/PV_Array_Sweep)
set(PVS_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/pv_sweep)
# Measured: the 30-iteration rows on 3 and 2 ranks agree to the 9 digits written; the steady rows on 1, 2 and
# 4 ranks (four, two and one box a rank) to 2.8e-7. The stored table was made with AppleClang on arm64: 1e-4 for other compilers.
set(PVS_SHORT_RTOL 1e-6)
set(PVS_RANK_RTOL 1e-5)
set(PVS_STORED_RTOL 1e-4)
if(STEER_PRECISION STREQUAL "SINGLE")
    set(PVS_SHORT_RTOL 1e-3)
    set(PVS_RANK_RTOL 1e-2)
    set(PVS_STORED_RTOL 1e-2)
endif()
add_test(NAME pv_sweep_selftest COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py selftest)
add_test(NAME pv_sweep_fit_selftest COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_fit.py selftest)
add_test(NAME pv_sweep_relations
         COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_fit.py check ${PVS_CASE}/sweep_results.csv
                 ${PVS_CASE}/relationships.csv)
set_tests_properties(pv_sweep_selftest pv_sweep_fit_selftest pv_sweep_relations PROPERTIES
                     LABELS "regression;smoke" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
add_test(NAME pv_sweep_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); [os.makedirs(os.path.join(sys.argv[1], d)) for d in sys.argv[2:]]"
                 ${PVS_DIR} short3 short2 np1 np2 np4)
set_tests_properties(pv_sweep_clean PROPERTIES LABELS "regression;smoke;nightly" FIXTURES_SETUP pv_sweep_clean)
execute_process(COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py args base --lines --max-iterations 30
                OUTPUT_VARIABLE _pvs_short OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE _pvs_rc)
execute_process(COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py args base --lines
                OUTPUT_VARIABLE _pvs_full OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE _pvs_rc_full)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${PVS_CASE}/pv_sweep.py)
if(NOT _pvs_rc EQUAL 0 OR NOT _pvs_rc_full EQUAL 0)
    message(FATAL_ERROR "STEER: pv_sweep.py args base failed")
endif()
string(REPLACE "\n" ";" PVS_SHORT "${_pvs_short}")
string(REPLACE "\n" ";" PVS_FULL "${_pvs_full}")
foreach(np 3 2)
    steer_add_test(NAME pv_sweep_short_np${np} NP ${np} LABELS "regression;smoke" RUN_DIR ${PVS_DIR}/short${np}
                  FIXTURES_REQUIRED pv_sweep_clean FIXTURES_SETUP pv_sweep_short_np${np}
                  PREFIX ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py exec --
                  COMMAND $<TARGET_FILE:steer> ${PVS_CASE}/inputs_base ${PVS_SHORT} ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME pv_sweep_short_np${np}_row NP 1 LABELS "regression;smoke" RUN_DIR ${PVS_DIR}/short${np}
                  FIXTURES_REQUIRED pv_sweep_short_np${np} FIXTURES_SETUP pv_sweep_short_np${np}_row
                  COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py row . base --out row.csv)
endforeach()
steer_add_test(NAME pv_sweep_short_same NP 1 LABELS "regression;smoke" RUN_DIR ${PVS_DIR}
              FIXTURES_REQUIRED "pv_sweep_short_np3_row;pv_sweep_short_np2_row"
              COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py same short3/row.csv short2/row.csv --rtol ${PVS_SHORT_RTOL})
# The comparison must see a difference: the 30-iteration row is not the stored steady row.
steer_add_test(NAME pv_sweep_short_same_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${PVS_DIR}
              FIXTURES_REQUIRED pv_sweep_short_np3_row
              COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py same short3/row.csv ${PVS_CASE}/sweep_results.csv
                      --case base --rtol ${PVS_STORED_RTOL})
set_tests_properties(pv_sweep_short_same_detects_change PROPERTIES WILL_FAIL TRUE)
foreach(np 1 2 4)
    steer_add_test(NAME pv_sweep_base_np${np} NP ${np} LABELS "nightly" RUN_DIR ${PVS_DIR}/np${np}
                  FIXTURES_REQUIRED pv_sweep_clean FIXTURES_SETUP pv_sweep_base_np${np}
                  PREFIX ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py exec --
                  COMMAND $<TARGET_FILE:steer> ${PVS_CASE}/inputs_base ${PVS_FULL} ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME pv_sweep_base_np${np}_row NP 1 LABELS "nightly" RUN_DIR ${PVS_DIR}/np${np}
                  FIXTURES_REQUIRED pv_sweep_base_np${np} FIXTURES_SETUP pv_sweep_base_np${np}_row
                  COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py row . base --out row.csv)
    set_tests_properties(pv_sweep_base_np${np} PROPERTIES TIMEOUT 3600)
endforeach()
steer_add_test(NAME pv_sweep_base_ranks NP 1 LABELS "nightly" RUN_DIR ${PVS_DIR}
              FIXTURES_REQUIRED "pv_sweep_base_np1_row;pv_sweep_base_np2_row;pv_sweep_base_np4_row"
              COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py same np1/row.csv np2/row.csv np4/row.csv
                      --rtol ${PVS_RANK_RTOL})
steer_add_test(NAME pv_sweep_base_stored NP 1 LABELS "nightly" RUN_DIR ${PVS_DIR}
              FIXTURES_REQUIRED pv_sweep_base_np4_row
              COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py same np4/row.csv ${PVS_CASE}/sweep_results.csv
                      --case base --rtol ${PVS_STORED_RTOL})
# PV_Moment_Table: the moment of a tracker table about its axis over its angle
# (Tests/Canonical_RANS/PV_Moment_Table/README.md), and the table's reader (tools/pv_moment_table.py).
set(PVM_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/PV_Moment_Table)
set(PVM_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/pv_moment)
# Measured: the 30-iteration rows on 1, 2 and 4 ranks agree to the 10 digits written (fy, zero but for round-off,
# is compared against fx). The stored results were made
# with AppleClang on arm64: 1e-4 for other compilers.
set(PVM_SHORT_RTOL 1e-6)
set(PVM_STORED_RTOL 1e-4)
if(STEER_PRECISION STREQUAL "SINGLE")
    set(PVM_SHORT_RTOL 1e-3)
    set(PVM_STORED_RTOL 1e-2)
endif()
add_test(NAME pv_moment_table_reader
         COMMAND ${Python3_EXECUTABLE} -m unittest -v test_pv_moment_table
         WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
set_tests_properties(pv_moment_table_reader PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
add_test(NAME pv_moment_selftest COMMAND ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py selftest)
# The stored table is the one the stored results give, and read back it gives every run's moment and force.
add_test(NAME pv_moment_table_current
         COMMAND ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py check ${PVM_CASE}/moment_results.csv
                 ${PVM_CASE}/moment_table.txt)
add_test(NAME pv_moment_table_reproduces_runs
         COMMAND ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py reproduce ${PVM_CASE}/moment_results.csv
                 ${PVM_CASE}/moment_table.txt)
set_tests_properties(pv_moment_selftest pv_moment_table_current pv_moment_table_reproduces_runs
                     PROPERTIES LABELS "regression;smoke" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
add_test(NAME pv_moment_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); [os.makedirs(os.path.join(sys.argv[1], d)) for d in sys.argv[2:]]"
                 ${PVM_DIR} short1 short2 short4 p25 m25)
set_tests_properties(pv_moment_clean PROPERTIES LABELS "regression;smoke;nightly" FIXTURES_SETUP pv_moment_clean)
foreach(case p25 m25)
    execute_process(COMMAND ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py args ${case} --lines
                    OUTPUT_VARIABLE _pvm_full OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE _pvm_rc)
    if(NOT _pvm_rc EQUAL 0)
        message(FATAL_ERROR "STEER: pv_moment.py args ${case} failed")
    endif()
    string(REPLACE "\n" ";" PVM_FULL_${case} "${_pvm_full}")
endforeach()
execute_process(COMMAND ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py args p25 --lines --max-iterations 30
                OUTPUT_VARIABLE _pvm_short OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE _pvm_rc)
if(NOT _pvm_rc EQUAL 0)
    message(FATAL_ERROR "STEER: pv_moment.py args p25 failed")
endif()
string(REPLACE "\n" ";" PVM_SHORT "${_pvm_short}")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${PVM_CASE}/pv_moment.py)
# 30 iterations of the 25 degree case on 1, 2 and 4 ranks (four boxes): the same rows.
foreach(np 1 2 4)
    steer_add_test(NAME pv_moment_short_np${np} NP ${np} LABELS "regression;smoke" RUN_DIR ${PVM_DIR}/short${np}
                  FIXTURES_REQUIRED pv_moment_clean FIXTURES_SETUP pv_moment_short_np${np}
                  PREFIX ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py exec --
                  COMMAND $<TARGET_FILE:steer> ${PVM_CASE}/inputs_base ${PVM_SHORT}
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME pv_moment_short_np${np}_rows NP 1 LABELS "regression;smoke" RUN_DIR ${PVM_DIR}/short${np}
                  FIXTURES_REQUIRED pv_moment_short_np${np} FIXTURES_SETUP pv_moment_short_np${np}_rows
                  COMMAND ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py rows . p25 --out rows.csv)
endforeach()
steer_add_test(NAME pv_moment_short_same NP 1 LABELS "regression;smoke" RUN_DIR ${PVM_DIR}
              FIXTURES_REQUIRED "pv_moment_short_np1_rows;pv_moment_short_np2_rows;pv_moment_short_np4_rows"
              COMMAND ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py same short1/rows.csv short2/rows.csv short4/rows.csv
                      --rtol ${PVM_SHORT_RTOL})
# The comparison must see a difference in a number: the 30-iteration rows are not the stored steady rows (the
# steady flag is left out, so the difference reported is a load's or the slab wind's).
steer_add_test(NAME pv_moment_short_same_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${PVM_DIR}
              FIXTURES_REQUIRED pv_moment_short_np4_rows
              COMMAND ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py same short4/rows.csv ${PVM_CASE}/moment_results.csv
                      --case p25 --skip converged --rtol ${PVM_STORED_RTOL})
set_tests_properties(pv_moment_short_same_detects_change PROPERTIES PASS_REGULAR_EXPRESSION
                     "largest relative difference [0-9.e+-]+ at p25 row [0-9]+ (un2|fx|fz|moment|cm|cx|cz|cm_ref|xcp)")
# The tables' torsion (tools/pv_torsion.py; docs/pv_arrays.rst): closed forms, and the wind file the solver writes read
# as it is (the first row's table is the last of the file; by hand from its un2 0.331 degrees, before the twist changes the moment).
if(STEER_PYTHON_NUMPY)
    add_test(NAME pv_torsion_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_pv_torsion
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(pv_torsion_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    steer_add_test(NAME pv_torsion_solver_file NP 1 LABELS "regression;smoke" RUN_DIR ${PVM_DIR}/short4
                  FIXTURES_REQUIRED pv_moment_short_np4
                  COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/pv_torsion.py wind.csv
                          ${PVM_CASE}/moment_table.txt --out torsion.csv --geometry 2 6 1.5 7.8 --azimuth 270 --angle 25
                          --inertia 60 --stiffness 6000 --damping-ratio 0.02 --arm 0.25)
    set_tests_properties(pv_torsion_solver_file PROPERTIES PASS_REGULAR_EXPRESSION
                         "8 tables, 1 in the row class first.*largest static twist: 0\\.3(2[89]|30)[0-9]* degrees at table 8")
else()
    message(STATUS "STEER: numpy not found for ${Python3_EXECUTABLE}; pv_torsion_selftest and pv_torsion_solver_file "
                   "are not registered")
endif()
# Nightly: the 25 degree case with the wind onto the front and onto the back, to the steady state, against the
# stored rows.
foreach(case p25 m25)
    steer_add_test(NAME pv_moment_${case} NP 4 LABELS "nightly" RUN_DIR ${PVM_DIR}/${case}
                  FIXTURES_REQUIRED pv_moment_clean FIXTURES_SETUP pv_moment_${case}
                  PREFIX ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py exec --
                  COMMAND $<TARGET_FILE:steer> ${PVM_CASE}/inputs_base ${PVM_FULL_${case}} ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(pv_moment_${case} PROPERTIES TIMEOUT 7200)
    steer_add_test(NAME pv_moment_${case}_rows NP 1 LABELS "nightly" RUN_DIR ${PVM_DIR}/${case}
                  FIXTURES_REQUIRED pv_moment_${case} FIXTURES_SETUP pv_moment_${case}_rows
                  COMMAND ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py rows . ${case} --out rows.csv)
    steer_add_test(NAME pv_moment_${case}_stored NP 1 LABELS "nightly" RUN_DIR ${PVM_DIR}/${case}
                  FIXTURES_REQUIRED pv_moment_${case}_rows
                  COMMAND ${Python3_EXECUTABLE} ${PVM_CASE}/pv_moment.py same rows.csv ${PVM_CASE}/moment_results.csv
                          --case ${case} --rtol ${PVM_STORED_RTOL})
endforeach()
# PV_Torsion_Patch: three rows of resolved tables that turn under their own load, against the torsion tool
# (Tests/Canonical_RANS/PV_Torsion_Patch/README.md). The loop itself runs mpiexec, one run at a time.
set(PVT_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/PV_Torsion_Patch)
set(PVT_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/pv_patch)
# The two layouts number the tables in opposite orders, which differs in round-off. The default tolerance of the pressure solve
# (1e-3) lets that grow to 1e-5 of a load in 30 iterations, 1e-6 to 2e-8: the short runs take the tighter one.
set(PVT_TIGHT simplec.pressure_reltol=1e-6)
set(PVT_ROWS_RTOL 1e-6)
set(PVT_STIFF_RTOL 1e-5)
set(PVT_STORED_RTOL 1e-3)
if(STEER_PRECISION STREQUAL "SINGLE")
    set(PVT_TIGHT simplec.pressure_reltol=1e-5)     # at least 10 machine epsilon
    set(PVT_ROWS_RTOL 1e-3)
    set(PVT_STIFF_RTOL 1e-3)
    set(PVT_STORED_RTOL 1e-2)
endif()
add_test(NAME pv_patch_selftest COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py selftest)
set_tests_properties(pv_patch_selftest PROPERTIES LABELS "regression;smoke" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
if(STEER_PYTHON_NUMPY)
    # the stored loops: every run steady, every loop ended as known (u040 in a cycle, without a verdict), the first row's
    # twist within the tolerances set before the runs
    add_test(NAME pv_patch_stored_compare
             COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py compare ${PVT_CASE}/patch_results.csv)
    set_tests_properties(pv_patch_stored_compare PROPERTIES LABELS "regression;smoke"
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
endif()
if(STEER_MPI)
    set(PVT_NP 4)
    set(PVT_EXTRA)
    foreach(flag ${MPIEXEC_PREFLAGS} ${_extra_mpiexec})
        list(APPEND PVT_EXTRA --mpiexec-flag=${flag})
    endforeach()
    foreach(key ${STEER_TEST_AMREX_FLAGS})
        list(APPEND PVT_EXTRA --extra ${key})
    endforeach()
    add_test(NAME pv_patch_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(os.path.join(sys.argv[1], 'rows'))"
                     ${PVT_DIR})
    set_tests_properties(pv_patch_clean PROPERTIES LABELS "regression;smoke;nightly" FIXTURES_SETUP pv_patch_clean)
    # 30 iterations a run: the loop from start to end, and tables too stiff to turn keep the first run's loads.
    add_test(NAME pv_patch_stiff
             COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py run stiff --force --steer $<TARGET_FILE:steer> --np ${PVT_NP}
                     --mpiexec ${MPIEXEC_EXECUTABLE} --max-iterations 30 --dir ${PVT_DIR}/short ${PVT_EXTRA} --extra ${PVT_TIGHT})
    add_test(NAME pv_patch_stiff_collect
             COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py collect stiff --dir ${PVT_DIR}/short
                     --out ${PVT_DIR}/short/stiff.csv)
    add_test(NAME pv_patch_stiff_same_loads
             COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py stiff ${PVT_DIR}/short/stiff.csv
                     --rtol ${PVT_STIFF_RTOL})
    # the same tables from pv.layout = rows: the file the loop writes is the array it stands for
    execute_process(COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py args stiff --layout rows --max-iterations 30
                    OUTPUT_VARIABLE _pvt_args OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE _pvt_rc)
    if(NOT _pvt_rc EQUAL 0)
        message(FATAL_ERROR "STEER: pv_patch.py args stiff failed")
    endif()
    string(REPLACE "\n" ";" PVT_ROWS "${_pvt_args}")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${PVT_CASE}/pv_patch.py)
    steer_add_test(NAME pv_patch_rows NP ${PVT_NP} LABELS "regression;smoke" RUN_DIR ${PVT_DIR}/rows
                  FIXTURES_REQUIRED pv_patch_clean FIXTURES_SETUP pv_patch_rows
                  COMMAND $<TARGET_FILE:steer> ${PVT_CASE}/inputs_patch ${PVT_ROWS} ${PVT_TIGHT} ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME pv_patch_layouts
             COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py layouts ${PVT_DIR}/rows ${PVT_DIR}/short/stiff/step00
                     --rtol ${PVT_ROWS_RTOL})
    # turned tables close other faces and get other loads
    add_test(NAME pv_patch_turned_run
             COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py at stiff 14 12 13.5 --force --steer $<TARGET_FILE:steer>
                     --np ${PVT_NP} --mpiexec ${MPIEXEC_EXECUTABLE} --max-iterations 30 --dir ${PVT_DIR}/short ${PVT_EXTRA}
                     --extra ${PVT_TIGHT})
    add_test(NAME pv_patch_turned
             COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py turned ${PVT_DIR}/short/stiff_at_14_12_13.5
                     ${PVT_DIR}/short/stiff/step00)
    # nightly: the loop at the lower wind to its end, against the stored one
    add_test(NAME pv_patch_u030
             COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py run u030 --force --steer $<TARGET_FILE:steer> --np ${PVT_NP}
                     --mpiexec ${MPIEXEC_EXECUTABLE} --dir ${PVT_DIR}/full ${PVT_EXTRA})
    add_test(NAME pv_patch_u030_collect
             COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py collect u030 --dir ${PVT_DIR}/full
                     --out ${PVT_DIR}/full/u030.csv)
    add_test(NAME pv_patch_u030_stored
             COMMAND ${Python3_EXECUTABLE} ${PVT_CASE}/pv_patch.py same ${PVT_CASE}/patch_results.csv
                     ${PVT_DIR}/full/u030.csv --rtol ${PVT_STORED_RTOL})
    set_tests_properties(pv_patch_stiff pv_patch_stiff_collect pv_patch_stiff_same_loads pv_patch_layouts
                         pv_patch_turned_run pv_patch_turned
                         PROPERTIES LABELS "regression;smoke" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    set_tests_properties(pv_patch_u030 pv_patch_u030_collect pv_patch_u030_stored
                         PROPERTIES LABELS nightly ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    set_tests_properties(pv_patch_stiff PROPERTIES PROCESSORS ${PVT_NP} FIXTURES_REQUIRED pv_patch_clean
                         FIXTURES_SETUP pv_patch_stiff)
    set_tests_properties(pv_patch_stiff_collect PROPERTIES FIXTURES_REQUIRED pv_patch_stiff
                         FIXTURES_SETUP pv_patch_stiff_collect)
    set_tests_properties(pv_patch_stiff_same_loads PROPERTIES FIXTURES_REQUIRED pv_patch_stiff_collect)
    set_tests_properties(pv_patch_layouts PROPERTIES FIXTURES_REQUIRED "pv_patch_stiff;pv_patch_rows")
    set_tests_properties(pv_patch_turned_run PROPERTIES PROCESSORS ${PVT_NP} FIXTURES_REQUIRED pv_patch_clean
                         FIXTURES_SETUP pv_patch_turned)
    set_tests_properties(pv_patch_turned PROPERTIES FIXTURES_REQUIRED "pv_patch_stiff;pv_patch_turned")
    set_tests_properties(pv_patch_u030 PROPERTIES PROCESSORS ${PVT_NP} FIXTURES_REQUIRED pv_patch_clean
                         FIXTURES_SETUP pv_patch_u030 TIMEOUT 28800)
    set_tests_properties(pv_patch_u030_collect PROPERTIES FIXTURES_REQUIRED pv_patch_u030
                         FIXTURES_SETUP pv_patch_u030_collect)
    set_tests_properties(pv_patch_u030_stored PROPERTIES FIXTURES_REQUIRED pv_patch_u030_collect)
endif()
# The porous array (PvPorous.H). The table of coefficients beside the comparison's decks is the one
# pv_porous_table.py writes from the sweep's stored table.
set(PVP_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/PV_Porous_Array)
set(PVH_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/PV_Porous_Hill)
set(PVP_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/pv_porous)
set(PVP_TABLE pv.porous_table=${PVP_CASE}/porous_table.txt)
set(PVP_FINE mesh.zlevels_file=${PVP_CASE}/zlevels.txt)
set(PVP_FULL steady.max_iterations=6000)
set(PVP_COARSE mesh.zlevels_file=${PVP_CASE}/zlevels_coarse.txt)
set(PVH_ARGS mesh.zlevels_file=${PVH_CASE}/zlevels.txt ${PVP_TABLE})
# Measured: the 30-iteration numbers on 1, 2 and 4 ranks agree to the digits written.
set(PVP_RANK_RTOL 1e-6)
set(PVP_STORED_RTOL 1e-4)
if(STEER_PRECISION STREQUAL "SINGLE")
    set(PVP_RANK_RTOL 1e-3)
    set(PVP_STORED_RTOL 1e-2)
endif()
add_test(NAME pv_porous_table_selftest COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_porous_table.py selftest)
add_test(NAME pv_porous_compare_selftest COMMAND ${Python3_EXECUTABLE} ${PVP_CASE}/pv_porous_compare.py selftest)
add_test(NAME pv_porous_hill_selftest COMMAND ${Python3_EXECUTABLE} ${PVH_CASE}/check_hill.py selftest)
add_test(NAME pv_porous_table_current
         COMMAND ${Python3_EXECUTABLE} ${PVS_CASE}/pv_porous_table.py check ${PVS_CASE}/sweep_results.csv
                 ${PVP_CASE}/porous_table.txt)
set_tests_properties(pv_porous_table_selftest pv_porous_compare_selftest pv_porous_hill_selftest pv_porous_table_current
                     PROPERTIES LABELS "regression;smoke" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
add_test(NAME pv_porous_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); [os.makedirs(os.path.join(sys.argv[1], d)) for d in sys.argv[2:]]"
                 ${PVP_DIR} short1 short2 short4 coarse fine resolved hill1 hill2 hill4 hill hill300 restart)
set_tests_properties(pv_porous_clean PROPERTIES LABELS "regression;smoke;nightly" FIXTURES_SETUP pv_porous_clean)
# 30 iterations of the coarse deck and 20 of the hill's on 1, 2 and 4 ranks (eight boxes): the same numbers.
foreach(np 1 2 4)
    steer_add_test(NAME pv_porous_short_np${np} NP ${np} LABELS "regression;smoke" RUN_DIR ${PVP_DIR}/short${np}
                  FIXTURES_REQUIRED pv_porous_clean FIXTURES_SETUP pv_porous_short_np${np}
                  PREFIX ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py exec --
                  COMMAND $<TARGET_FILE:steer> ${PVP_CASE}/inputs_porous_coarse ${PVP_COARSE} ${PVP_TABLE}
                          steady.max_iterations=30 pv.table_wind_file=wind.csv ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME pv_porous_short_np${np}_numbers NP 1 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}/short${np}
                  FIXTURES_REQUIRED pv_porous_short_np${np} FIXTURES_SETUP pv_porous_short_np${np}_numbers
                  COMMAND ${Python3_EXECUTABLE} ${PVP_CASE}/pv_porous_compare.py numbers . --zlevels
                          ${PVP_CASE}/zlevels_coarse.txt --out numbers.csv)
    steer_add_test(NAME pv_porous_hill_short_np${np} NP ${np} LABELS "regression;smoke" RUN_DIR ${PVP_DIR}/hill${np}
                  FIXTURES_REQUIRED pv_porous_clean FIXTURES_SETUP pv_porous_hill_short_np${np}
                  PREFIX ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py exec --
                  COMMAND $<TARGET_FILE:steer> ${PVH_CASE}/inputs_hill ${PVH_ARGS} steady.max_iterations=20
                          pv.table_wind_file=wind.csv ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME pv_porous_hill_short_np${np}_numbers NP 1 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}/hill${np}
                  FIXTURES_REQUIRED pv_porous_hill_short_np${np} FIXTURES_SETUP pv_porous_hill_short_np${np}_numbers
                  COMMAND ${Python3_EXECUTABLE} ${PVH_CASE}/check_hill.py numbers log --out numbers.csv)
endforeach()
steer_add_test(NAME pv_porous_short_ranks NP 1 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}
              FIXTURES_REQUIRED "pv_porous_short_np1_numbers;pv_porous_short_np2_numbers;pv_porous_short_np4_numbers"
              COMMAND ${Python3_EXECUTABLE} ${PVP_CASE}/pv_porous_compare.py same short1/numbers.csv short2/numbers.csv
                      short4/numbers.csv --rtol ${PVP_RANK_RTOL})
steer_add_test(NAME pv_porous_hill_short_ranks NP 1 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}
              FIXTURES_REQUIRED "pv_porous_hill_short_np1_numbers;pv_porous_hill_short_np2_numbers;pv_porous_hill_short_np4_numbers"
              COMMAND ${Python3_EXECUTABLE} ${PVH_CASE}/check_hill.py same hill1/numbers.csv hill2/numbers.csv
                      hill4/numbers.csv --rtol ${PVP_RANK_RTOL})
# The hill's array turned 20 degrees from the grid (the deck without pv.azimuth, which the command line then gives),
# where the rows' implicit coefficient needs the cross term's size: with the own coefficient alone the relative
# residual stays at 0.16; it is 0.026 after 300 iterations.
file(STRINGS ${PVH_CASE}/inputs_hill _pvh_lines)
set(_pvh_no_azimuth "")
foreach(_line IN LISTS _pvh_lines)
    if(NOT _line MATCHES "^pv\\.azimuth ")
        string(APPEND _pvh_no_azimuth "${_line}\n")
    endif()
endforeach()
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/pv_porous_hill_deck_no_azimuth "${_pvh_no_azimuth}")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${PVH_CASE}/inputs_hill)
steer_add_test(NAME pv_porous_hill_turned NP 4 LABELS "regression" RUN_DIR ${PVP_DIR}/hill300
              FIXTURES_REQUIRED pv_porous_clean FIXTURES_SETUP pv_porous_hill_turned
              PREFIX ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py exec --
              COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_BINARY_DIR}/pv_porous_hill_deck_no_azimuth ${PVH_ARGS}
                      pv.azimuth=250 steady.max_iterations=300
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_porous_hill_turned_residual NP 1 LABELS "regression" RUN_DIR ${PVP_DIR}/hill300
              FIXTURES_REQUIRED pv_porous_hill_turned
              COMMAND ${Python3_EXECUTABLE} ${PVH_CASE}/check_hill.py residual log --iteration 300 --below 0.05)
# On the hill's slopes the cells hold the 600 tables' area.
steer_add_test(NAME pv_porous_hill_area NP 1 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}/hill4
              FIXTURES_REQUIRED pv_porous_hill_short_np4
              COMMAND ${Python3_EXECUTABLE} ${PVH_CASE}/check_hill.py area log)
# The comparison must see a difference: 30 iterations are not the resolved run's steady state.
steer_add_test(NAME pv_porous_compare_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}/short4
              FIXTURES_REQUIRED pv_porous_short_np4_numbers
              COMMAND ${Python3_EXECUTABLE} ${PVP_CASE}/pv_porous_compare.py compare ${PVP_CASE}/resolved_numbers.csv
                      numbers.csv --tolerance above_speed_mean=10)
set_tests_properties(pv_porous_compare_detects_change PROPERTIES PASS_REGULAR_EXPRESSION "beyond the tolerance: ")
# The coarse porous run (2 m cells) against the stored numbers of the resolved run, within the stated tolerances.
steer_add_test(NAME pv_porous_coarse NP 4 LABELS "regression" RUN_DIR ${PVP_DIR}/coarse
              FIXTURES_REQUIRED pv_porous_clean FIXTURES_SETUP pv_porous_coarse
              PREFIX ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py exec --
              COMMAND $<TARGET_FILE:steer> ${PVP_CASE}/inputs_porous_coarse ${PVP_COARSE} ${PVP_TABLE} ${PVP_FULL}
                      pv.table_wind_file=wind.csv ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_porous_coarse_numbers NP 1 LABELS "regression" RUN_DIR ${PVP_DIR}/coarse
              FIXTURES_REQUIRED pv_porous_coarse FIXTURES_SETUP pv_porous_coarse_numbers
              COMMAND ${Python3_EXECUTABLE} ${PVP_CASE}/pv_porous_compare.py numbers . --zlevels
                      ${PVP_CASE}/zlevels_coarse.txt --out numbers.csv)
steer_add_test(NAME pv_porous_coarse_vs_resolved NP 1 LABELS "regression" RUN_DIR ${PVP_DIR}/coarse
              FIXTURES_REQUIRED pv_porous_coarse_numbers
              COMMAND ${Python3_EXECUTABLE} ${PVP_CASE}/pv_porous_compare.py compare ${PVP_CASE}/resolved_numbers.csv
                      numbers.csv --tolerance above_speed_mean=10)
set_tests_properties(pv_porous_coarse PROPERTIES TIMEOUT 1800)
# Nightly: the resolved run and the porous run on its mesh, against each other; the resolved run against its
# stored numbers; the array on the hill to its steady state.
steer_add_test(NAME pv_porous_resolved NP 4 LABELS "nightly" RUN_DIR ${PVP_DIR}/resolved
              FIXTURES_REQUIRED pv_porous_clean FIXTURES_SETUP pv_porous_resolved
              PREFIX ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py exec --
              COMMAND $<TARGET_FILE:steer> ${PVP_CASE}/inputs_resolved ${PVP_FINE} ${PVP_FULL} ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_porous_fine NP 4 LABELS "nightly" RUN_DIR ${PVP_DIR}/fine
              FIXTURES_REQUIRED pv_porous_clean FIXTURES_SETUP pv_porous_fine
              PREFIX ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py exec --
              COMMAND $<TARGET_FILE:steer> ${PVP_CASE}/inputs_porous ${PVP_FINE} ${PVP_TABLE} ${PVP_FULL} ${STEER_TEST_AMREX_FLAGS})
foreach(run resolved fine)
    steer_add_test(NAME pv_porous_${run}_numbers NP 1 LABELS "nightly" RUN_DIR ${PVP_DIR}/${run}
                  FIXTURES_REQUIRED pv_porous_${run} FIXTURES_SETUP pv_porous_${run}_numbers
                  COMMAND ${Python3_EXECUTABLE} ${PVP_CASE}/pv_porous_compare.py numbers . --zlevels
                          ${PVP_CASE}/zlevels.txt --out numbers.csv)
    set_tests_properties(pv_porous_${run} PROPERTIES TIMEOUT 3600)
endforeach()
steer_add_test(NAME pv_porous_fine_vs_resolved NP 1 LABELS "nightly" RUN_DIR ${PVP_DIR}
              FIXTURES_REQUIRED "pv_porous_resolved_numbers;pv_porous_fine_numbers"
              COMMAND ${Python3_EXECUTABLE} ${PVP_CASE}/pv_porous_compare.py compare resolved/numbers.csv fine/numbers.csv)
steer_add_test(NAME pv_porous_resolved_stored NP 1 LABELS "nightly" RUN_DIR ${PVP_DIR}
              FIXTURES_REQUIRED pv_porous_resolved_numbers
              COMMAND ${Python3_EXECUTABLE} ${PVP_CASE}/pv_porous_compare.py same resolved/numbers.csv
                      ${PVP_CASE}/resolved_numbers.csv --rtol ${PVP_STORED_RTOL})
steer_add_test(NAME pv_porous_hill NP 4 LABELS "nightly" RUN_DIR ${PVP_DIR}/hill
              FIXTURES_REQUIRED pv_porous_clean FIXTURES_SETUP pv_porous_hill
              PREFIX ${Python3_EXECUTABLE} ${PVS_CASE}/pv_sweep.py exec --
              COMMAND $<TARGET_FILE:steer> ${PVH_CASE}/inputs_hill ${PVH_ARGS} ${PVP_FULL} ${STEER_TEST_AMREX_FLAGS})
set_tests_properties(pv_porous_hill PROPERTIES TIMEOUT 3600)
steer_add_test(NAME pv_porous_hill_steady NP 1 LABELS "nightly" RUN_DIR ${PVP_DIR}/hill
              FIXTURES_REQUIRED pv_porous_hill
              COMMAND ${Python3_EXECUTABLE} ${PVH_CASE}/check_hill.py steady log)
steer_add_test(NAME pv_porous_hill_numbers NP 1 LABELS "nightly" RUN_DIR ${PVP_DIR}/hill
              FIXTURES_REQUIRED pv_porous_hill FIXTURES_SETUP pv_porous_hill_numbers
              COMMAND ${Python3_EXECUTABLE} ${PVH_CASE}/check_hill.py numbers log --out numbers.csv)
steer_add_test(NAME pv_porous_hill_stored NP 1 LABELS "nightly" RUN_DIR ${PVP_DIR}/hill
              FIXTURES_REQUIRED pv_porous_hill_numbers
              COMMAND ${Python3_EXECUTABLE} ${PVH_CASE}/check_hill.py same numbers.csv ${PVH_CASE}/hill_numbers.csv
                      --rtol ${PVP_STORED_RTOL})
steer_add_test(NAME pv_porous_hill_heat NP 1 LABELS "nightly" RUN_DIR ${PVP_DIR}/hill
              FIXTURES_REQUIRED pv_porous_hill
              COMMAND ${Python3_EXECUTABLE} ${PVH_CASE}/check_hill.py heat log)
# The porous array's refusals. A key of the deck given again is an error of its own, so these give keys the deck
# does not have, or use a copy of the coarse deck without the keys they change (pv_porous_deck_*).
steer_add_test(NAME abort_pv_porous_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "pv\\.porous_table is required with pv\\.type = porous"
                     "pv\\.z0 .*with pv\\.type = porous"
                     "pv\\.force_file .*with pv\\.type = porous" --
              COMMAND $<TARGET_FILE:steer> ${PVP_CASE}/inputs_porous_coarse ${PVP_COARSE} ${PVP_FULL} pv.z0=1.e-3
                      pv.force_file=loads.csv ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_porous_table_unused NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.porous_table .*unless pv\\.type = porous" --
              COMMAND $<TARGET_FILE:steer> ${PVP_CASE}/inputs_resolved ${PVP_FINE} ${PVP_TABLE} ${PVP_FULL} ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_porous_stage_options NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "pv\\.type = porous is not supported with buildings\\.type"
                     "pv\\.type = porous needs mesh\\.hierarchy_levels = 1"
                     "nest\\.names is not supported with pv\\.type" --
              COMMAND $<TARGET_FILE:steer> ${PVP_CASE}/inputs_porous_coarse ${PVP_COARSE} ${PVP_TABLE} ${PVP_FULL}
                      buildings.type=immersed_forcing
                      buildings.file=${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Building_Cube/cube.txt
                      mesh.hierarchy_levels=2 nest.names=a ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_porous_table_missing NP 2 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.porous_table = no_such_table\\.txt: cannot be read" --
              COMMAND $<TARGET_FILE:steer> ${PVP_CASE}/inputs_porous_coarse ${PVP_COARSE} ${PVP_FULL}
                      pv.porous_table=no_such_table.txt ${STEER_TEST_AMREX_FLAGS})
# The wind at every table (pv.table_wind_file; PvTableWind.H), written by the runs above: the same file on 1, 2 and 4
# ranks for the resolved trackers, the porous rows and the hill's 600 tables; every number against the same means taken
# from the run's plotfile by the check's own loops; the porous array's force against 1/2 A K_n sum(un2) (1.4 % apart
# at the steady state: the solver applies it at the faces).
set(PVW_CHECK ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/PV_Array_Flow/check_pv_wind.py)
# Measured: the plotfile's means agree to 2e-15 (the plotfile holds doubles; 1e-5 with a single-precision solver).
set(PVW_PLT_RTOL 1e-10)
if(STEER_PRECISION STREQUAL "SINGLE")
    set(PVW_PLT_RTOL 1e-5)
endif()
set(PVW_FILE_ARGS steady.stage=simplec steady.sweep=zjacobi steady.max_iterations=5 init.first_guess=profile bc.xlo=inflow
    bc.xhi=outflow bc.inflow_profile=log_law bc.inflow_ustar=0.3 bc.inflow_z0=0.03)
# The deck without its plotfile's name, which the command line then gives.
file(STRINGS ${PV_CASE}/inputs_file _pvw_lines)
list(FILTER _pvw_lines EXCLUDE REGEX "^io\\.plot_file ")
list(JOIN _pvw_lines "\n" _pvw_deck)
set(PVW_FILE_DECK ${CMAKE_CURRENT_BINARY_DIR}/pv_wind_file_deck)
file(WRITE ${PVW_FILE_DECK} "${_pvw_deck}\n")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${PV_CASE}/inputs_file)
add_test(NAME pv_wind_selftest COMMAND ${Python3_EXECUTABLE} ${PVW_CHECK} selftest)
set_tests_properties(pv_wind_selftest PROPERTIES LABELS "regression;smoke" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
steer_add_test(NAME pv_wind_panels_ranks NP 1 LABELS "regression;smoke" RUN_DIR ${PVM_DIR}
              FIXTURES_REQUIRED "pv_moment_short_np1;pv_moment_short_np2;pv_moment_short_np4"
              COMMAND ${Python3_EXECUTABLE} ${PVW_CHECK} same short1/wind.csv short2/wind.csv short4/wind.csv
                      --rtol ${PVM_SHORT_RTOL})
steer_add_test(NAME pv_wind_porous_ranks NP 1 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}
              FIXTURES_REQUIRED "pv_porous_short_np1;pv_porous_short_np2;pv_porous_short_np4"
              COMMAND ${Python3_EXECUTABLE} ${PVW_CHECK} same short1/wind.csv short2/wind.csv short4/wind.csv
                      --rtol ${PVP_RANK_RTOL})
steer_add_test(NAME pv_wind_hill_ranks NP 1 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}
              FIXTURES_REQUIRED "pv_porous_hill_short_np1;pv_porous_hill_short_np2;pv_porous_hill_short_np4"
              COMMAND ${Python3_EXECUTABLE} ${PVW_CHECK} same hill1/wind.csv hill2/wind.csv hill4/wind.csv
                      --rtol ${PVP_RANK_RTOL})
# The tracker at 25 degrees: 1.5 -+ sin 25 m. The porous array at 25 degrees from 0.8 m: the top at 0.8 + 2 sin 25 m.
steer_add_test(NAME pv_wind_panels_plotfile NP 1 LABELS "regression;smoke" RUN_DIR ${PVM_DIR}/short4
              FIXTURES_REQUIRED pv_moment_short_np4
              COMMAND ${Python3_EXECUTABLE} ${PVW_CHECK} plotfile wind.csv plt00030 --zlevels ${PVM_CASE}/zlevels.txt
                      --low 1.0773817382593006 --top 1.9226182617406994 --axis 1.5 --pitch 6 --length 7.8
                      --rtol ${PVW_PLT_RTOL})
steer_add_test(NAME pv_wind_porous_plotfile NP 1 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}/short4
              FIXTURES_REQUIRED pv_porous_short_np4
              COMMAND ${Python3_EXECUTABLE} ${PVW_CHECK} plotfile wind.csv plt00030 --zlevels ${PVP_CASE}/zlevels_coarse.txt
                      --low 0.8 --top 1.6452365234813989 --axis 1.2226182617406994 --pitch 6 --length 7.8
                      --rtol ${PVW_PLT_RTOL})
steer_add_test(NAME pv_wind_plotfile_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${PVM_DIR}/short4
              FIXTURES_REQUIRED pv_moment_short_np4
              COMMAND ${Python3_EXECUTABLE} ${PVW_CHECK} plotfile wind.csv plt00030 --zlevels ${PVM_CASE}/zlevels.txt
                      --low 1.0773817382593006 --top 1.9226182617406994 --axis 1.5 --pitch 5.9 --length 7.8
                      --rtol ${PVW_PLT_RTOL})
set_tests_properties(pv_wind_plotfile_detects_change PROPERTIES PASS_REGULAR_EXPRESSION "FAIL")
steer_add_test(NAME pv_wind_porous_force NP 1 LABELS "regression" RUN_DIR ${PVP_DIR}/coarse
              FIXTURES_REQUIRED pv_porous_coarse
              COMMAND ${Python3_EXECUTABLE} ${PVW_CHECK} force wind.csv log --area 15.6 --kn 15.93870849 --tol 0.03)
# Turned tables from pv.file, 5 iterations with and without the file: the same plotfile at zero tolerance.
steer_add_test(NAME pv_wind_file_layout NP 3 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_clean FIXTURES_SETUP pv_wind_file_layout
              COMMAND $<TARGET_FILE:steer> ${PVW_FILE_DECK} pv.file=${PV_CASE}/pv_tables.txt ${PVW_FILE_ARGS}
                      io.plot_file=pv_wind_on_plt pv.table_wind_file=pv_wind_file.csv pv.pitch=9 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_wind_file_layout_off NP 3 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_clean FIXTURES_SETUP pv_wind_file_layout
              COMMAND $<TARGET_FILE:steer> ${PVW_FILE_DECK} pv.file=${PV_CASE}/pv_tables.txt ${PVW_FILE_ARGS}
                      io.plot_file=pv_wind_off_plt ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_wind_file_layout_same_flow NP 1 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_wind_file_layout
              COMMAND ${FCOMPARE} pv_wind_on_plt00005 pv_wind_off_plt00005)
# Its refusals.
steer_add_test(NAME abort_pv_table_wind_pitch NP 2 LABELS "regression;smoke" RUN_DIR ${PVF_DIR}
              FIXTURES_REQUIRED pv_flow_clean
              PREFIX ${EXPECT_ABORT} "pv\\.pitch must be larger than the panels' horizontal run" --
              COMMAND $<TARGET_FILE:steer> ${PVW_FILE_DECK} pv.file=${PV_CASE}/pv_tables.txt ${PVW_FILE_ARGS}
                      pv.table_wind_file=pv_wind_abort.csv pv.pitch=1.9 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_table_wind_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.table_wind_file has no effect without steady\\.stage" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows pv.table_wind_file=wind.csv ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_table_wind_unsteady NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "pv\\.table_wind_file is not supported with steady\\.stage = unsteady"
                     "pv\\.table_wind_file and pv\\.force_file must be two files"
                     "pv\\.table_wind_file and vapour\\.budget_file must be two files" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows steady.stage=unsteady unsteady.dt=0.1 unsteady.stop_time=1
                      pv.table_wind_file=a.csv pv.force_file=a.csv
                      vapour.type=passive vapour.budget_file=a.csv ${STEER_TEST_AMREX_FLAGS})
# The solve's refusals with the porous type: a copy of the coarse deck without steady.stage.
file(STRINGS ${PVP_CASE}/inputs_porous_coarse _pvp_lines)
set(_pvp_no_stage "")
set(_pvp_no_type "")
foreach(_line IN LISTS _pvp_lines)
    if(NOT _line MATCHES "^steady\\.stage ")
        string(APPEND _pvp_no_stage "${_line}\n")
    endif()
    if(NOT _line MATCHES "^(pv\\.type|pv\\.pitch|init\\.first_guess|convection\\.hybrid_sigma_max|convection\\.hybrid_height) ")
        string(APPEND _pvp_no_type "${_line}\n")
    endif()
endforeach()
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/pv_porous_deck_no_stage "${_pvp_no_stage}")
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/pv_porous_deck_no_type "${_pvp_no_type}")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${PVP_CASE}/inputs_porous_coarse)
set(PVP_NO_STAGE ${CMAKE_CURRENT_BINARY_DIR}/pv_porous_deck_no_stage ${PVP_COARSE} ${PVP_TABLE})
set(PVP_NO_TYPE ${CMAKE_CURRENT_BINARY_DIR}/pv_porous_deck_no_type ${PVP_COARSE})
steer_add_test(NAME abort_pv_porous_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.type = porous needs steady\\.stage" --
              COMMAND $<TARGET_FILE:steer> ${PVP_NO_STAGE} ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_porous_newton NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.type = porous is not supported with steady\\.stage = simplec_newton" --
              COMMAND $<TARGET_FILE:steer> ${PVP_NO_STAGE} ${PVP_FULL} steady.stage=simplec_newton ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_porous_unsteady NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.type = porous is not supported with steady\\.stage = unsteady" --
              COMMAND $<TARGET_FILE:steer> ${PVP_NO_STAGE} steady.stage=unsteady unsteady.dt=0.1 unsteady.stop_time=1
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_porous_immersed NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.type = porous is not supported with terrain\\.representation = immersed_forcing" --
              COMMAND $<TARGET_FILE:steer> ${PVP_CASE}/inputs_porous_coarse ${PVP_COARSE} ${PVP_TABLE} ${PVP_FULL}
                      terrain.representation=immersed_forcing ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_porous_frozen_theta NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "pv\\.theta_mode = energy_balance has no effect with simplec\\.theta = frozen" --
              COMMAND $<TARGET_FILE:steer> ${PVP_CASE}/inputs_porous_coarse ${PVP_COARSE} ${PVP_TABLE} ${PVP_FULL}
                      simplec.theta=frozen ${STEER_TEST_AMREX_FLAGS})
# A restart keeps the slab: a checkpoint after 5 iterations restarts; a restart as resolved panels or with another
# pitch is refused (the table of another pitch is the one made for this test below). The deck's copy leaves out
# pv.type and pv.pitch, and the first guess and the blend, which a restart refuses.
set(PVP_FIRST init.first_guess=profile convection.hybrid_sigma_max=0.1 convection.hybrid_height=6.)
steer_add_test(NAME pv_porous_restart_chk NP 2 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}/restart
              FIXTURES_REQUIRED pv_porous_clean FIXTURES_SETUP pv_porous_restart_chk
              COMMAND $<TARGET_FILE:steer> ${PVP_NO_TYPE} pv.type=porous pv.pitch=6 ${PVP_TABLE} ${PVP_FIRST} steady.max_iterations=5
                      io.write_checkpoint=1 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME pv_porous_restart_same NP 2 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}/restart
              FIXTURES_REQUIRED pv_porous_restart_chk
              COMMAND $<TARGET_FILE:steer> ${PVP_NO_TYPE} pv.type=porous pv.pitch=6 ${PVP_TABLE} steady.max_iterations=10
                      io.restart=chk00005 io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
set_tests_properties(pv_porous_restart_same PROPERTIES PASS_REGULAR_EXPRESSION "steer: pv: force on the porous array")
steer_add_test(NAME abort_pv_porous_restart_as_panels NP 1 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}/restart
              FIXTURES_REQUIRED pv_porous_restart_chk
              PREFIX ${EXPECT_ABORT} "the pv inputs differ from the checkpoint's" --
              COMMAND $<TARGET_FILE:steer> ${PVP_NO_TYPE} pv.type=panels pv.pitch=6 steady.max_iterations=10
                      io.restart=chk00005 io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_pv_porous_restart_other_pitch NP 1 LABELS "regression;smoke" RUN_DIR ${PVP_DIR}/restart
              FIXTURES_REQUIRED pv_porous_restart_chk
              PREFIX ${EXPECT_ABORT} "the pv inputs differ from the checkpoint's" --
              COMMAND $<TARGET_FILE:steer> ${PVP_NO_TYPE} pv.type=porous pv.pitch=7
                      pv.porous_table=${CMAKE_CURRENT_BINARY_DIR}/pv_porous_other_table.txt steady.max_iterations=10
                      io.restart=chk00005 io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
# A table made for another array: the sweep's base table has 8 rows of the same panels, so its geometry line fits;
# a file whose geometry line has another pitch does not.
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/pv_porous_other_table.txt "geometry 25 7 2 0.8\n0 16 0.02 -10 0.003\n")
steer_add_test(NAME abort_pv_porous_table_other_array NP 2 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "was made for another array: its pitch \\(pv\\.pitch\\) is 7, the inputs give 6" --
              COMMAND $<TARGET_FILE:steer> ${PVP_CASE}/inputs_porous_coarse ${PVP_COARSE} ${PVP_FULL}
                      pv.porous_table=${CMAKE_CURRENT_BINARY_DIR}/pv_porous_other_table.txt ${STEER_TEST_AMREX_FLAGS})
# The refusals.
set(VAP_ON vapour.type=passive forcing.gravity=0)
set(VAP_CYL ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Cylinder_Laminar)
steer_add_test(NAME abort_vapour_ranges NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "vapour\\.inflow_qv must be in .0, 0\\.1. kg/kg"
                     "vapour\\.pressure must be in .30000, 110000. Pa"
                     "vapour\\.ground_flux must be finite with \\|E\\| <= "
                     "vapour\\.max_iterations must be an integer from 1 to 1000000"
                     "vapour\\.tolerance must be in .1e-12, 1. "
                     "vapour\\.fluxes.*not an input of namespace 'vapour'" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${VAP_ON} vapour.inflow_qv=0.2 vapour.pressure=1000
                      vapour.ground_flux=0.01 vapour.max_iterations=0 vapour.tolerance=1
                      vapour.fluxes=1 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_vapour_type NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "vapour\\.type must be none or passive \\(got moist\\)" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat vapour.type=moist ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_vapour_none_keys NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "vapour\\.inflow_qv has no effect with vapour\\.type = none"
                     "canopy\\.transpiration = resistance needs vapour\\.type = passive" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat vapour.inflow_qv=0.01 canopy.type=patches
                      canopy.file=${PVF_CASE}/grass_patch.txt canopy.transpiration=resistance canopy.leaf_theta=298
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_canopy_transpiration_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "canopy\\.stomatal_conductance must be in .0, 10. mol/.m.2 s."
                     "canopy\\.leaf_theta" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${VAP_ON} canopy.type=patches
                      canopy.file=${PVF_CASE}/grass_patch.txt canopy.transpiration=resistance canopy.stomatal_conductance=0
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_canopy_transpiration_name NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "canopy\\.transpiration must be off or resistance \\(got on\\)" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${VAP_ON} canopy.type=patches
                      canopy.file=${PVF_CASE}/grass_patch.txt canopy.transpiration=on ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_canopy_conductance_off NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "canopy\\.stomatal_conductance.*with canopy\\.transpiration = off" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${VAP_ON} canopy.type=patches
                      canopy.file=${PVF_CASE}/grass_patch.txt canopy.stomatal_conductance=0.02 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_vapour_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "vapour\\.type = passive has no effect without steady\\.stage" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows vapour.type=passive ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_vapour_unsteady NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "vapour\\.type = passive is not supported with steady\\.stage = unsteady yet" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows steady.stage=unsteady unsteady.dt=0.1 unsteady.stop_time=1
                      vapour.type=passive ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_vapour_nests NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "vapour\\.type = passive is not supported with nests yet" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${VAP_ON} nest.names=a "nest.a.lo=8 4" "nest.a.hi=24 12"
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_vapour_buildings NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "vapour\\.type = passive is not supported with buildings\\.type yet" --
              COMMAND $<TARGET_FILE:steer> ${VAP_CYL}/inputs_cylinder "mesh.n_cell=200 2 120"
                      buildings.file=${VAP_CYL}/cylinder_10.txt bc.inflow_file=${VAP_CYL}/inflow_uniform.txt
                      turb.nu_molecular=0.025 steady.stage=simplec vapour.type=passive ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_vapour_hybrid NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "vapour\\.type = passive is not supported with terrain\\.representation = immersed_forcing or hybrid yet" --
              COMMAND $<TARGET_FILE:steer> ${VAP_PLATE} ${VAP_E} ${VAP_NEW} terrain.representation=hybrid
                      ${STEER_TEST_AMREX_FLAGS})
# A ground flux with periodic sides and no open face: the vapour has no way out (the PV balance deck).
steer_add_test(NAME abort_vapour_no_open_face NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "vapour\\.ground_flux, vapour\\.ground_flux_file and vapour\\.shaded_ground_flux need an inflow or an outflow face" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_balance pv.tilt=25 init.first_guess=profile vapour.type=passive
                      vapour.ground_flux=1e-5 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_vapour_shadow_no_sun NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "vapour\\.shaded_ground_flux needs pv\\.type = panels or porous with pv\\.sun_zenith and pv\\.sun_azimuth"
                     "pv\\.sun_zenith is required with any of .*and with vapour\\.shaded_ground_flux" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${VAP_ON} vapour.shaded_ground_flux=1e-5
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_vapour_shadow_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "vapour\\.shaded_ground_flux must be finite with \\|E\\| <= "
                     "vapour\\.shaded_ground_flux and vapour\\.ground_flux_file cannot both be given"
                     "vapour\\.ground_flux has no effect with vapour\\.ground_flux_file" --
              COMMAND $<TARGET_FILE:steer> ${PVF_CASE}/inputs_heat ${VAP_ON} pv.sun_zenith=30 pv.sun_azimuth=270
                      vapour.shaded_ground_flux=1 vapour.ground_flux=1e-5 vapour.ground_flux_file=${PVF_CASE}/inputs_heat
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_vapour_flux_file_missing NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "vapour\\.ground_flux_file = no_such_file\\.xyz: cannot be read" --
              COMMAND $<TARGET_FILE:steer> ${VAP_PLATE} ${VAP_NEW}
                      vapour.ground_flux_file=no_such_file.xyz ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_vapour_flux_file_range NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "vapour\\.ground_flux_file = .*ground_flux_large\\.txt:"
                     "1 points have .E. above 0\\.001 kg/kg m/s" --
              COMMAND $<TARGET_FILE:steer> ${VAP_PLATE} ${VAP_NEW}
                      vapour.ground_flux_file=${VAP_CASE}/ground_flux_large.txt ${STEER_TEST_AMREX_FLAGS})

# --- Laminar cylinder ------------------------------------------------------------
# turb.closure = none and buildings.force_file (Closure.H, BuildingLoads.H) on the
# staircase cylinder of Canonical_RANS/Cylinder_Laminar: the refusals, and the
# steady Re = 40 flow at D/d = 10 against its pinned drag, lift and wake length.
set(CYLINDER_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Cylinder_Laminar)
set(CYLINDER_FILES buildings.file=${CYLINDER_CASE}/cylinder_10.txt bc.inflow_file=${CYLINDER_CASE}/inflow_uniform.txt)
steer_add_test(NAME abort_laminar_nu_zero NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.nu_molecular = 0: must be > 0 with turb\\.closure = none" --
              COMMAND $<TARGET_FILE:steer> ${CYLINDER_CASE}/inputs_cylinder "mesh.n_cell=200 2 120" ${CYLINDER_FILES}
                      turb.nu_molecular=0 steady.stage=simplec ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_laminar_kl_key NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.Cmu0 has no effect with turb\\.closure = none"
                     "turb\\.face_mean has no effect with turb\\.closure = none" --
              COMMAND $<TARGET_FILE:steer> ${CYLINDER_CASE}/inputs_cylinder "mesh.n_cell=200 2 120" ${CYLINDER_FILES}
                      turb.nu_molecular=0.025 turb.Cmu0=0.5 turb.face_mean=arithmetic steady.stage=simplec
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_laminar_cross_checks NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.zlo = surface_layer needs turb\\.closure = kl"
                     "buildings\\.wall_form = fraction_stress needs turb\\.closure = kl"
                     "buildings\\.wall_tke = on needs turb\\.closure = kl" --
              COMMAND $<TARGET_FILE:steer> ${CYLINDER_CASE}/inputs_abort_laminar ${CYLINDER_FILES} ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_laminar_other_options NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "canopy\\.type needs turb\\.closure = kl"
                     "init\\.first_guess = column needs turb\\.closure = kl"
                     "steady\\.stage = simplec_newton is not supported with turb\\.closure = none" --
              COMMAND $<TARGET_FILE:steer> ${CYLINDER_CASE}/inputs_abort_laminar_other ${CYLINDER_FILES} ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_force_file_without_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.force_file has no effect without steady\\.stage" --
              COMMAND $<TARGET_FILE:steer> ${CYLINDER_CASE}/inputs_cylinder "mesh.n_cell=200 2 120" ${CYLINDER_FILES}
                      turb.nu_molecular=0.025 ${STEER_TEST_AMREX_FLAGS})
# Re = 40, D/d = 10, steady (about 2 minutes on 2 ranks).
set(CYLINDER_RE40_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_cylinder_re40)
add_test(NAME rt_cylinder_re40_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${CYLINDER_RE40_DIR})
set_tests_properties(rt_cylinder_re40_clean PROPERTIES LABELS "regression" FIXTURES_SETUP cylinder_re40_clean)
steer_add_test(NAME rt_cylinder_re40_run NP 2 LABELS "regression" RUN_DIR ${CYLINDER_RE40_DIR}
              FIXTURES_REQUIRED cylinder_re40_clean FIXTURES_SETUP cylinder_re40
              PREFIX ${EXPECT_ABORT} --success --timeout 900 "steer: steady after" --
              COMMAND $<TARGET_FILE:steer> ${CYLINDER_CASE}/inputs_cylinder "mesh.n_cell=200 2 120" ${CYLINDER_FILES}
                      turb.nu_molecular=0.025 steady.stage=simplec steady.max_iterations=3000 ${STEER_TEST_AMREX_FLAGS})
set_tests_properties(rt_cylinder_re40_run PROPERTIES TIMEOUT 900)
steer_add_test(NAME rt_cylinder_re40 NP 1 LABELS "regression" RUN_DIR ${CYLINDER_RE40_DIR}
              FIXTURES_REQUIRED cylinder_re40
              COMMAND ${Python3_EXECUTABLE} ${CYLINDER_CASE}/compare_cylinder.py --run . --re 40 --cells-per-d 10
                      --check-cd 1.68,1.72 --check-cl=-0.01,0.01 --check-lw 1.93,2.00)
set_tests_properties(rt_cylinder_re40 PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)

# buildings.force_file in unsteady runs (BuildingLoads.H): the cube with the wall law, four steps of 0.5 s
# (init.first_guess on the command line: a restart refuses it).
# The force file does not change the solution; a restart reproduces the uninterrupted file (a stray row
# past the checkpoint dropped), and one that finds no file starts it at the checkpoint's time.
set(FORCE_CUBE_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Building_Cube)
set(FORCE_CUBE_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/force_file_cube)
set(FORCE_CUBE_ARGS ${FORCE_CUBE_CASE}/inputs_cube_unsteady buildings.file=${FORCE_CUBE_CASE}/cube.txt
                    steady.stage=unsteady unsteady.dt=0.5 unsteady.max_inner=10)
add_test(NAME force_file_cube_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); [os.makedirs(os.path.join(sys.argv[1], d)) for d in ('plain', 'file', 'restart', 'missing', 'header')]"
                 ${FORCE_CUBE_DIR})
set_tests_properties(force_file_cube_clean PROPERTIES LABELS "regression" FIXTURES_SETUP force_cube_clean)
steer_add_test(NAME force_file_cube_plain NP 2 LABELS "regression" RUN_DIR ${FORCE_CUBE_DIR}/plain
              FIXTURES_REQUIRED force_cube_clean FIXTURES_SETUP force_cube_plain
              COMMAND $<TARGET_FILE:steer> ${FORCE_CUBE_ARGS} init.first_guess=profile unsteady.stop_time=2
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME force_file_cube_file NP 2 LABELS "regression" RUN_DIR ${FORCE_CUBE_DIR}/file
              FIXTURES_REQUIRED force_cube_clean FIXTURES_SETUP force_cube_file
              COMMAND $<TARGET_FILE:steer> ${FORCE_CUBE_ARGS} init.first_guess=profile unsteady.stop_time=2
                      buildings.force_file=force.csv ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME force_file_cube_bit_identical NP 1 LABELS "regression" RUN_DIR ${FORCE_CUBE_DIR}
              FIXTURES_REQUIRED "force_cube_plain;force_cube_file"
              COMMAND ${Python3_EXECUTABLE} ${FORCE_CUBE_CASE}/check_force_file.py same-plotfile plain/cube_plt00040
                      file/cube_plt00040)
steer_add_test(NAME force_file_cube_first NP 2 LABELS "regression" RUN_DIR ${FORCE_CUBE_DIR}/restart
              FIXTURES_REQUIRED force_cube_clean FIXTURES_SETUP force_cube_first
              COMMAND $<TARGET_FILE:steer> ${FORCE_CUBE_ARGS} init.first_guess=profile unsteady.stop_time=1 buildings.force_file=force.csv
                      ${STEER_TEST_AMREX_FLAGS})
# A row past the checkpoint, as a run stopped after its checkpoint leaves: the restart drops it.
add_test(NAME force_file_cube_stray_row
         COMMAND ${Python3_EXECUTABLE} -c "import sys; open(sys.argv[1], 'a').write('1.5,9,9,9\\n')"
                 ${FORCE_CUBE_DIR}/restart/force.csv)
set_tests_properties(force_file_cube_stray_row PROPERTIES LABELS "regression"
                     FIXTURES_REQUIRED force_cube_first FIXTURES_SETUP force_cube_stray)
steer_add_test(NAME force_file_cube_restart NP 2 LABELS "regression" RUN_DIR ${FORCE_CUBE_DIR}/restart
              FIXTURES_REQUIRED "force_cube_stray" FIXTURES_SETUP force_cube_restart
              COMMAND $<TARGET_FILE:steer> ${FORCE_CUBE_ARGS} unsteady.stop_time=2 buildings.force_file=force.csv
                      io.restart=chk00020 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME force_file_cube_restart_rows NP 1 LABELS "regression" RUN_DIR ${FORCE_CUBE_DIR}
              FIXTURES_REQUIRED "force_cube_restart;force_cube_file"
              COMMAND ${Python3_EXECUTABLE} ${FORCE_CUBE_CASE}/check_force_file.py same-file file/force.csv
                      restart/force.csv)
steer_add_test(NAME force_file_cube_restart_no_file NP 2 LABELS "regression" RUN_DIR ${FORCE_CUBE_DIR}/missing
              FIXTURES_REQUIRED force_cube_first FIXTURES_SETUP force_cube_missing
              COMMAND $<TARGET_FILE:steer> ${FORCE_CUBE_ARGS} unsteady.stop_time=2 buildings.force_file=force.csv
                      io.restart=../restart/chk00020 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME force_file_cube_restart_no_file_rows NP 1 LABELS "regression" RUN_DIR ${FORCE_CUBE_DIR}
              FIXTURES_REQUIRED "force_cube_missing;force_cube_file"
              COMMAND ${Python3_EXECUTABLE} ${FORCE_CUBE_CASE}/check_force_file.py tail-file file/force.csv
                      missing/force.csv 1)
# A force file of another kind where the restart expects its own: refused, not overwritten.
add_test(NAME force_file_cube_other_header
         COMMAND ${Python3_EXECUTABLE} -c "import sys; open(sys.argv[1], 'w').write('t,u,v\\n0,1,2\\n')"
                 ${FORCE_CUBE_DIR}/header/force.csv)
set_tests_properties(force_file_cube_other_header PROPERTIES LABELS "regression"
                     FIXTURES_REQUIRED force_cube_clean FIXTURES_SETUP force_cube_header)
steer_add_test(NAME abort_force_file_restart_header NP 2 LABELS "regression" RUN_DIR ${FORCE_CUBE_DIR}/header
              FIXTURES_REQUIRED "force_cube_header;force_cube_first"
              PREFIX ${EXPECT_ABORT} "buildings\\.force_file = force\\.csv: the restart's file has another header" --
              COMMAND $<TARGET_FILE:steer> ${FORCE_CUBE_ARGS} unsteady.stop_time=2 buildings.force_file=force.csv
                      io.restart=../restart/chk00020 ${STEER_TEST_AMREX_FLAGS})

# --- One block in a log-law wind (BuildingForcing.H) ---------------------------
set(BUILDING_CUBE_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Building_Cube)
set(BUILDING_CUBE_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/building_cube)
add_test(NAME building_cube_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDING_CUBE_DIR})
set_tests_properties(building_cube_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP building_cube_clean)
steer_add_test(NAME building_cube_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_DIR}
              FIXTURES_REQUIRED building_cube_clean FIXTURES_SETUP building_cube
              PREFIX ${EXPECT_ABORT} --success --timeout 900 "steer: steady after" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME building_cube_flow NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_DIR}
              FIXTURES_REQUIRED building_cube
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube.py --latest cube_plt --theta-solid 300
                      --k-windward 0.0079)
# The wall value of k no lower than the k the flow carries onto a wall (buildings.wall_k_bound = impinging): k in the
# windward side's wall cell rises; the roof's and the sides' pinned values stay within the default's tolerances.
set(BUILDING_CUBE_IMP_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/building_cube_wall_k_impinging)
add_test(NAME building_cube_wall_k_impinging_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDING_CUBE_IMP_DIR})
set_tests_properties(building_cube_wall_k_impinging_clean PROPERTIES LABELS "regression;smoke"
                     FIXTURES_SETUP building_cube_wall_k_impinging_clean)
steer_add_test(NAME building_cube_wall_k_impinging_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_IMP_DIR}
              FIXTURES_REQUIRED building_cube_wall_k_impinging_clean FIXTURES_SETUP building_cube_wall_k_impinging
              PREFIX ${EXPECT_ABORT} --success --timeout 900 "buildings\\.wall_k_bound = impinging" "steer: steady after" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      buildings.wall_k_bound=impinging ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME building_cube_wall_k_impinging_flow NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_IMP_DIR}
              FIXTURES_REQUIRED building_cube_wall_k_impinging
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube.py --latest cube_plt --roof 2.804 --side 1.499
                      --k-roof 0.412 --k-ground 0.0132 --k-windward 0.922)
# The form before the sides had the wall law (buildings.wall_form = roof_stress): its pinned values.
set(BUILDING_CUBE_ROOF_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/building_cube_roof_stress)
add_test(NAME building_cube_roof_stress_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDING_CUBE_ROOF_DIR})
set_tests_properties(building_cube_roof_stress_clean PROPERTIES LABELS "regression;smoke"
                     FIXTURES_SETUP building_cube_roof_stress_clean)
steer_add_test(NAME building_cube_roof_stress_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_ROOF_DIR}
              FIXTURES_REQUIRED building_cube_roof_stress_clean FIXTURES_SETUP building_cube_roof_stress
              PREFIX ${EXPECT_ABORT} --success --timeout 900 "steer: steady after" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      buildings.wall_form=roof_stress ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME building_cube_roof_stress_flow NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_ROOF_DIR}
              FIXTURES_REQUIRED building_cube_roof_stress
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube.py --latest cube_plt --roof 3.888 --side 1.505
                      --k-roof 8.589 --k-ground 0.0089 --k-solid 1e9)
# The form before k and the length scale saw the buildings (buildings.wall_tke = off): its pinned values.
set(BUILDING_CUBE_NOTKE_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/building_cube_wall_tke_off)
add_test(NAME building_cube_wall_tke_off_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDING_CUBE_NOTKE_DIR})
set_tests_properties(building_cube_wall_tke_off_clean PROPERTIES LABELS "regression;smoke"
                     FIXTURES_SETUP building_cube_wall_tke_off_clean)
steer_add_test(NAME building_cube_wall_tke_off_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_NOTKE_DIR}
              FIXTURES_REQUIRED building_cube_wall_tke_off_clean FIXTURES_SETUP building_cube_wall_tke_off
              PREFIX ${EXPECT_ABORT} --success --timeout 900 "steer: steady after" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      buildings.wall_tke=off ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME building_cube_wall_tke_off_flow NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_NOTKE_DIR}
              FIXTURES_REQUIRED building_cube_wall_tke_off
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube.py --latest cube_plt --roof 3.833 --side 2.387
                      --k-roof 8.618 --k-ground 0.0099 --k-solid 1e9)
# The ground's wall k as a source (bc.surface_wall_k = source): the buildings' rows are then added to the cells' equations.
set(BUILDING_CUBE_SOURCE_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/building_cube_wall_k_source)
add_test(NAME building_cube_wall_k_source_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDING_CUBE_SOURCE_DIR})
set_tests_properties(building_cube_wall_k_source_clean PROPERTIES LABELS "regression;smoke"
                     FIXTURES_SETUP building_cube_wall_k_source_clean)
steer_add_test(NAME building_cube_wall_k_source_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_SOURCE_DIR}
              FIXTURES_REQUIRED building_cube_wall_k_source_clean FIXTURES_SETUP building_cube_wall_k_source
              PREFIX ${EXPECT_ABORT} --success --timeout 900 "steer: steady after" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      bc.surface_wall_k=source ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME building_cube_wall_k_source_flow NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_SOURCE_DIR}
              FIXTURES_REQUIRED building_cube_wall_k_source
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube.py --latest cube_plt --roof 2.843 --side 1.599
                      --k-roof 0.911 --k-ground 0.3124)
# The fixed rows alone (buildings.wall_form = drag) with buildings.wall_tke not given: off, so the closure does not
# see the block.
set(BUILDING_CUBE_DRAG_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/building_cube_drag)
add_test(NAME building_cube_drag_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDING_CUBE_DRAG_DIR})
set_tests_properties(building_cube_drag_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP building_cube_drag_clean)
steer_add_test(NAME building_cube_drag_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_DRAG_DIR}
              FIXTURES_REQUIRED building_cube_drag_clean FIXTURES_SETUP building_cube_drag
              PREFIX ${EXPECT_ABORT} --success "buildings\\.wall_form = drag, buildings\\.wall_tke = off" "steer: steady after" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube_drag buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME building_cube_drag_flow NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_DRAG_DIR}
              FIXTURES_REQUIRED building_cube_drag
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube.py --latest cube_plt --roof 2.136 --side 1.524
                      --k-roof 7.283 --k-ground 0.0086 --k-solid 1e9)
# Walls 5 K warmer than the air, with gravity (buildings.theta_mode = fixed): the solid cells at 305 K, the heat
# the walls give equal to the heat carried downstream, and the deck's values.
set(BUILDING_CUBE_HEATED_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/building_cube_heated)
add_test(NAME building_cube_heated_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDING_CUBE_HEATED_DIR})
set_tests_properties(building_cube_heated_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP building_cube_heated_clean)
steer_add_test(NAME building_cube_heated_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_HEATED_DIR}
              FIXTURES_REQUIRED building_cube_heated_clean FIXTURES_SETUP building_cube_heated
              PREFIX ${EXPECT_ABORT} --success --log heated.log
                     "buildings\\.theta_mode = fixed \\(buildings\\.theta_surface 305 K\\)" "steer: steady after" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube_heated buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME building_cube_heated_heat NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_HEATED_DIR}
              FIXTURES_REQUIRED building_cube_heated
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube_heat.py --latest cube_plt --log heated.log
                      --theta-wall 305 --heat 585.5)
steer_add_test(NAME building_cube_heated_flow NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_HEATED_DIR}
              FIXTURES_REQUIRED building_cube_heated
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube.py --latest cube_plt --roof 2.870 --side 1.556
                      --k-roof 0.432 --k-ground 0.0089 --theta-solid 305)
# The heated block with its roof inside a layer (24.6 m: the roof's cells are 0.92 solid), so the wall cells'
# reference-cell term carries most of their exchange: converges, the air stays between the inflow's and the walls'
# temperature, and the heat balance closes.
set(BUILDING_CUBE_HEATED_ROOF_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/building_cube_heated_roof)
add_test(NAME building_cube_heated_roof_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDING_CUBE_HEATED_ROOF_DIR})
set_tests_properties(building_cube_heated_roof_clean PROPERTIES LABELS "regression;smoke"
                     FIXTURES_SETUP building_cube_heated_roof_clean)
steer_add_test(NAME building_cube_heated_roof_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_HEATED_ROOF_DIR}
              FIXTURES_REQUIRED building_cube_heated_roof_clean FIXTURES_SETUP building_cube_heated_roof
              PREFIX ${EXPECT_ABORT} --success --log heated.log "144 solid and 36 partial cells" "steer: steady after" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube_heated
                      buildings.file=${BUILDING_CUBE_CASE}/cube_24p6.txt ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME building_cube_heated_roof_heat NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_HEATED_ROOF_DIR}
              FIXTURES_REQUIRED building_cube_heated_roof
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube_heat.py --latest cube_plt --log heated.log
                      --theta-wall 305 --heat 842.7)
# theta's terms do not act where theta is data: the key, when given, is refused. (Frozen theta needs
# mesh.hierarchy_levels > 1 and buildings need 1, so the run stops on both; this pins the message.)
steer_add_test(NAME abort_buildings_theta_frozen NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.theta_mode = ambient has no effect with simplec\\.theta = frozen" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      simplec.theta=frozen buildings.theta_mode=ambient ${STEER_TEST_AMREX_FLAGS})
# theta as before its building terms (buildings.theta_mode = none): the deck's values, theta solved inside the block
# (not held at 300 K, as the deck's default holds it: building_cube_flow), and no line with the walls' heat.
set(BUILDING_CUBE_NOTHETA_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/building_cube_theta_none)
add_test(NAME building_cube_theta_none_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDING_CUBE_NOTHETA_DIR})
set_tests_properties(building_cube_theta_none_clean PROPERTIES LABELS "regression;smoke"
                     FIXTURES_SETUP building_cube_theta_none_clean)
steer_add_test(NAME building_cube_theta_none_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_NOTHETA_DIR}
              FIXTURES_REQUIRED building_cube_theta_none_clean FIXTURES_SETUP building_cube_theta_none
              PREFIX ${EXPECT_ABORT} --success "buildings\\.theta_mode = none" "steer: steady after" "!the walls take" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      buildings.theta_mode=none ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME building_cube_theta_none_flow NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_NOTHETA_DIR}
              FIXTURES_REQUIRED building_cube_theta_none
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube.py --latest cube_plt --theta-solid-free 300)
# Walls smoother than the ground (buildings.z0 = 0.01 m, bc.surface_z0 = 0.1 m): the closure's length beside a wall
# takes the wall's roughness, through the level's set-up (the turbulence plotfile's walldist).
set(BUILDING_CUBE_SMOOTH_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/building_cube_smooth_walls)
add_test(NAME building_cube_smooth_walls_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDING_CUBE_SMOOTH_DIR})
set_tests_properties(building_cube_smooth_walls_clean PROPERTIES LABELS "regression;smoke"
                     FIXTURES_SETUP building_cube_smooth_walls_clean)
steer_add_test(NAME building_cube_smooth_walls_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_SMOOTH_DIR}
              FIXTURES_REQUIRED building_cube_smooth_walls_clean FIXTURES_SETUP building_cube_smooth_walls
              PREFIX ${EXPECT_ABORT} --success "steer: steady after" "steer: wrote cube_turb" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube_smooth_walls
                      buildings.file=${BUILDING_CUBE_CASE}/cube.txt ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME building_cube_smooth_walls_length NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_SMOOTH_DIR}
              FIXTURES_REQUIRED building_cube_smooth_walls
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube_length.py --latest cube_turb --z0-ground 0.1
                      --z0-wall 0.01)
steer_add_test(NAME building_cube_smooth_walls_flow NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_CUBE_SMOOTH_DIR}
              FIXTURES_REQUIRED building_cube_smooth_walls
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_CUBE_CASE}/check_cube.py --latest cube_plt --roof 2.855 --side 1.452
                      --k-roof 0.145 --k-ground 0.0152)
# --- The cube of Snyder and Lawson (1994) against the measurements ---
# 20 mm cells, 5 mm layers to 0.3 m: the plain closure; the lee options of the terrain decks with their zone around
# the cube (buildings.limiter_zone, default 3), which gives the plain closure's answer; and the same without the
# zone (0, the form before it), whose cap lengthens the bubble. compare_snyder.py pins the rms difference, the hit
# rate and the reattachment length of each (2 %), and u 1.5 m behind the cube at z = 0.2 m (0.01 m/s): beyond the
# zone, where the cap acts again, so a zone that covered everything would fail. Minutes each on 4 ranks: not smoke
# tests.
set(SNYDER_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Snyder_Lawson_Cube)
foreach(variant plain lee lee_nozone)
    set(_dir ${CMAKE_CURRENT_BINARY_DIR}/run/snyder_cube_${variant})
    if(variant STREQUAL "plain")
        set(_deck inputs_snyder_cube)
        set(_extra "")
        set(_log "!fade out near buildings")
        set(_pins --pin rms_all=0.244 --pin q_all=0.882 --pin reattach=0.268 --probe 1.5,0,0.2=2.838)
    elseif(variant STREQUAL "lee")
        set(_deck inputs_snyder_cube_lee)
        set(_extra "")
        set(_log "turb\\.realizability and the upwind blend fade out near buildings")
        set(_pins --pin rms_all=0.244 --pin q_all=0.882 --pin reattach=0.269 --probe 1.5,0,0.2=2.802)
    else()
        set(_deck inputs_snyder_cube_lee)
        set(_extra buildings.limiter_zone=0)
        set(_log "!fade out near buildings")
        set(_pins --pin rms_all=0.317 --pin q_all=0.713 --pin reattach=0.378 --probe 1.5,0,0.2=2.728)
    endif()
    add_test(NAME snyder_cube_${variant}_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                     ${_dir})
    set_tests_properties(snyder_cube_${variant}_clean PROPERTIES LABELS "regression" FIXTURES_SETUP snyder_cube_${variant}_clean)
    steer_add_test(NAME snyder_cube_${variant}_run NP 4 LABELS "regression" RUN_DIR ${_dir}
                  FIXTURES_REQUIRED snyder_cube_${variant}_clean FIXTURES_SETUP snyder_cube_${variant}
                  PREFIX ${EXPECT_ABORT} --success --timeout 1800 "steer: steady after" "${_log}" --
                  COMMAND $<TARGET_FILE:steer> ${SNYDER_CASE}/${_deck} buildings.file=${SNYDER_CASE}/cube_snyder.txt
                          mesh.zlevels_file=${SNYDER_CASE}/zlevels_5mm.txt ${_extra} ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(snyder_cube_${variant}_run PROPERTIES TIMEOUT 1800)
    steer_add_test(NAME snyder_cube_${variant}_compare NP 1 LABELS "regression" RUN_DIR ${_dir}
                  FIXTURES_REQUIRED snyder_cube_${variant}
                  COMMAND ${Python3_EXECUTABLE} ${SNYDER_CASE}/compare_snyder.py --latest snyder_plt ${_pins})
endforeach()
# --- The staggered cube array of Castro et al. (2006) against its measurements ---
# The 25 % array as Munoz-Esparza et al. (2020) set it up for FastEddy: one periodic tile, pressure driven, 2 mm
# cells. The run does not meet the steady criteria in 3000 iterations (the k residual falls slowly), but its
# answer moves by less than 0.001 u_r between 3000 and 8000 iterations, so the run stops at 3000 and the test
# expects that message. compare_array.py pins the rms difference and hit rate of u, the rms difference of
# -<u'w'> and its peaks near the roof at P1 and P3 (2 %). About 12 minutes on 4 ranks: not a smoke test.
set(CASTRO_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Castro_Cube_Array)
set(_dir ${CMAKE_CURRENT_BINARY_DIR}/run/castro_cube_array)
add_test(NAME castro_cube_array_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${_dir})
set_tests_properties(castro_cube_array_clean PROPERTIES LABELS "regression" FIXTURES_SETUP castro_cube_array_clean)
steer_add_test(NAME castro_cube_array_run NP 4 LABELS "regression" RUN_DIR ${_dir}
              FIXTURES_REQUIRED castro_cube_array_clean FIXTURES_SETUP castro_cube_array
              PREFIX ${EXPECT_ABORT} --success --timeout 2400 "steer: not steady after 3000 iterations"
                     "steer: wrote turb03000" --
              COMMAND $<TARGET_FILE:steer> ${CASTRO_CASE}/inputs_cube_array buildings.file=${CASTRO_CASE}/array_tile.xyz
                      mesh.zlevels_file=${CASTRO_CASE}/zlevels_1mm.txt io.turb_plot_file=turb ${STEER_TEST_AMREX_FLAGS})
set_tests_properties(castro_cube_array_run PROPERTIES TIMEOUT 2400)
steer_add_test(NAME castro_cube_array_compare NP 1 LABELS "regression" RUN_DIR ${_dir}
              FIXTURES_REQUIRED castro_cube_array
              COMMAND ${Python3_EXECUTABLE} ${CASTRO_CASE}/compare_array.py --latest array_plt turb
                      ${CASTRO_CASE}/castro2006_fig3.csv --pin rms_u=0.042 --pin q_u=0.724 --pin rms_uw=1.707
                      --pin peak_uw_P1=10.45 --pin peak_uw_P3=5.97)
steer_add_test(NAME abort_buildings_limiter_zone NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.limiter_zone must be 0 \\(off\\) or in \\[0\\.5, 20\\] building heights" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.limiter_zone=0.2 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_limiter_zone_wall_tke NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.limiter_zone needs buildings\\.wall_tke = on" --
              COMMAND $<TARGET_FILE:steer> ${BUILDINGS_CASE}/inputs_buildings buildings.file=${BUILDINGS_CASE}/building_map.txt
                      buildings.wall_tke=off buildings.limiter_zone=3 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_limiter_zone_no_cap NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.limiter_zone has no effect without turb\\.realizability > 0" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      buildings.limiter_zone=2 ${STEER_TEST_AMREX_FLAGS})
# --- A courtyard: corner and edge cells of the wall law (buildings.wall_speed) ---
set(BUILDING_COURT_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Building_Courtyard)
foreach(form open_faces all_faces cell_mean)
    set(_keys buildings.wall_speed=${form})
    if(form STREQUAL "open_faces")
        set(_name building_courtyard)
        set(_pins --k-corner 0.0227 --k-top 0.633)
    elseif(form STREQUAL "cell_mean")
        # The wall value of k at the cell's root-mean-square speed (buildings.wall_k_speed), the stress as open_faces.
        set(_name building_courtyard_k_cell_mean)
        set(_pins --k-corner 0.0097 --k-top 0.454)
        set(_keys buildings.wall_speed=open_faces buildings.wall_k_speed=cell_mean)
    else()
        # The form before the speed skipped fixed faces: its pinned values.
        set(_name building_courtyard_all_faces)
        set(_pins --k-corner 0.0081 --k-top 0.432)
    endif()
    set(_dir ${CMAKE_CURRENT_BINARY_DIR}/run/${_name})
    add_test(NAME ${_name}_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                     ${_dir})
    set_tests_properties(${_name}_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP ${_name}_clean)
    steer_add_test(NAME ${_name}_run NP 2 LABELS "regression;smoke" RUN_DIR ${_dir}
                  FIXTURES_REQUIRED ${_name}_clean FIXTURES_SETUP ${_name}
                  PREFIX ${EXPECT_ABORT} --success --timeout 900 "steer: steady after" --
                  COMMAND $<TARGET_FILE:steer> ${BUILDING_COURT_CASE}/inputs_courtyard
                          buildings.file=${BUILDING_COURT_CASE}/courtyard.txt ${_keys}
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME ${_name}_flow NP 1 LABELS "regression;smoke" RUN_DIR ${_dir}
                  FIXTURES_REQUIRED ${_name}
                  COMMAND ${Python3_EXECUTABLE} ${BUILDING_COURT_CASE}/check_courtyard.py courtyard_plt ${_pins})
endforeach()
# --- The same block on a ridge: heights from the local ground ------------------
set(BUILDING_HILL_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Building_Hill)
set(BUILDING_HILL_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/building_hill)
add_test(NAME building_hill_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${BUILDING_HILL_DIR})
set_tests_properties(building_hill_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP building_hill_clean)
steer_add_test(NAME building_hill_run NP 2 LABELS "regression;smoke" RUN_DIR ${BUILDING_HILL_DIR}
              FIXTURES_REQUIRED building_hill_clean FIXTURES_SETUP building_hill
              PREFIX ${EXPECT_ABORT} --success --timeout 3600 "steer: steady after" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_HILL_CASE}/inputs_block_hill buildings.file=${BUILDING_HILL_CASE}/block.txt
                      ${STEER_TEST_AMREX_FLAGS})
# About 30 s in Release; the gcc Debug job needs several minutes more than the default 300 s.
set_tests_properties(building_hill_run PROPERTIES TIMEOUT 3600)
steer_add_test(NAME building_hill_flow NP 1 LABELS "regression;smoke" RUN_DIR ${BUILDING_HILL_DIR}
              FIXTURES_REQUIRED building_hill
              COMMAND ${Python3_EXECUTABLE} ${BUILDING_HILL_CASE}/check_block_hill.py block_hill_plt)
steer_add_test(NAME abort_buildings_newton NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.type = immersed_forcing is not supported with steady\\.stage = simplec_newton" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_abort_newton buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_lusgs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.type = immersed_forcing needs z-line sweeps" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_abort_lusgs buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_levels NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "buildings\\.type = immersed_forcing needs mesh\\.hierarchy_levels = 1" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      mesh.hierarchy_levels=2 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_buildings_mlmg NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "solver\\.poisson_backend = mlmg cannot solve with buildings" --
              COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                      solver.poisson_backend=mlmg ${STEER_TEST_AMREX_FLAGS})

# --- The immersed ground (ImmersedTerrain.H): plotfile, restart, refusals ----
set(IMMERSED_GROUND_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Immersed_Column)
set(IMMERSED_GROUND_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/immersed_ground)
add_test(NAME immersed_ground_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${IMMERSED_GROUND_DIR})
set_tests_properties(immersed_ground_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP immersed_ground_clean)
steer_add_test(NAME immersed_ground_run NP 2 LABELS "regression;smoke" RUN_DIR ${IMMERSED_GROUND_DIR}
              FIXTURES_REQUIRED immersed_ground_clean FIXTURES_SETUP immersed_ground
              PREFIX ${EXPECT_ABORT} --success "steer: immersed terrain \\(terrain\\.representation = immersed_forcing" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_GROUND_CASE}/inputs_immersed_ground terrain.flat_height=42.1875
                      ${STEER_TEST_AMREX_FLAGS})
# The same ground on another layout and three ranks: accepted.
steer_add_test(NAME immersed_ground_restart NP 3 LABELS "regression;smoke" RUN_DIR ${IMMERSED_GROUND_DIR}
              FIXTURES_REQUIRED immersed_ground
              PREFIX ${EXPECT_ABORT} --success "restarted from immersed_ground_chk00001 at step 1" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_GROUND_CASE}/inputs_immersed_restart terrain.flat_height=42.1875
                      ${STEER_TEST_AMREX_FLAGS})
# A changed ground, and the other representation, are refused.
steer_add_test(NAME abort_immersed_restart_changed NP 1 LABELS "regression;smoke" RUN_DIR ${IMMERSED_GROUND_DIR}
              FIXTURES_REQUIRED immersed_ground
              PREFIX ${EXPECT_ABORT} "io\\.restart = immersed_ground_chk00001: the immersed ground.s inputs .* differ" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_GROUND_CASE}/inputs_immersed_restart terrain.flat_height=43.
                      io.write_plotfile=0 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_immersed_restart_body_fitted NP 1 LABELS "regression;smoke" RUN_DIR ${IMMERSED_GROUND_DIR}
              FIXTURES_REQUIRED immersed_ground
              PREFIX ${EXPECT_ABORT} "io\\.restart = immersed_ground_chk00001: the checkpoint's ground is immersed" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_GROUND_CASE}/inputs_restart_body_fitted ${STEER_TEST_AMREX_FLAGS})
# The hybrid mesh (terrain.representation = hybrid) on the 2-D ridge, without terrain.flat_height and
# terrain.hybrid_half_width: the run logs both defaults and writes a checkpoint; a restart on another
# layout and three ranks with the defaults again is accepted (the restart hash takes their values);
# a width of 100 m gives the same node count (2) but is refused by the restart hash.
set(HYBRID_GROUND_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/hybrid_ground)
add_test(NAME hybrid_ground_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${HYBRID_GROUND_DIR})
set_tests_properties(hybrid_ground_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP hybrid_ground_clean)
steer_add_test(NAME hybrid_ground_run NP 2 LABELS "regression;smoke" RUN_DIR ${HYBRID_GROUND_DIR}
              FIXTURES_REQUIRED hybrid_ground_clean FIXTURES_SETUP hybrid_ground
              PREFIX ${EXPECT_ABORT} --success "steer: terrain\\.hybrid_half_width = 80 m \\(default: 2 cells\\)" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_RIDGE_CASE}/inputs_hybrid_ground ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME hybrid_ground_restart NP 3 LABELS "regression;smoke" RUN_DIR ${HYBRID_GROUND_DIR}
              FIXTURES_REQUIRED hybrid_ground
              PREFIX ${EXPECT_ABORT} --success "restarted from hybrid_ground_chk00002 at step 2" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_RIDGE_CASE}/inputs_hybrid_restart ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_hybrid_restart_width NP 1 LABELS "regression;smoke" RUN_DIR ${HYBRID_GROUND_DIR}
              FIXTURES_REQUIRED hybrid_ground
              PREFIX ${EXPECT_ABORT} "io\\.restart = hybrid_ground_chk00002: the immersed ground.s inputs .* differ" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_RIDGE_CASE}/inputs_hybrid_restart terrain.hybrid_half_width=100
                      io.write_plotfile=0 ${STEER_TEST_AMREX_FLAGS})
# terrain.representation = immersed_forcing over a ridge: a fresh start prints the warning that recommends
# hybrid; a restart from its checkpoint keeps the checkpoint's representation and does not print it.
set(IMMERSED_ADVICE_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/immersed_advice)
add_test(NAME immersed_advice_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${IMMERSED_ADVICE_DIR})
set_tests_properties(immersed_advice_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP immersed_advice_clean)
steer_add_test(NAME immersed_advice_run NP 2 LABELS "regression;smoke" RUN_DIR ${IMMERSED_ADVICE_DIR}
              FIXTURES_REQUIRED immersed_advice_clean FIXTURES_SETUP immersed_advice
              PREFIX ${EXPECT_ABORT} --success
                     "steer: warning: terrain\\.representation = immersed_forcing over terrain\\.type = agnesi.*hybrid is recommended"
                     "steer: wrote immersed_advice_chk00002" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_RIDGE_CASE}/inputs_immersed_advice ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME immersed_advice_restart NP 3 LABELS "regression;smoke" RUN_DIR ${IMMERSED_ADVICE_DIR}
              FIXTURES_REQUIRED immersed_advice
              PREFIX ${EXPECT_ABORT} --success "restarted from immersed_advice_chk00002 at step 2"
                     "!steer: warning: terrain\\.representation" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_RIDGE_CASE}/inputs_immersed_advice_restart ${STEER_TEST_AMREX_FLAGS})
# A roughness map (bc.surface_z0_file) under an immersed ground and under a hybrid mesh's ground
# (Canonical_RANS/Immersed_Roughness_Step): two iterations write a checkpoint whose record of the ground
# holds the map file's SHA-256 and the interpolation's settings. A restart on another layout and three
# ranks with the same map is accepted; another map file, a uniform bc.surface_z0 and another
# terrain.idw_neighbors are refused.
set(ROUGHNESS_STEP_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Immersed_Roughness_Step)
foreach(_rep IN ITEMS "immersed|immersed_forcing|39.0625" "hybrid|hybrid|7.8125")
    string(REPLACE "|" ";" _parts "${_rep}")
    list(GET _parts 0 _tag)
    list(GET _parts 1 _representation)
    list(GET _parts 2 _height)
    set(_dir ${CMAKE_CURRENT_BINARY_DIR}/run/${_tag}_z0_map)
    set(_ground terrain.representation=${_representation} terrain.flat_height=${_height})
    set(_map bc.surface_z0_file=${ROUGHNESS_STEP_CASE}/z0_step.xyz terrain.idw_neighbors=1)
    add_test(NAME ${_tag}_z0_map_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                     ${_dir})
    set_tests_properties(${_tag}_z0_map_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP ${_tag}_z0_map_clean)
    steer_add_test(NAME ${_tag}_z0_map_run NP 2 LABELS "regression;smoke" RUN_DIR ${_dir}
                  FIXTURES_REQUIRED ${_tag}_z0_map_clean FIXTURES_SETUP ${_tag}_z0_map
                  PREFIX ${EXPECT_ABORT} --success "each column's z0 from bc\\.surface_z0_file" --
                  COMMAND $<TARGET_FILE:steer> ${ROUGHNESS_STEP_CASE}/inputs_map_checkpoint ${_ground} ${_map}
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME ${_tag}_z0_map_restart NP 3 LABELS "regression;smoke" RUN_DIR ${_dir}
                  FIXTURES_REQUIRED ${_tag}_z0_map
                  PREFIX ${EXPECT_ABORT} --success "restarted from step_map_chk00002 at step 2" --
                  COMMAND $<TARGET_FILE:steer> ${ROUGHNESS_STEP_CASE}/inputs_map_restart ${_ground} ${_map}
                          ${STEER_TEST_AMREX_FLAGS})
    set(_changed
        "other_map|bc.surface_z0_file=${ROUGHNESS_STEP_CASE}/z0_step_other.xyz|terrain.idw_neighbors=1"
        "uniform|bc.surface_z0=0.03"
        "neighbors|bc.surface_z0_file=${ROUGHNESS_STEP_CASE}/z0_step.xyz|terrain.idw_neighbors=2")
    foreach(_change IN LISTS _changed)
        string(REPLACE "|" ";" _keys "${_change}")
        list(POP_FRONT _keys _name)
        steer_add_test(NAME abort_${_tag}_z0_map_restart_${_name} NP 1 LABELS "regression;smoke" RUN_DIR ${_dir}
                      FIXTURES_REQUIRED ${_tag}_z0_map
                      PREFIX ${EXPECT_ABORT} "io\\.restart = step_map_chk00002: the immersed ground.s inputs .* differ" --
                      COMMAND $<TARGET_FILE:steer> ${ROUGHNESS_STEP_CASE}/inputs_map_restart ${_ground} ${_keys}
                              io.write_plotfile=0 ${STEER_TEST_AMREX_FLAGS})
    endforeach()
    # A map that cannot be read stops the run before it starts (two ranks: each one stops).
    steer_add_test(NAME abort_${_tag}_z0_map_missing NP 2 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "bc\\.surface_z0_file = no_such_map\\.xyz:? cannot be read" --
                  COMMAND $<TARGET_FILE:steer> ${ROUGHNESS_STEP_CASE}/inputs_map_checkpoint ${_ground}
                          bc.surface_z0_file=no_such_map.xyz terrain.idw_neighbors=1 io.write_plotfile=0
                          ${STEER_TEST_AMREX_FLAGS})
endforeach()
# The ground inside the mesh's first layer, a combination the ground does not support (with no stage
# too), and a surface key with no effect are refused.
steer_add_test(NAME abort_immersed_first_layer NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "terrain\\.flat_height must lie between the top of the mesh's first layer" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_GROUND_CASE}/inputs_immersed_ground terrain.flat_height=7.8125
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_immersed_buildings NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "terrain\\.representation = immersed_forcing cannot be combined with buildings\\.type" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_GROUND_CASE}/inputs_immersed_ground terrain.flat_height=42.1875
                      buildings.type=immersed_forcing buildings.file=${BUILDING_CUBE_CASE}/cube.txt ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_immersed_canopy_heat NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "terrain\\.representation = immersed_forcing cannot be combined with canopy\\.heat = fixed" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_GROUND_CASE}/inputs_immersed_ground terrain.flat_height=42.1875
                      canopy.type=patches canopy.file=${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Canopy_Drag/canopy_patches.txt
                      canopy.heat=fixed canopy.leaf_theta=300. ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_immersed_surface_zref NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.surface_zref has no effect with terrain\\.representation = immersed_forcing" --
              COMMAND $<TARGET_FILE:steer> ${IMMERSED_GROUND_CASE}/inputs_immersed_column terrain.flat_height=42.1875
                      bc.surface_zref=20. ${STEER_TEST_AMREX_FLAGS})

# --- The canopy's drag field (Canopy.H): plotfile, restart, refusals ---------
set(CANOPY_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/canopy)
add_test(NAME canopy_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${CANOPY_DIR})
set_tests_properties(canopy_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP canopy_clean)
steer_add_test(NAME canopy_run NP 2 LABELS "regression;smoke" RUN_DIR ${CANOPY_DIR}
              FIXTURES_REQUIRED canopy_clean FIXTURES_SETUP canopy
              COMMAND $<TARGET_FILE:steer> ${CANOPY_CASE}/inputs_canopy canopy.file=${CANOPY_CASE}/canopy_patches.txt
                      ${STEER_TEST_AMREX_FLAGS})
# Every column's integral of canopy_drag is cd LAI of the patches over it.
steer_add_test(NAME canopy_column_integrals NP 1 LABELS "regression;smoke" RUN_DIR ${CANOPY_DIR}
              FIXTURES_REQUIRED canopy
              COMMAND ${Python3_EXECUTABLE} ${CANOPY_CASE}/check_canopy.py canopy_plt00000
                      ${CANOPY_CASE}/canopy_patches.txt)
# The check is not vacuous: against the patch file with one LAI changed it fails.
steer_add_test(NAME canopy_check_detects_change NP 1 LABELS "regression;smoke" RUN_DIR ${CANOPY_DIR}
              FIXTURES_REQUIRED canopy
              COMMAND ${Python3_EXECUTABLE} ${CANOPY_CASE}/check_canopy.py canopy_plt00000
                      ${CANOPY_CASE}/canopy_patches_changed.txt)
set_tests_properties(canopy_check_detects_change PROPERTIES WILL_FAIL TRUE)
steer_add_test(NAME canopy_restart NP 3 LABELS "regression;smoke" RUN_DIR ${CANOPY_DIR}
              FIXTURES_REQUIRED canopy FIXTURES_SETUP canopy_restart
              PREFIX ${EXPECT_ABORT} --success "restarted from canopy_chk00000 at step 0" --
              COMMAND $<TARGET_FILE:steer> ${CANOPY_CASE}/inputs_restart canopy.file=${CANOPY_CASE}/canopy_patches.txt
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME canopy_restart_matches NP 1 LABELS "regression;smoke" RUN_DIR ${CANOPY_DIR}
              FIXTURES_REQUIRED canopy_restart
              COMMAND ${FCOMPARE} --allow_diff_grids canopy_plt00000 canopy_restart_plt00000)
steer_add_test(NAME abort_canopy_restart_changed NP 1 LABELS "regression;smoke" RUN_DIR ${CANOPY_DIR}
              FIXTURES_REQUIRED canopy
              PREFIX ${EXPECT_ABORT} "io\\.restart = canopy_chk00000: the canopy inputs differ from the checkpoint's" --
              COMMAND $<TARGET_FILE:steer> ${CANOPY_CASE}/inputs_restart canopy.file=${CANOPY_CASE}/canopy_patches_changed.txt
                      io.write_plotfile=0 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_canopy_restart_none NP 1 LABELS "regression;smoke" RUN_DIR ${CANOPY_DIR}
              FIXTURES_REQUIRED canopy
              PREFIX ${EXPECT_ABORT} "the checkpoint was written with a canopy; give the run's canopy\\.\\* inputs" --
              COMMAND $<TARGET_FILE:steer> ${CANOPY_CASE}/inputs_abort_restart_no_canopy ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_canopy_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "canopy\\.file has no effect with canopy\\.type = map"
                     "canopy\\.height_file = no_such_canopy_height\\.xyz: cannot be read"
                     "canopy\\.lai_file is required with canopy\\.type = map"
                     "canopy\\.type = map needs canopy\\.cd or canopy\\.cd_file"
                     "canopy\\.laimax has no effect with canopy\\.profile = uniform"
                     "canopy\\.drag_diagonal must be derivative, picard or none \\(got explicit\\)"
                     "canopy\\.beta_p must be in \\[0, 1\\]"
                     "canopy\\.leaf_area.*not an input of namespace 'canopy'" --
              COMMAND $<TARGET_FILE:steer> ${CANOPY_CASE}/inputs_abort_canopy ${STEER_TEST_AMREX_FLAGS})
# The leaf heat's inputs (CanopyHeat.H): a missing leaf temperature, a bad canopy.heat_frozen and
# canopy.heat_frozen without simplec.theta = frozen.
steer_add_test(NAME abort_canopy_heat_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "canopy\\.heat = fixed needs canopy\\.leaf_theta"
                     "canopy\\.heat_frozen must be skip or blend \\(got relax\\)" --
              COMMAND $<TARGET_FILE:steer> ${CANOPY_CASE}/inputs_canopy canopy.file=${CANOPY_CASE}/canopy_patches.txt
                      canopy.heat=fixed canopy.heat_frozen=relax ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_canopy_heat_celsius NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "canopy\\.leaf_theta must be in \\[150, 400\\] K, a potential temperature in kelvin \\(got 25" --
              COMMAND $<TARGET_FILE:steer> ${CANOPY_CASE}/inputs_canopy canopy.file=${CANOPY_CASE}/canopy_patches.txt
                      canopy.heat=fixed canopy.leaf_theta=25 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_canopy_heat_frozen_unused NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "canopy\\.heat_frozen has no effect without simplec\\.theta = frozen" --
              COMMAND $<TARGET_FILE:steer> ${ESCARPMENT_CASE}/inputs_forested_escarpment init.first_guess=profile
                      canopy.heat=fixed canopy.leaf_theta=302 canopy.heat_frozen=blend ${STEER_TEST_AMREX_FLAGS})
# A nest with frozen theta and the leaves' blend: the nest would blend the outer domain's blended theta again.
steer_add_test(NAME abort_nests_canopy_heat_blend NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "nest\\.names is not supported with simplec\\.theta = frozen and canopy\\.heat_frozen = blend" --
              COMMAND $<TARGET_FILE:steer> ${ESCARPMENT_CASE}/inputs_frozen_theta simplec.theta=frozen
                      init.first_guess=profile canopy.heat=fixed canopy.leaf_theta=302 canopy.heat_frozen=blend
                      nest.names=a "nest.a.lo=2000 0" "nest.a.hi=3000 200" ${STEER_TEST_AMREX_FLAGS})

# --- The named set-ups abl.drive and abl.theta (AblSetup.H) --------------------
# A name adds no physics: the named run equals the deck with the keys written
# out, at zero tolerance.
set(ABL_SETUP_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/abl_setup)
steer_add_test(NAME rt_abl_explicit NP 2 LABELS "regression;smoke" RUN_DIR ${ABL_SETUP_DIR}/explicit
              FIXTURES_SETUP abl_explicit
              COMMAND $<TARGET_FILE:steer> ${ABL_SETUP_CASE}/inputs_abl_column
                      forcing.coriolis=1 forcing.geostrophic=1 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_abl_named NP 2 LABELS "regression;smoke" RUN_DIR ${ABL_SETUP_DIR}/named
              FIXTURES_SETUP abl_named
              PREFIX ${EXPECT_ABORT} --success
                     "set-up: abl\\.drive = geostrophic_column, abl\\.theta = neutral" --
              COMMAND $<TARGET_FILE:steer> ${ABL_SETUP_CASE}/inputs_abl_column
                      abl.drive=geostrophic_column abl.theta=neutral ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_abl_named_matches NP 1 LABELS "regression;smoke" RUN_DIR ${ABL_SETUP_DIR}
              FIXTURES_REQUIRED "abl_explicit;abl_named"
              COMMAND ${FCOMPARE} explicit/abl_column_plt00020 named/abl_column_plt00020)
steer_add_test(NAME abort_abl_names NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "abl\\.drive = ekman: must be inflow_only"
                     "abl\\.theta = warm: must be neutral" --
              COMMAND $<TARGET_FILE:steer> ${ABL_SETUP_CASE}/inputs_abl_column forcing.coriolis=1 forcing.geostrophic=1
                      abl.drive=ekman abl.theta=warm ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_abl_contradiction NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "abl\\.drive = pressure_driven refuses forcing\\.coriolis = 1"
                     "abl\\.drive = pressure_driven needs a non-zero horizontal forcing\\.pressure_gradient" --
              COMMAND $<TARGET_FILE:steer> ${ABL_SETUP_CASE}/inputs_abl_column
                      abl.drive=pressure_driven forcing.coriolis=1 forcing.geostrophic=1 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_abl_deck_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "abl\\.drive = geostrophic_column refuses forcing\\.coriolis = 0"
                     "!has no effect" --
              COMMAND $<TARGET_FILE:steer> ${ABL_SETUP_CASE}/inputs_abl_column
                      abl.drive=geostrophic_column forcing.coriolis=0 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_abl_no_inflow NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "abl\\.drive = inflow_only needs an inflow face"
                     "abl\\.drive = inflow_only refuses a non-zero forcing\\.pressure_gradient" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column abl.drive=inflow_only ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_abl_couette_stratified NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "abl\\.drive = couette needs abl\\.theta = neutral" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column abl.drive=couette abl.theta=capped
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_abl_capped_no_sink NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "abl\\.theta = capped needs a Rayleigh layer on w and theta" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column abl.theta=capped bc.zhi_theta_grad=0.003
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_abl_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "abl\\.drive has no effect without steady\\.stage = simplec" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_abort_no_stage abl.drive=inflow_only
                      ${STEER_TEST_AMREX_FLAGS})

# --- Decks that must abort, with the input named ------------------------------
steer_add_test(NAME abort_unknown_key NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "mesh\\.max_grid_sise.*not an input of namespace 'mesh'"
                     "turb\\.Cmu0 has no effect without steady\\.stage = simplec"
                     "mehs\\.n_cell.*unknown namespace 'mehs'"
                     "steady\\.residual_tol has no effect without steady\\.stage = simplec"
                     "solver\\.poisson_reltol.*not an input of namespace 'solver'" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_abort_unknown_key
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_range NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "mesh\\.n_cell must be three integers >= 1"
                     "mesh\\.is_periodic: z cannot be periodic"
                     "mesh\\.prob_lo and mesh\\.prob_hi must be finite" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_abort_range
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "forcing\\.gravity has no effect without steady\\.stage = simplec"
                     "convection\\.limiter has no effect without steady\\.stage = simplec"
                     "simplec\\.alpha_p has no effect without steady\\.stage = simplec"
                     "turb\\.Cmu0 has no effect without steady\\.stage = simplec"
                     "steady\\.cfl0 has no effect without steady\\.stage = simplec"
                     "io\\.turb_plot_file has no effect without steady\\.stage = simplec" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_abort_no_stage
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_stage_no_guess NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "steady\\.stage = simplec needs a first guess" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_abort_stage_no_guess
                      ${STEER_TEST_AMREX_FLAGS})
# Grid sequencing (Sequencing.H): the range checks, a key without
# steady.sequencing = 1, a value other than 0 or 1 (or cfl0 or previous), and
# the keys without the stage.
steer_add_test(NAME abort_sequencing_range NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "steady\\.sequencing_drop_orders = 9\\.000e\\+00: must be > 0 and <= steady\\.residual_drop_orders = 8\\.000e\\+00"
                     "steady\\.sequencing_monitor_tol = 1\\.000e\\+00: must be 0 \\(off\\) or > 0 and < 1"
                     "steady\\.sequencing = 1 needs mesh\\.hierarchy_levels >= 2 \\(it is 1\\)"
                     "steady\\.sequencing_cfl_start = previous needs steady\\.sequencing_hold = 0" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral steady.sequencing=1
                      steady.sequencing_drop_orders=9 steady.sequencing_monitor_tol=1 steady.sequencing_hold=1
                      steady.sequencing_cfl_start=previous ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_sequencing_coarsest NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "steady\\.sequencing = 1 needs at least 2 cells in x and in y on the coarsest level: mesh\\.n_cell x and y / mesh\\.hierarchy_ratio\\^\\(mesh\\.hierarchy_levels - 1\\) = 4 1" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral steady.sequencing=1
                      mesh.hierarchy_levels=5 "mesh.n_cell=64 16 16" ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_sequencing_unused NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "steady\\.sequencing_drop_orders has no effect unless steady\\.sequencing = 1"
                     "steady\\.sequencing_hold has no effect unless steady\\.sequencing = 1"
                     "steady\\.sequencing_cfl_start has no effect unless steady\\.sequencing = 1" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      steady.sequencing_drop_orders=1 steady.sequencing_hold=0 steady.sequencing_cfl_start=cfl0
                      ${STEER_TEST_AMREX_FLAGS})
# bc.inflow_tke_length takes closure or unbounded only.
steer_add_test(NAME abort_inflow_tke_length_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.inflow_tke_length = capped: must be closure or unbounded" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      bc.inflow_tke_length=capped ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_sequencing_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.sequencing = 2: must be 0 or 1" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      steady.sequencing=2 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_sequencing_hold_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.sequencing_hold = 2: must be 0 or 1" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      steady.sequencing=1 mesh.hierarchy_levels=2 steady.sequencing_hold=2 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_sequencing_cfl_start_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.sequencing_cfl_start = last: must be cfl0 or previous" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      steady.sequencing=1 mesh.hierarchy_levels=2 steady.sequencing_cfl_start=last ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_sequencing_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.sequencing has no effect without steady\\.stage = simplec" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_abort_no_stage steady.sequencing=1
                      ${STEER_TEST_AMREX_FLAGS})
# steady.newton_preconditioner: a bad value aborts naming the
# key; a good one aborts without the Newton stage (steady.stage = simplec).
steer_add_test(NAME abort_newton_preconditioner_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.newton_preconditioner = hypre: must be identity or simplec" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      steady.newton_preconditioner=hypre ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_newton_preconditioner_no_newton NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.newton_preconditioner has no effect without steady\\.stage = simplec_newton" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      steady.newton_preconditioner=identity ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_newton_preconditioner_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.newton_preconditioner has no effect without steady\\.stage = simplec" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_abort_no_stage steady.newton_preconditioner=simplec
                      ${STEER_TEST_AMREX_FLAGS})
# turb.frozen_switch: a bad value aborts naming the key; a good
# one aborts without the Newton stage. turb.ri_gate out of range aborts naming
# the key.
steer_add_test(NAME abort_frozen_switch_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.frozen_switch must be 0 or 1" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      turb.frozen_switch=2 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_frozen_switch_no_newton NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.frozen_switch has no effect without steady\\.stage = simplec_newton" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      turb.frozen_switch=1 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_ri_gate_range NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.ri_gate = 2\\.0+: must be 0 \\(off\\) or finite, >= 1e-6 and <= 1" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      turb.ri_gate=2 ${STEER_TEST_AMREX_FLAGS})
# turb.realizability_low (CapRamp.H): refused without the cap, and where the ramp changes the steady state of flat ground.
steer_add_test(NAME abort_realizability_low_needs_cap NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.realizability_low has no effect without turb\\.realizability > 0" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      turb.realizability_low=0.25 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_realizability_ramp_two_states NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "change the steady state of neutral flat ground" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      turb.realizability=0.309 turb.realizability_low=0.25 turb.realizability_ramp_start=1.05
                      turb.realizability_ramp_end=1.5 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_long_tail_length_range NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.long_tail_length = -1\\.0+: must be 0 \\(off\\) or finite and > 0 \\(m\\)" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      turb.long_tail_length=-1 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_long_tail_ri_onset_range NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.long_tail_ri_onset = 1\\.50*: must be 0 \\(no ramp\\) or in \\[1e-6, 1\\]" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      turb.long_tail_length=30 turb.long_tail_ri_onset=1.5 ${STEER_TEST_AMREX_FLAGS})
# turb.convective (ConvectiveLength.H): a bad value, a mode without its map and the fraction's range abort naming
# the key.
steer_add_test(NAME abort_convective_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.convective = on: must be none, zi_fraction or zi_balance" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      turb.convective=on ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_convective_needs_map NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.convective = zi_balance needs turb\\.convective_zi_file" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      turb.convective=zi_balance ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_convective_fraction_range NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.convective_fraction = 1\\.50*: must be finite, > 0 and <= 1" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      turb.convective=zi_fraction turb.convective_zi_file=zi.xyq turb.convective_fraction=1.5
                      ${STEER_TEST_AMREX_FLAGS})
# turb.convective in a run (Infrastructure/Convective_Length): the level's fields from the map and the flux (the log
# pins (g/theta_0) q (1 - 1.2 z_1/zi) and 0.18 zi), the closure's use of them (the run differs from the run without
# the option), and what the option needs, each with its full message.
set(CVL_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Convective_Length)
set(CVL_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/convective_length)
set(CVL_HEAT bc.surface_stability=heat_flux bc.surface_heat_flux=0.1)
add_test(NAME convective_length_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                 ${CVL_DIR})
set_tests_properties(convective_length_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP cvl_clean)
steer_add_test(NAME convective_length_none NP 2 LABELS "regression;smoke" RUN_DIR ${CVL_DIR}
              FIXTURES_REQUIRED cvl_clean FIXTURES_SETUP cvl_none
              COMMAND $<TARGET_FILE:steer> ${CVL_CASE}/inputs_convective_length ${CVL_HEAT} simplec.theta=frozen
                      io.plot_file=none_plt io.chk_file=none_chk ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME convective_length_balance NP 2 LABELS "regression;smoke" RUN_DIR ${CVL_DIR}
              FIXTURES_REQUIRED cvl_clean FIXTURES_SETUP cvl_balance
              PREFIX ${EXPECT_ABORT} --success
                     "steer: turb\\.convective: length cap 30 to .* m; added production of k up to 0\\.00313[0-9]* m2/s3; zi 250 to 355 m" --
              COMMAND $<TARGET_FILE:steer> ${CVL_CASE}/inputs_convective_length ${CVL_HEAT} simplec.theta=frozen
                      turb.convective_zi_file=${CVL_CASE}/zi.xyq io.plot_file=balance_plt io.chk_file=balance_chk
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME convective_length_fraction NP 3 LABELS "regression;smoke" RUN_DIR ${CVL_DIR}
              FIXTURES_REQUIRED cvl_clean
              PREFIX ${EXPECT_ABORT} --success "steer: turb\\.convective: length cap 45 to 63\\.9 m; zi 250 to 355 m" --
              COMMAND $<TARGET_FILE:steer> ${CVL_CASE}/inputs_convective_length ${CVL_HEAT} simplec.theta=frozen
                      turb.convective=zi_fraction turb.convective_zi_file=${CVL_CASE}/zi.xyq io.plot_file=fraction_plt
                      io.chk_file=fraction_chk ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME convective_length_changes_the_run NP 1 LABELS "regression;smoke" RUN_DIR ${CVL_DIR}
              FIXTURES_REQUIRED "cvl_none;cvl_balance"
              COMMAND ${FCOMPARE} none_plt00025 balance_plt00025)
set_tests_properties(convective_length_changes_the_run PROPERTIES WILL_FAIL TRUE)
steer_add_test(NAME abort_convective_needs_heat_flux NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "turb\\.convective = zi_balance needs bc\\.zlo = surface_layer with bc\\.surface_stability = heat_flux" --
              COMMAND $<TARGET_FILE:steer> ${CVL_CASE}/inputs_convective_length simplec.theta=frozen
                      turb.convective_zi_file=${CVL_CASE}/zi.xyq ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_convective_needs_frozen_theta NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.convective = zi_fraction needs simplec\\.theta = frozen" --
              COMMAND $<TARGET_FILE:steer> ${CVL_CASE}/inputs_convective_length ${CVL_HEAT} turb.convective=zi_fraction
                      turb.convective_zi_file=${CVL_CASE}/zi.xyq ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_convective_needs_gravity NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "turb\\.convective = zi_balance needs forcing\\.gravity > 0" --
              COMMAND $<TARGET_FILE:steer> ${CVL_CASE}/inputs_convective_length ${CVL_HEAT} simplec.theta=frozen
                      forcing.gravity=0 turb.convective_zi_file=${CVL_CASE}/zi.xyq ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_theta_ref_height_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.theta_ref_height = terrain: must be absolute or above_ground" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      bc.theta_ref_height=terrain ${STEER_TEST_AMREX_FLAGS})
# simplec.theta: a bad value aborts naming the key; frozen aborts with the
# Newton stage, with a restart and without grid sequencing or a parent run.
# Frozen with a stratified column first guess and with nests runs in
# rt_nests_flat_abl_*; in a patch of a parent run, in rt_nest_faces_frozen.
steer_add_test(NAME abort_simplec_theta_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "simplec\\.theta = fixed: must be solve, frozen or frozen_buoyant" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      simplec.theta=fixed ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_simplec_theta_newton NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "simplec\\.theta = frozen is not supported with steady\\.stage = simplec_newton" --
              COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_newton simplec.theta=frozen
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_simplec_theta_restart NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "simplec\\.theta = frozen is not supported with io\\.restart" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_sequencing_restart simplec.theta=frozen
                      io.restart=seq_chk00003 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_simplec_theta_no_sequencing NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "simplec\\.theta = frozen needs grid sequencing" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral simplec.theta=frozen
                      ${STEER_TEST_AMREX_FLAGS})
# The Newton stage's keys and the switch rules have no effect
# with steady.stage = simplec (one stage), so they abort there.
steer_add_test(NAME abort_newton_keys_no_newton_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.newton_gmres_restart has no effect without steady\\.stage = simplec_newton"
                     "steady\\.switch_residual has no effect without steady\\.stage = simplec_newton" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      steady.newton_gmres_restart=50 steady.switch_residual=1e-3 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_newton_keys_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.newton_gmres_restart has no effect without steady\\.stage = simplec_newton" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_abort_no_stage steady.newton_gmres_restart=50
                      ${STEER_TEST_AMREX_FLAGS})
# The truly neutral 2-D hill (32 x 1 x 16, no Coriolis, van
# Albada) with steady.stage = simplec_newton switches to Newton once (at
# r <= 1e-3, iteration 1812), finishes in the Newton stage without a fallback
# and ends steady within 1800-2199 iterations (1868 measured on 1, 2 and 4
# ranks; SIMPLEC alone takes 2906). About 10 s on two ranks.
set(HILL2D_NEWTON_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_steady_hill2d_newton)
steer_add_test(NAME rt_steady_hill2d_newton NP 2 LABELS "regression;smoke" RUN_DIR ${HILL2D_NEWTON_DIR}
              PREFIX ${EXPECT_ABORT} --success
                     "switching from stage simplec to newton: relative residual"
                     "steer: steady after (1[89][0-9][0-9]|2[01][0-9][0-9]) iterations"
                     "(?m)^ +[0-9]+ +\\S+  newton "
                     "!switching from stage newton to simplec" --
              COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_newton ${STEER_TEST_AMREX_FLAGS})
# The LU-SGS overlap against the coarse levels' boxes: overlap 3 fits level 0's
# 16-wide boxes but not level 3's, 2 wide.
steer_add_test(NAME abort_sequencing_overlap NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "\\(on grid hierarchy level 3, steady\\.sequencing = 1\\)" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_abort_sequencing_overlap
                      ${STEER_TEST_AMREX_FLAGS})
# A restart with steady.sequencing = 1 continues level 0 and says so: three
# sequenced iterations of the truly neutral hill, then three more from the
# checkpoint (seconds).
set(SEQ_RESTART_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_sequencing_restart)
steer_add_test(NAME rt_sequencing_restart_first NP 2 LABELS "regression;smoke" RUN_DIR ${SEQ_RESTART_DIR}
              FIXTURES_SETUP sequencing_restart
              PREFIX ${EXPECT_ABORT} --success "steer: not steady after 3 iterations" "grid sequencing summary"
                     "WARNING: level 1: stopped at steady\\.max_iterations = 3 before the loose stop" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_sequencing_restart steady.max_iterations=3
                      init.first_guess=profile io.chk_file=seq_chk ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_sequencing_restart NP 2 LABELS "regression;smoke" RUN_DIR ${SEQ_RESTART_DIR}
              FIXTURES_REQUIRED sequencing_restart
              PREFIX ${EXPECT_ABORT} --success "steer: restarted from seq_chk00003"
                     "grid sequencing: the restart continues on level 0; the coarse levels are not run"
                     "steer: not steady after 3 iterations \\(6 over the run\\)"
                     "driver history restored: 3 iterations, cfl .*, reference hold 0 iterations \\(released" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_sequencing_restart steady.max_iterations=6
                      io.restart=seq_chk00003 io.chk_file=seq_chk_b ${STEER_TEST_AMREX_FLAGS})
# The roughness map on the two-level deck: each level's logged summary against the Python values
# (README.md): level 1 is the geometric mean of level 0's 2 x 2 blocks, not a fresh IDW of the file.
steer_add_test(NAME rt_sequencing_z0map NP 2 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} --success
                     "steer: surface z0 map \\(bc\\.surface_z0_file\\): min 0\\.000302[0-9]*, max 0\\.0148[0-9]*, geometric mean 0\\.00212[0-9]* m"
                     "steer: level 1: surface z0 map \\(geometric mean of level 0\\): min 0\\.000313[0-9]*, max 0\\.0143[0-9]*, geometric mean 0\\.00212[0-9]* m"
                     "steer: not steady after 3 iterations" "steer: wrote z0map_turb" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_sequencing_z0map steady.max_iterations=3
                      init.first_guess=profile bc.surface_z0_file=${HILL3D_NEUTRAL_CASE}/z0_two_points.xyz
                      ${STEER_TEST_AMREX_FLAGS})
# Old against new steady.sequencing_hold on the same two-level deck (only
# level 0 is seeded; seconds): with the hold (1, the default before) level 0 runs
# its first iterations at steady.cfl0 with r = 1; without it (0, the
# default) r is below 1 from the first iteration and the CFL leaves cfl0 at
# the second; with steady.sequencing_cfl_start = previous level 0 starts at
# the CFL level 1 ended with (steady.cfl_max = 4 after its 150 iterations).
steer_add_test(NAME rt_sequencing_hold_kept NP 2 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} --success "every level holds steady\\.cfl0 for the reference iterations"
                     "  Iter        CFL  Line solver      u-res      v-res      w-res    tke-res  theta-res      p-res          r"
                     "(?m)^ +1  1\\.000e\\+00  [a-z]+ +([0-9.e+-]+ +){6}1\\.000e\\+00"
                     "(?m)^ +3  1\\.000e\\+00  [a-z]+ +([0-9.e+-]+ +){6}1\\.000e\\+00" "!steer: it " --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_sequencing_restart steady.max_iterations=3
                      init.first_guess=profile steady.sequencing_hold=1 ${STEER_TEST_AMREX_FLAGS})
# The same run with io.iteration_log = full: the one-line log of before the
# table (every diagnostic on a "steer: it" line), and no table header.
steer_add_test(NAME rt_iteration_log_full NP 2 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} --success "every level holds steady\\.cfl0 for the reference iterations"
                     "steer: it 1 cfl 1\\.000e\\+00 r 1\\.000e\\+00 res " "steer: it 3 cfl 1\\.000e\\+00 r 1\\.000e\\+00 res "
                     "steer: level 1: it 1 cfl " " poisson [0-9]+ div " "!Line solver" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_sequencing_restart steady.max_iterations=3
                      init.first_guess=profile steady.sequencing_hold=1 io.iteration_log=full ${STEER_TEST_AMREX_FLAGS})
# With steady.confidence a table row adds the confidence share and height after r.
steer_add_test(NAME rt_iteration_table_confidence NP 2 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} --success
                     "(?m)^ +15  [0-9.e+-]+  zjacobi .*  confidence [0-9]\\.[0-9]{3}e[+-][0-9]{2} zmax [0-9]\\.[0-9]{3}e[+-][0-9]{2}" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_sequencing_restart steady.max_iterations=15
                      init.first_guess=profile steady.confidence=0.95 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_iteration_log_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "io\\.iteration_log must be table or full \\(got 'pretty'\\)" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      io.iteration_log=pretty ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_sequencing_hold_released NP 2 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} --success "the seeded levels without the reference hold"
                     "(?m)^ +1  1\\.000e\\+00  [a-z]+ +([0-9.e+-]+ +){6}[1-9]\\.[0-9]+e-0[1-9]" "!(?m)^ +2  1\\.000e\\+00 "
                     "(?m)^ +2  [1-9]\\.[0-9]+e\\+00  [a-z]+ +([0-9.e+-]+ +){6}[1-9]\\.[0-9]+e-0[1-9]" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_sequencing_restart steady.max_iterations=3
                      init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_sequencing_cfl_previous NP 2 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} --success "starting at the previous level's CFL"
                     "(?m)^level 1: +150  4\\.000e\\+00 "
                     "(?m)^ +1  4\\.000e\\+00  [a-z]+ +([0-9.e+-]+ +){6}[1-9]\\.[0-9]+e-0[1-9]" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_sequencing_restart steady.max_iterations=150
                      init.first_guess=profile steady.sequencing_cfl_start=previous ${STEER_TEST_AMREX_FLAGS})
# simplec.w_vnn_cap over terrain above the tested aspect ratio: without the
# slope margin (simplec.w_vnn_cap_slope_margin = 0, #32's cap) the run goes on
# with a warning; with the default margin there is none. Below its floor of 16
# the cap is refused, and so is a margin below 1 or given without the cap.
steer_add_test(NAME warn_w_vnn_cap_terrain NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} --success
                     "WARNING: simplec\\.w_vnn_cap = 16 over terrain with max aspect ratio .* above the tested 50\\.78"
                     "simplec\\.w_vnn_cap_slope_margin = 0" "without the cap \\(simplec\\.w_vnn_cap = 0\\) w converges"
                     "steer: not steady after 1 iterations" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_w_vnn_cap_terrain simplec.w_vnn_cap=16
                      simplec.w_vnn_cap_slope_margin=0 mesh.dz0=0.7 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME warn_w_vnn_cap_terrain_margin NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} --success
                     "max aspect ratio max\\(dx,dy\\) / thickness += [1-9]\\.[0-9]+e\\+02"
                     "!WARNING: simplec\\.w_vnn_cap" "w_vnn_cap 16 \\(slope margin 4\\)" "steer: not steady after 1 iterations" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_w_vnn_cap_terrain simplec.w_vnn_cap=16
                      mesh.dz0=0.7 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_w_vnn_cap_slope_margin NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "simplec\\.w_vnn_cap_slope_margin = 0\\.50+: must be 0 \\(off\\), or finite and >= 1" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_w_vnn_cap_terrain simplec.w_vnn_cap=16
                      simplec.w_vnn_cap_slope_margin=0.5 mesh.dz0=0.7 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_w_vnn_cap_slope_margin_alone NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "simplec\\.w_vnn_cap_slope_margin has no effect unless simplec\\.w_vnn_cap > 0" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_w_vnn_cap_terrain
                      simplec.w_vnn_cap_slope_margin=2 mesh.dz0=0.7 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME warn_w_vnn_cap_terrain_below NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} --success
                     "max aspect ratio max\\(dx,dy\\) / thickness += [1-4]\\.[0-9]+e\\+01"
                     "!WARNING: simplec\\.w_vnn_cap"
                     "steer: not steady after 1 iterations" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_w_vnn_cap_terrain simplec.w_vnn_cap=16
                      mesh.dz0=4. ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_w_vnn_cap_floor NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "simplec\\.w_vnn_cap = 4\\.0+: must be 0 \\(off\\), or finite and >= 16" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_w_vnn_cap_terrain simplec.w_vnn_cap=4 mesh.dz0=0.7
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_repeated_key NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "mesh\\.n_cell is given more than once"
                     "io\\.write_plotfile takes exactly one value"
                     "io\\.restart takes exactly one value" --
              COMMAND $<TARGET_FILE:steer> ${VALIDATION_CASE}/inputs_abort_repeated_key
                      ${STEER_TEST_AMREX_FLAGS})
# The turb.* and bc.surface_* readers stop at their first error, so one
# test each: the deck sets the key and the command line repeats it.
steer_add_test(NAME abort_repeated_turb_key NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "turb\\.max_geom_lscale is given more than once" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column turb.max_geom_lscale=5
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_repeated_surface_key NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "bc\\.surface_z0 is given more than once" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column bc.surface_z0=0.2
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_restart_mesh NP 1 LABELS "regression;smoke" RUN_DIR ${SMOKE_DIR}
              FIXTURES_REQUIRED smoke
              PREFIX ${EXPECT_ABORT}
                     "io\\.restart = smoke_chk00000: checkpoint mesh\\.n_cell" --
              COMMAND $<TARGET_FILE:steer> ${SMOKE_CASE}/inputs_abort_restart_mesh
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_restart_overwrite NP 1 LABELS "regression;smoke" RUN_DIR ${SMOKE_DIR}
              FIXTURES_REQUIRED smoke
              PREFIX ${EXPECT_ABORT}
                     "io\\.chk_file = smoke_chk would overwrite io\\.restart = smoke_chk00000" --
              COMMAND $<TARGET_FILE:steer> ${SMOKE_CASE}/inputs_abort_restart_overwrite
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_restart_overwrite_spelled NP 1 LABELS "regression;smoke" RUN_DIR ${SMOKE_DIR}
              FIXTURES_REQUIRED smoke
              PREFIX ${EXPECT_ABORT}
                     "io\\.chk_file = smoke_chk would overwrite io\\.restart = \\./smoke_chk00000/" --
              COMMAND $<TARGET_FILE:steer> ${SMOKE_CASE}/inputs_abort_restart_overwrite_spelled
                      ${STEER_TEST_AMREX_FLAGS})

# --- Mesh ---------------------------------------------------------------------
set(CHECK_MESH ${Python3_EXECUTABLE} ${SUPPORT}/check_mesh.py)
# The mesh golds are double-precision values: a single-precision build
# compares the plotfile at a single-precision tolerance and skips the
# statistics checks, whose golds and tolerances are double-precision ones.
if(STEER_PRECISION STREQUAL "SINGLE")
    set(FCOMPARE_RTOL 1e-5)
else()
    set(FCOMPARE_RTOL 1e-12)
    # ERF's Askervein mesh, coarsened; field statistics of z and detJ and
    # the quality report against
    # Gold/askervein_mesh.json.
    steer_add_test(NAME rt_askervein_mesh NP 2 LABELS "regression;smoke"
                  PREFIX ${CHECK_MESH} ${MESH_CASE}/Gold/askervein_mesh.json --
                  COMMAND $<TARGET_FILE:steer> ${MESH_CASE}/inputs_mesh_askervein
                          terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                          ${STEER_TEST_AMREX_FLAGS})
    # The quality report of a steep ridge, with the STF warning.
    steer_add_test(NAME rt_steep_ridge_quality NP 1 LABELS "regression;smoke"
                  PREFIX ${CHECK_MESH} ${MESH_CASE}/Gold/steep_ridge_mesh.json --
                  COMMAND $<TARGET_FILE:steer> ${MESH_CASE}/inputs_mesh_steep_ridge
                          ${STEER_TEST_AMREX_FLAGS})
endif()
# The Askervein mesh with STF and a three-level x/y grid hierarchy (60, 30, 15 cells a side; the same 18 layers).
# In double precision, level 0's statistics and every level's quality report
# against Gold/askervein_hierarchy_mesh.json; in both precisions, the z and
# detJ of levels 1 and 2 against their gold plotfiles (fcompare).
set(ASKH_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_askervein_hierarchy)
if(STEER_PRECISION STREQUAL "DOUBLE")
    set(_askh_prefix ${CHECK_MESH} ${HIERARCHY_CASE}/Gold/askervein_hierarchy_mesh.json --)
else()
    set(_askh_prefix "")
endif()
steer_add_test(NAME rt_askervein_hierarchy NP 2 LABELS "regression;smoke" RUN_DIR ${ASKH_DIR}
              FIXTURES_SETUP askervein_hierarchy PREFIX ${_askh_prefix}
              COMMAND $<TARGET_FILE:steer> ${HIERARCHY_CASE}/inputs_mesh_askervein_hierarchy
                      terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                      ${STEER_TEST_AMREX_FLAGS})
foreach(lev 1 2)
    steer_add_test(NAME rt_askervein_hierarchy_level${lev}_matches NP 1 LABELS "regression;smoke"
                  RUN_DIR ${ASKH_DIR} FIXTURES_REQUIRED askervein_hierarchy
                  COMMAND ${FCOMPARE} --rel_tol ${FCOMPARE_RTOL} askervein_hier_plt_level${lev}_00000
                          ${HIERARCHY_CASE}/Gold/askervein_hierarchy_level${lev}_plt00000)
endforeach()
# A restart rebuilds the hierarchy: a checkpoint written without one,
# continued with three levels on another layout (4 boxes from 2 ranks to 3),
# gives the coarse levels of the fresh run's golds.
set(HRS_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_hierarchy_restart)
steer_add_test(NAME rt_hierarchy_restart_first NP 2 LABELS "regression;smoke" RUN_DIR ${HRS_DIR}
              FIXTURES_SETUP hierarchy_restart_first
              COMMAND $<TARGET_FILE:steer> ${HIERARCHY_CASE}/inputs_hierarchy_restart_first
                      terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_hierarchy_restart NP 3 LABELS "regression;smoke" RUN_DIR ${HRS_DIR}
              FIXTURES_REQUIRED hierarchy_restart_first FIXTURES_SETUP hierarchy_restart
              COMMAND $<TARGET_FILE:steer> ${HIERARCHY_CASE}/inputs_hierarchy_restart
                      terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt ${STEER_TEST_AMREX_FLAGS})
foreach(lev 1 2)
    steer_add_test(NAME rt_hierarchy_restart_level${lev}_matches NP 1 LABELS "regression;smoke"
                  RUN_DIR ${HRS_DIR} FIXTURES_REQUIRED hierarchy_restart
                  COMMAND ${FCOMPARE} --rel_tol ${FCOMPARE_RTOL} hier_restart_plt_level${lev}_00000
                          ${HIERARCHY_CASE}/Gold/askervein_hierarchy_level${lev}_plt00000)
endforeach()
# The same checkpoint restarted with two levels at mesh.hierarchy_ratio = 4:
# level 1 is level 2 of the ratio-2 hierarchy (same cells, same passes).
steer_add_test(NAME rt_hierarchy_restart_ratio4 NP 3 LABELS "regression;smoke" RUN_DIR ${HRS_DIR}
              FIXTURES_REQUIRED hierarchy_restart_first FIXTURES_SETUP hierarchy_restart_ratio4
              COMMAND $<TARGET_FILE:steer> ${HIERARCHY_CASE}/inputs_hierarchy_restart_ratio4
                      terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_hierarchy_restart_ratio4_matches NP 1 LABELS "regression;smoke"
              RUN_DIR ${HRS_DIR} FIXTURES_REQUIRED hierarchy_restart_ratio4
              COMMAND ${FCOMPARE} --rel_tol ${FCOMPARE_RTOL} hier_restart_q4_plt_level1_00000
                      ${HIERARCHY_CASE}/Gold/askervein_hierarchy_level2_plt00000)
if(STEER_PRECISION STREQUAL "DOUBLE")
    # The same mesh with unsmoothed coarse grounds: the coarse
    # levels cap STF more than level 0 and the report gives the hint.
    steer_add_test(NAME rt_askervein_hierarchy_hint NP 2 LABELS "regression;smoke"
                  PREFIX ${CHECK_MESH} ${HIERARCHY_CASE}/Gold/askervein_hierarchy_p0_mesh.json --
                  COMMAND $<TARGET_FILE:steer> ${HIERARCHY_CASE}/inputs_mesh_askervein_hierarchy_p0
                          terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                          ${STEER_TEST_AMREX_FLAGS})
    # The steep ridge with a three-level hierarchy: the report of
    # every level, with the STF warnings and the coarse-level hint.
    steer_add_test(NAME rt_steep_ridge_hierarchy_quality NP 1 LABELS "regression;smoke"
                  PREFIX ${CHECK_MESH} ${HIERARCHY_CASE}/Gold/steep_ridge_hierarchy_mesh.json --
                  COMMAND $<TARGET_FILE:steer> ${HIERARCHY_CASE}/inputs_mesh_steep_ridge_hierarchy
                          ${STEER_TEST_AMREX_FLAGS})
endif()
# The unit tests' hierarchy input checks at the application: a hierarchy that
# does not divide the mesh, a box size below the coarsening and passes out of
# range abort, naming the keys.
steer_add_test(NAME abort_hierarchy NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "mesh\\.hierarchy_levels = 3 needs mesh\\.n_cell x and y divisible by 2\\^2 = 4 \\(got 30 32\\)"
                     "mesh\\.max_grid_size must be a multiple of mesh\\.hierarchy_ratio\\^\\(mesh\\.hierarchy_levels - 1\\) = 2\\^2 = 4"
                     "terrain\\.hierarchy_passes must be an integer from 0 to 64 \\(got -1\\)" --
              COMMAND $<TARGET_FILE:steer> ${HIERARCHY_CASE}/inputs_abort_hierarchy
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_hierarchy_passes_unused NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "terrain\\.hierarchy_passes has no effect unless mesh\\.hierarchy_levels > 1" --
              COMMAND $<TARGET_FILE:steer> ${HIERARCHY_CASE}/inputs_abort_hierarchy_unused
                      ${STEER_TEST_AMREX_FLAGS})
# mesh.hierarchy_ratio: 2 or 4 only, divisibility by 4^(L-1), and no effect with one level.
steer_add_test(NAME abort_hierarchy_ratio NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "mesh\\.hierarchy_ratio must be 2 or 4 \\(got 3\\)" --
              COMMAND $<TARGET_FILE:steer> ${HIERARCHY_CASE}/inputs_abort_hierarchy_ratio
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_hierarchy_ratio4 NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "mesh\\.hierarchy_levels = 2 needs mesh\\.n_cell x and y divisible by 4\\^1 = 4 \\(got 32 30\\)"
                     "mesh\\.max_grid_size must be a multiple of mesh\\.hierarchy_ratio\\^\\(mesh\\.hierarchy_levels - 1\\) = 4\\^1 = 4" --
              COMMAND $<TARGET_FILE:steer> ${HIERARCHY_CASE}/inputs_abort_hierarchy_ratio4
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_hierarchy_ratio_unused NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "mesh\\.hierarchy_ratio has no effect unless mesh\\.hierarchy_levels > 1" --
              COMMAND $<TARGET_FILE:steer> ${HIERARCHY_CASE}/inputs_abort_hierarchy_ratio_unused
                      ${STEER_TEST_AMREX_FLAGS})
# A test-only tool works on level 0 alone and refuses a hierarchy.
steer_add_test(NAME abort_hierarchy_tool NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "mesh\\.hierarchy_levels has no effect in wall_distance" --
              COMMAND $<TARGET_FILE:wall_distance> ${HIERARCHY_CASE}/inputs_abort_hierarchy_tool
                      ${STEER_TEST_AMREX_FLAGS})
# A run without a solve writes the mapped-grid plotfile of the 2-D
# hill; it matches Gold/hill2d_plt00000 (relative tolerance 1e-12: compilers
# that fuse multiply-adds differ from those that do not in the last bit).
set(HILL2D_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_hill2d)
steer_add_test(NAME rt_hill2d_run NP 2 LABELS "regression;smoke" RUN_DIR ${HILL2D_DIR}
              FIXTURES_SETUP hill2d
              COMMAND $<TARGET_FILE:steer> ${MESH_CASE}/inputs_mesh_hill2d ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_hill2d_matches NP 1 LABELS "regression;smoke" RUN_DIR ${HILL2D_DIR}
              FIXTURES_REQUIRED hill2d
              COMMAND ${FCOMPARE} --rel_tol ${FCOMPARE_RTOL} hill2d_plt00000 ${MESH_CASE}/Gold/hill2d_plt00000)

# --- Poisson layer ------------------------------------------------------------
# A fixed wind projected on the Askervein mesh; iterations and
# divergence against Gold/poisson_askervein.json, the potential against
# Gold/poisson_askervein_plt00000. The golds are double-precision runs, so a
# single-precision build skips both (its unit tests cover the layer).
# The reader of solver.poisson_* stops on a repeated key and on a value out
# of range (the deck sets poisson_reltol; the command line repeats it).
steer_add_test(NAME abort_poisson_options NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "solver\\.poisson_reltol is given more than once"
                     "solver\\.poisson_reltol must be >=" --
              COMMAND $<TARGET_FILE:poisson_projection> ${POISSON_CASE}/inputs_poisson_askervein
                      terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                      solver.poisson_reltol=0 ${STEER_TEST_AMREX_FLAGS})
if(STEER_PRECISION STREQUAL "DOUBLE")
    set(POISSON_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_poisson_askervein)
    steer_add_test(NAME rt_poisson_askervein NP 2 LABELS "regression;smoke" RUN_DIR ${POISSON_DIR}
                  FIXTURES_SETUP poisson_askervein
                  PREFIX ${Python3_EXECUTABLE} ${POISSON_CASE}/check_poisson.py
                         ${POISSON_CASE}/Gold/poisson_askervein.json --
                  COMMAND $<TARGET_FILE:poisson_projection> ${POISSON_CASE}/inputs_poisson_askervein
                          terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                          ${STEER_TEST_AMREX_FLAGS})
    # The potential converges to solver.poisson_reltol = 1e-10; 1e-8 allows
    # for compilers that round differently (fused multiply-adds).
    steer_add_test(NAME rt_poisson_askervein_matches NP 1 LABELS "regression;smoke" RUN_DIR ${POISSON_DIR}
                  FIXTURES_REQUIRED poisson_askervein
                  COMMAND ${FCOMPARE} --rel_tol 1e-8 poisson_askervein_plt00000
                          ${POISSON_CASE}/Gold/poisson_askervein_plt00000)
    # The same projection with back end B (MLMG). It solves the same
    # discrete operator, so its potential matches back end A's gold.
    set(POISSON_B_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_poisson_askervein_mlmg)
    steer_add_test(NAME rt_poisson_askervein_mlmg NP 2 LABELS "regression;smoke" RUN_DIR ${POISSON_B_DIR}
                  FIXTURES_SETUP poisson_askervein_mlmg
                  PREFIX ${Python3_EXECUTABLE} ${POISSON_CASE}/check_poisson.py
                         ${POISSON_CASE}/Gold/poisson_askervein_mlmg.json --
                  COMMAND $<TARGET_FILE:poisson_projection> ${POISSON_CASE}/inputs_poisson_askervein_mlmg
                          terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_poisson_askervein_mlmg_matches NP 1 LABELS "regression;smoke"
                  RUN_DIR ${POISSON_B_DIR} FIXTURES_REQUIRED poisson_askervein_mlmg
                  COMMAND ${FCOMPARE} --rel_tol 1e-8 poisson_askervein_mlmg_plt00000
                          ${POISSON_CASE}/Gold/poisson_askervein_plt00000)
    # The mass-consistent initial field on the Askervein mesh (log-law
    # first guess, alpha_v = 0.5): iterations, divergence and field extrema
    # against Gold/init_askervein.json, the state against
    # Gold/init_askervein_plt00000 (1e-8 as the Poisson golds). The gold is a
    # double-precision run, so a single-precision build skips it.
    set(INIT_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_init_askervein)
    steer_add_test(NAME rt_init_askervein NP 2 LABELS "regression;smoke" RUN_DIR ${INIT_DIR}
                  FIXTURES_SETUP init_askervein
                  PREFIX ${Python3_EXECUTABLE} ${SUPPORT}/check_init.py askervein
                         ${INIT_CASE}/Gold/init_askervein.json --
                  COMMAND $<TARGET_FILE:steer> ${INIT_CASE}/inputs_init_askervein
                          terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_init_askervein_matches NP 1 LABELS "regression;smoke" RUN_DIR ${INIT_DIR}
                  FIXTURES_REQUIRED init_askervein
                  COMMAND ${FCOMPARE} --rel_tol 1e-8 init_askervein_plt00000
                          ${INIT_CASE}/Gold/init_askervein_plt00000)
    # This run has no SIMPLEC stage, so it refuses turb.* and its inflow k takes the default cap of
    # turb.max_geom_lscale. The gold was rewritten when the default became 100 m: tke changed (0.37 relative),
    # the other fields agreed with the 30 m gold to 1e-15.
    # The hilltop speed-up over FastWindTerrain's bump for alpha_v =
    # 1, 0.7, 0.5, 0.3, 0.1 (five runs) against FastWindTerrain's own on the
    # same hill and profile (Gold/init_bump_trend.json: ranking, sign, spread).
    steer_add_test(NAME rt_init_bump_trend NP 2 LABELS "regression;smoke"
                  PREFIX ${Python3_EXECUTABLE} ${SUPPORT}/check_init.py trend
                         ${BUMP_CASE}/Gold/init_bump_trend.json --
                  COMMAND $<TARGET_FILE:steer> ${BUMP_CASE}/inputs_init_bump
                          terrain.file=${BUMP_CASE}/terrain_bump_fwt.txt ${STEER_TEST_AMREX_FLAGS})
    # The nested patch (NestParent.H): the parent's
    # initial field over a round hill and its checkpoint (2 ranks), then the
    # patch over parent cells 8 to 23 x 6 to 17 at 2 2 1 on 3 ranks (other
    # layouts): theta and k equal the parent's bilinear interpolation per
    # zeta-level to a relative 1e-12 (computed by check_nest.py from the
    # plotfiles), and the correction leaves the divergence at the Poisson
    # tolerance. Then the inputs refused around it.
    set(NEST_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_nest_patch_hill)
    add_test(NAME rt_nest_patch_hill_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(sys.argv[1])"
                     ${NEST_DIR})
    set_tests_properties(rt_nest_patch_hill_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP nest_clean)
    steer_add_test(NAME rt_nest_patch_hill_parent NP 2 LABELS "regression;smoke" RUN_DIR ${NEST_DIR}
                  FIXTURES_REQUIRED nest_clean FIXTURES_SETUP nest_parent
                  COMMAND $<TARGET_FILE:steer> ${NEST_CASE}/inputs_parent ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_patch_hill NP 3 LABELS "regression;smoke" RUN_DIR ${NEST_DIR}
                  FIXTURES_REQUIRED nest_parent
                  PREFIX ${Python3_EXECUTABLE} ${NEST_CASE}/check_nest.py nest_parent_plt00000 8 6 1e-10 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_CASE}/inputs_patch ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_placement NP 1 LABELS "regression;smoke" RUN_DIR ${NEST_DIR}
                  FIXTURES_REQUIRED nest_parent
                  PREFIX ${EXPECT_ABORT}
                         "bc\\.nest_parent: mesh\\.prob_lo and mesh\\.prob_hi x must lie on the parent's cell faces"
                         "bc\\.nest_parent: mesh\\.n_cell y = 20: the patch spans 12 parent cells, so it needs 24" --
                  COMMAND $<TARGET_FILE:steer> ${NEST_CASE}/inputs_patch_misplaced ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_inputs NP 1 LABELS "regression;smoke" RUN_DIR ${NEST_DIR}
                  FIXTURES_REQUIRED nest_parent
                  PREFIX ${EXPECT_ABORT}
                         "init\\.first_guess = nest is not supported with steady\\.sequencing = 1" --
                  COMMAND $<TARGET_FILE:steer> ${NEST_CASE}/inputs_patch steady.stage=simplec steady.sequencing=1
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_init_keys NP 1 LABELS "regression;smoke" RUN_DIR ${NEST_DIR}
                  FIXTURES_REQUIRED nest_parent
                  PREFIX ${EXPECT_ABORT} "init\\.z_agl_min has no effect with init\\.first_guess = nest" --
                  COMMAND $<TARGET_FILE:steer> ${NEST_CASE}/inputs_patch init.z_agl_min=2 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_parent_missing NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "init\\.first_guess = nest needs bc\\.nest_parent" --
                  COMMAND $<TARGET_FILE:steer> ${SMOKE_CASE}/inputs_smoke init.first_guess=nest ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_parent_unused NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "bc\\.nest_parent has no effect without init\\.first_guess = nest" --
                  COMMAND $<TARGET_FILE:steer> ${NEST_CASE}/inputs_parent bc.nest_parent=x ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_parent_not_a_checkpoint NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "bc\\.nest_parent = no_such_chk: no checkpoint Header there" --
                  COMMAND $<TARGET_FILE:steer> ${SMOKE_CASE}/inputs_smoke init.first_guess=nest bc.nest_parent=no_such_chk
                          ${STEER_TEST_AMREX_FLAGS})
    # The nest faces of a nested patch (NestFaces.H):
    # a parent to steady, then the patch over parent cells 8 to 23 x 6
    # to 17 at 2 2 1 with its four lateral faces taken from the parent, to
    # steady (check_nest_faces.py: the net flux removed, the first pressure
    # correction converged, the steady verdict, the patch against its parent).
    #  flat ground: the patch keeps the parent's profile (1e-3 m/s), also with
    #    the relaxation zone;
    #  the hill on 1, 2 and 4 ranks: steady on each, the same answer (1e-6;
    #    the sweeps are box-local and the Krylov sums depend on the ranks, so
    #    not bit for bit), and with the zone and the ground blend;
    #  a restart (10 iterations, continued to 20, against 20 straight, same
    #    boxes and ranks, with the zone and the ground blend): bit for bit; a
    #    restart with another zone, another blend or another parent (the same
    #    step, cells and ground, another flow) and the input faults stop,
    #    naming the key.
    set(NESTF_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_nest_faces)
    set(NESTF_CHECK ${Python3_EXECUTABLE} ${NEST_FACES_CASE}/check_nest_faces.py)
    add_test(NAME rt_nest_faces_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); os.makedirs(os.path.join(sys.argv[1], 'straight'))"
                     ${NESTF_DIR})
    set_tests_properties(rt_nest_faces_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP nest_faces_clean)
    foreach(ground flat hill)
        steer_add_test(NAME rt_nest_faces_${ground}_parent NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                      FIXTURES_REQUIRED nest_faces_clean FIXTURES_SETUP nest_faces_${ground}_parent
                      PREFIX ${NESTF_CHECK} parent ${ground}_parent --
                      COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_${ground}_parent ${STEER_TEST_AMREX_FLAGS})
    endforeach()
    steer_add_test(NAME rt_nest_faces_flat NP 3 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_flat_parent
                  PREFIX ${NESTF_CHECK} patch flat_parent_plt_final flat_patch 8 6 1e-3 2e-3 0 1e-10 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_flat_patch ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_faces_flat_zone NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_flat_parent
                  PREFIX ${NESTF_CHECK} patch flat_parent_plt_final flat_zone 8 6 1e-3 2e-3 0 1e-10 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_flat_patch bc.nest_relax_width=4
                          ${STEER_TEST_AMREX_FLAGS})
    # One nest face, an outflow face and periodic y (the patch spans the parent's width): nothing is removed.
    steer_add_test(NAME rt_nest_faces_flat_open NP 3 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_flat_parent
                  PREFIX ${NESTF_CHECK} open flat_parent_plt_final flat_open 8 0 5e-3 2e-3 0.999 1.001 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_flat_patch_open ${STEER_TEST_AMREX_FLAGS})
    foreach(np 1 2 4)
        steer_add_test(NAME rt_nest_faces_hill_np${np} NP ${np} LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                      FIXTURES_REQUIRED nest_faces_hill_parent FIXTURES_SETUP nest_faces_hill_np${np}
                      PREFIX ${NESTF_CHECK} patch hill_parent_plt_final hill_np${np} 8 6 0.15 0.06 1e-8 1e-3 --
                      COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch ${STEER_TEST_AMREX_FLAGS})
    endforeach()
    foreach(np 2 4)
        steer_add_test(NAME rt_nest_faces_hill_np${np}_matches NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                      FIXTURES_REQUIRED "nest_faces_hill_np1;nest_faces_hill_np${np}"
                      COMMAND ${FCOMPARE} --rel_tol 1e-6 --abs_tol 1e-6 hill_np1_plt_final hill_np${np}_plt_final)
    endforeach()
    steer_add_test(NAME rt_nest_faces_hill_zone NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_hill_parent
                  PREFIX ${NESTF_CHECK} patch hill_parent_plt_final hill_zone 8 6 0.15 0.06 1e-8 1e-3 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch bc.nest_relax_width=4
                          terrain.nest_blend_width=150 ${STEER_TEST_AMREX_FLAGS})
    # simplec.theta = frozen in a patch (it holds the parent run's theta): a stably stratified hill parent with
    # theta solved (300 K at the ground to 304 K at 800 m at the inflow; the hill bends the surfaces), then the
    # patch for one iteration and to steady. check_nest_faces.py frozen lists the checks.
    # The patch's own sounding differs from the parent's (310 K to 330 K): with nest faces on the four sides it is
    # read and not used, and check 4 (theta against the parent's) says so.
    set(NESTF_STABLE "bc.theta_profile_z=0. 800." "bc.theta_profile=300. 304.")
    set(NESTF_OTHER "bc.theta_profile_z=0. 800." "bc.theta_profile=310. 330.")
    steer_add_test(NAME rt_nest_faces_frozen_parent NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_clean FIXTURES_SETUP nest_faces_frozen_parent
                  PREFIX ${NESTF_CHECK} parent frozen_parent --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_parent ${NESTF_STABLE}
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_faces_frozen NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_frozen_parent FIXTURES_SETUP nest_faces_frozen_patch
                  PREFIX ${NESTF_CHECK} frozen frozen_parent_plt_final frozen_patch 8 6 1e-10 0.01 0.15 0.06 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch_restart "mesh.max_grid_size=13 9"
                          bc.nest_parent=frozen_parent_chk_final init.first_guess=nest ${NESTF_OTHER}
                          ${STEER_TEST_AMREX_FLAGS})
    # The parent's wind held above a height given per column (bc.rayleigh_zi_file, bc.rayleigh_parent_w = zero), and
    # the buoyancy force of the held theta (simplec.theta = frozen_buoyant): the same patch three times.
    # check_nest_faces.py held lists the checks.
    steer_add_test(NAME rt_nest_faces_held NP 3 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_frozen_parent
                  PREFIX ${NESTF_CHECK} held frozen_parent_plt_final held_patch 8 6 0.05 0.08 0.01 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch_held "mesh.max_grid_size=13 9"
                          bc.nest_parent=frozen_parent_chk_final init.first_guess=nest ${NESTF_STABLE}
                          ${STEER_TEST_AMREX_FLAGS})
    # The reference by height above the ground would add a force of its own over the hill.
    steer_add_test(NAME abort_frozen_buoyant_ref_above_ground NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_frozen_parent
                  PREFIX ${EXPECT_ABORT}
                         "simplec\\.theta = frozen_buoyant is not supported with bc\\.theta_ref_height = above_ground" --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch_held
                          bc.nest_parent=frozen_parent_chk_final init.first_guess=nest ${NESTF_STABLE}
                          simplec.theta=frozen_buoyant bc.theta_ref_height=above_ground ${STEER_TEST_AMREX_FLAGS})
    # The columns' layer on an immersed ground: its height would be measured from the mesh's lower face.
    steer_add_test(NAME abort_rayleigh_zi_immersed NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_frozen_parent
                  PREFIX ${EXPECT_ABORT}
                         "bc\\.rayleigh_zi_file is not supported with terrain\\.representation = immersed_forcing" --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch_held
                          bc.nest_parent=frozen_parent_chk_final init.first_guess=nest ${NESTF_STABLE}
                          terrain.representation=immersed_forcing terrain.flat_height=40. bc.rayleigh_zdamp=700.
                          bc.rayleigh_dampcoef=0.2 bc.rayleigh_reference=parent bc.rayleigh_zi_file=zi.xyz
                          ${STEER_TEST_AMREX_FLAGS})
    # frozen_buoyant outside a patch is refused: a theta given by height above the ground is not tested with its force.
    steer_add_test(NAME abort_frozen_buoyant_no_patch NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  PREFIX ${EXPECT_ABORT} "simplec\\.theta = frozen_buoyant needs init\\.first_guess = nest" --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_parent ${NESTF_STABLE} simplec.theta=frozen_buoyant
                          ${STEER_TEST_AMREX_FLAGS})
    # The leaves' blend in a patch with frozen theta: the parent run's theta would be blended again.
    steer_add_test(NAME abort_nest_faces_frozen_canopy_blend NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_frozen_parent
                  PREFIX ${EXPECT_ABORT}
                         "init\\.first_guess = nest is not supported with simplec\\.theta = frozen and canopy\\.heat_frozen = blend" --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch_restart "mesh.max_grid_size=13 9"
                          bc.nest_parent=frozen_parent_chk_final init.first_guess=nest ${NESTF_STABLE}
                          steady.max_iterations=5 simplec.theta=frozen canopy.type=patches
                          canopy.file=${NEST_FACES_CASE}/canopy_inside.txt canopy.heat=fixed canopy.leaf_theta=302
                          canopy.heat_frozen=blend
                          ${STEER_TEST_AMREX_FLAGS})
    # A building in a patch with frozen theta (the two could not meet before: frozen theta needed grid sequencing,
    # which buildings do not have): the run goes on, theta after 5 iterations is the one-iteration frozen patch's
    # bit for bit, and buildings.theta_mode other than none is refused.
    steer_add_test(NAME rt_nest_faces_frozen_building NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_frozen_parent FIXTURES_SETUP nest_faces_frozen_building
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch_restart "mesh.max_grid_size=13 9"
                          bc.nest_parent=frozen_parent_chk_final init.first_guess=nest ${NESTF_STABLE}
                          steady.max_iterations=5 steady.sweep=zjacobi simplec.theta=frozen
                          buildings.type=immersed_forcing buildings.format=xyz
                          buildings.file=${NEST_FACES_CASE}/building_inside.txt io.plot_file=frozen_building_plt
                          io.chk_file=frozen_building_chk ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_nest_faces_frozen_building PROPERTIES
                         PASS_REGULAR_EXPRESSION "[1-9][0-9]* solid and [0-9]+ partial cells.*steer: wrote frozen_building_chk00005")
    steer_add_test(NAME rt_nest_faces_frozen_building_theta NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED "nest_faces_frozen_patch;nest_faces_frozen_building"
                  COMMAND ${NESTF_CHECK} same theta frozen_building_plt00005 frozen_patch_one_plt_final)
    steer_add_test(NAME abort_nest_faces_frozen_building_theta NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_frozen_parent
                  PREFIX ${EXPECT_ABORT} "buildings\\.theta_mode = ambient has no effect with simplec\\.theta = frozen" --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch_restart "mesh.max_grid_size=13 9"
                          bc.nest_parent=frozen_parent_chk_final init.first_guess=nest ${NESTF_STABLE}
                          steady.max_iterations=5 steady.sweep=zjacobi simplec.theta=frozen
                          buildings.type=immersed_forcing buildings.format=xyz
                          buildings.file=${NEST_FACES_CASE}/building_inside.txt buildings.theta_mode=ambient
                          ${STEER_TEST_AMREX_FLAGS})
    # An inflow face on xlo and an outflow face on xhi (nest faces on ylo and yhi): the interior still holds the
    # parent's theta (only the inflow face's ghost cells take bc.theta_profile's).
    steer_add_test(NAME rt_nest_faces_frozen_inflow NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_frozen_parent FIXTURES_SETUP nest_faces_frozen_inflow
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch_inflow "mesh.max_grid_size=13 9"
                          bc.nest_parent=frozen_parent_chk_final init.first_guess=nest ${NESTF_STABLE}
                          steady.max_iterations=20 simplec.theta=frozen io.plot_file=frozen_inflow_plt
                          io.chk_file=frozen_inflow_chk ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_faces_frozen_inflow_theta NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED "nest_faces_frozen_patch;nest_faces_frozen_inflow"
                  COMMAND ${NESTF_CHECK} same theta frozen_inflow_plt00020 frozen_patch_one_plt_final)
    # steady.stage = unsteady with frozen theta in a patch is refused (not tested).
    steer_add_test(NAME abort_nest_faces_frozen_unsteady NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  PREFIX ${EXPECT_ABORT}
                         "simplec\\.theta = frozen is not supported with steady\\.stage = unsteady and init\\.first_guess = nest" --
                  COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.dt=60 unsteady.stop_time=600
                          io.write_checkpoint=0 init.first_guess=nest bc.nest_parent=frozen_parent_chk_final
                          simplec.theta=frozen ${STEER_TEST_AMREX_FLAGS})
    set(NESTF_RESTART $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch_restart "mesh.max_grid_size=13 9"
                      io.plot_file=hill_restart_plt io.chk_file=hill_restart_chk)
    foreach(pair a b)
        if(pair STREQUAL "a")
            set(NESTF_USTAR 0.4)
        else()
            set(NESTF_USTAR 0.6)
        endif()
        steer_add_test(NAME rt_nest_faces_pair_${pair} NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                      FIXTURES_REQUIRED nest_faces_clean FIXTURES_SETUP nest_faces_pair_${pair}
                      COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_parent_pair bc.inflow_ustar=${NESTF_USTAR}
                              steady.max_iterations=30 io.plot_file=pair_${pair}_plt io.chk_file=pair_${pair}_chk
                              ${STEER_TEST_AMREX_FLAGS})
    endforeach()
    # The chain's nest settings: a zone and a ground blend.
    set(NESTF_CHAIN bc.nest_relax_width=2 terrain.nest_blend_width=100)
    steer_add_test(NAME rt_nest_faces_restart_first NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_pair_a FIXTURES_SETUP nest_faces_restart_first
                  COMMAND ${NESTF_RESTART} ${NESTF_CHAIN} bc.nest_parent=pair_a_chk00030 init.first_guess=nest
                          steady.max_iterations=10 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_faces_restart_continued NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_restart_first FIXTURES_SETUP nest_faces_restart_continued
                  PREFIX ${EXPECT_ABORT} --success "restarted from hill_restart_chk00010 at step 10"
                         "nest faces: xlo xhi ylo yhi take the parent's"
                         "nest faces: relaxation zone of 2 cells"
                         "terrain\\.nest_blend_width = 100 m: the ground is the parent's on the nest faces; it moved by up to [1-9]" --
                  COMMAND ${NESTF_RESTART} ${NESTF_CHAIN} bc.nest_parent=pair_a_chk00030 io.restart=hill_restart_chk00010
                          steady.max_iterations=20 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_faces_restart_straight NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}/straight
                  FIXTURES_REQUIRED nest_faces_pair_a FIXTURES_SETUP nest_faces_restart_straight
                  COMMAND ${NESTF_RESTART} ${NESTF_CHAIN} bc.nest_parent=../pair_a_chk00030 init.first_guess=nest
                          steady.max_iterations=20 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_faces_restart_matches NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED "nest_faces_restart_continued;nest_faces_restart_straight"
                  COMMAND ${FCOMPARE} hill_restart_plt00020 straight/hill_restart_plt00020)
    set(NESTF_CHANGED "io\\.restart = hill_restart_chk00010: the checkpoint was written with other nest settings")
    steer_add_test(NAME abort_nest_faces_restart_zone NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_restart_first
                  PREFIX ${EXPECT_ABORT} "${NESTF_CHANGED}" --
                  COMMAND ${NESTF_RESTART} bc.nest_relax_width=3 terrain.nest_blend_width=100 bc.nest_parent=pair_a_chk00030
                          io.restart=hill_restart_chk00010 steady.max_iterations=20 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_faces_restart_blend NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_restart_first
                  PREFIX ${EXPECT_ABORT} "${NESTF_CHANGED}" --
                  COMMAND ${NESTF_RESTART} bc.nest_relax_width=2 terrain.nest_blend_width=150 bc.nest_parent=pair_a_chk00030
                          io.restart=hill_restart_chk00010 steady.max_iterations=20 ${STEER_TEST_AMREX_FLAGS})
    # The other parent: the same step, cells, ground and place, another flow.
    steer_add_test(NAME abort_nest_faces_restart_parent NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED "nest_faces_restart_first;nest_faces_pair_b"
                  PREFIX ${EXPECT_ABORT} "${NESTF_CHANGED}" --
                  COMMAND ${NESTF_RESTART} ${NESTF_CHAIN} bc.nest_parent=pair_b_chk00030 io.restart=hill_restart_chk00010
                          steady.max_iterations=20 ${STEER_TEST_AMREX_FLAGS})
    # Buildings in a patch (NestBuildings.H): a block one cell inside a nest face is refused, naming the tile and
    # the face; one on the hill's crest runs (z-line sweeps, as buildings need).
    steer_add_test(NAME abort_nest_faces_buildings NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_hill_parent
                  PREFIX ${EXPECT_ABORT} "the building tile x in \\[425, 450\\] m, y in \\[600, 625\\] m \\(top 20 m\\) lies within 50 m of the nest face bc\\.xlo" --
                  COMMAND ${NESTF_RESTART} bc.nest_parent=hill_parent_chk_final init.first_guess=nest
                          steady.max_iterations=5 steady.sweep=zjacobi buildings.type=immersed_forcing buildings.format=xyz
                          buildings.file=${NEST_FACES_CASE}/building_near_face.txt ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_faces_building_inside NP 2 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_hill_parent
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_patch_restart "mesh.max_grid_size=13 9"
                          bc.nest_parent=hill_parent_chk_final init.first_guess=nest
                          steady.max_iterations=5 steady.sweep=zjacobi buildings.type=immersed_forcing buildings.format=xyz
                          buildings.file=${NEST_FACES_CASE}/building_inside.txt io.plot_file=building_inside_plt
                          io.chk_file=building_inside_chk ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_nest_faces_building_inside PROPERTIES
                         PASS_REGULAR_EXPRESSION "[1-9][0-9]* solid and [0-9]+ partial cells.*steer: wrote building_inside_chk00005")
    # What a patch with nest faces does not take: a damping layer towards the inflow profile.
    steer_add_test(NAME abort_nest_faces_damping NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_hill_parent
                  PREFIX ${EXPECT_ABORT} "bc\\.rayleigh_fields: with a nest face and no inflow face the Rayleigh layer may damp w and theta only" --
                  COMMAND ${NESTF_RESTART} bc.nest_parent=hill_parent_chk_final init.first_guess=nest
                          steady.max_iterations=5 bc.rayleigh_zdamp=600 bc.rayleigh_dampcoef=0.1 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_faces_no_parent NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_clean
                  PREFIX ${EXPECT_ABORT} "bc\\.xlo = nest needs bc\\.nest_parent" --
                  COMMAND ${NESTF_RESTART} init.first_guess=nest steady.max_iterations=5 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_faces_no_guess NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_hill_parent
                  PREFIX ${EXPECT_ABORT} "bc\\.xlo = nest needs init\\.first_guess = nest" --
                  COMMAND ${NESTF_RESTART} bc.nest_parent=hill_parent_chk_final init.first_guess=profile
                          steady.max_iterations=5 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_faces_sequencing NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_hill_parent
                  PREFIX ${EXPECT_ABORT} "bc\\.xlo = nest is not supported with steady\\.sequencing = 1" --
                  COMMAND ${NESTF_RESTART} bc.nest_parent=hill_parent_chk_final init.first_guess=nest
                          steady.max_iterations=5 steady.sequencing=1 ${STEER_TEST_AMREX_FLAGS})
    # The terrain.* fault is reported with the run's inputs, the bc.* faults
    # with the boundary conditions (two lists), so two runs each.
    steer_add_test(NAME abort_nest_faces_widths NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_hill_parent
                  PREFIX ${EXPECT_ABORT}
                         "bc\\.nest_relax_width = 12: must be below half the patch's cells in y \\(24 cells\\)"
                         "bc\\.nest_relax_factor = 0\\.0+: must be finite and > 0" --
                  COMMAND ${NESTF_RESTART} bc.nest_parent=hill_parent_chk_final init.first_guess=nest
                          steady.max_iterations=5 bc.nest_relax_width=12 bc.nest_relax_factor=0 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_faces_blend_width NP 1 LABELS "regression;smoke" RUN_DIR ${NESTF_DIR}
                  FIXTURES_REQUIRED nest_faces_hill_parent
                  PREFIX ${EXPECT_ABORT}
                         "terrain\\.nest_blend_width = 300: must be below half the patch's width in y \\(300 m\\)" --
                  COMMAND ${NESTF_RESTART} bc.nest_parent=hill_parent_chk_final init.first_guess=nest
                          steady.max_iterations=5 terrain.nest_blend_width=300 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_faces_keys_unused NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "bc\\.nest_relax_width has no effect without a nest face"
                         "bc\\.nest_relax_factor has no effect without bc\\.nest_relax_width > 0" --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_parent bc.nest_relax_width=0
                          bc.nest_relax_factor=2 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nest_faces_blend_unused NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "terrain\\.nest_blend_width has no effect without a nest face" --
                  COMMAND $<TARGET_FILE:steer> ${NEST_FACES_CASE}/inputs_hill_parent terrain.nest_blend_width=50
                          ${STEER_TEST_AMREX_FLAGS})
    # Nests in one process (Nests_One_Process): the hill parent of
    # Nest_Faces with two touching nests given as nest.names and corners only.
    # The outer domain must be bit for bit that of the run without nests, and
    # each nest bit for bit that of its own deck with the derived settings
    # (inputs_nest) started from the outer run's final checkpoint.
    set(NESTS_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Nests_One_Process)
    set(NESTS_OUTER $<TARGET_FILE:steer> ${NESTS_CASE}/inputs_outer)
    steer_add_test(NAME rt_nests_one_process NP 2 LABELS "regression;smoke"
                  PREFIX ${Python3_EXECUTABLE} ${NESTS_CASE}/check_nests_one_process.py ${FCOMPARE} --
                  COMMAND ${NESTS_OUTER} ${STEER_TEST_AMREX_FLAGS})
    # The nest inputs' faults stop the run before the outer domain starts, naming the key.
    set(NESTS_A nest.names=a "nest.a.lo=400 300" "nest.a.hi=1200 900")
    steer_add_test(NAME abort_nests_misaligned NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.a\\.lo and nest\\.a\\.hi x must lie on the outer cell faces" --
                  COMMAND ${NESTS_OUTER} nest.names=a "nest.a.lo=410 300" "nest.a.hi=1200 900" ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_margin NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.a must lie at least 2 outer cells inside the outer x faces" --
                  COMMAND ${NESTS_OUTER} nest.names=a "nest.a.lo=50 300" "nest.a.hi=1200 900" ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_overlap NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.b overlaps nest\\.a" --
                  COMMAND ${NESTS_OUTER} "nest.names=a b" "nest.a.lo=400 300" "nest.a.hi=1200 900"
                          "nest.b.lo=1100 300" "nest.b.hi=1400 600" ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_missing_corner NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.a\\.hi is missing" --
                  COMMAND ${NESTS_OUTER} nest.names=a "nest.a.lo=400 300" ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_unknown_key NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "unknown input 'nest\\.a\\.ratio'" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.a.ratio=3 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_no_checkpoint NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.names needs io\\.write_checkpoint = 1" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_stage NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.names needs steady\\.stage = simplec or simplec_newton" --
                  COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Discretization/Boundary_Fluxes/inputs_bc_neutral_flat
                          nest.names=a "nest.a.lo=640 640" "nest.a.hi=1280 1280" ${STEER_TEST_AMREX_FLAGS})
    # STF (terrain.smoothing = 1, the default) over a hill: a nest's heights above the ground would differ from the
    # outer domain's at its faces.
    steer_add_test(NAME abort_nests_stf NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.names is not supported with terrain\\.smoothing = 1" --
                  COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Steep_Ridge_Thin_Cell/inputs_steep_ridge_thin_cell
                          nest.names=a "nest.a.lo=312.5 0" "nest.a.hi=1187.5 187.5" ${STEER_TEST_AMREX_FLAGS})
    # A nest's layout fault (2 nest cells across, under steady.line_overlap = 4) stops the run before the outer
    # domain starts: had the outer domain run, its one iteration would end in the not-steady stop instead.
    steer_add_test(NAME abort_nests_layout_before_outer NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "steady\\.line_overlap = 4: must be <= the narrowest box's width in x and y \\(2 cells" --
                  COMMAND ${NESTS_OUTER} nest.names=a "nest.a.lo=400 300" "nest.a.hi=450 900" steady.sweep=lusgs
                          steady.line_overlap=4 steady.line_ghosts=zero steady.max_iterations=1 ${STEER_TEST_AMREX_FLAGS})
    # The outer domain stops at steady.max_iterations: no nest runs from a field that is not steady.
    steer_add_test(NAME abort_nests_outer_not_steady NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.names: the outer domain did not reach steady" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} steady.max_iterations=3 ${STEER_TEST_AMREX_FLAGS})
    # Every nest runs, then the run stops if one did not reach steady: at 90 iterations the outer domain (84) and
    # the edge nest (73) are steady, the hill nest (96) is not.
    steer_add_test(NAME abort_nests_nest_not_steady NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.hill \\(last checkpoint outer_chk_hill00090\\)"
                         "steer: nest\\.edge: 1200 300 to 1500 600" "!nest\\.edge \\(last checkpoint" --
                  COMMAND ${NESTS_OUTER} "nest.names=hill edge" "nest.hill.lo=400 300" "nest.hill.hi=1200 900"
                          "nest.edge.lo=1200 300" "nest.edge.hi=1500 600" steady.max_iterations=90 ${STEER_TEST_AMREX_FLAGS})
    # The outer deck's init.* keys set up the outer first guess only: a nest runs with init.z_agl_min given.
    steer_add_test(NAME rt_nests_outer_init_keys NP 1 LABELS "regression;smoke"
                  COMMAND ${NESTS_OUTER} ${NESTS_A} init.z_agl_min=5
                          ${STEER_TEST_AMREX_FLAGS})
    # Two-way nesting: the outer domain and the nest of a steeper hill run one way, then jointly with the
    # defect source (nest.feedback = defect); against the uniform 25 m run, the joint nest's u error must be at most
    # half the one-way nest's, and the outer error outside the footprint at most 0.6 of the one-way one's
    # (README.md has the measured ratios).
    set(NESTS2_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Nests_Two_Way)
    set(NESTS2_OUTER $<TARGET_FILE:steer> ${NESTS2_CASE}/inputs_outer)
    if(STEER_PYTHON_NUMPY)
        steer_add_test(NAME rt_nests_two_way NP 2 LABELS "regression;smoke"
                      PREFIX ${Python3_EXECUTABLE} ${NESTS2_CASE}/check_nests_two_way.py --
                      COMMAND ${NESTS2_OUTER} ${STEER_TEST_AMREX_FLAGS})
        # Feedback by relaxation (nest.feedback = relax) on the same hill: the joint runs at
        # nest.feedback_factor = 1, 4 and 16 beside the defect run; the parent - restricted nest difference under the
        # nest must fall with the factor (at 16 at most 0.35 of its value at 1), and at factor 1 the nest and outer
        # errors against the 25 m run at most 0.5 and 0.6 of the one-way ones (README.md has the measured values).
        # Old against new default: a run without the factor uses 0.5; its nest and outer errors at
        # most 0.8 and 1.05 of the factor-1 run's.
        steer_add_test(NAME rt_nests_relax NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${NESTS2_CASE}/check_nests_two_way.py --relax --
                      COMMAND ${NESTS2_OUTER} ${STEER_TEST_AMREX_FLAGS})
        # Conservative nest faces, old against new: the nest crest alone with its downstream
        # face on the lee slope (x = 900 m), nest.feedback_flux = outer and nest. With outer the joint nest error is
        # at least 2 times the one-way one; with nest at most 1.6 times (outer domain 1.25) and at most 0.6 of the
        # errors with outer; the hill with nest keeps the bounds of rt_nests_two_way (README.md has the values).
        steer_add_test(NAME rt_nests_feedback_flux NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${NESTS2_CASE}/check_nests_two_way.py --feedback-flux --
                      COMMAND ${NESTS2_OUTER} ${STEER_TEST_AMREX_FLAGS})
        # Feedback by injection (nest.feedback = inject) on the same hill at the default
        # nest.feedback_factor (0.5): steady, and the nest and outer errors against the 25 m run pinned against the
        # one-way ones (README.md has the measured values).
        steer_add_test(NAME rt_nests_inject NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${NESTS2_CASE}/check_nests_two_way.py --inject --
                      COMMAND ${NESTS2_OUTER} ${STEER_TEST_AMREX_FLAGS})
        # Pressure-consistent relaxation (nest.feedback = relax_consistent) on the same hill,
        # old against new: relax at factor 1 and relax_consistent at 1 and 4. At factor 1 the parent - restricted
        # nest difference under the nest is pinned against relax's and falls from 1 to 4; the nest and outer errors
        # against the 25 m run are pinned against the one-way ones (README.md has the measured values).
        steer_add_test(NAME rt_nests_relax_consistent NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${NESTS2_CASE}/check_nests_two_way.py --relax-consistent --
                      COMMAND ${NESTS2_OUTER} ${STEER_TEST_AMREX_FLAGS})
    endif()
    # A joint run stopped after 150 exchanges (steady.max_iterations) and restarted from the joint record its
    # message names: the restart is steady after the straight run's exchanges, and the last
    # plotfiles and checkpoints are byte for byte the straight run's. The two nests on 3 ranks with the defect
    # source; the nest hill on 2 ranks with the relaxation (relax and relax_consistent) and with the injection.
    steer_add_test(NAME rt_nests_joint_restart NP 3 LABELS "regression;smoke"
                  PREFIX ${Python3_EXECUTABLE} ${NESTS2_CASE}/check_joint_restart.py --stop 150 --
                  COMMAND ${NESTS2_OUTER} ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nests_joint_restart_relax NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${NESTS2_CASE}/check_joint_restart.py --relax --stop 140 --
                  COMMAND ${NESTS2_OUTER} ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nests_joint_restart_relax_consistent NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${NESTS2_CASE}/check_joint_restart.py --relax-consistent --stop 140 --
                  COMMAND ${NESTS2_OUTER} ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nests_joint_restart_inject NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${NESTS2_CASE}/check_joint_restart.py --inject --stop 150 --
                  COMMAND ${NESTS2_OUTER} ${STEER_TEST_AMREX_FLAGS})
    # Nests on a flat, horizontally uniform ABL (Nests_Flat_ABL): the doubly periodic outer domain starts from the
    # steady column, and the nest, one way and joint (nest.feedback = defect), must return the outer domain's level
    # means. Neutral (Churchfield S) and buoyant (Churchfield B) freeze theta at the column's and damp u, v, w and
    # theta towards the column's table in the outer domain and the nest (nest.damping = outer). Stable (GABLS1)
    # solves theta and damps w and theta only; its joint run takes about 7 minutes (nightly). README.md has the
    # measured values.
    if(STEER_PYTHON_NUMPY)
        set(NFA_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Nests_Flat_ABL)
        set(NFA_CHECK ${Python3_EXECUTABLE} ${NFA_CASE}/check_nests_flat_abl.py)
        steer_add_test(NAME rt_nests_flat_abl_neutral NP 2 LABELS "regression"
                      PREFIX ${NFA_CHECK} --
                      COMMAND $<TARGET_FILE:steer> ${NFA_CASE}/inputs_neutral_s ${STEER_TEST_AMREX_FLAGS})
        steer_add_test(NAME rt_nests_flat_abl_buoyant NP 2 LABELS "regression"
                      PREFIX ${NFA_CHECK} --
                      COMMAND $<TARGET_FILE:steer> ${NFA_CASE}/inputs_buoyant_b ${STEER_TEST_AMREX_FLAGS})
        steer_add_test(NAME rt_nests_flat_abl_stable NP 2 LABELS "regression"
                      PREFIX ${NFA_CHECK} --one-way --
                      COMMAND $<TARGET_FILE:steer> ${NFA_CASE}/inputs_stable_gabls1 ${STEER_TEST_AMREX_FLAGS})
        steer_add_test(NAME rt_nests_flat_abl_stable_joint NP 2 LABELS "nightly"
                      PREFIX ${NFA_CHECK} --
                      COMMAND $<TARGET_FILE:steer> ${NFA_CASE}/inputs_stable_gabls1 ${STEER_TEST_AMREX_FLAGS})
    endif()
    # nest.damping: one of w_theta or outer, once, with nest.names; outer needs a layer on u, v or tke.
    steer_add_test(NAME abort_nests_damping_value NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.damping = 'all' is not w_theta or outer" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.damping=all ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_damping_two_values NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.damping takes one value: w_theta or outer" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} "nest.damping=outer w_theta" ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_damping_twice NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.damping is given more than once" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.damping=outer nest.damping=outer ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_damping_no_names NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.damping needs nest\\.names" --
                  COMMAND ${NESTS_OUTER} nest.damping=outer ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_damping_no_effect NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.damping = outer has no effect without a Rayleigh layer on u, v or tke" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} bc.rayleigh_fields=w nest.damping=outer ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_feedback_value NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback = 'average' is not none, defect, relax, relax_consistent or inject" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=average ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_feedback_factor NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback_factor = 0: must be finite and > 0" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=relax nest.feedback_factor=0 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_feedback_factor_nan NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback_factor = nan: must be finite and > 0" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=relax nest.feedback_factor=nan ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_feedback_factor_unused NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback_factor has no effect without nest\\.feedback = relax, relax_consistent or inject" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=defect nest.feedback_factor=2 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_feedback_flux_value NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback_flux = 'fine' is not outer or nest" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=defect nest.feedback_flux=fine ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_feedback_flux_unused NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback_flux has no effect without nest\\.feedback = defect" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback_flux=nest ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_relax_consistent_feedback_flux NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback_flux has no effect without nest\\.feedback = defect"
                         "!is not none, defect, relax" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=relax_consistent nest.feedback_flux=nest
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_relax_consistent_factor NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback_factor = -1: must be finite and > 0"
                         "!is not none, defect, relax" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=relax_consistent nest.feedback_factor=-1
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_inject_factor NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback_factor = 2 with nest\\.feedback = inject: must be finite, > 0 and <= 1" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=inject nest.feedback_factor=2 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_inject_mlmg NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback = inject needs solver\\.poisson_backend = gmres_mlmg or gmres_fft" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=inject solver.poisson_backend=mlmg ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_inject_periodic NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback = inject: nest\\.a spans the periodic outer direction y" --
                  COMMAND ${NESTS_OUTER} nest.names=a "nest.a.lo=400 0" "nest.a.hi=1200 1200" nest.feedback=inject
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_inject_feedback_flux NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback_flux has no effect without nest\\.feedback = defect" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=inject nest.feedback_flux=nest ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_feedback_relax_damping NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback = relax needs bc\\.rayleigh_fields without u, v and tke" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=relax ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_feedback_no_nests NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback = defect needs nest\\.names" --
                  COMMAND ${NESTS_OUTER} nest.feedback=defect ${STEER_TEST_AMREX_FLAGS})
    # inputs_abort: inputs_outer without mesh.max_grid_size and steady.stage, which these tests set.
    set(NESTS2_ABORT $<TARGET_FILE:steer> ${NESTS2_CASE}/inputs_abort)
    steer_add_test(NAME abort_nests_feedback_newton NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback = defect needs steady\\.stage = simplec \\(not simplec_newton\\)" --
                  COMMAND ${NESTS2_ABORT} ${NESTS_A} nest.feedback=defect steady.stage=simplec_newton ${STEER_TEST_AMREX_FLAGS})
    # A joint restart reads the joint record (Joint) in io.restart before anything runs:
    # records written here stand in for a joint run's checkpoint.
    set(JOINT_RECORDS ${CMAKE_CURRENT_BINARY_DIR}/joint_records)
    file(WRITE ${JOINT_RECORDS}/names/Joint "STEER_JOINT 1\nfeedback defect\nexchanges 5\nouter 0x1p+3\nnest other 0x1p+3 chk_other00010\n")
    file(WRITE ${JOINT_RECORDS}/iterations/Joint "STEER_JOINT 1\nfeedback defect\nexchanges 5\nouter 0x1p+3\nnest a 0x1p+3 chk_a00010\n")
    file(WRITE ${JOINT_RECORDS}/version/Joint "STEER_JOINT 4\n")
    file(WRITE ${JOINT_RECORDS}/missing/Joint "STEER_JOINT 1\nfeedback defect\nexchanges 5\nouter 0x1p+3\nnest a 0x1p+3 chk_a_missing00010\n")
    steer_add_test(NAME abort_nests_joint_restart_names NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "its joint record has the nests other, nest\\.names has a; a joint restart keeps the nests and their order" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=defect io.restart=${JOINT_RECORDS}/names ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_joint_restart_iterations NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "the joint run took 5 exchanges; steady\\.max_iterations = 5 leaves none" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=defect io.restart=${JOINT_RECORDS}/iterations
                          steady.max_iterations=5 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_joint_restart_version NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "its Joint file cannot be read \\(expected STEER_JOINT 1 to 3\\)" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=relax io.restart=${JOINT_RECORDS}/version ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_nests_joint_restart_missing NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "its joint record names nest checkpoints that are not here: chk_a_missing00010" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=defect io.restart=${JOINT_RECORDS}/missing
                          steady.max_iterations=100 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_steady_plot_interval_joint NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "steady\\.plot_interval > 0 is not supported with nest\\.names \\(a joint run\\)" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} steady.plot_interval=5 ${STEER_TEST_AMREX_FLAGS})
    # Nests_One_Process damps every field (the default bc.rayleigh_fields).
    steer_add_test(NAME abort_nests_feedback_damping NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback = defect needs bc\\.rayleigh_fields without u, v and tke" --
                  COMMAND ${NESTS_OUTER} ${NESTS_A} nest.feedback=defect ${STEER_TEST_AMREX_FLAGS})
    # 32 nest cells in x at an odd mesh.max_grid_size of 15: boxes of 11, 11 and 10 (an even size keeps them even).
    steer_add_test(NAME abort_nests_feedback_odd_boxes NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback = defect: nest\\.a splits into boxes with an odd number of cells" --
                  COMMAND ${NESTS2_ABORT} ${NESTS_A} nest.feedback=defect steady.stage=simplec "mesh.max_grid_size=15 12"
                          ${STEER_TEST_AMREX_FLAGS})
    # 4 outer cells in x: the source would keep no cell 2 cells from both faces; stops before the one-way runs.
    steer_add_test(NAME abort_nests_feedback_narrow NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "nest\\.feedback = defect: nest\\.a spans 4 outer cells in x; it needs at least 5" --
                  COMMAND $<TARGET_FILE:steer> ${NESTS2_CASE}/inputs_outer nest.names=a "nest.a.lo=400 300" "nest.a.hi=600 900"
                          nest.feedback=defect ${STEER_TEST_AMREX_FLAGS})
    # One-way nesting against a uniform fine run (Nest_Validation):
    # a 150 m hill in 3200 m x 2400 m. The smoke set
    # runs the whole domain on 100 m cells (the parent) and on 50 m cells (the
    # reference), and 50 m patches of half-width 400 and 600 m with four nest
    # faces. The 600 m patch must be within 0.2 % of U_ref of the reference
    # over the hill (RMS; measured 0.091 %), at most a quarter of its
    # parent's difference (measured 2.36 %), and not above the 400 m patch
    # (0.348 %). The nightly study is the README's: 25 m and 12.5 m
    # references, one nest at four sizes, the zone and the chain of three,
    # and D = 600 m on 1, 2 and 4 ranks, with targets T1 to T5. The smoke runs
    # have four boxes each (the parent, the reference and the 400 m patch on
    # two ranks) or six (the 600 m patch on three).
    set(NESTV_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_nest_validation)
    set(NESTV ${Python3_EXECUTABLE} ${NEST_VALID_CASE}/nest_validation.py)
    add_test(NAME rt_nest_validation_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import os, shutil, sys; [ (shutil.rmtree(d, ignore_errors=True), os.makedirs(d)) for d in sys.argv[1:] ]"
                     ${NESTV_DIR})
    set_tests_properties(rt_nest_validation_clean PROPERTIES LABELS "regression;smoke"
                         FIXTURES_SETUP nest_validation_clean)
    add_test(NAME rt_nest_validation_study_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import os, shutil, sys; [ (shutil.rmtree(d, ignore_errors=True), os.makedirs(d)) for d in sys.argv[1:] ]"
                     ${NESTV_DIR}_study)
    set_tests_properties(rt_nest_validation_study_clean PROPERTIES LABELS "nightly"
                         FIXTURES_SETUP nest_validation_study_clean)
    steer_add_test(NAME rt_nest_validation_parent NP 2 LABELS "regression;smoke" RUN_DIR ${NESTV_DIR}
                  FIXTURES_REQUIRED nest_validation_clean FIXTURES_SETUP nest_validation_parent
                  PREFIX ${NESTV} run par100 100 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_VALID_CASE}/inputs_hill_domain "mesh.max_grid_size=16 12"
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_validation_reference NP 2 LABELS "regression;smoke" RUN_DIR ${NESTV_DIR}
                  FIXTURES_REQUIRED nest_validation_clean FIXTURES_SETUP nest_validation_reference
                  PREFIX ${NESTV} run ref50 50 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_VALID_CASE}/inputs_hill_domain "mesh.max_grid_size=32 24"
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_validation_d400 NP 2 LABELS "regression;smoke" RUN_DIR ${NESTV_DIR}
                  FIXTURES_REQUIRED nest_validation_parent FIXTURES_SETUP nest_validation_d400
                  PREFIX ${NESTV} nest d400 par100 400 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_VALID_CASE}/inputs_hill_nest "mesh.max_grid_size=8"
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_validation_d600 NP 3 LABELS "regression;smoke" RUN_DIR ${NESTV_DIR}
                  FIXTURES_REQUIRED nest_validation_parent FIXTURES_SETUP nest_validation_d600
                  PREFIX ${NESTV} nest d600 par100 600 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_VALID_CASE}/inputs_hill_nest "mesh.max_grid_size=13 9"
                          ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_nest_validation_hill
             COMMAND ${NESTV} compare d600 ref50 par100 --rms-hill 2e-3 --ratio 0.25 --below d400
             WORKING_DIRECTORY ${NESTV_DIR})
    set_tests_properties(rt_nest_validation_hill PROPERTIES LABELS "regression;smoke"
                         FIXTURES_REQUIRED "nest_validation_reference;nest_validation_d400;nest_validation_d600")
    steer_add_test(NAME rt_nest_validation_study NP 4 LABELS "nightly" RUN_DIR ${NESTV_DIR}_study
                  FIXTURES_REQUIRED nest_validation_study_clean
                  PREFIX ${NESTV} study --
                  COMMAND $<TARGET_FILE:steer> -- ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_nest_validation_study PROPERTIES TIMEOUT 7200)
    # One-way patches around canonical shapes (Nest_Shapes):
    # the smoke set runs the cube of Building_Cube in a
    # patch. The whole domain on 10 m cells (the parent) and on 5 m cells
    # (the reference), and a 5 m patch of half-width 70 m with four nest
    # faces, the walls 55 m from them. The patch must be within 2 % of U_ref
    # of the reference around the cube (RMS; measured 1.394 %) and at most a
    # quarter of the parent's difference (measured 18.43 %). Each run has
    # four boxes on two ranks. The nightly study is the README's for the
    # hill, the escarpment, the cube and the plate, with the hill and the
    # cube on 1, 2 and 4 ranks; the ridge is left out (it misses T1 and T2,
    # README).
    set(NESTS_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_nest_shapes)
    set(NESTS ${Python3_EXECUTABLE} ${NEST_SHAPES_CASE}/nest_shapes.py)
    add_test(NAME rt_nest_shapes_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import os, shutil, sys; [ (shutil.rmtree(d, ignore_errors=True), os.makedirs(d)) for d in sys.argv[1:] ]"
                     ${NESTS_DIR})
    set_tests_properties(rt_nest_shapes_clean PROPERTIES LABELS "regression;smoke"
                         FIXTURES_SETUP nest_shapes_clean)
    add_test(NAME rt_nest_shapes_study_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import os, shutil, sys; [ (shutil.rmtree(d, ignore_errors=True), os.makedirs(d)) for d in sys.argv[1:] ]"
                     ${NESTS_DIR}_study)
    set_tests_properties(rt_nest_shapes_study_clean PROPERTIES LABELS "nightly"
                         FIXTURES_SETUP nest_shapes_study_clean)
    steer_add_test(NAME rt_nest_shapes_cube_parent NP 2 LABELS "regression;smoke" RUN_DIR ${NESTS_DIR}
                  FIXTURES_REQUIRED nest_shapes_clean FIXTURES_SETUP nest_shapes_cube_parent
                  PREFIX ${NESTS} run cube cube_par 10 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_SHAPES_CASE}/inputs_building_domain "mesh.max_grid_size=24 12"
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_shapes_cube_reference NP 2 LABELS "regression;smoke" RUN_DIR ${NESTS_DIR}
                  FIXTURES_REQUIRED nest_shapes_clean FIXTURES_SETUP nest_shapes_cube_reference
                  PREFIX ${NESTS} run cube cube_ref 5 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_SHAPES_CASE}/inputs_building_domain "mesh.max_grid_size=48 24"
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_shapes_cube_d70 NP 2 LABELS "regression;smoke" RUN_DIR ${NESTS_DIR}
                  FIXTURES_REQUIRED nest_shapes_cube_parent FIXTURES_SETUP nest_shapes_cube_d70
                  PREFIX ${NESTS} nest cube cube_d70 cube_par 70 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_SHAPES_CASE}/inputs_building_nest "mesh.max_grid_size=14"
                          ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_nest_shapes_cube
             COMMAND ${NESTS} compare cube cube_d70 cube_ref cube_par --rms-roi 2e-2 --ratio 0.25
             WORKING_DIRECTORY ${NESTS_DIR})
    set_tests_properties(rt_nest_shapes_cube PROPERTIES LABELS "regression;smoke"
                         FIXTURES_REQUIRED "nest_shapes_cube_reference;nest_shapes_cube_d70")
    # bc.nest_ratio: the same cube from a 20 m parent. A
    # 5 m patch at ratio 4 (half-widths 70 m by 60 m) and a chain of two
    # ratio-2 patches (20 m -> 10 m with half-widths 90 m by 100 m -> 5 m on
    # the same 70 m by 60 m) against the 5 m reference. Measured ROI RMS:
    # ratio 4 3.969 %, chain 2.598 %, parent 42.03 %; ratio 4 vs chain
    # 1.399 %. The ratio-4 patch on 1 and 4 ranks must match its 2-rank run
    # to 1e-8 of U_ref (the study's rank limit). Each run has four boxes.
    steer_add_test(NAME rt_nest_shapes_cube_parent20 NP 2 LABELS "regression;smoke" RUN_DIR ${NESTS_DIR}
                  FIXTURES_REQUIRED nest_shapes_clean FIXTURES_SETUP nest_shapes_cube_parent20
                  PREFIX ${NESTS} run cube cube_par20 20 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_SHAPES_CASE}/inputs_building_domain "mesh.max_grid_size=12 6"
                          ${STEER_TEST_AMREX_FLAGS})
    foreach(np 1 2 4)
        if(np EQUAL 2)
            set(_r4 cube_r4)
        else()
            set(_r4 cube_r4_np${np})
        endif()
        steer_add_test(NAME rt_nest_shapes_${_r4} NP ${np} LABELS "regression;smoke" RUN_DIR ${NESTS_DIR}
                      FIXTURES_REQUIRED nest_shapes_cube_parent20 FIXTURES_SETUP nest_shapes_${_r4}
                      PREFIX ${NESTS} nest cube ${_r4} cube_par20 70,60 --nest-ratio 4 --
                      COMMAND $<TARGET_FILE:steer> ${NEST_SHAPES_CASE}/inputs_building_nest "mesh.max_grid_size=14 12"
                              ${STEER_TEST_AMREX_FLAGS})
    endforeach()
    steer_add_test(NAME rt_nest_shapes_cube_c10 NP 2 LABELS "regression;smoke" RUN_DIR ${NESTS_DIR}
                  FIXTURES_REQUIRED nest_shapes_cube_parent20 FIXTURES_SETUP nest_shapes_cube_c10
                  PREFIX ${NESTS} nest cube cube_c10 cube_par20 90,100 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_SHAPES_CASE}/inputs_building_nest "mesh.max_grid_size=9 10"
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_nest_shapes_cube_chain NP 2 LABELS "regression;smoke" RUN_DIR ${NESTS_DIR}
                  FIXTURES_REQUIRED nest_shapes_cube_c10 FIXTURES_SETUP nest_shapes_cube_chain
                  PREFIX ${NESTS} nest cube cube_chain cube_c10 70,60 --
                  COMMAND $<TARGET_FILE:steer> ${NEST_SHAPES_CASE}/inputs_building_nest "mesh.max_grid_size=14 12"
                          ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_nest_shapes_cube_ratio4
             COMMAND ${NESTS} compare cube cube_r4 cube_ref cube_par20 --rms-roi 5e-2 --ratio 0.15
             WORKING_DIRECTORY ${NESTS_DIR})
    set_tests_properties(rt_nest_shapes_cube_ratio4 PROPERTIES LABELS "regression;smoke"
                         FIXTURES_REQUIRED "nest_shapes_cube_reference;nest_shapes_cube_r4")
    add_test(NAME rt_nest_shapes_cube_chain2
             COMMAND ${NESTS} compare cube cube_chain cube_ref cube_par20 --rms-roi 3.5e-2 --ratio 0.1
             WORKING_DIRECTORY ${NESTS_DIR})
    set_tests_properties(rt_nest_shapes_cube_chain2 PROPERTIES LABELS "regression;smoke"
                         FIXTURES_REQUIRED "nest_shapes_cube_reference;nest_shapes_cube_chain")
    add_test(NAME rt_nest_shapes_cube_ratio4_vs_chain
             COMMAND ${NESTS} compare cube cube_r4 cube_chain --rms-roi 2e-2
             WORKING_DIRECTORY ${NESTS_DIR})
    set_tests_properties(rt_nest_shapes_cube_ratio4_vs_chain PROPERTIES LABELS "regression;smoke"
                         FIXTURES_REQUIRED "nest_shapes_cube_r4;nest_shapes_cube_chain")
    foreach(np 1 4)
        add_test(NAME rt_nest_shapes_cube_ratio4_ranks${np}
                 COMMAND ${NESTS} compare cube cube_r4_np${np} cube_r4 --max-patch 1e-8
                 WORKING_DIRECTORY ${NESTS_DIR})
        set_tests_properties(rt_nest_shapes_cube_ratio4_ranks${np} PROPERTIES LABELS "regression;smoke"
                             FIXTURES_REQUIRED "nest_shapes_cube_r4;nest_shapes_cube_r4_np${np}")
    endforeach()
    steer_add_test(NAME rt_nest_shapes_study NP 4 LABELS "nightly" RUN_DIR ${NESTS_DIR}_study
                  FIXTURES_REQUIRED nest_shapes_study_clean
                  PREFIX ${NESTS} study --shapes hill,escarpment,cube,plate --ranks hill,cube --
                  COMMAND $<TARGET_FILE:steer> -- ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_nest_shapes_study PROPERTIES TIMEOUT 14400)
    # The Tucker wall distance on ERF's Neutral_Hill_2D mesh: ERF's
    # wall-distance checks (Tests/Discretization/Wall_Distance/check_walldist.py), and the field against
    # Gold/walldist_hill2d_plt00000, at double-precision tolerances (double
    # builds only).
    set(WALLDIST_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_walldist_hill2d)
    steer_add_test(NAME rt_walldist_hill2d NP 2 LABELS "regression;smoke" RUN_DIR ${WALLDIST_DIR}
                  FIXTURES_SETUP walldist_hill2d
                  PREFIX ${Python3_EXECUTABLE} ${WALLDIST_CASE}/check_walldist.py
                         --hmax 100 --half-width 500 --
                  COMMAND $<TARGET_FILE:wall_distance> ${WALLDIST_CASE}/inputs_walldist_hill2d
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_walldist_hill2d_matches NP 1 LABELS "regression;smoke"
                  RUN_DIR ${WALLDIST_DIR} FIXTURES_REQUIRED walldist_hill2d
                  COMMAND ${FCOMPARE} --rel_tol 1e-8 walldist_hill2d_plt00000
                          ${WALLDIST_CASE}/Gold/walldist_hill2d_plt00000)
endif()

# --- Boundary fluxes of a fixed log-law state ---------------------------------
# Double precision only (the gold is double).
if(STEER_PRECISION STREQUAL "DOUBLE")
    set(BC_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_bc_neutral_flat)
    steer_add_test(NAME rt_bc_neutral_flat NP 2 LABELS "regression;smoke" RUN_DIR ${BC_DIR}
                  FIXTURES_SETUP bc_neutral_flat
                  PREFIX ${Python3_EXECUTABLE} ${BC_CASE}/check_bc.py
                         --ustar 0.35 --z0 0.1 --direction 15 --dz 15.625 --
                  COMMAND $<TARGET_FILE:boundary_fluxes> ${BC_CASE}/inputs_bc_neutral_flat
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_bc_neutral_flat_matches NP 1 LABELS "regression;smoke"
                  RUN_DIR ${BC_DIR} FIXTURES_REQUIRED bc_neutral_flat
                  COMMAND ${FCOMPARE} --rel_tol 1e-10 bc_neutral_flat_plt00000
                          ${BC_CASE}/Gold/bc_neutral_flat_plt00000)
endif()

# --- The neutral log-law column with the k-L closure --------------------------
# Double precision only (the gold is double).
if(STEER_PRECISION STREQUAL "DOUBLE")
    set(CL_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_closure_column)
    steer_add_test(NAME rt_closure_column NP 2 LABELS "regression;smoke" RUN_DIR ${CL_DIR}
                  FIXTURES_SETUP closure_column
                  PREFIX ${Python3_EXECUTABLE} ${CLOSURE_CASE}/check_closure.py
                         --ustar 0.35 --z0 0.1 --direction 15 --dz 15.625 --
                  COMMAND $<TARGET_FILE:closure_column> ${CLOSURE_CASE}/inputs_closure_column
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_closure_column_matches NP 1 LABELS "regression;smoke"
                  RUN_DIR ${CL_DIR} FIXTURES_REQUIRED closure_column
                  COMMAND ${FCOMPARE} --rel_tol 1e-10 closure_column_plt00000
                          ${CLOSURE_CASE}/Gold/closure_column_plt00000)
endif()

# --- The SIMPLEC stage to steady ----------------------------------------------
# The 1-D neutral column driven by a pressure-gradient force: the steady
# verdict, u* = sqrt(F H) exactly, the wall law in the first cell, the log law
# within 1 % (second cell) and 2 % (lowest eight), the wall k, nu_t, a residual
# drop of six orders (the Driver history) and identical columns. Double
# precision only (six orders and 1e-8 are below single's floor); the restart
# chain below runs in both.
if(STEER_PRECISION STREQUAL "DOUBLE")
    # The closed form through the name: abl.drive = pressure_driven only checks this deck.
    steer_add_test(NAME rt_abl_pressure_driven NP 2 LABELS "regression;smoke"
                  PREFIX ${Python3_EXECUTABLE} ${COLUMN_CASE}/check_steady_column.py
                         --ustar 0.35 --z0 0.1 --force 1.225e-4 --height 1000 --dz 15.625 --orders 6 --
                  COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column abl.drive=pressure_driven
                          abl.theta=neutral ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_steady_column NP 2 LABELS "regression;smoke"
                  PREFIX ${Python3_EXECUTABLE} ${COLUMN_CASE}/check_steady_column.py
                         --ustar 0.35 --z0 0.1 --force 1.225e-4 --height 1000 --dz 15.625 --orders 6 --
                  COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column ${STEER_TEST_AMREX_FLAGS})
    # The column with the ground immersed (terrain.representation = immersed_forcing) in layer
    # k = 2 with solid fraction f: the exact wall stress u*^2 = F D (1e-5), the solid layers at
    # rest, the cells above within 1 % / 2.5 % of the log law, the cut cell at most a measured
    # margin above the log law at its centroid (README.md). f = 0 also runs the body-fitted column
    # of the fluid's height and matches it to 1e-6 (the old-vs-new check). About 30 s each on two
    # ranks. f = 0.99 does not reach the steady verdict (README.md, Not covered).
    steer_add_test(NAME rt_immersed_column_f0 NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${IMMERSED_COLUMN_CASE}/check_immersed_column.py --f 0 --cut-max 0.1
                         --body-fitted ${IMMERSED_COLUMN_CASE}/inputs_body_fitted_column --
                  COMMAND $<TARGET_FILE:steer> ${IMMERSED_COLUMN_CASE}/inputs_immersed_column turb.shear_stencil=central
                              ${STEER_TEST_AMREX_FLAGS})
    foreach(_case "0.3;1" "0.7;2.5" "0.9;6.5")
        list(GET _case 0 _f)
        list(GET _case 1 _cut)
        string(REPLACE "." "" _tag ${_f})
        steer_add_test(NAME rt_immersed_column_f${_tag} NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${IMMERSED_COLUMN_CASE}/check_immersed_column.py --f ${_f} --cut-max ${_cut} --
                      COMMAND $<TARGET_FILE:steer> ${IMMERSED_COLUMN_CASE}/inputs_immersed_column turb.shear_stencil=central
                              ${STEER_TEST_AMREX_FLAGS})
    endforeach()
    # The same columns with turb.shear_stencil = log_law (LogShear.H): the wall stress to 1e-5 as
    # above, the cut cell within 0.2 % of the log law on either side, the three cells above it
    # within 0.5 %, and their tke within 1 %, 1.5 % and 2 % of the local balance
    # u*^2 (1 - d/D) / Cmu0^2 (the central difference: +13 to +22 % in the first, the reason for the
    # option). f = 0 also runs the body-fitted column with the option and matches it to 1e-6: the
    # body-fitted and the immersed kernel of LogShear agree. About 30 s each on two ranks.
    steer_add_test(NAME rt_log_shear_column_f0 NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${IMMERSED_COLUMN_CASE}/check_immersed_column.py --f 0 --cut-max 0.2 --log-shear
                         --body-fitted ${IMMERSED_COLUMN_CASE}/inputs_body_fitted_column --
                  COMMAND $<TARGET_FILE:steer> ${IMMERSED_COLUMN_CASE}/inputs_immersed_column turb.shear_stencil=log_law
                          ${STEER_TEST_AMREX_FLAGS})
    # f = 0.9 solves the pressure to simplec.pressure_reltol = 1e-6: with the default 1e-3 each solve leaves a
    # uniform w near 1e-10 and the u and w residuals level off near 2e-8, above steady.residual_tol (README.md).
    foreach(_case "0.3;" "0.7;" "0.9;simplec.pressure_reltol=1e-6")
        list(GET _case 0 _f)
        list(SUBLIST _case 1 -1 _key)
        string(REPLACE "." "" _tag ${_f})
        steer_add_test(NAME rt_log_shear_column_f${_tag} NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${IMMERSED_COLUMN_CASE}/check_immersed_column.py --f ${_f} --cut-max 0.2 --log-shear --
                      COMMAND $<TARGET_FILE:steer> ${IMMERSED_COLUMN_CASE}/inputs_immersed_column turb.shear_stencil=log_law
                              ${_key} ${STEER_TEST_AMREX_FLAGS})
    endforeach()
    # The refusals of turb.shear_stencil.
    steer_add_test(NAME abort_shear_stencil_value NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "turb\\.shear_stencil = foo: must be central or log_law" --
                  COMMAND $<TARGET_FILE:steer> ${IMMERSED_COLUMN_CASE}/inputs_immersed_column terrain.flat_height=42.1875
                          turb.shear_stencil=foo ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_shear_stencil_buildings NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "turb\\.shear_stencil = log_law does not support buildings" --
                  COMMAND $<TARGET_FILE:steer> ${BUILDING_CUBE_CASE}/inputs_cube buildings.file=${BUILDING_CUBE_CASE}/cube.txt
                          turb.shear_stencil=log_law ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_shear_stencil_tucker NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "turb\\.shear_stencil = log_law needs turb\\.wall_distance = terrain_height" --
                  COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column turb.shear_stencil=log_law
                          turb.wall_distance=tucker ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME abort_shear_stencil_no_surface_layer NP 1 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "turb\\.shear_stencil = log_law needs bc\\.zlo = surface_layer" --
                  COMMAND $<TARGET_FILE:steer> ${IMMERSED_COLUMN_CASE}/inputs_abort_log_shear_wall ${STEER_TEST_AMREX_FLAGS})
    # A sloping immersed ground against the body-fitted mesh (Immersed_Ridge_2D/README.md), on
    # four ranks. The wind at 20, 40, 80 and 160 m above the ground, from the fluid cells only.
    # Wind along a ridge (slopes up to 18 degrees across the wind, no flow over the ridge): every
    # column within 2 % of the body-fitted far-field speed. Wind across a 100 m ridge: the crest
    # speed, the lee minimum and the rms within measured margins. Each test runs the body-fitted deck too.
    # The round hill (32 x 32 columns) is the nightly one: about 40 min with its reference.
    foreach(_pair "ridge;across;regression;--crest;4;--lee;16;--rms;8" "along;along;regression;--max;2;--rms;1.5"
                  "hill;hill;nightly;--crest;5;--lee;27;--rms;13")
        list(GET _pair 0 _tag)
        list(GET _pair 1 _wind)
        list(GET _pair 2 _label)
        list(SUBLIST _pair 3 -1 _limits)
        steer_add_test(NAME rt_immersed_${_tag}_vertical NP 4 LABELS "${_label}"
                      RUN_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_immersed_${_tag}
                      PREFIX ${Python3_EXECUTABLE} ${IMMERSED_RIDGE_CASE}/check_immersed_ridge.py --wind ${_wind}
                             ${_limits} --body-fitted ${IMMERSED_RIDGE_CASE}/inputs_body_fitted_${_tag} --
                      COMMAND $<TARGET_FILE:steer> ${IMMERSED_RIDGE_CASE}/inputs_immersed_${_tag} ${STEER_TEST_AMREX_FLAGS})
    endforeach()
    # The ridge across the wind with LU-SGS (steady.sweep = lusgs) in place of z-line Jacobi, every other key the
    # same: the same limits against the same body-fitted run, and u, w and k within --sweep percent of the z-line
    # Jacobi immersed run, whose log must name another sweep (both run again in this test's folder: three runs,
    # about 2.5 min on 4 ranks). The largest measured difference is 1.9e-5 %.
    steer_add_test(NAME rt_immersed_ridge_lusgs NP 4 LABELS "regression"
                  RUN_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_immersed_ridge_lusgs
                  PREFIX ${Python3_EXECUTABLE} ${IMMERSED_RIDGE_CASE}/check_immersed_ridge.py --wind across --variant lusgs
                         --crest 4 --lee 16 --rms 8 --body-fitted ${IMMERSED_RIDGE_CASE}/inputs_body_fitted_ridge
                         --reference-immersed ${IMMERSED_RIDGE_CASE}/inputs_immersed_ridge --sweep 2e-4 --
                  COMMAND $<TARGET_FILE:steer> ${IMMERSED_RIDGE_CASE}/inputs_immersed_ridge_lusgs ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_immersed_ridge_lusgs PROPERTIES TIMEOUT 1800)
    # The ridge across the wind with the lee turn (terrain.lee_turn = 0.25), every other key the same, against the
    # same body-fitted run, with tighter limits than rt_immersed_ridge_vertical in the lee: measured at 20 m, crest
    # +0.55 %, lee minimum -6.76 %, rms 3.43 % (without the lee turn +0.12 %, -10.4 % and 4.8 %, which fail the
    # lee and rms limits here). Two runs, about 8 min on 4 ranks.
    steer_add_test(NAME rt_immersed_ridge_lee NP 4 LABELS "regression"
                  RUN_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_immersed_ridge_lee
                  PREFIX ${Python3_EXECUTABLE} ${IMMERSED_RIDGE_CASE}/check_immersed_ridge.py --wind across --variant lee
                         --crest 2 --lee 8.5 --rms 4.2 --body-fitted ${IMMERSED_RIDGE_CASE}/inputs_body_fitted_ridge --
                  COMMAND $<TARGET_FILE:steer> ${IMMERSED_RIDGE_CASE}/inputs_immersed_ridge_lee ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_immersed_ridge_lee PROPERTIES TIMEOUT 1800)
    if(STEER_PYTHON_NUMPY)
        # An immersed flat ground between an inflow and an outflow face against the body-fitted
        # run (Immersed_Open_Faces/README.md), one rank per run: the ground on a layer's face
        # (solid fraction 0 and 1), in mid-layer (0.5), and in a layer that
        # terrain.small_volfrac = 0.1 turns solid (0.95), whose inflow faces must carry no wind.
        # Each run reaches the steady verdict, the outflow flux equals the inflow flux to 1e-6,
        # and u and tke in the outflow column are within 1.5 % and 8 % of the body-fitted column.
        add_test(NAME rt_immersed_open_faces
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Immersed_Open_Faces/sweep_flat.py
                         $<TARGET_FILE:steer> ${CMAKE_CURRENT_BINARY_DIR}/run/rt_immersed_open_faces --fresh --limits 0.6 2.5
                         steady.max_iterations=1000 ${STEER_TEST_AMREX_FLAGS} 0 0.5 0.9 0.99 1)
        set_tests_properties(rt_immersed_open_faces PROPERTIES LABELS "regression")
        # The same with terrain.small_volfrac = 0.1, the hybrid mesh's default: F = 0.5, 0.89 (the thinnest cut
        # cell it leaves open) and 0.95 (merged into the ground: solid inflow faces). Measured at 0.89: 0.29 %
        # and 1.27 %; with the wall stress halved on the outflow face (its rate 0 in the ghost column) 0.79 % and
        # 4.39 %, which fail these limits.
        add_test(NAME rt_immersed_open_faces_merged
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Immersed_Open_Faces/sweep_flat.py
                         $<TARGET_FILE:steer> ${CMAKE_CURRENT_BINARY_DIR}/run/rt_immersed_open_faces_merged --fresh
                         --limits 0.5 2 terrain.small_volfrac=0.1
                         steady.max_iterations=1000 ${STEER_TEST_AMREX_FLAGS} 0.5 0.89 0.95)
        set_tests_properties(rt_immersed_open_faces_merged PROPERTIES LABELS "regression")
        # The same channel with the face options the case above does not set, at F = 0.5 (a cut cell) and
        # 0.95 (merged into the ground, solid inflow faces): a lateral sponge, a power-law inflow, no-slip
        # side walls with a wall velocity, and a Rayleigh layer at an absolute height (measured from the
        # terrain's zero on both meshes). The side walls make the outflow column differ from the log law
        # near the wall; their limits are 3 % and 15 % (measured 2.3 % and 13.2 % at F = 0.5).
        set(OPEN_FACE_OPTIONS
            "sponge|1.5|8|bc.sponge_width=320|bc.sponge_strength=0.05"
            "power_law|1.5|8|bc.inflow_profile=power_law|bc.inflow_ustar=|bc.inflow_z0=|bc.inflow_speed=8|bc.inflow_zref=10|bc.inflow_alpha=0.143"
            "wall_velocity|3|15|mesh.is_periodic=0 0 0|bc.ylo=no_slip_wall|bc.yhi=no_slip_wall|bc.ylo_wall_velocity=8 0 0|bc.yhi_wall_velocity=8 0 0"
            "rayleigh_absolute|1.5|8|bc.rayleigh_zdamp=700|bc.rayleigh_dampcoef=0.05|bc.rayleigh_fields=u v w tke")
        foreach(opt IN LISTS OPEN_FACE_OPTIONS)
            string(REPLACE "|" ";" parts "${opt}")
            list(POP_FRONT parts name du dk)
            add_test(NAME rt_immersed_open_faces_${name}
                     COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Immersed_Open_Faces/sweep_flat.py
                             $<TARGET_FILE:steer> ${CMAKE_CURRENT_BINARY_DIR}/run/rt_immersed_open_faces_${name} --fresh
                             --limits ${du} ${dk} terrain.small_volfrac=0.1 steady.max_iterations=1000
                             ${parts} ${STEER_TEST_AMREX_FLAGS} 0.5 0.95)
            set_tests_properties(rt_immersed_open_faces_${name} PROPERTIES LABELS "regression")
        endforeach()
        # A step of the roughness length (bc.surface_z0_file: 0.03 m, then 0.3 m from x = 1120 m, inside a
        # box) under a flat ground between an inflow and an outflow face (Immersed_Roughness_Step/README.md):
        # the immersed ground on a layer's face and in mid-layer (solid fraction 0, 0.3, 0.7) and the
        # hybrid mesh's ground on the lower face and in the first layer, against the body-fitted run with
        # the same map, the runs on 1, 2 and 4 ranks in turn. Each run reaches the steady verdict; u is
        # within 4 % in every column (measured 1.3 %), tke within 18 % away from the step (10.8 %) and
        # within 13 % in the wall cells (10.6 %); the map changes u of the body-fitted run by 25 %.
        if(STEER_MPI)
            string(JOIN " " _step_launch ${MPIEXEC_EXECUTABLE} ${MPIEXEC_PREFLAGS} ${_extra_mpiexec} ${MPIEXEC_NUMPROC_FLAG})
            set(_step_mpi --mpi "${_step_launch}")
        else()
            set(_step_mpi "")
        endif()
        add_test(NAME rt_immersed_roughness_step
                 COMMAND ${Python3_EXECUTABLE} ${ROUGHNESS_STEP_CASE}/check_roughness_step.py
                         $<TARGET_FILE:steer> ${CMAKE_CURRENT_BINARY_DIR}/run/rt_immersed_roughness_step --fresh
                         --limits 4 18 13 ${_step_mpi} turb.shear_stencil=log_law terrain.small_volfrac=0.1
                         ${STEER_TEST_AMREX_FLAGS})
        set_tests_properties(rt_immersed_roughness_step PROPERTIES LABELS "regression" TIMEOUT 900
                             ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
        if(STEER_MPI)
            set_tests_properties(rt_immersed_roughness_step PROPERTIES PROCESSORS 4)
        endif()
        # The forest canopy cases over an immersed ground and on a hybrid mesh (Immersed_Canopy/README.md):
        # the decks of Homogeneous_Canopy, Forest_Edge and Forested_Hill as they are (body-fitted), with
        # the ground immersed at solid fraction 0, 0.3 and 0.7 of a layer, and on the hybrid mesh, the
        # runs on 2, 4 and 1 ranks in turn. Each run reaches the steady verdict; u and tke are compared
        # with the body-fitted run at equal height above the ground, and the canopy's drag integral over
        # the fluid cells of each column equals the body-fitted one. The limits are 1.5 to 2.2 times the
        # measured differences (README.md). The edge and the hill take 15 to 20 minutes each.
        set(IMMERSED_CANOPY_OPTIONS "homogeneous|regression|0.5|1|1|900" "edge|nightly|3|13|5|3600" "hill|nightly|5|7|28|3600")
        foreach(opt IN LISTS IMMERSED_CANOPY_OPTIONS)
            string(REPLACE "|" ";" parts "${opt}")
            list(POP_FRONT parts name label du dk dktop timeout)
            add_test(NAME rt_immersed_canopy_${name}
                     COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Immersed_Canopy/check_immersed_canopy.py
                             $<TARGET_FILE:steer> ${CMAKE_CURRENT_BINARY_DIR}/run/rt_immersed_canopy_${name} --fresh
                             --cases ${name} --limits ${du} ${dk} ${dktop} ${_step_mpi} turb.realizability=0.309 turb.nut_relax=0.5
                             turb.shear_stencil=log_law turb.face_mean=logarithmic terrain.small_volfrac=0.1 steady.max_iterations=30000
                             ${STEER_TEST_AMREX_FLAGS})
            set_tests_properties(rt_immersed_canopy_${name} PROPERTIES LABELS "${label}" TIMEOUT ${timeout}
                                 ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
            if(STEER_MPI)
                set_tests_properties(rt_immersed_canopy_${name} PROPERTIES PROCESSORS 4)
            endif()
        endforeach()
        # A real terrain immersed between two inflow and two outflow faces against the mesh that
        # follows it (Real_Terrain/Immersed_Terrain_Cases/README.md): the Askervein pair of that
        # folder on 32 x 32 columns, four ranks. Both runs reach the steady verdict; the speed at
        # 10 m above the ground differs by a measured margin (the limits detect a change).
        set(IMMERSED_CASES ${CMAKE_CURRENT_SOURCE_DIR}/Real_Terrain/Immersed_Terrain_Cases)
        steer_add_test(NAME rt_immersed_askervein_coarse NP 4 LABELS "nightly"
                      PREFIX ${Python3_EXECUTABLE} ${IMMERSED_CASES}/check_coarse_pair.py
                             --body-fitted ${IMMERSED_CASES}/inputs_askervein_210_body_fitted --n-cell "32 32"
                             --agl 10 --z0 0.03 --border 1000 --rms 22 --top 52
                             --key terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                             --key mesh.zlevels_file=${IMMERSED_CASES}/zlevels_askervein.txt --
                      COMMAND $<TARGET_FILE:steer> ${IMMERSED_CASES}/inputs_askervein_210_immersed mesh.max_grid_size=16
                              ${STEER_TEST_AMREX_FLAGS})
        # 4.5 minutes on an idle laptop, up to 50 on a loaded one (the immersed run takes 401 iterations).
        set_tests_properties(rt_immersed_askervein_coarse PROPERTIES TIMEOUT 3600)
    endif()
    # The iteration table's columns (io.iteration_log = table) on the flat ABL,
    # whose second row has all six residuals non-zero and distinct: the row
    # pins which residual sits in which column (u, v, w, tke, theta, p), the
    # line solver and r = 1 of the reference hold. Row 1 has w = p = 0. The
    # values are those of the "full" line (res in the order u v w p theta tke)
    # on main at 438ad71, with the plain local step (steady.dtau_floor = 0:
    # the floor moves row 2's values); p to three digits (it is small after one
    # iteration). Only the early rows are pinned: the iteration count of the
    # verdict may move with the compiler's multiply-adds. About 15 s on two
    # ranks.
    steer_add_test(NAME rt_iteration_table_columns NP 2 LABELS "regression"
                  PREFIX ${EXPECT_ABORT} --success "steer: steady after [0-9]+ iterations"
                         "(?m)^     1  1\\.000e\\+00  zjacobi      2\\.630e-03  3\\.099e-03  0\\.000e\\+00  4\\.308e\\+00  2\\.688e-03  0\\.000e\\+00  1\\.000e\\+00"
                         "(?m)^     2  1\\.000e\\+00  zjacobi      2\\.562e-03  3\\.072e-03  1\\.382e-03  2\\.536e\\+00  1\\.206e-03  7\\.6[0-9][0-9]e-06  1\\.000e\\+00" --
                  COMMAND $<TARGET_FILE:steer> ${FLAT_CASE}/inputs_steady_neutral_flat io.write_plotfile=0 io.write_checkpoint=0
                          steady.dtau_floor=0 ${STEER_TEST_AMREX_FLAGS})
    # The column with turb.kappa and turb.Cmu0 off their defaults: the wall
    # model and the inflow profile take the closure's constants, so the first
    # cell is on the wall law with kappa = 0.40 and the wall k is u*^2/0.55^2.
    # Before, they kept 0.41 and 0.5562 (2.4 % and 2.2 % off). The pair is
    # chosen inside the swept range kappa 0.38-0.42, Cmu0 0.53-0.58, where the
    # discretization checks (log law over k < 8 within 2 %, nu_t within 6 %)
    # keep their margin; the wall law and wall k hold to round-off there.
    steer_add_test(NAME rt_steady_column_constants NP 2 LABELS "regression;smoke"
                  PREFIX ${Python3_EXECUTABLE} ${COLUMN_CASE}/check_steady_column.py
                         --ustar 0.35 --z0 0.1 --force 1.225e-4 --height 1000 --dz 15.625 --orders 6
                         --kappa 0.40 --cmu0 0.55 --
                  COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column turb.kappa=0.40
                          turb.Cmu0=0.55 ${STEER_TEST_AMREX_FLAGS})
    # The rough column (z0 = 0.5 m, 1 m layers, the first
    # centre below (e - 1) z0). The default floor follows the log law in the
    # first cell, and the profile of the shallow column's stress u*^2 (1 - z/H)
    # above it; the floor one (the earlier form, m = 1) gives 1/ln 2 = 1.44 times
    # the log law's speed in the first cell.
    steer_add_test(NAME rt_steady_column_rough NP 2 LABELS "regression;smoke"
                  PREFIX ${Python3_EXECUTABLE} ${COLUMN_CASE}/check_steady_column.py
                         --ustar 0.3535533905932738 --z0 0.5 --force 1.953125e-3 --height 64 --dz 1 --orders 6
                         --stress-profile --
                  COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column_rough ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_steady_column_rough_floor_one NP 2 LABELS "regression;smoke"
                  PREFIX ${Python3_EXECUTABLE} ${COLUMN_CASE}/check_steady_column.py
                         --ustar 0.3535533905932738 --z0 0.5 --force 1.953125e-3 --height 64 --dz 1 --orders 6
                         --floor one --
                  COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column_rough
                          bc.surface_denominator_floor=one ${STEER_TEST_AMREX_FLAGS})
endif()
# A restart continues the stage bit for bit: 40 iterations, continued to 80
# from the checkpoint (the driver and closure histories), against 80 straight.
set(SCR_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_steady_column_restart)
steer_add_test(NAME rt_steady_column_restart_first NP 2 LABELS "regression;smoke" RUN_DIR ${SCR_DIR}
              FIXTURES_SETUP steady_column_first
              COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column_restart steady.max_iterations=40
                      init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_steady_column_restart_continued NP 2 LABELS "regression;smoke" RUN_DIR ${SCR_DIR}
              FIXTURES_REQUIRED steady_column_first FIXTURES_SETUP steady_column_continued
              COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column_restart steady.max_iterations=80
                      io.restart=steady_column_restart_chk00040 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_steady_column_restart_straight NP 2 LABELS "regression;smoke" RUN_DIR ${SCR_DIR}/straight
              FIXTURES_SETUP steady_column_straight
              COMMAND $<TARGET_FILE:steer> ${COLUMN_CASE}/inputs_steady_column_restart steady.max_iterations=80
                      init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_steady_column_restart_matches NP 1 LABELS "regression;smoke" RUN_DIR ${SCR_DIR}
              FIXTURES_REQUIRED steady_column_continued steady_column_straight
              COMMAND ${FCOMPARE} --rel_tol 1e-14 --abs_tol 1e-300 steady_column_restart_plt00080
                      straight/steady_column_restart_plt00080)
# The same over terrain: the 2-D hill, 5 iterations continued to 10 from the
# checkpoint against 10 straight, bit for bit. The restart restores valid
# points only, and the first step's local dtau reads the u and v ghosts below
# the ground and above the top (Omega at those faces, z_x u_f != 0 on the
# slope), so the stage fills the ghosts first (SimplecStage::init). Without
# that fill the runs differed by up to 8.5e-4 (v, relative); with it but a
# fill that is not a fixed point (the wall model read the ground w face the
# fill then rewrites), by 1.5e-12.
set(SHR_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_steady_hill2d_restart)
steer_add_test(NAME rt_steady_hill2d_restart_first NP 2 LABELS "regression;smoke" RUN_DIR ${SHR_DIR}
              FIXTURES_SETUP steady_hill2d_first
              COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_restart steady.max_iterations=5
                      init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_steady_hill2d_restart_continued NP 2 LABELS "regression;smoke" RUN_DIR ${SHR_DIR}
              FIXTURES_REQUIRED steady_hill2d_first FIXTURES_SETUP steady_hill2d_continued
              COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_restart steady.max_iterations=10
                      io.restart=steady_hill2d_restart_chk00005 ${STEER_TEST_AMREX_FLAGS})
# steady.probes_file, a row per iteration, and its restart (check_steady_probes.py).
# Double precision: the check wants theta off its first guess of 300 K after one iteration.
if(STEER_PRECISION STREQUAL "DOUBLE")
    steer_add_test(NAME rt_steady_hill2d_probes NP 2 LABELS "regression;smoke"
                  PREFIX ${Python3_EXECUTABLE} ${HILL2D_CASE}/check_steady_probes.py --
                  COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_restart ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_steady_hill2d_probes PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
endif()
# steady.plot_interval: a plotfile every so many iterations (check_plot_interval.py): the files of iterations 5, 10
# and 12, the one of iteration 10 byte for byte a 10-iteration run's last, and the run byte for byte the run
# without the key. Its refusals follow.
steer_add_test(NAME rt_steady_hill2d_plot_interval NP 2 LABELS "regression;smoke"
              PREFIX ${Python3_EXECUTABLE} ${HILL2D_CASE}/check_plot_interval.py --
              COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_restart ${STEER_TEST_AMREX_FLAGS})
set_tests_properties(rt_steady_hill2d_plot_interval PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
steer_add_test(NAME abort_steady_plot_interval_negative NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.plot_interval = -1: must be 0 \\(off\\) or >= 1" --
              COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_restart steady.plot_interval=-1
                      steady.max_iterations=1 init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_steady_plot_interval_no_plotfile NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.plot_interval > 0 needs io\\.write_plotfile = 1" --
              COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_restart steady.plot_interval=5
                      io.write_plotfile=0 steady.max_iterations=1 init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_steady_plot_interval_sequencing NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.plot_interval > 0 is not supported with steady\\.sequencing = 1" --
              COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_restart steady.plot_interval=5
                      steady.sequencing=1 steady.max_iterations=1 init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_steady_plot_interval_no_stage NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "steady\\.plot_interval has no effect without steady\\.stage = simplec" --
              COMMAND $<TARGET_FILE:steer> ${PV_CASE}/inputs_rows steady.plot_interval=5 ${STEER_TEST_AMREX_FLAGS})
# An unsteady checkpoint (two steps of 60 s) and the refusals of a restart from
# it: another averaging start, and a stop time not after the checkpoint's.
set(UNSTEADY_CHK_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_unsteady_hill2d_chk)
set(UNSTEADY_PROBES_DIR ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Unsteady_Hill_2D)
steer_add_test(NAME rt_unsteady_hill2d_chk NP 2 LABELS "regression;smoke" RUN_DIR ${UNSTEADY_CHK_DIR}
              FIXTURES_SETUP unsteady_hill2d_chk
              PREFIX ${EXPECT_ABORT} --success "steer: wrote chk00096" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} unsteady.stop_time=120 unsteady.dt=60 init.first_guess=profile
                      unsteady.probes_file=${UNSTEADY_PROBES_DIR}/probes_hill2d.txt ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_unsteady_restart_average_start NP 2 LABELS "regression;smoke" RUN_DIR ${UNSTEADY_CHK_DIR}/avg
              FIXTURES_REQUIRED unsteady_hill2d_chk
              PREFIX ${EXPECT_ABORT} "unsteady\\.average_start = 30 s differs from the checkpoint's 0 s" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} io.restart=../chk00096 unsteady.stop_time=600 unsteady.dt=60
                      unsteady.average_start=30 io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_unsteady_restart_past_stop NP 2 LABELS "regression;smoke" RUN_DIR ${UNSTEADY_CHK_DIR}/stop
              FIXTURES_REQUIRED unsteady_hill2d_chk
              PREFIX ${EXPECT_ABORT} "the checkpoint is at t = 120 s, not before unsteady\\.stop_time = 120 s" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} io.restart=../chk00096 unsteady.stop_time=120 unsteady.dt=60
                      io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
# A restart with other probes than the checkpoint's run: its probe file (found
# through io.plot_file, so it runs in the fixture's directory) has another
# header. The refusal comes before any write, so the fixture's files stay.
steer_add_test(NAME abort_unsteady_restart_probes NP 2 LABELS "regression;smoke" RUN_DIR ${UNSTEADY_CHK_DIR}
              FIXTURES_REQUIRED unsteady_hill2d_chk
              PREFIX ${EXPECT_ABORT} "was written for other probes \\(its header differs\\)" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} io.restart=chk00096 unsteady.stop_time=600 unsteady.dt=60
                      unsteady.probes_file=${UNSTEADY_PROBES_DIR}/probes_restart_hill2d.txt
                      io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
# The time-mean option of the plotfile column reader (askervein_lines.py
# sample --mean, rushil.py compare --mean):
# five steps of 60 s with a plotfile each and the averages from t = 0, so the
# last plotfile's u_mean, v_mean are the mean of the five fields. The run
# directory is emptied first: a plotfile of an earlier run would enter the mean.
# The clean step also writes the deck with two cells in y (inputs_two_in_y): the
# mast sampler interpolates between four columns.
if(STEER_PRECISION STREQUAL "DOUBLE")
    set(URANS_MEAN_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_urans_mean_option)
    add_test(NAME rt_urans_mean_option_clean
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Real_Terrain/URANS_Averages/check_mean_option.py
                --prepare ${URANS_MEAN_DIR} ${UNSTEADY_DECK})
    set_tests_properties(rt_urans_mean_option_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP urans_mean_clean)
    steer_add_test(NAME rt_urans_mean_option_run NP 2 LABELS "regression;smoke" RUN_DIR ${URANS_MEAN_DIR}
                  FIXTURES_REQUIRED urans_mean_clean FIXTURES_SETUP urans_mean_run
                  COMMAND $<TARGET_FILE:steer> inputs_two_in_y unsteady.stop_time=300 unsteady.dt=60 unsteady.average_start=0
                          unsteady.plot_interval=1 init.first_guess=profile io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_urans_mean_option
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Real_Terrain/URANS_Averages/check_mean_option.py
                ${URANS_MEAN_DIR} unsteady_hill2d_plt)
    set_tests_properties(rt_urans_mean_option PROPERTIES LABELS "regression;smoke" FIXTURES_REQUIRED urans_mean_run)
endif()
# An unsteady run restarted from the steady run's checkpoint: two steps of 60 s
# from its state, the driver history continued (TimeDriver.H).
steer_add_test(NAME rt_unsteady_hill2d_from_steady NP 2 LABELS "regression;smoke" RUN_DIR ${SHR_DIR}/unsteady
              FIXTURES_REQUIRED steady_hill2d_first
              PREFIX ${EXPECT_ABORT} --success "restarted from \\.\\./steady_hill2d_restart_chk00005"
                     "steer: unsteady: 2 physical steps to t = 120 s" --
              COMMAND $<TARGET_FILE:steer> ${UNSTEADY_DECK} io.restart=../steady_hill2d_restart_chk00005
                      unsteady.stop_time=120 unsteady.dt=60 io.write_checkpoint=0 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_steady_hill2d_restart_straight NP 2 LABELS "regression;smoke" RUN_DIR ${SHR_DIR}/straight
              FIXTURES_SETUP steady_hill2d_straight
              COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_restart steady.max_iterations=10
                      init.first_guess=profile ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_steady_hill2d_restart_matches NP 1 LABELS "regression;smoke" RUN_DIR ${SHR_DIR}
              FIXTURES_REQUIRED steady_hill2d_continued steady_hill2d_straight
              COMMAND ${FCOMPARE} --rel_tol 1e-14 --abs_tol 1e-300 steady_hill2d_restart_plt00010
                      straight/steady_hill2d_restart_plt00010)
# The 2-D hill with Coriolis, run twice on the same two ranks and layout: the
# plotfiles and the turbulence plotfiles (which carry the residual fields and
# the wall state) identical at zero tolerance. The Coriolis coupling takes a
# horizontal mean of the other residual per level; before #60 that
# mean added every face atomically into one address per level, an order that
# can change from run to run on a GPU. On a CPU two runs are identical either
# way; the test is there for the nightly H100 job (tools/kestrel/nightly_gpu.sh),
# which runs every smoke test. 40 iterations, from inputs_steady_hill2d_restart
# (inputs_steady_hill2d without the iteration cap; the same Coriolis case).
set(CRP_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_coriolis_repeat)
# Both run directories start empty (as smoke_clean).
add_test(NAME rt_coriolis_repeat_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); [os.makedirs(os.path.join(sys.argv[1], d)) for d in ('first', 'second')]"
                 ${CRP_DIR})
set_tests_properties(rt_coriolis_repeat_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP coriolis_repeat_clean)
foreach(run first second)
    steer_add_test(NAME rt_coriolis_repeat_${run} NP 2 LABELS "regression;smoke" RUN_DIR ${CRP_DIR}/${run}
                  FIXTURES_REQUIRED coriolis_repeat_clean FIXTURES_SETUP coriolis_repeat_${run}
                  COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_restart steady.max_iterations=40
                          init.first_guess=profile io.turb_plot_file=steady_hill2d_restart_turb
                          ${STEER_TEST_AMREX_FLAGS})
endforeach()
foreach(kind plt turb)
    steer_add_test(NAME rt_coriolis_repeat_${kind}_matches NP 1 LABELS "regression;smoke" RUN_DIR ${CRP_DIR}
                  FIXTURES_REQUIRED coriolis_repeat_first coriolis_repeat_second
                  COMMAND ${FCOMPARE} --rel_tol 0 --abs_tol 0 first/steady_hill2d_restart_${kind}00040
                          second/steady_hill2d_restart_${kind}00040)
endforeach()
# The column's target wind carried into the 3-D run (init.column_target_*), neutral and with a
# stable column (L = 1000 m) whose flux and theta the run takes (bc.surface_stability = heat_flux). The 3-D wind at
# 10 m is the target to 0.5 % and, stable, the 3-D surface's L is 1000 m to 2 %.
# Tests/Canonical_RANS/Column_Target/check_column_target.py.
set(COLUMN_TARGET_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Column_Target)
steer_add_test(NAME rt_column_target NP 1 LABELS "regression"
              PREFIX ${Python3_EXECUTABLE} ${COLUMN_TARGET_CASE}/check_column_target.py --target 8 --height 10 --z0 0.1 --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_TARGET_CASE}/inputs_column_target ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_column_target_mol NP 1 LABELS "regression"
              PREFIX ${Python3_EXECUTABLE} ${COLUMN_TARGET_CASE}/check_column_target.py --target 8 --height 10 --z0 0.1
                     --mol 1000 --table column_target_mol_table.dat --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_TARGET_CASE}/inputs_column_target init.column_mol=1000
                      bc.surface_stability=heat_flux io.column_guess_file=column_target_mol_table.dat
                      ${STEER_TEST_AMREX_FLAGS})
# A cooled surface in the time-marching column (init.column_stability = surface_cooling), Tests/Canonical_RANS/
# Column_Cooling: the rate given (the surface temperature at the end is 265 K + rate t / 3600, and the surface
# buoyancy flux inside the GABLS1 LES range of Beare et al. 2006), and an Obukhov length
# of 100 m with 6 m/s at 79.6875 m (a cell centre) reached together by the rate search and the held finish, the 3-D
# run taking the column's flux. check_column_cooling.py.
set(COLUMN_COOLING_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Column_Cooling)
steer_add_test(NAME rt_column_cooling_rate NP 1 LABELS "regression;smoke"
              PREFIX ${Python3_EXECUTABLE} ${COLUMN_COOLING_CASE}/check_column_cooling.py --theta-s0 265 --time 32400
                     --rate -0.25 --gabls1 263.5 --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_COOLING_CASE}/inputs_column_cooling ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_column_cooling_mol_target NP 1 LABELS "regression;smoke"
              PREFIX ${Python3_EXECUTABLE} ${COLUMN_COOLING_CASE}/check_column_cooling.py --theta-s0 265 --time 32400
                     --mol 100 --target 6 --height 79.6875 --table column_cooling_mol_table.dat --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_COOLING_CASE}/inputs_column_cooling_mol ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_column_cooling_steady NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "init\\.column_stability = surface_cooling needs init\\.column_time > 0" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_TARGET_CASE}/inputs_column_target init.column_stability=surface_cooling
                      init.column_surface_theta=300 init.column_cooling_rate=-1 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_column_finish_value NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "init\\.column_finish = held: must be none or hold_theta" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_COOLING_CASE}/inputs_column_cooling init.column_finish=held
                      ${STEER_TEST_AMREX_FLAGS})
# The held time-marching column with a given Obukhov length (Tests/Canonical_RANS/Column_Held_Length): an unstable
# surface (L = -200 m) marched 3 h over an inversion, theta held, a target wind, the 3-D run taking the column's flux.
# check_column_held_length.py.
set(COLUMN_HELD_LENGTH_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Column_Held_Length)
steer_add_test(NAME rt_column_held_length NP 1 LABELS "regression;smoke"
              PREFIX ${Python3_EXECUTABLE} ${COLUMN_HELD_LENGTH_CASE}/check_column_held_length.py --mol -200 --time 10800
                     --sounding 0,300,200,300,250,305,400,305.45 --target 6 --height 79.6875 --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_HELD_LENGTH_CASE}/inputs_column_held_length ${STEER_TEST_AMREX_FLAGS})
# The same column stopped at a first-cell theta (init.column_stop_theta = 300.8 K): the march ends at the first step
# whose first cell has reached it (490 s), with the target wind; the held finish, the flux and the wind as above.
# check_column_held_length.py --stop. A stop the first cell has at t = 0, one it does not reach in the march, a stable
# L (on Column_Target's deck) and 0 stop the run, naming the inputs.
steer_add_test(NAME rt_column_stop_theta NP 1 LABELS "regression;smoke"
              PREFIX ${Python3_EXECUTABLE} ${COLUMN_HELD_LENGTH_CASE}/check_column_held_length.py --mol -200 --time 10800
                     --sounding 0,300,200,300,250,305,400,305.45 --target 6 --height 79.6875 --stop 300.8 --stop-time 490 --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_HELD_LENGTH_CASE}/inputs_column_held_length init.column_stop_theta=300.8
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_column_stop_theta_at_start NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "init\\.column_stop_theta = 300 K is reached at t = 0" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_HELD_LENGTH_CASE}/inputs_column_held_length init.column_stop_theta=300
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_column_stop_theta_not_reached NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "at t = 10800 s \\(init\\.column_time\\) is below init\\.column_stop_theta = 303 K" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_HELD_LENGTH_CASE}/inputs_column_held_length init.column_stop_theta=303
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_column_stop_theta_stable NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "init\\.column_stop_theta needs init\\.column_stability = mol with init\\.column_mol < 0" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_TARGET_CASE}/inputs_column_target init.column_stop_theta=300.8
                      init.column_stability=mol init.column_mol=200 init.column_time=600 init.column_finish=hold_theta
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_column_stop_theta_zero NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "init\\.column_stop_theta" "finite and > 0" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_HELD_LENGTH_CASE}/inputs_column_held_length init.column_stop_theta=0
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_column_finish_neutral NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "init\\.column_finish = hold_theta with the neutral surface" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_TARGET_CASE}/inputs_column_target init.column_time=600
                      init.column_finish=hold_theta ${STEER_TEST_AMREX_FLAGS})
# bc.inflow_profile = column (Tests/Canonical_RANS/Column_Inflow): the single run solves its own column with the
# target wind and takes it as the inflow faces' profile, with the adjusted geostrophic wind. Its column is the
# periodic column run's to the last bit (the two tables, written in %.17g) with the same wind (the logs, %.9g); its
# checkpoint holds the column and the wind; 2 iterations and a restart to 4 match 4 straight iterations to the last
# bit (fcompare, zero tolerances, both on two ranks); a checkpoint without the record is refused.
set(COLUMN_INFLOW_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Column_Inflow)
set(COLUMN_INFLOW_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_column_inflow)
add_test(NAME rt_column_inflow_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); [os.makedirs(os.path.join(sys.argv[1], d)) for d in ('two', 'one', 'restart')]"
                 ${COLUMN_INFLOW_DIR})
set_tests_properties(rt_column_inflow_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP column_inflow_clean)
steer_add_test(NAME rt_column_inflow_two_run NP 2 LABELS "regression;smoke" RUN_DIR ${COLUMN_INFLOW_DIR}/two
              FIXTURES_REQUIRED column_inflow_clean FIXTURES_SETUP column_inflow_two
              PREFIX ${EXPECT_ABORT} --success --log ${COLUMN_INFLOW_DIR}/two/run.log "steer: not steady after 1 iterations" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_INFLOW_CASE}/inputs_column ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_column_inflow_one_run NP 2 LABELS "regression;smoke" RUN_DIR ${COLUMN_INFLOW_DIR}/one
              FIXTURES_REQUIRED column_inflow_clean FIXTURES_SETUP column_inflow_one
              PREFIX ${EXPECT_ABORT} --success --log ${COLUMN_INFLOW_DIR}/one/run.log
                     "steer: inflow faces: the converged column \\(bc\\.inflow_profile = column\\), 33 rows, z0 0\\.05 m, with the target wind's forcing"
                     "steer: not steady after 4 iterations" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_INFLOW_CASE}/inputs_inflow_column steady.max_iterations=4
                      ${STEER_TEST_AMREX_FLAGS})
add_test(NAME rt_column_inflow_same_column
         COMMAND ${Python3_EXECUTABLE} ${COLUMN_INFLOW_CASE}/check_inflow_column.py same-column
                 two/two_run_inflow.txt two/run.log one/one_run_inflow.txt one/run.log
         WORKING_DIRECTORY ${COLUMN_INFLOW_DIR})
add_test(NAME rt_column_inflow_record
         COMMAND ${Python3_EXECUTABLE} ${COLUMN_INFLOW_CASE}/check_inflow_column.py record
                 one/chk00004 one/one_run_inflow.txt one/run.log 0.05
         WORKING_DIRECTORY ${COLUMN_INFLOW_DIR})
set_tests_properties(rt_column_inflow_same_column rt_column_inflow_record PROPERTIES LABELS "regression;smoke"
                     FIXTURES_REQUIRED "column_inflow_two;column_inflow_one" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
steer_add_test(NAME rt_column_inflow_first NP 2 LABELS "regression;smoke" RUN_DIR ${COLUMN_INFLOW_DIR}/restart
              FIXTURES_REQUIRED column_inflow_clean FIXTURES_SETUP column_inflow_first
              COMMAND $<TARGET_FILE:steer> ${COLUMN_INFLOW_CASE}/inputs_inflow_column steady.max_iterations=2
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_column_inflow_restart NP 2 LABELS "regression;smoke" RUN_DIR ${COLUMN_INFLOW_DIR}/restart
              FIXTURES_REQUIRED column_inflow_first FIXTURES_SETUP column_inflow_restart
              PREFIX ${EXPECT_ABORT} --success
                     "steer: inflow faces: the column of the checkpoint \\(bc\\.inflow_profile = column\\), 33 rows, z0 0\\.05 m; the forcing of its target wind replaces"
                     "steer: not steady after 2 iterations \\(4 over the run\\)" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_INFLOW_CASE}/inputs_inflow_column_restart steady.max_iterations=4
                      io.restart=chk00002 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_column_inflow_restart_matches NP 1 LABELS "regression;smoke" RUN_DIR ${COLUMN_INFLOW_DIR}
              FIXTURES_REQUIRED "column_inflow_restart;column_inflow_one"
              COMMAND ${FCOMPARE} --rel_tol 0 --abs_tol 0 one/plt00004 restart/restart_plt00004)
add_test(NAME rt_column_inflow_drop_record
         COMMAND ${Python3_EXECUTABLE} ${COLUMN_INFLOW_CASE}/check_inflow_column.py drop-record chk00002 chk_no_record
         WORKING_DIRECTORY ${COLUMN_INFLOW_DIR}/restart)
set_tests_properties(rt_column_inflow_drop_record PROPERTIES LABELS "regression;smoke" FIXTURES_REQUIRED column_inflow_first
                     FIXTURES_SETUP column_inflow_no_record ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
steer_add_test(NAME abort_column_inflow_no_record NP 1 LABELS "regression;smoke" RUN_DIR ${COLUMN_INFLOW_DIR}/restart
              FIXTURES_REQUIRED column_inflow_no_record
              PREFIX ${EXPECT_ABORT} "io\\.restart = chk_no_record: the checkpoint was written without bc\\.inflow_profile = column" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_INFLOW_CASE}/inputs_inflow_column_restart steady.max_iterations=3
                      io.restart=chk_no_record ${STEER_TEST_AMREX_FLAGS})
# A restart deck at another latitude or roughness than the checkpoint's column is refused, naming each key.
steer_add_test(NAME abort_column_inflow_restart_changed NP 1 LABELS "regression;smoke" RUN_DIR ${COLUMN_INFLOW_DIR}/restart
              FIXTURES_REQUIRED column_inflow_first
              PREFIX ${EXPECT_ABORT} "io\\.restart = chk00002: the checkpoint's column ran at forcing\\.latitude = 45"
                     "io\\.restart = chk00002: the checkpoint's column ran on bc\\.surface_z0 = 0\\.05" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_INFLOW_CASE}/inputs_inflow_column_restart_changed steady.max_iterations=3
                      io.restart=chk00002 ${STEER_TEST_AMREX_FLAGS})
# A restart with no stage reads no bc.* keys; its checkpoint carries the record of the one it read.
steer_add_test(NAME rt_column_inflow_nostage NP 2 LABELS "regression;smoke" RUN_DIR ${COLUMN_INFLOW_DIR}/one
              FIXTURES_REQUIRED column_inflow_one FIXTURES_SETUP column_inflow_nostage
              COMMAND $<TARGET_FILE:steer> ${COLUMN_INFLOW_CASE}/inputs_inflow_column_nostage io.restart=chk00004
                      ${STEER_TEST_AMREX_FLAGS})
add_test(NAME rt_column_inflow_nostage_record
         COMMAND ${Python3_EXECUTABLE} ${COLUMN_INFLOW_CASE}/check_inflow_column.py record
                 one/nostage_chk00004 one/one_run_inflow.txt one/run.log 0.05
         WORKING_DIRECTORY ${COLUMN_INFLOW_DIR})
set_tests_properties(rt_column_inflow_nostage_record PROPERTIES LABELS "regression;smoke"
                     FIXTURES_REQUIRED column_inflow_nostage ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
# Mass inflow/outflow side faces under a wind that turns with height (Tests/Canonical_RANS/Veering_Hill_Open_Faces).
# The laminar Ekman spiral on flat ground with bc.* = mass_inflow_outflow on all four sides: the run reaches the
# steady verdict, u and v are within 0.1 m/s of the closed form at every cell (measured 0.062, G = 10 m/s), v
# changes sign between the cell centres around z = pi d, and the south and north faces are mixed below 2 pi d.
# rt_veering_hill_clean clears the run folders of both parts and writes the spiral's table.
if(STEER_PRECISION STREQUAL "DOUBLE")
    set(VEERING_HILL_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Veering_Hill_Open_Faces)
    set(VEERING_HILL_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_veering_hill)
    add_test(NAME rt_veering_hill_clean
             COMMAND ${Python3_EXECUTABLE} -c
                     "import shutil, os, subprocess, sys; d = sys.argv[1]; shutil.rmtree(d, ignore_errors=True); [os.makedirs(os.path.join(d, n)) for n in ('ekman', 'mio')]; sys.exit(subprocess.call([sys.executable, sys.argv[2], 'table', os.path.join(d, 'ekman', 'ekman_spiral.txt')]))"
                     ${VEERING_HILL_DIR} ${VEERING_HILL_CASE}/check_ekman_spiral.py)
    set_tests_properties(rt_veering_hill_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP veering_hill_clean
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    steer_add_test(NAME rt_ekman_mio_run NP 2 LABELS "regression;smoke" RUN_DIR ${VEERING_HILL_DIR}/ekman
                  FIXTURES_REQUIRED veering_hill_clean FIXTURES_SETUP ekman_mio_run
                  PREFIX ${EXPECT_ABORT} --success --log ${VEERING_HILL_DIR}/ekman/run.log "steer: steady after" --
                  COMMAND $<TARGET_FILE:steer> ${VEERING_HILL_CASE}/inputs_ekman_laminar_mio ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_ekman_mio_closed_form
             COMMAND ${Python3_EXECUTABLE} ${VEERING_HILL_CASE}/check_ekman_spiral.py check ekman --log ekman/run.log
                     --max-error 0.1
             WORKING_DIRECTORY ${VEERING_HILL_DIR})
    set_tests_properties(rt_ekman_mio_closed_form PROPERTIES LABELS "regression;smoke" FIXTURES_REQUIRED ekman_mio_run
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The round hill under a neutral column (17 degrees of turning), mass inflow/outflow on all four sides, against the
    # stored table of the periodic run three times wider (reference_periodic.csv, 768 points at 50, 100 and 300 m
    # above the ground): speed rms within 0.25 m/s (measured 0.15; the box width sets it), direction rms within
    # 1.1 degrees (0.80) and the largest direction difference within 7 degrees (4.6); the north face is inflow
    # aloft and outflow below 500 m. The fixed inflow and outflow faces of inputs_veering_hill_io give 1.47 and
    # 11.75 degrees and fail the two direction limits. Double precision only.
    steer_add_test(NAME rt_veering_hill_mio_run NP 2 LABELS "regression" RUN_DIR ${VEERING_HILL_DIR}/mio
                  FIXTURES_REQUIRED veering_hill_clean FIXTURES_SETUP veering_hill_mio_run
                  PREFIX ${EXPECT_ABORT} --success --log ${VEERING_HILL_DIR}/mio/run.log "steer: steady after" --
                  COMMAND $<TARGET_FILE:steer> ${VEERING_HILL_CASE}/inputs_veering_hill_mio ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_veering_hill_mio_reference
             COMMAND ${Python3_EXECUTABLE} ${VEERING_HILL_CASE}/compare_veering_hill.py check mio
                     ${VEERING_HILL_CASE}/reference_periodic.csv --log mio/run.log
                     --speed-rms 0.25 --dir-rms 1.1 --dir-max 7 --north-low-inflow 50
             WORKING_DIRECTORY ${VEERING_HILL_DIR})
    set_tests_properties(rt_veering_hill_mio_reference PROPERTIES LABELS "regression"
                         FIXTURES_REQUIRED veering_hill_mio_run ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
endif()
# The low-latitude column (Tests/Canonical_RANS/Low_Latitude): at 1.35 degrees, below
# init.column_low_latitude_cutoff (default 5), the column has no Coriolis term and is driven by its velocity sponge;
# its table has no veer and reaches the target at 100 m (check_low_latitude.py column). At the equator the column is
# the 1.35-degree column to the last bit (same), and geostrophic forcing at latitude 0 is accepted for the column's
# run and for its restart: 2 iterations and a restart to 4 match 4 straight iterations to the last bit. Latitude 0
# without the column, and the column below the cutoff without a sponge, are refused with the keys named.
set(LOW_LATITUDE_CASE ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Low_Latitude)
set(LOW_LATITUDE_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_low_latitude)
add_test(NAME rt_low_latitude_clean
         COMMAND ${Python3_EXECUTABLE} -c
                 "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); [os.makedirs(os.path.join(sys.argv[1], d)) for d in ('sg', 'eq', 'eqr')]"
                 ${LOW_LATITUDE_DIR})
set_tests_properties(rt_low_latitude_clean PROPERTIES LABELS "regression;smoke" FIXTURES_SETUP low_latitude_clean)
steer_add_test(NAME rt_low_latitude_sg NP 2 LABELS "regression;smoke" RUN_DIR ${LOW_LATITUDE_DIR}/sg
              FIXTURES_REQUIRED low_latitude_clean FIXTURES_SETUP low_latitude_sg
              PREFIX ${EXPECT_ABORT} --success --log ${LOW_LATITUDE_DIR}/sg/run.log
                     "steer: column guess: \\|forcing\\.latitude\\| < init\\.column_low_latitude_cutoff: no Coriolis term"
                     "steer: not steady after 4 iterations" --
              COMMAND $<TARGET_FILE:steer> ${LOW_LATITUDE_CASE}/inputs_low_latitude steady.max_iterations=4
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_low_latitude_equator NP 2 LABELS "regression;smoke" RUN_DIR ${LOW_LATITUDE_DIR}/eq
              FIXTURES_REQUIRED low_latitude_clean FIXTURES_SETUP low_latitude_eq
              PREFIX ${EXPECT_ABORT} --success --log ${LOW_LATITUDE_DIR}/eq/run.log "steer: not steady after 4 iterations" --
              COMMAND $<TARGET_FILE:steer> ${LOW_LATITUDE_CASE}/inputs_low_latitude_equator steady.max_iterations=4
                      ${STEER_TEST_AMREX_FLAGS})
add_test(NAME rt_low_latitude_column
         COMMAND ${Python3_EXECUTABLE} ${LOW_LATITUDE_CASE}/check_low_latitude.py column sg/low_latitude_inflow.txt sg/run.log
                 12 2 100 0.05
         WORKING_DIRECTORY ${LOW_LATITUDE_DIR})
add_test(NAME rt_low_latitude_same
         COMMAND ${Python3_EXECUTABLE} ${LOW_LATITUDE_CASE}/check_low_latitude.py same sg/low_latitude_inflow.txt
                 eq/equator_inflow.txt
         WORKING_DIRECTORY ${LOW_LATITUDE_DIR})
set_tests_properties(rt_low_latitude_column rt_low_latitude_same PROPERTIES LABELS "regression;smoke"
                     FIXTURES_REQUIRED "low_latitude_sg;low_latitude_eq" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
steer_add_test(NAME rt_low_latitude_equator_first NP 2 LABELS "regression;smoke" RUN_DIR ${LOW_LATITUDE_DIR}/eqr
              FIXTURES_REQUIRED low_latitude_clean FIXTURES_SETUP low_latitude_eq_first
              COMMAND $<TARGET_FILE:steer> ${LOW_LATITUDE_CASE}/inputs_low_latitude_equator steady.max_iterations=2
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_low_latitude_equator_restart NP 2 LABELS "regression;smoke" RUN_DIR ${LOW_LATITUDE_DIR}/eqr
              FIXTURES_REQUIRED low_latitude_eq_first FIXTURES_SETUP low_latitude_eq_restart
              PREFIX ${EXPECT_ABORT} --success "steer: not steady after 2 iterations \\(4 over the run\\)" --
              COMMAND $<TARGET_FILE:steer> ${LOW_LATITUDE_CASE}/inputs_low_latitude_equator_restart steady.max_iterations=4
                      io.restart=chk00002 ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME rt_low_latitude_equator_restart_matches NP 1 LABELS "regression;smoke" RUN_DIR ${LOW_LATITUDE_DIR}
              FIXTURES_REQUIRED "low_latitude_eq_restart;low_latitude_eq"
              COMMAND ${FCOMPARE} --rel_tol 0 --abs_tol 0 eq/plt00004 eqr/restart_plt00004)
# The column before the cutoff (init.column_low_latitude_cutoff = 0, no sponge) is the gold written before it was added.
steer_add_test(NAME rt_low_latitude_coriolis NP 1 LABELS "regression;smoke" RUN_DIR ${LOW_LATITUDE_DIR}/sg
              FIXTURES_REQUIRED low_latitude_clean FIXTURES_SETUP low_latitude_coriolis
              PREFIX ${EXPECT_ABORT} --success "steer: not steady after 1 iterations" --
              COMMAND $<TARGET_FILE:steer> ${LOW_LATITUDE_CASE}/inputs_low_latitude_coriolis steady.max_iterations=1
                      ${STEER_TEST_AMREX_FLAGS})
add_test(NAME rt_low_latitude_coriolis_gold
         COMMAND ${Python3_EXECUTABLE} ${LOW_LATITUDE_CASE}/check_low_latitude.py gold sg/coriolis_inflow.txt
                 ${LOW_LATITUDE_CASE}/Gold/coriolis_column.txt
         WORKING_DIRECTORY ${LOW_LATITUDE_DIR})
set_tests_properties(rt_low_latitude_coriolis_gold PROPERTIES LABELS "regression;smoke" FIXTURES_REQUIRED low_latitude_coriolis
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
steer_add_test(NAME abort_low_latitude_equator_no_column NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "forcing\\.geostrophic = 1 at forcing\\.latitude = 0: f = 0" --
              COMMAND $<TARGET_FILE:steer> ${LOW_LATITUDE_CASE}/inputs_low_latitude_equator_restart steady.max_iterations=1
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_low_latitude_no_sponge NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "forcing\\.latitude = 0 is below init\\.column_low_latitude_cutoff = 5: the column has no Coriolis term and needs init\\.column_velocity_sponge_height" --
              COMMAND $<TARGET_FILE:steer> ${LOW_LATITUDE_CASE}/inputs_low_latitude_equator_restart init.first_guess=column
                      steady.max_iterations=1 ${STEER_TEST_AMREX_FLAGS})
# bc.inflow_profile = column on the periodic column deck: no inflow face, refused with the key named.
steer_add_test(NAME abort_column_inflow_no_face NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "bc\\.inflow_profile = column needs an inflow face" --
              COMMAND $<TARGET_FILE:steer> ${COLUMN_INFLOW_CASE}/inputs_column bc.inflow_profile=column ${STEER_TEST_AMREX_FLAGS})
# io.column_guess_file without the column guess has no effect: refused, the key named.
steer_add_test(NAME abort_column_guess_file_no_column NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT} "io\\.column_guess_file has no effect without init\\.first_guess = column" --
              COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                      io.column_guess_file=x.dat ${STEER_TEST_AMREX_FLAGS})
# ERF's Neutral_ABL_Flat to steady (about 13 s on two ranks); ERF's own
# check_neutral.py --physics on the turbulence plotfile (extern_erf/
# check_neutral.py). Regression label, not smoke (the run time).
if(STEER_PRECISION STREQUAL "DOUBLE")
    steer_add_test(NAME rt_steady_neutral_flat NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${FLAT_CASE}/check_steady_neutral.py --
                  COMMAND $<TARGET_FILE:steer> ${FLAT_CASE}/inputs_steady_neutral_flat ${STEER_TEST_AMREX_FLAGS})
    # The default of turb.max_geom_lscale through the application (check_default_cap.py, three runs of 40
    # iterations on the deck without its cap line): no key and 100 m are identical in every field, and 30 m
    # (the default before November 2026) differs in tke by more than 1 % of the largest tke.
    steer_add_test(NAME rt_default_geom_lscale NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${FLAT_CASE}/check_default_cap.py --
                  COMMAND $<TARGET_FILE:steer> ${FLAT_CASE}/inputs_steady_neutral_flat ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_default_geom_lscale PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The w rows' VNN cap (simplec.w_vnn_cap = 16) on a flat
    # strip with a 0.7 m first cell (about 50 s on two ranks): the verdict
    # with and without the cap, at least 5 times fewer iterations with it,
    # u, v, w of the two steady states within 2e-4 m/s, and a restart of the
    # capped run bit for bit (check_w_vnn_cap.py runs all five).
    steer_add_test(NAME rt_thin_cell_w_vnn_cap NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${THIN_CELL_CASE}/check_w_vnn_cap.py
                         --cap 16 --min-ratio 5 --tol 2e-4 --
                  COMMAND $<TARGET_FILE:steer> ${THIN_CELL_CASE}/inputs_thin_cell_flat ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_thin_cell_w_vnn_cap PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 300)
    # The canopy's drag on the momentum equations, alone (canopy.tke = off; the
    # k terms are rt_canopy_tke's) (Canonical_RANS/Canopy_Drag, about 4 min on two ranks): the derivative and picard diagonals and grid
    # sequencing reach the same fixed point, the drag slows the wind in the
    # dense patch, the explicit drag departs within 20 iterations, a restart is
    # bit for bit and one with another diagonal is accepted.
    steer_add_test(NAME rt_canopy_drag NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${CANOPY_DRAG_CASE}/check_canopy_drag.py --tol 1e-6 --max-ratio 0.6 --
                  COMMAND $<TARGET_FILE:steer> ${CANOPY_DRAG_CASE}/inputs_canopy_drag
                          canopy.file=${CANOPY_DRAG_CASE}/canopy_patches.txt canopy.tke=off ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_canopy_drag PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 600)
    # The canopy terms of the k-L closure (Canonical_RANS/Canopy_Drag, about
    # 3 min on two ranks): with canopy.tke on and off to the verdict; L <= alpha / f
    # in the canopy and the crown's eddy viscosity cut by the k terms.
    steer_add_test(NAME rt_canopy_tke NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${CANOPY_DRAG_CASE}/check_canopy_tke.py --nut-ratio 0.1 --
                  COMMAND $<TARGET_FILE:steer> ${CANOPY_DRAG_CASE}/inputs_canopy_drag
                          canopy.file=${CANOPY_DRAG_CASE}/canopy_patches.txt ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_canopy_tke PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 600)
    # The column first guess with a uniform canopy (Canonical_RANS/
    # Canopy_Drag, about 3 min on two ranks): the column's first residuals are
    # below 2e-3 of the profile's (1e-9 measured), the converged 3-D column is
    # within 2e-3 of the table (1.3e-3), the column run needs at most 0.7 of the
    # profile run's iterations (1082 against 2046), and a canopy that differs
    # between columns is refused.
    steer_add_test(NAME rt_canopy_column NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${CANOPY_DRAG_CASE}/check_canopy_column.py --tol 2e-3 --max-ratio 0.7 --
                  COMMAND $<TARGET_FILE:steer> ${CANOPY_DRAG_CASE}/inputs_canopy_column ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_canopy_column PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 900)
    # A uniform canopy under a pressure gradient against the canopy-flow relations
    # (Canonical_RANS/Homogeneous_Canopy): momentum budget, U = sqrt(F/f) deep in
    # the canopy, the exponential upper canopy, beta, and LAI 10 on 1, 2, 4 ranks.
    if(STEER_MPI)
        steer_add_test(NAME rt_homogeneous_canopy NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Homogeneous_Canopy/check_homogeneous_canopy.py --
                      COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Homogeneous_Canopy/inputs_homogeneous_canopy ${STEER_TEST_AMREX_FLAGS})
        set_tests_properties(rt_homogeneous_canopy PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 1800)
        # A forest-clearing-forest pattern (Canonical_RANS/Forest_Edge, about 12 min):
        # budget, volume flux, the adjustment length against Dupont and Brunet (2008).
        steer_add_test(NAME rt_forest_edge NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Forest_Edge/check_forest_edge.py --
                      COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Forest_Edge/inputs_forest_edge steady.max_iterations=8000 ${STEER_TEST_AMREX_FLAGS})
        set_tests_properties(rt_forest_edge PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 3600)
        # A canopy on cosine hills (Canonical_RANS/Forested_Hill, about 3 min): the
        # lower-canopy balance, lee reversal, 1, 2 and 4 ranks at the verdict.
        steer_add_test(NAME rt_forested_hill NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Forested_Hill/check_forested_hill.py
                             --flume ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Forested_Hill/inputs_flume_hill
                             --deep ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Forested_Hill/inputs_deep_hill --
                      COMMAND $<TARGET_FILE:steer> steady.max_iterations=20000 ${STEER_TEST_AMREX_FLAGS})
        set_tests_properties(rt_forested_hill PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 1800)
    endif()
    # A dense canopy on steep terrain with an inflow face (Canonical_RANS/
    # Forested_Escarpment, about 1 min): steady at
    # the default CFL cap within 300 iterations, the same answer on 1, 2 and 4
    # ranks, the canopy slows the wind, a restart bit for bit, and the
    # inflow-face warning with the forest at the inflow.
    # MPI builds only: the script runs 1, 2 and 4 ranks through the launcher's -n.
    if(STEER_MPI)
        steer_add_test(NAME rt_forested_escarpment NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${ESCARPMENT_CASE}/check_forested_escarpment.py --max-iterations 300 --
                      COMMAND $<TARGET_FILE:steer> ${ESCARPMENT_CASE}/inputs_forested_escarpment ${STEER_TEST_AMREX_FLAGS})
        set_tests_properties(rt_forested_escarpment PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 900)
        # simplec.theta = frozen on the same escarpment with a stable sounding
        # (inputs_frozen_theta, about 40 s): steady within 400 iterations, theta
        # the sounding at each cell's height above the ground on every
        # sequenced level (1e-9 K), its residual 0, the same answer on 2 and
        # 4 ranks, and theta moving when it is solved.
        steer_add_test(NAME rt_frozen_theta NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${ESCARPMENT_CASE}/check_frozen_theta.py --max-iterations 400 --
                      COMMAND $<TARGET_FILE:steer> ${ESCARPMENT_CASE}/inputs_frozen_theta ${STEER_TEST_AMREX_FLAGS})
        set_tests_properties(rt_frozen_theta PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 900)
        # The leaves' heat exchange on the same escarpment (check_canopy_heat.py, about 2 min): theta solved
        # with leaves cooler than the air stays between the two and has the same answer on 2 and 4 ranks; with
        # theta frozen, canopy.heat_frozen = skip gives the frozen run bit for bit and blend changes theta in
        # the canopy only, between the frozen theta and the leaves'.
        steer_add_test(NAME rt_canopy_heat NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${ESCARPMENT_CASE}/check_canopy_heat.py --max-iterations 400 --
                      COMMAND $<TARGET_FILE:steer> ${STEER_TEST_AMREX_FLAGS})
        set_tests_properties(rt_canopy_heat PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 900)
    endif()
    # The slope margin of the cap on a steep ridge with a 0.4 m
    # first cell (Canonical_RANS/Steep_Ridge_Thin_Cell). With the default margin
    # the run is steady within 3500 iterations; with the margin off (#32's cap)
    # the pressure correction stalls and it is not.
    steer_add_test(NAME rt_steep_ridge_w_vnn_cap NP 2 LABELS "regression"
                  PREFIX ${EXPECT_ABORT} --success "w_vnn_cap 16 \\(slope margin 4\\)"
                         "steer: steady after [0-9]+ iterations" --
                  COMMAND $<TARGET_FILE:steer> ${STEEP_RIDGE_CASE}/inputs_steep_ridge_thin_cell simplec.w_vnn_cap=16
                          steady.max_iterations=3500 ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_steep_ridge_w_vnn_cap_margin_off NP 2 LABELS "regression"
                  PREFIX ${EXPECT_ABORT} --success "w_vnn_cap 16 \\(slope margin off\\)"
                         "steer: not steady after 3500 iterations" --
                  COMMAND $<TARGET_FILE:steer> ${STEEP_RIDGE_CASE}/inputs_steep_ridge_thin_cell simplec.w_vnn_cap=16
                          simplec.w_vnn_cap_slope_margin=0 steady.max_iterations=3500 ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_steep_ridge_w_vnn_cap rt_steep_ridge_w_vnn_cap_margin_off PROPERTIES TIMEOUT 600)
    # The ground step of the mesh report on a 2-D rampart (Canonical_RANS/Rampart_2D, check_rampart.py):
    # the closed-form numbers, the warning above the tested 64, and the iterations of a gentle and a steep
    # cliff at the same ground step.
    steer_add_test(NAME rt_rampart_ground_step NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Rampart_2D/check_rampart.py --
                  COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Rampart_2D/inputs_rampart
                          ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_rampart_ground_step PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 600)
    # A narrow 2-D bump, 16 m wide at the base, on a terrain-following and on a hybrid mesh with the same levels
    # (Canonical_RANS/Narrow_Bump_2D, check_narrow_bump.py): at a = 32 m and 64 m the terrain-following run
    # diverges and the hybrid run reaches the steady verdict. About 9 and 14 min on 4 ranks; the serial build
    # runs on one process, hence the longer timeouts there.
    foreach(_set IN ITEMS "a32|regression|2400|7200" "a64|nightly|3600|10800")
        string(REPLACE "|" ";" _set "${_set}")
        list(GET _set 0 _name)
        list(GET _set 1 _label)
        list(GET _set 2 _timeout)
        if(NOT STEER_MPI)
            list(GET _set 3 _timeout)
        endif()
        steer_add_test(NAME rt_narrow_bump_${_name} NP 4 LABELS "${_label}"
                      PREFIX ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Narrow_Bump_2D/check_narrow_bump.py
                             --set ${_name} --
                      COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Narrow_Bump_2D/inputs_narrow_bump
                              ${STEER_TEST_AMREX_FLAGS})
        set_tests_properties(rt_narrow_bump_${_name} PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT ${_timeout})
    endforeach()
    # Analytic 3-D terrain shapes (Canonical_RANS/Terrain_Shapes_3D, check_terrain_shapes.py) on 200 m cells:
    # a gentle butte reaches the steady verdict; a steep one has none at 200 iterations while its 2560 probes
    # have stopped moving (within 0.25 m/s). The matrix on 100 m cells is run by hand (README).
    steer_add_test(NAME rt_terrain_shapes_settle NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Terrain_Shapes_3D/check_terrain_shapes.py --
                  COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Terrain_Shapes_3D/inputs_terrain_shapes
                          ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_terrain_shapes_settle PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 900)
    # Thin first cells on a 2-D hill (Canonical_RANS/Aspect_Ratio_Hill_2D): with the realizability
    # sensor, dx/dz1 = 10, 100 and 200 reach a relative residual of 1e-4 within 400 iterations
    # (173, 161 and 284 measured). The full sweep up to 5000 is run by hand (README).
    set(AR_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_aspect_ratio_hill)
    set(AR_STEER_ARGS "")
    foreach(flag ${STEER_TEST_AMREX_FLAGS})
        list(APPEND AR_STEER_ARGS "--steer-arg=${flag}")
    endforeach()
    file(MAKE_DIRECTORY ${AR_DIR})
    if(STEER_MPI)
        string(JOIN " " AR_MPIEXEC ${MPIEXEC_EXECUTABLE} ${MPIEXEC_PREFLAGS} ${_extra_mpiexec} ${MPIEXEC_NUMPROC_FLAG})
    else()
        set(AR_MPIEXEC "")
    endif()
    add_test(NAME rt_aspect_ratio_hill
             COMMAND ${Python3_EXECUTABLE} ${AR_CASE}/aspect_ratio_sweep.py --steer $<TARGET_FILE:steer> --out ${AR_DIR}
                     --np 2 --ratios 10 100 200 --max-iterations 400 --check "--mpiexec=${AR_MPIEXEC}" ${AR_STEER_ARGS}
             WORKING_DIRECTORY ${AR_DIR})
    set_tests_properties(rt_aspect_ratio_hill PROPERTIES LABELS "regression" PROCESSORS 2 TIMEOUT 900
                         ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Steep terrain at an outflow face (Canonical_RANS/Outflow_Steep_Terrain): with the terrain levelled at the
    # outflow face the limit alone is steady within 400 iterations (162 measured); with the face cutting the
    # steepest part of the slope it is steady too with the ghost cells' transport fluxes mirrored from the cells
    # inside (bc.outflow_transport = mirror, 148 measured), and with bc.outflow_transport = from_velocity (up to
    # GUST v1.0.0) it alternates between two states (r = 0.176): the old behaviour, still reachable, against the new.
    set(OUTFLOW_TERRAIN ${CMAKE_CURRENT_BINARY_DIR}/run/outflow_steep_terrain)
    add_test(NAME outflow_steep_terrain_prepare
             COMMAND ${Python3_EXECUTABLE} ${OUTFLOW_CASE}/make_terrain.py ${OUTFLOW_TERRAIN})
    set_tests_properties(outflow_steep_terrain_prepare PROPERTIES LABELS "regression"
                         FIXTURES_SETUP outflow_terrain ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    steer_add_test(NAME rt_outflow_steep_terrain_flat NP 2 LABELS "regression" FIXTURES_REQUIRED outflow_terrain
                  PREFIX ${EXPECT_ABORT} --success --timeout 600 "steer: steady after [0-9]+ iterations" --
                  COMMAND $<TARGET_FILE:steer> ${OUTFLOW_CASE}/inputs_outflow_slope
                          terrain.file=${OUTFLOW_TERRAIN}/outflow_slope_flat.xyz steady.max_iterations=400
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_outflow_steep_terrain_cut NP 2 LABELS "regression" FIXTURES_REQUIRED outflow_terrain
                  PREFIX ${EXPECT_ABORT} --success --timeout 600 "steer: steady after [0-9]+ iterations" --
                  COMMAND $<TARGET_FILE:steer> ${OUTFLOW_CASE}/inputs_outflow_slope
                          terrain.file=${OUTFLOW_TERRAIN}/outflow_slope.xyz steady.max_iterations=400
                          ${STEER_TEST_AMREX_FLAGS})
    steer_add_test(NAME rt_outflow_steep_terrain_from_velocity NP 2 LABELS "regression" FIXTURES_REQUIRED outflow_terrain
                  PREFIX ${EXPECT_ABORT} --success --timeout 600 "steer: not steady after 400 iterations"
                         "(?m)^ +400  \\S+  [a-z]+ +([0-9.e+-]+ +){6}[1-9]\\.[0-9]+e-01" --
                  COMMAND $<TARGET_FILE:steer> ${OUTFLOW_CASE}/inputs_outflow_slope
                          terrain.file=${OUTFLOW_TERRAIN}/outflow_slope.xyz bc.outflow_transport=from_velocity
                          steady.max_iterations=400 ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_outflow_steep_terrain_flat rt_outflow_steep_terrain_cut rt_outflow_steep_terrain_from_velocity
                         PROPERTIES TIMEOUT 600)
    # ERF's Neutral_Hill_2D to steady (about 80 s on two ranks);
    # the verdict, a two-order drop of the u residual and ERF's own
    # check_hill.py --physics (extern_erf/) on the turbulence plotfile.
    steer_add_test(NAME rt_steady_hill2d NP 2 LABELS "regression"
                  PREFIX ${Python3_EXECUTABLE} ${SUPPORT}/check_steady_hill.py
                         --erf-check check_hill.py --orders 2 --
                  COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d ${STEER_TEST_AMREX_FLAGS})
    # The same hill as
    # unsteady RANS (Canonical_RANS/Unsteady_Hill_2D), ten steps of 60 s on 1,
    # 2 and 4 ranks: the step log, the same inner counts and the same answer
    # (1e-9). MPI builds only: the script sets the rank count through -n.
    if(STEER_MPI)
        steer_add_test(NAME rt_unsteady_hill2d NP 2 LABELS "regression"
                      PREFIX ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Unsteady_Hill_2D/check_unsteady_hill2d.py --
                      COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_SOURCE_DIR}/Canonical_RANS/Unsteady_Hill_2D/inputs_unsteady_hill2d ${STEER_TEST_AMREX_FLAGS})
        set_tests_properties(rt_unsteady_hill2d PROPERTIES ENVIRONMENT PYTHONDONTWRITEBYTECODE=1 TIMEOUT 1200)
    endif()
    # The same case with the line LU-SGS sweeps (two symmetric
    # sweeps, CFL cap 16): the verdict, the residual drop and ERF's checks.
    set(HILL_COL_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_steady_hill2d_column)
    steer_add_test(NAME rt_steady_hill2d_lusgs NP 2 LABELS "regression" RUN_DIR ${HILL_COL_DIR}
                  FIXTURES_SETUP hill2d_lusgs
                  PREFIX ${Python3_EXECUTABLE} ${SUPPORT}/check_steady_hill.py
                         --erf-check check_hill.py --orders 2 --
                  COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_lusgs ${STEER_TEST_AMREX_FLAGS})
    # The same case from the converged column (init.first_guess =
    # column): the verdict, the drop and ERF's checks; then the spin-up check
    # against the profile run's history (both checkpoints in HILL_COL_DIR).
    steer_add_test(NAME rt_steady_hill2d_column NP 2 LABELS "regression" RUN_DIR ${HILL_COL_DIR}
                  FIXTURES_SETUP hill2d_column
                  PREFIX ${Python3_EXECUTABLE} ${SUPPORT}/check_steady_hill.py
                         --erf-check check_hill.py --orders 2 --
                  COMMAND $<TARGET_FILE:steer> ${HILL2D_CASE}/inputs_steady_hill2d_column ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_column_guess_spinup
             COMMAND ${Python3_EXECUTABLE} ${HILL2D_CASE}/check_column_guess.py
                steady_hill2d_lusgs_chk steady_hill2d_column_chk
             WORKING_DIRECTORY ${HILL_COL_DIR})
    set_tests_properties(rt_column_guess_spinup PROPERTIES LABELS "regression"
                    FIXTURES_REQUIRED "hill2d_lusgs;hill2d_column" ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # ERF's Neutral_Hill_3D (64 x 64 x 20) to steady with
    # check_hill3d.py; minutes on four ranks, so label nightly (not in
    # ctest -L regression).
    steer_add_test(NAME rt_steady_hill3d NP 4 LABELS "nightly"
                  PREFIX ${Python3_EXECUTABLE} ${SUPPORT}/check_steady_hill.py
                         --erf-check check_hill3d.py --orders 2 --
                  COMMAND $<TARGET_FILE:steer> ${HILL3D_CASE}/inputs_steady_hill3d ${STEER_TEST_AMREX_FLAGS})
    # The same deck with grid sequencing over three
    # levels (16 x 16, 32 x 32, then 64 x 64); the same checks and the same
    # two-order drop, measured from the coarsest level's reference.
    steer_add_test(NAME rt_steady_hill3d_sequencing NP 4 LABELS "nightly"
                  PREFIX ${Python3_EXECUTABLE} ${SUPPORT}/check_steady_hill.py
                         --erf-check check_hill3d.py --orders 2 --
                  COMMAND $<TARGET_FILE:steer> ${HILL3D_CASE}/inputs_steady_hill3d mesh.hierarchy_levels=3
                          steady.sequencing=1 ${STEER_TEST_AMREX_FLAGS})
    # A truly neutral Hill_3D (inputs_steady_hill3d_neutral) to
    # round-off with the z-line Jacobi sweeps and with the box-local line
    # LU-SGS sweeps (zero ghosts, overlap 2, diagonal ordering); then
    # check_line_match.py compares the two states to 1e-8: u, v, w, p and k
    # directly, theta after subtracting its mean (with no theta condition and
    # gravity 0 its constant is free and drifts by about 1e-4 K at round-off).
    # The setup step empties the run directories, so a plotfile left by an
    # earlier run cannot be compared.
    set(RT221_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_steady_hill3d_neutral)
    add_test(NAME rt_steady_hill3d_neutral_clean
             COMMAND ${Python3_EXECUTABLE} -c
                "import shutil, os, sys; shutil.rmtree(sys.argv[1], ignore_errors=True); [os.makedirs(os.path.join(sys.argv[1], d)) for d in ('zjacobi', 'lusgs', 'lusgs_fft', 'sequencing')]"
                ${RT221_DIR})
    set_tests_properties(rt_steady_hill3d_neutral_clean PROPERTIES LABELS "nightly" FIXTURES_SETUP hill3d_neutral_clean)
    steer_add_test(NAME rt_steady_hill3d_neutral_zjacobi NP 4 LABELS "nightly" RUN_DIR ${RT221_DIR}/zjacobi
                  FIXTURES_REQUIRED hill3d_neutral_clean FIXTURES_SETUP hill3d_neutral_zjacobi
                  PREFIX ${EXPECT_ABORT} --success --timeout 900 "steer: steady after" --
                  COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                          ${STEER_TEST_AMREX_FLAGS})
    # The default back end, gmres_mlmg, for the pressure correction and for the
    # alpha_v = alpha_h projection (both checked in the log).
    steer_add_test(NAME rt_steady_hill3d_neutral_lusgs NP 4 LABELS "nightly" RUN_DIR ${RT221_DIR}/lusgs
                  FIXTURES_REQUIRED hill3d_neutral_clean FIXTURES_SETUP hill3d_neutral_lusgs
                  PREFIX ${EXPECT_ABORT} --success "steer: steady after" "pressure gmres_mlmg reltol"
                         "Poisson iterations \\(gmres_mlmg," --
                  COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral_lusgs
                          ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_steady_hill3d_neutral_matches
             COMMAND ${Python3_EXECUTABLE} ${HILL3D_NEUTRAL_CASE}/check_line_match.py zjacobi lusgs
                steady_hill3d_neutral_plt --rel_tol 1e-8
             WORKING_DIRECTORY ${RT221_DIR})
    set_tests_properties(rt_steady_hill3d_neutral_matches PROPERTIES LABELS "nightly"
                    FIXTURES_REQUIRED "hill3d_neutral_zjacobi;hill3d_neutral_lusgs"
                    ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Old against new default of solver.poisson_backend: the same deck with
    # gmres_fft (the default before) reaches the gmres_mlmg run's steady state
    # to 1e-8 of each field's maximum (both run to round-off).
    steer_add_test(NAME rt_poisson_default_gmres_fft NP 4 LABELS "nightly" RUN_DIR ${RT221_DIR}/lusgs_fft
                  FIXTURES_REQUIRED hill3d_neutral_clean FIXTURES_SETUP hill3d_neutral_lusgs_fft
                  PREFIX ${EXPECT_ABORT} --success "steer: steady after" "pressure gmres_fft reltol" --
                  COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral_lusgs
                          solver.poisson_backend=gmres_fft ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_poisson_default_matches
             COMMAND ${Python3_EXECUTABLE} ${HILL3D_NEUTRAL_CASE}/check_line_match.py lusgs lusgs_fft
                steady_hill3d_neutral_plt --rel_tol 1e-8
             WORKING_DIRECTORY ${RT221_DIR})
    set_tests_properties(rt_poisson_default_matches PROPERTIES LABELS "nightly"
                    FIXTURES_REQUIRED "hill3d_neutral_lusgs;hill3d_neutral_lusgs_fft"
                    ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The same deck with grid sequencing over three levels (8 x 8,
    # 16 x 16, then 32 x 32 to round-off); the loose stops of levels 2 and 1
    # (by the residual branch) and the strict stop of level 0 are checked in
    # the log, level 0 in fewer than 3000 iterations
    # (rt_steady_hill3d_neutral_zjacobi takes 3495; sequencing 2688 (2773 with steady.sequencing_hold = 1), so a
    # lost coarse start or reference shows), and the steady state must match
    # rt_steady_hill3d_neutral_zjacobi's to 1e-8;
    # p after subtracting each run's mean (no face fixes its level: the
    # prolonged start carries another constant, -1.8e-3 here).
    steer_add_test(NAME rt_steady_hill3d_neutral_sequencing NP 4 LABELS "nightly" RUN_DIR ${RT221_DIR}/sequencing
                  FIXTURES_REQUIRED hill3d_neutral_clean FIXTURES_SETUP hill3d_neutral_sequencing
                  PREFIX ${EXPECT_ABORT} --success
                         "steer: steady after ([0-9]{1,3}|[12][0-9]{3}) iterations"
                         "steer: level 2: loose stop after [0-9]+ iterations \\(every residual 2\\.000e\\+00 orders below its reference\\)"
                         "steer: level 1: loose stop after [0-9]+ iterations \\(every residual 2\\.000e\\+00 orders below its reference\\)"
                         "grid sequencing summary" --
                  COMMAND $<TARGET_FILE:steer> ${HILL3D_NEUTRAL_CASE}/inputs_steady_hill3d_neutral
                          mesh.hierarchy_levels=3 steady.sequencing=1 ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_steady_hill3d_neutral_sequencing_matches
             COMMAND ${Python3_EXECUTABLE} ${HILL3D_NEUTRAL_CASE}/check_line_match.py zjacobi sequencing
                steady_hill3d_neutral_plt --rel_tol 1e-8 --mean_free p
             WORKING_DIRECTORY ${RT221_DIR})
    set_tests_properties(rt_steady_hill3d_neutral_sequencing_matches PROPERTIES LABELS "nightly"
                    FIXTURES_REQUIRED "hill3d_neutral_zjacobi;hill3d_neutral_sequencing"
                    ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Askervein on the ERF grid with an inflow and an outflow face to the
    # steady verdict (about 2 s on two ranks), with the z-line Jacobi sweeps.
    # The comparison with ERF's URANS on lines A and AA is
    # rt_askervein_210_erf_lines (Askervein_210, below).
    # alpha_v != alpha_h: the projection falls back to gmres_fft (logged), the
    # stage keeps the default gmres_mlmg.
    steer_add_test(NAME rt_steady_askervein NP 2 LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} --success "steer: steady after"
                         "Poisson iterations \\(gmres_fft," "the projection used gmres_fft, the SIMPLEC stage keeps gmres_mlmg"
                         "pressure gmres_mlmg reltol" --
                  COMMAND $<TARGET_FILE:steer> ${ASKERVEIN_CASE}/inputs_steady_askervein
                          terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                          ${STEER_TEST_AMREX_FLAGS})
    # Askervein in a conventionally neutral boundary layer.
    # The precursor column runs to steady; a companion run of the same deck
    # stops at the table's step, and tools/make_inflow_table.py checks its
    # 10 m wind is along +x (0.01 deg), u* = 0.6 m/s (1e-3) and the committed
    # inflow table matches it (1e-3, the same step). The 3-D case runs on that
    # table to the steady verdict.
    set(CNBL_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_precursor_askervein_cnbl)
    steer_add_test(NAME rt_precursor_askervein_cnbl NP 2 LABELS "regression" RUN_DIR ${CNBL_DIR}
                  FIXTURES_SETUP precursor_askervein_cnbl
                  PREFIX ${EXPECT_ABORT} --success --timeout 900 "steer: steady after" --
                  COMMAND $<TARGET_FILE:steer> ${CNBL_CASE}/inputs_precursor_askervein_cnbl
                          ${STEER_TEST_AMREX_FLAGS})
    # The table check reads a companion run stopped at the table's own step
    # (read from the table's header, so a regenerated table carries its step
    # here), not the run above. Under the capping inversion theta has no
    # fixed point: the inversion base cools by 1.35e-4 K per iteration as it
    # rises and the mixed layer warms by 1.5e-5 K. The verdict comes when the
    # k residual leaves a limit cycle of about 600 iterations (the Poisson
    # iteration count switching between 5 and 6), at an iteration that depends
    # on the compiler's rounding: 11087 with Apple clang, 11073 with gcc-16,
    # theta 1.7e-3 K apart. At the fixed step the two builds agree to 2e-4 K,
    # so theta keeps 1e-3 K like u, v and k. A build that left the cycle one
    # cycle later would fail here, and the verdict run would show its step.
    # The deck is the precursor's with only the step limit and an unreachable
    # drop criterion changed, written at configure time.
    file(STRINGS ${CNBL_CASE}/askervein_cnbl_inflow.txt _cnbl_header LIMIT_COUNT 1 REGEX "planar means of")
    string(REGEX MATCH "_plt([0-9]+) " _cnbl_step_match "${_cnbl_header}")
    if(NOT _cnbl_step_match)
        message(FATAL_ERROR "askervein_cnbl_inflow.txt: no \"planar means of <plotfile><step> (\" header line")
    endif()
    set(CNBL_TABLE_STEP ${CMAKE_MATCH_1})
    file(READ ${CNBL_CASE}/inputs_precursor_askervein_cnbl _cnbl_deck)
    foreach(_kv "max_iterations          = ${CNBL_TABLE_STEP}" "residual_drop_orders    = 9")
        string(REGEX MATCH "^[a-z_]+" _k "${_kv}")
        string(REGEX MATCHALL "\nsteady\\.${_k} [^\n]*" _hits "${_cnbl_deck}")
        list(LENGTH _hits _n)
        if(NOT _n EQUAL 1)
            message(FATAL_ERROR "inputs_precursor_askervein_cnbl must set steady.${_k} exactly once (found ${_n})")
        endif()
        string(REGEX REPLACE "\nsteady\\.${_k} [^\n]*" "\nsteady.${_kv}" _cnbl_deck "${_cnbl_deck}")
    endforeach()
    file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/inputs_precursor_askervein_cnbl_fixed "${_cnbl_deck}")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
                 ${CNBL_CASE}/inputs_precursor_askervein_cnbl ${CNBL_CASE}/askervein_cnbl_inflow.txt)
    set(CNBL_FIXED_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_precursor_askervein_cnbl_fixed)
    steer_add_test(NAME rt_precursor_askervein_cnbl_fixed NP 2 LABELS "regression" RUN_DIR ${CNBL_FIXED_DIR}
                  FIXTURES_SETUP precursor_askervein_cnbl_fixed
                  PREFIX ${EXPECT_ABORT} --success "steer: not steady after ${CNBL_TABLE_STEP} iterations" --
                  COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_BINARY_DIR}/inputs_precursor_askervein_cnbl_fixed
                          ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_precursor_askervein_cnbl_table
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/make_inflow_table.py
                precursor_askervein_cnbl_plt precursor_askervein_cnbl_turb
                --ug 17.028798 --vg -7.380863 --check ${CNBL_CASE}/askervein_cnbl_inflow.txt
             WORKING_DIRECTORY ${CNBL_FIXED_DIR})
    set_tests_properties(rt_precursor_askervein_cnbl_table PROPERTIES LABELS "regression"
                    FIXTURES_REQUIRED precursor_askervein_cnbl_fixed)
    steer_add_test(NAME rt_steady_askervein_cnbl NP 2 LABELS "regression"
                  PREFIX ${EXPECT_ABORT} --success --timeout 900 "steer: steady after" --
                  COMMAND $<TARGET_FILE:steer> ${CNBL_CASE}/inputs_steady_askervein_cnbl
                          terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                          bc.inflow_file=${CNBL_CASE}/askervein_cnbl_inflow.txt
                          ${STEER_TEST_AMREX_FLAGS})
    # Four real terrains at 128 m cells (Tests/Real_Terrain/Sites_128m), one inflow option each, to the steady
    # verdict with grid sequencing on three levels. The terrain, the roughness map, the levels and the inflow
    # tables are given on the command line. The column runs of the Flatirons and Perdigao cases write their tables
    # again, and check_column_table.py compares each with the committed one to 1e-4.
    foreach(_site "BigSouthernButte_LogLaw|inputs_butte_log_law|butte_log_law|"
                  "AltamontPass_PowerLaw|inputs_altamont_power_law|altamont_power_law|"
                  "Perdigao_TargetWind|inputs_perdigao_target_wind|perdigao_target_wind|perdigao_inflow.txt"
                  "Flatirons_InflowFile|inputs_flatirons_inflow_file|flatirons_inflow_file|flatirons_inflow.txt")
        string(REPLACE "|" ";" _site "${_site}")
        list(GET _site 0 _dir)
        list(GET _site 1 _deck)
        list(GET _site 2 _name)
        list(GET _site 3 _table)
        set(_extra "")
        if(_table)
            set(_extra bc.inflow_file=${SITES_128M_CASE}/${_dir}/${_table})
        endif()
        steer_add_test(NAME rt_sites128_${_name} NP 4 LABELS "nightly"
                      PREFIX ${EXPECT_ABORT} --success --timeout 3600 "steer: steady after" --
                      COMMAND $<TARGET_FILE:steer> ${SITES_128M_CASE}/${_dir}/${_deck}
                              terrain.file=${SITES_128M_CASE}/${_dir}/terrain.xyz
                              bc.surface_z0_file=${SITES_128M_CASE}/${_dir}/roughness.xyz
                              mesh.zlevels_file=${SITES_128M_CASE}/zlevels_128m.txt ${_extra}
                              ${STEER_TEST_AMREX_FLAGS})
        set_tests_properties(rt_sites128_${_name} PROPERTIES TIMEOUT 3600)
    endforeach()
    # The same four sites on the hybrid mesh (terrain.representation = hybrid): one level, LU-SGS, to the steady
    # verdict. Altamont uses the 127 layers of zlevels_128m_hybrid.txt, the other three the terrain-following
    # levels (zlevels_128m.txt): each converges on its own levels only (Sites_128m/README.md).
    foreach(_site "BigSouthernButte_LogLaw|inputs_butte_log_law|butte_log_law||zlevels_128m.txt"
                  "AltamontPass_PowerLaw|inputs_altamont_power_law|altamont_power_law||zlevels_128m_hybrid.txt"
                  "Perdigao_TargetWind|inputs_perdigao_target_wind|perdigao_target_wind|perdigao_inflow.txt|zlevels_128m.txt"
                  "Flatirons_InflowFile|inputs_flatirons_inflow_file|flatirons_inflow_file|flatirons_inflow.txt|zlevels_128m.txt")
        string(REPLACE "|" ";" _site "${_site}")
        list(GET _site 0 _dir)
        list(GET _site 1 _deck)
        list(GET _site 2 _name)
        list(GET _site 3 _table)
        list(GET _site 4 _levels)
        set(_extra "")
        if(_table)
            set(_extra bc.inflow_file=${SITES_128M_CASE}/${_dir}/${_table})
        endif()
        steer_add_test(NAME rt_sites128_${_name}_hybrid NP 4 LABELS "nightly"
                      PREFIX ${EXPECT_ABORT} --success --timeout 3600 "steer: steady after" --
                      COMMAND $<TARGET_FILE:steer> ${SITES_128M_CASE}/${_dir}/${_deck}_hybrid
                              terrain.file=${SITES_128M_CASE}/${_dir}/terrain.xyz
                              bc.surface_z0_file=${SITES_128M_CASE}/${_dir}/roughness.xyz
                              mesh.zlevels_file=${SITES_128M_CASE}/${_levels} ${_extra}
                              ${STEER_TEST_AMREX_FLAGS})
        set_tests_properties(rt_sites128_${_name}_hybrid PROPERTIES TIMEOUT 3600)
    endforeach()
    foreach(_site "Flatirons_InflowFile|flatirons" "Perdigao_TargetWind|perdigao")
        string(REPLACE "|" ";" _site "${_site}")
        list(GET _site 0 _dir)
        list(GET _site 1 _name)
        set(_run ${CMAKE_CURRENT_BINARY_DIR}/run/rt_sites128_${_name}_column)
        # A table left by an earlier run must not pass the table test.
        add_test(NAME rt_sites128_${_name}_clean COMMAND ${CMAKE_COMMAND} -E rm -f ${_run}/${_name}_inflow.txt)
        set_tests_properties(rt_sites128_${_name}_clean PROPERTIES LABELS "regression;smoke"
                             FIXTURES_SETUP sites128_${_name}_clean)
        steer_add_test(NAME rt_sites128_${_name}_column NP 1 LABELS "regression;smoke" RUN_DIR ${_run}
                      FIXTURES_REQUIRED sites128_${_name}_clean FIXTURES_SETUP sites128_${_name}_column
                      PREFIX ${EXPECT_ABORT} --success "steer: not steady after 1 iterations" --
                      COMMAND $<TARGET_FILE:steer> ${SITES_128M_CASE}/${_dir}/inputs_${_name}_column
                              mesh.zlevels_file=${SITES_128M_CASE}/zlevels_128m.txt ${STEER_TEST_AMREX_FLAGS})
        add_test(NAME rt_sites128_${_name}_table
                 COMMAND ${Python3_EXECUTABLE} ${SITES_128M_CASE}/check_column_table.py ${_name}_inflow.txt
                         --committed ${SITES_128M_CASE}/${_dir}/${_name}_inflow.txt
                 WORKING_DIRECTORY ${_run})
        set_tests_properties(rt_sites128_${_name}_table PROPERTIES LABELS "regression;smoke"
                        FIXTURES_REQUIRED sites128_${_name}_column ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    endforeach()
    # init.column_z0 through the executable: the Perdigao column deck with the site's roughness map in place of
    # bc.surface_z0 and init.column_z0 = 0.398 must write the committed table; without init.column_z0 it aborts.
    set(_pcol ${SITES_128M_CASE}/Perdigao_TargetWind/inputs_perdigao_column)
    file(READ ${_pcol} _pdeck)
    string(REGEX MATCHALL "\nbc\.surface_z0 [^\n]*" _hits "${_pdeck}")
    list(LENGTH _hits _n)
    if(NOT _n EQUAL 1)
        message(FATAL_ERROR "inputs_perdigao_column must set bc.surface_z0 exactly once (found ${_n})")
    endif()
    string(REGEX REPLACE "\nbc\.surface_z0 [^\n]*" "" _pdeck "${_pdeck}")
    file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/inputs_perdigao_column_map "${_pdeck}")
    file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/inputs_perdigao_column_z0 "${_pdeck}init.column_z0 = 0.398\n")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${_pcol})
    set(_zrun ${CMAKE_CURRENT_BINARY_DIR}/run/rt_sites128_perdigao_column_z0)
    set(_zargs mesh.zlevels_file=${SITES_128M_CASE}/zlevels_128m.txt
               bc.surface_z0_file=${SITES_128M_CASE}/Perdigao_TargetWind/roughness.xyz ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_sites128_perdigao_column_z0_clean COMMAND ${CMAKE_COMMAND} -E rm -f ${_zrun}/perdigao_inflow.txt)
    set_tests_properties(rt_sites128_perdigao_column_z0_clean PROPERTIES LABELS "regression;smoke"
                         FIXTURES_SETUP sites128_perdigao_column_z0_clean)
    steer_add_test(NAME rt_sites128_perdigao_column_z0 NP 1 LABELS "regression;smoke" RUN_DIR ${_zrun}
                  FIXTURES_REQUIRED sites128_perdigao_column_z0_clean FIXTURES_SETUP sites128_perdigao_column_z0
                  PREFIX ${EXPECT_ABORT} --success "column guess: z0 0.398 m" --
                  COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_BINARY_DIR}/inputs_perdigao_column_z0 ${_zargs})
    add_test(NAME rt_sites128_perdigao_column_z0_table
             COMMAND ${Python3_EXECUTABLE} ${SITES_128M_CASE}/check_column_table.py perdigao_inflow.txt
                     --committed ${SITES_128M_CASE}/Perdigao_TargetWind/perdigao_inflow.txt
             WORKING_DIRECTORY ${_zrun})
    set_tests_properties(rt_sites128_perdigao_column_z0_table PROPERTIES LABELS "regression;smoke"
                         FIXTURES_REQUIRED sites128_perdigao_column_z0 ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    steer_add_test(NAME rt_sites128_column_z0_needed LABELS "regression;smoke"
                  PREFIX ${EXPECT_ABORT} "init.first_guess = column with bc.surface_z0_file needs init.column_z0" --
                  COMMAND $<TARGET_FILE:steer> ${CMAKE_CURRENT_BINARY_DIR}/inputs_perdigao_column_map ${_zargs})
    # Askervein against ERF: Askervein with ERF's own setup (wind from 210 degrees, ERF's 300 x 300 x 18 grid,
    # Tests/Real_Terrain/Askervein_210). The inflow table must be the one
    # tools/erf_inflow_table.py makes from ERF's profile (extern_erf/).
    add_test(NAME rt_askervein_210_inflow_table
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/erf_inflow_table.py
                ${PROJECT_SOURCE_DIR}/extern_erf/inflow_powerlaw.txt --theta 300
                --check ${ASKERVEIN_210_CASE}/askervein_210_inflow.txt)
    set_tests_properties(rt_askervein_210_inflow_table PROPERTIES LABELS "regression;smoke"
                    ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The line LU-SGS configuration: the CPU default sweep (lusgs, given here so
    # the gold holds on a GPU build too) with its default CFL cap, the default
    # reference window, grid sequencing over two levels (about 140
    # iterations, 2-3 min on four ranks). Its log is kept for
    # rt_askervein_210_level_history. The run directories are emptied first,
    # so no check reads an earlier run's plotfile or lines.
    set(ASK210_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_askervein_210)
    add_test(NAME rt_askervein_210_clean
             COMMAND ${Python3_EXECUTABLE} -c "import os, shutil, sys; [ (shutil.rmtree(d, ignore_errors=True), os.makedirs(d)) for d in sys.argv[1:] ]"
                ${ASK210_DIR}/lusgs ${ASK210_DIR}/zjacobi ${ASK210_DIR}/unbounded)
    set_tests_properties(rt_askervein_210_clean PROPERTIES LABELS "nightly" FIXTURES_SETUP askervein_210_clean)
    steer_add_test(NAME rt_steady_askervein_210 NP 4 LABELS "nightly" RUN_DIR ${ASK210_DIR}/lusgs
                  FIXTURES_SETUP askervein_210_lusgs FIXTURES_REQUIRED askervein_210_clean
                  PREFIX ${EXPECT_ABORT} --success --log ${ASK210_DIR}/lusgs/run.log --timeout 3600
                         "steer: steady after" "grid sequencing summary" --
                  COMMAND $<TARGET_FILE:steer> ${ASKERVEIN_210_CASE}/inputs_steady_askervein_210
                          terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                          bc.inflow_file=${ASKERVEIN_210_CASE}/askervein_210_inflow.txt
                          steady.sweep=lusgs steady.sequencing=1 mesh.hierarchy_levels=2 ${STEER_TEST_AMREX_FLAGS})
    # 10 m wind speeds on lines A and AA within 5 % of ERF's URANS
    # average (2400-4800 s, Gold/erf_urans_lines_10m.csv), 10 % at the lee
    # masts more than 300 m past the hilltop (steer's second-order
    # advection against ERF's fifth order sets the wake there).
    add_test(NAME rt_askervein_210_erf_lines
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/askervein_lines.py check
                steady_askervein_210_plt ${ASKERVEIN_210_CASE}/Gold/erf_urans_lines_10m.csv
                --terrain ${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                --lines ${ASKERVEIN_210_CASE}/askervein_lines.csv --out lines.csv --lee_d 300 --lee_rel_tol 0.10
             WORKING_DIRECTORY ${ASK210_DIR}/lusgs)
    set_tests_properties(rt_askervein_210_erf_lines PROPERTIES LABELS "nightly"
                    FIXTURES_REQUIRED askervein_210_lusgs FIXTURES_SETUP askervein_210_lines
                    ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The same lines against their own gold to 1e-4 (Gold/askervein_210_lines.csv):
    # the ERF tolerances alone would pass the run with the inflow k of before.
    add_test(NAME rt_askervein_210_lines_gold
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/askervein_lines.py compare lines.csv
                ${ASKERVEIN_210_CASE}/Gold/askervein_210_lines.csv --rel_tol 1e-4
             WORKING_DIRECTORY ${ASK210_DIR}/lusgs)
    set_tests_properties(rt_askervein_210_lines_gold PROPERTIES LABELS "nightly"
                    FIXTURES_REQUIRED askervein_210_lines ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The level history (cells, stop reasons, iterations within
    # 10 %) and the stage switches against the gold sequence.
    add_test(NAME rt_askervein_210_level_history
             COMMAND ${Python3_EXECUTABLE} ${SUPPORT}/check_sequencing_log.py ${ASK210_DIR}/lusgs/run.log
                ${ASKERVEIN_210_CASE}/Gold/askervein_210_level_history.json --iter_rel_tol 0.1)
    set_tests_properties(rt_askervein_210_level_history PROPERTIES LABELS "nightly"
                    FIXTURES_REQUIRED askervein_210_lusgs ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Old vs new: the z-line Jacobi configuration of rt_steady_askervein
    # (zjacobi, four sweeps, CFL cap 2, a 100-iteration reference, one level;
    # about 540 iterations) reaches the same lines as the default to 0.1 %.
    steer_add_test(NAME rt_steady_askervein_210_zjacobi NP 4 LABELS "nightly" RUN_DIR ${ASK210_DIR}/zjacobi
                  FIXTURES_SETUP askervein_210_zjacobi FIXTURES_REQUIRED askervein_210_clean
                  PREFIX ${EXPECT_ABORT} --success --timeout 3600 "steer: steady after"
                         "4 zjacobi sweeps" --
                  COMMAND $<TARGET_FILE:steer> ${ASKERVEIN_210_CASE}/inputs_steady_askervein_210
                          terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                          bc.inflow_file=${ASKERVEIN_210_CASE}/askervein_210_inflow.txt
                          steady.sweep=zjacobi steady.zline_sweeps=4 steady.cfl_max=2
                          steady.residual_ref_iterations=100 ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_askervein_210_zjacobi_matches
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/askervein_lines.py check
                steady_askervein_210_plt ${ASK210_DIR}/lusgs/lines.csv
                --terrain ${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                --lines ${ASKERVEIN_210_CASE}/askervein_lines.csv --out lines.csv --rel_tol 1e-3
             WORKING_DIRECTORY ${ASK210_DIR}/zjacobi)
    set_tests_properties(rt_askervein_210_zjacobi_matches PROPERTIES LABELS "nightly"
                    FIXTURES_REQUIRED "askervein_210_zjacobi;askervein_210_lines"
                    ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # One-way nesting on Askervein (Askervein_Nest):
    # the 40 m parent, the 20 m reference and 20 m patches of half-width
    # 1000, 1400 and 2000 m around the hilltop; the 10 m speeds at the masts of
    # lines A and AA against the reference, targets A1 to A3 of the README.
    set(ASKNEST_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/rt_askervein_nest)
    add_test(NAME rt_askervein_nest_clean
             COMMAND ${Python3_EXECUTABLE} -c "import os, shutil, sys; [ (shutil.rmtree(d, ignore_errors=True), os.makedirs(d)) for d in sys.argv[1:] ]"
                ${ASKNEST_DIR})
    set_tests_properties(rt_askervein_nest_clean PROPERTIES LABELS "nightly" FIXTURES_SETUP askervein_nest_clean)
    steer_add_test(NAME rt_askervein_nest_study NP 4 LABELS "nightly" RUN_DIR ${ASKNEST_DIR}
                  FIXTURES_REQUIRED askervein_nest_clean
                  PREFIX ${Python3_EXECUTABLE} ${ASKERVEIN_NEST_CASE}/askervein_nest.py study --
                  COMMAND $<TARGET_FILE:steer> -- ${STEER_TEST_AMREX_FLAGS})
    set_tests_properties(rt_askervein_nest_study PROPERTIES TIMEOUT 7200 ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Old against new for bc.inflow_tke_length: the line LU-SGS run with the
    # inflow k of before (unbounded length) reaches the lines of that run
    # (Gold/askervein_210_lines_unbounded.csv, #43) to 1e-4.
    steer_add_test(NAME rt_steady_askervein_210_unbounded NP 4 LABELS "nightly" RUN_DIR ${ASK210_DIR}/unbounded
                  FIXTURES_SETUP askervein_210_unbounded FIXTURES_REQUIRED askervein_210_clean
                  PREFIX ${EXPECT_ABORT} --success --timeout 3600 "steer: steady after" --
                  COMMAND $<TARGET_FILE:steer> ${ASKERVEIN_210_CASE}/inputs_steady_askervein_210
                          terrain.file=${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                          bc.inflow_file=${ASKERVEIN_210_CASE}/askervein_210_inflow.txt
                          bc.inflow_tke_length=unbounded
                          steady.sweep=lusgs steady.sequencing=1 mesh.hierarchy_levels=2 ${STEER_TEST_AMREX_FLAGS})
    add_test(NAME rt_askervein_210_unbounded_matches
             COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/askervein_lines.py check
                steady_askervein_210_plt ${ASKERVEIN_210_CASE}/Gold/askervein_210_lines_unbounded.csv
                --terrain ${PROJECT_SOURCE_DIR}/extern_erf/askervein.txt
                --lines ${ASKERVEIN_210_CASE}/askervein_lines.csv --out lines.csv --rel_tol 1e-4
             WORKING_DIRECTORY ${ASK210_DIR}/unbounded)
    set_tests_properties(rt_askervein_210_unbounded_matches PROPERTIES LABELS "nightly"
                    FIXTURES_REQUIRED askervein_210_unbounded ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
endif()

# --- Reference archives: steer_refavg end to end -------------------------------
# Three copies of the smoke plotfile at t = 0, 5 and 10 s: their trapezoid
# average (weights 1/4, 1/2, 1/4, fma) reproduces the plotfile bit for bit.
# This checks the archive round trip; the weights themselves are tested in
# the unit tests (identical snapshots cannot tell weights apart).
set(REFAVG_FIX ${Python3_EXECUTABLE} ${REFAVG_CASE}/refavg_fixtures.py)
set(REFAVG_META refavg.case=Smoke refavg.erf_sha=92410d578f612ab9e844c450bf8e900194becfb5
                refavg.machine=kestrel-cpu refavg.nodes=2 refavg.ranks=8 refavg.wall_seconds=1800)
add_test(NAME refavg_snapshots
         COMMAND ${REFAVG_FIX} snapshots smoke_plt00000 refsnap_a:0 refsnap_b:5 refsnap_c:10
         WORKING_DIRECTORY ${SMOKE_DIR})
set_tests_properties(refavg_snapshots PROPERTIES LABELS "regression;smoke"
                FIXTURES_REQUIRED smoke FIXTURES_SETUP refavg_snapshots
                ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
steer_add_test(NAME refavg_build NP 2 LABELS "regression;smoke" RUN_DIR ${SMOKE_DIR}
              FIXTURES_REQUIRED refavg_snapshots FIXTURES_SETUP refavg_archive
              COMMAND $<TARGET_FILE:steer_refavg> "refavg.plotfiles=refsnap_a refsnap_b refsnap_c/"
                      refavg.output=ref_archive
                      "refavg.inputs_files=${SMOKE_CASE}/inputs_smoke ${SMOKE_CASE}/inputs_restart"
                      ${REFAVG_META} ${STEER_TEST_AMREX_FLAGS})
# 2 nodes x 0.5 h x 10 AU = 10 AU
steer_add_test(NAME refavg_verify NP 3 LABELS "regression;smoke" RUN_DIR ${SMOKE_DIR}
              FIXTURES_REQUIRED refavg_archive
              PREFIX ${EXPECT_ABORT} --success
                     "ref_archive verifies: case Smoke, ERF 92410d578, 3 snapshots, kestrel-cpu, 2 node\\(s\\), 8 rank\\(s\\), 10.000 AU"
                     "theta +half-window change 0.000e\\+00" --
              COMMAND $<TARGET_FILE:steer_refavg> refavg.verify=ref_archive
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME refavg_matches NP 1 LABELS "regression;smoke" RUN_DIR ${SMOKE_DIR}
              FIXTURES_REQUIRED refavg_archive
              COMMAND ${FCOMPARE} --allow_diff_grids smoke_plt00000 ref_archive/average)
add_test(NAME refavg_damage
         COMMAND ${REFAVG_FIX} damage ref_archive ref_archive_damaged
         WORKING_DIRECTORY ${SMOKE_DIR})
set_tests_properties(refavg_damage PROPERTIES LABELS "regression;smoke"
                FIXTURES_REQUIRED refavg_archive FIXTURES_SETUP refavg_damaged
                ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
steer_add_test(NAME abort_refavg_damaged NP 2 LABELS "regression;smoke" RUN_DIR ${SMOKE_DIR}
              FIXTURES_REQUIRED refavg_damaged
              PREFIX ${EXPECT_ABORT}
                     "reference ref_archive_damaged does not verify"
                     "average/Level_0/Cell_D_00000: SHA-256 differs from MANIFEST" --
              COMMAND $<TARGET_FILE:steer_refavg> refavg.verify=ref_archive_damaged
                      ${STEER_TEST_AMREX_FLAGS})
steer_add_test(NAME abort_refavg_inputs NP 1 LABELS "regression;smoke"
              PREFIX ${EXPECT_ABORT}
                     "refavg\\.machine must be kestrel-cpu, kestrel-gpu or local \\(got kestrel\\)"
                     "refavg\\.nodes must be >= 1"
                     "refavg\\.erf_sha must be a full 40-character"
                     "refavg\\.plotfiles needs at least 3 plotfiles"
                     "'refavg\\.typo': not an input of namespace 'refavg'" --
              COMMAND $<TARGET_FILE:steer_refavg> refavg.plotfiles=only_one refavg.output=x
                      refavg.case=C refavg.erf_sha=92410d5 refavg.machine=kestrel refavg.nodes=0
                      refavg.typo=1 ${STEER_TEST_AMREX_FLAGS})

steer_add_test(NAME abort_refavg_verify_keys NP 1 LABELS "regression;smoke" RUN_DIR ${SMOKE_DIR}
              FIXTURES_REQUIRED refavg_archive
              PREFIX ${EXPECT_ABORT}
                     "refavg\\.output has no effect with refavg\\.verify; remove it" --
              COMMAND $<TARGET_FILE:steer_refavg> refavg.verify=ref_archive refavg.output=x
                      ${STEER_TEST_AMREX_FLAGS})

# --- external/VERSIONS and the Kestrel scripts --------------------------------
add_test(NAME versions_check
         COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/check_versions.py)
set_tests_properties(versions_check PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
add_test(NAME versions_check_selftest
         COMMAND ${Python3_EXECUTABLE} -m unittest -v test_check_versions
         WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
set_tests_properties(versions_check_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
# The Kestrel scripts cannot run here; at least they must parse. They are
# bash scripts for a Linux cluster, so they are not registered on Windows.
if(NOT WIN32)
    file(GLOB KESTREL_SCRIPTS ${PROJECT_SOURCE_DIR}/tools/kestrel/*.sh)
    foreach(script IN LISTS KESTREL_SCRIPTS)
        get_filename_component(sname ${script} NAME_WE)
        add_test(NAME kestrel_parse_${sname} COMMAND bash -n ${script})
        set_tests_properties(kestrel_parse_${sname} PROPERTIES LABELS unit)
    endforeach()
    # ... and a dry run with stub module/sbatch/srun exercises submit and archive.
    add_test(NAME kestrel_dryrun
             COMMAND bash ${KESTREL_CASE}/kestrel_dryrun.sh ${PROJECT_SOURCE_DIR}
                $<TARGET_FILE:steer_refavg> ${SMOKE_DIR}/smoke_plt00000
                ${CMAKE_CURRENT_BINARY_DIR}/run/kestrel_dryrun)
    set_tests_properties(kestrel_dryrun PROPERTIES LABELS "regression;smoke" FIXTURES_REQUIRED smoke)
    # The nightly GPU job (tools/kestrel/nightly_gpu.sh) with stub git, module, sbatch, srun, cmake and ctest.
    add_test(NAME kestrel_nightly_dryrun
             COMMAND bash ${KESTREL_CASE}/nightly_gpu_dryrun.sh ${PROJECT_SOURCE_DIR}
                ${CMAKE_CURRENT_BINARY_DIR}/run/kestrel_nightly_dryrun)
    set_tests_properties(kestrel_nightly_dryrun PROPERTIES LABELS unit)
    # The WindNinja2019 drivers' timing helper (Tests/Real_Terrain/WindNinja2019/timed_run.sh) and sweep.sh
    # with stub mpirun, steer and python3, on a path with a space (bash scripts: not on Windows).
    add_test(NAME wn2019_timed_run
             COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/Real_Terrain/WindNinja2019/test_timed_run.sh)
    set_tests_properties(wn2019_timed_run PROPERTIES LABELS unit)
endif()
# The terrain and roughness converter of Tests/Real_Terrain/Bolund_Terrain_Files on small made-up grids
# (the script imports numpy).
if(STEER_PYTHON_NUMPY)
    add_test(NAME rt_bolund_files_converter
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Real_Terrain/Bolund_Terrain_Files/to_steer_xyz.py selftest)
    set_tests_properties(rt_bolund_files_converter PROPERTIES LABELS unit)
endif()

# The plotfile reader of the check scripts (extern_erf/erf_plotfile.py, a
# local change): hand-made one-box plotfiles in float and double, little- and
# big-endian, read back exactly.
add_test(NAME erf_plotfile_selftest
         COMMAND ${Python3_EXECUTABLE} -m unittest -v test_erf_plotfile
         WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
set_tests_properties(erf_plotfile_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)

if(STEER_PYTHON_NUMPY)
    add_test(NAME speed_difference_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_speed_difference
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(speed_difference_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
endif()

# The nest-placement check (tools/nest_placement.py) on analytic terrains; it needs numpy and scipy, and
# without them the test is not registered (the configure says so).
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy, scipy"
                RESULT_VARIABLE _steer_scipy OUTPUT_QUIET ERROR_QUIET)
if(_steer_scipy EQUAL 0)
    add_test(NAME nest_placement_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_nest_placement
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(nest_placement_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
else()
    message(STATUS "STEER: numpy or scipy not found for ${Python3_EXECUTABLE}; nest_placement_selftest is not registered")
endif()

# A nested case for one HRRR hour (tools/make_hrrr_case.py) on a cut-out, a checkpoint and plotfiles made in the test:
# no network, no STEER.
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy, scipy, yaml"
                RESULT_VARIABLE _steer_hrrr_python OUTPUT_QUIET ERROR_QUIET)
if(_steer_hrrr_python EQUAL 0)
    add_test(NAME hrrr_case_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_hrrr_case
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(hrrr_case_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Several HRRR hours in order (tools/make_hrrr_hours.py), with a stand-in for mpiexec.
    add_test(NAME hrrr_hours_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_hrrr_hours
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(hrrr_hours_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
else()
    message(STATUS "STEER: numpy, scipy or PyYAML not found for ${Python3_EXECUTABLE}; hrrr_case_selftest and hrrr_hours_selftest are not registered")
endif()

# The plotting tool (tools/steer_plot.py) on hand-made plotfiles with closed-form fields; it needs numpy and
# matplotlib. The marimo notebook's check is skipped inside the test when marimo is missing.
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy, matplotlib"
                RESULT_VARIABLE _steer_mpl OUTPUT_QUIET ERROR_QUIET)
if(_steer_mpl EQUAL 0)
    add_test(NAME steer_plot_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_plot
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_plot_selftest PROPERTIES LABELS unit
                         ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1;MPLBACKEND=Agg")
else()
    message(STATUS "STEER: numpy or matplotlib not found for ${Python3_EXECUTABLE}; steer_plot_selftest is not registered")
endif()

# The hybrid half-width recommender (tools/hybrid_width.py) on analytic ridges; it needs numpy.
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import numpy"
                RESULT_VARIABLE _steer_numpy_hw OUTPUT_QUIET ERROR_QUIET)
if(_steer_numpy_hw EQUAL 0)
    add_test(NAME hybrid_width_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_hybrid_width
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(hybrid_width_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
else()
    message(STATUS "STEER: numpy not found for ${Python3_EXECUTABLE}; hybrid_width_selftest is not registered")
endif()

# --- The extern_erf drift check's own tests -----------------------------------
add_test(NAME drift_check_selftest
         COMMAND ${Python3_EXECUTABLE} -m unittest -v test_check_extern_erf
         WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
set_tests_properties(drift_check_selftest PROPERTIES LABELS unit
                ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)

# The master input reference (Tests/inputs_reference) is what
# tools/input_reference.py --write gives from docs/inputs.rst, and the keys of
# docs/inputs.rst are the keys the readers in Source/ query.
add_test(NAME input_reference_current
         COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tools/input_reference.py --check
         WORKING_DIRECTORY ${PROJECT_SOURCE_DIR})
set_tests_properties(input_reference_current PROPERTIES LABELS unit
                     ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
# STEER_OMP was removed (STEER runs MPI, not OpenMP): a configure
# with -DSTEER_OMP=ON stops at the top-level check, before AMReX is configured.
# The parent's generator and compilers, so the child reaches the check.
add_test(NAME cmake_steer_omp_refused
         COMMAND ${CMAKE_COMMAND} -S ${PROJECT_SOURCE_DIR} -B ${CMAKE_CURRENT_BINARY_DIR}/run/cmake_steer_omp_refused
                 -G "${CMAKE_GENERATOR}" "-DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}"
                 "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}" -DSTEER_OMP=ON)
set_tests_properties(cmake_steer_omp_refused PROPERTIES LABELS unit
                     PASS_REGULAR_EXPRESSION "STEER_OMP was removed")
# The old option names (GUST_*, the solver's name until December 2026, and
# ABLSTEADY_*) still reach the STEER_* options. Each case stops at a check that
# comes before AMReX is configured: the OpenMP refusal, or STEER_FFT=OFF.
set(_cmake_child -G "${CMAKE_GENERATOR}" "-DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}"
                 "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}")
add_test(NAME cmake_gust_omp_refused
         COMMAND ${CMAKE_COMMAND} -S ${PROJECT_SOURCE_DIR} -B ${CMAKE_CURRENT_BINARY_DIR}/run/cmake_gust_omp_refused
                 ${_cmake_child} -DGUST_OMP=ON)
set_tests_properties(cmake_gust_omp_refused PROPERTIES LABELS unit
                     PASS_REGULAR_EXPRESSION "STEER_OMP was removed")
# GUST_FFT=OFF becomes STEER_FFT=OFF, with a warning.
add_test(NAME cmake_gust_option_alias
         COMMAND ${CMAKE_COMMAND} -S ${PROJECT_SOURCE_DIR} -B ${CMAKE_CURRENT_BINARY_DIR}/run/cmake_gust_option_alias
                 ${_cmake_child} -DGUST_FFT=OFF)
set_tests_properties(cmake_gust_option_alias PROPERTIES LABELS unit
                     PASS_REGULAR_EXPRESSION "GUST_FFT is deprecated; use STEER_FFT.*STEER needs STEER_FFT=ON")
# Given together, STEER_FFT wins over GUST_FFT, and ABLSTEADY_FFT over GUST_FFT.
add_test(NAME cmake_steer_option_wins
         COMMAND ${CMAKE_COMMAND} -S ${PROJECT_SOURCE_DIR} -B ${CMAKE_CURRENT_BINARY_DIR}/run/cmake_steer_option_wins
                 ${_cmake_child} -DSTEER_FFT=OFF -DGUST_FFT=ON)
set_tests_properties(cmake_steer_option_wins PROPERTIES LABELS unit
                     PASS_REGULAR_EXPRESSION "GUST_FFT is deprecated and ignored: STEER_FFT is given.*STEER needs STEER_FFT=ON")
add_test(NAME cmake_oldest_option_wins
         COMMAND ${CMAKE_COMMAND} -S ${PROJECT_SOURCE_DIR} -B ${CMAKE_CURRENT_BINARY_DIR}/run/cmake_oldest_option_wins
                 ${_cmake_child} -DGUST_FFT=ON -DABLSTEADY_FFT=OFF)
set_tests_properties(cmake_oldest_option_wins PROPERTIES LABELS unit
                     PASS_REGULAR_EXPRESSION "ABLSTEADY_FFT is deprecated; use STEER_FFT.*STEER needs STEER_FFT=ON")
# The check's own tests, on a throw-away docs/ and Source/.
add_test(NAME input_reference_selftest
         COMMAND ${Python3_EXECUTABLE} -m unittest -v test_input_reference
         WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
set_tests_properties(input_reference_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)

# --- The case set-up tool and the deck checker ----------------------------------
# The deck checker (tools/check_steer_inputs.py) needs only the standard library.
add_test(NAME steer_input_checker_selftest
         COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_input_checker
         WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
set_tests_properties(steer_input_checker_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
# The case set-up tool (tools/make_steer_case.py) reads YAML and terrain grids
# with PyYAML and numpy; without them its tests are not registered (the
# configure says so).
execute_process(COMMAND ${Python3_EXECUTABLE} -c "import yaml, numpy"
                RESULT_VARIABLE _steer_case_python OUTPUT_QUIET ERROR_QUIET)
if(_steer_case_python EQUAL 0)
    add_test(NAME steer_case_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_case
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_case_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The wind library (tools/make_steer_library.py, tools/steer_library/) on plotfiles written in the test.
    add_test(NAME steer_library_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_library
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_library_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Ensemble statistics and WindNinja-format output of a wind library (tools/steer_library/ensemble.py, grids.py)
    # on libraries written in the test.
    add_test(NAME steer_ensemble_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_ensemble
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_ensemble_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The fit of a wind library to weather stations (tools/steer_library/stations.py), on libraries written in the
    # test.
    add_test(NAME steer_stations_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_stations
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_stations_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The forecast hours of weather models (tools/steer_library/nwp.py, forecast.py), with no network; the tests on real
    # GRIB fields (tools/testdata/nwp) skip without eccodes.
    add_test(NAME steer_forecast_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_forecast
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_forecast_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # WRF files and one run per forecast hour (tools/steer_library/wrf.py, hourly.py, tools/make_forecast_runs.py), with no
    # solver run; the tests that write WRF files skip without netCDF4.
    add_test(NAME steer_hourly_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_hourly
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_hourly_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Runs started from weather stations and matched to them (tools/steer_library/station_runs.py,
    # tools/make_station_run.py), with a stand-in for STEER.
    add_test(NAME steer_station_runs_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_station_runs
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_station_runs_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Fire-behaviour files of a wind library (tools/steer_library/atm.py): the FARSITE/FlamMap atmosphere file
    # and the cloud grid, on a library written in the test.
    add_test(NAME steer_atm_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_atm
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_atm_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # GeoTIFF, shapefile and KMZ outputs of a wind library (tools/steer_library/geotiff.py, shapefile.py,
    # kmz.py), the clip and the output resolution, on a library written in the test.
    add_test(NAME steer_gis_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_gis
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_gis_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Velocity-fluctuation, u/v and JSON grids of a wind library (tools/steer_library/turbulence.py, jsongrid.py), on a
    # library written in the test.
    add_test(NAME steer_turbulence_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_turbulence
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_turbulence_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Latitude and longitude points, EPSG:4326 grids and directions from true north (wind.direction_north,
    # tools/steer_library/geographic.py), against the projection itself, on a library written in the test.
    add_test(NAME steer_north_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_north
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_north_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Resumable sweeps: run.sh and the window skip a finished direction (tools/steer_case/resume.py), with a fake
    # steer; the run.sh tests skip on Windows.
    add_test(NAME steer_resume_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_resume
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_resume_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Upstream roughness per wind direction from a regional map (tools/steer_case/fetch.py,
    # wind.upstream_roughness = auto) on maps made in the test.
    add_test(NAME steer_fetch_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_fetch
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_fetch_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The boundary-layer wind profile of Gryning et al. (2007) (tools/steer_case/gryning.py,
    # wind.profile = gryning) against integrals of its gradients.
    add_test(NAME steer_gryning_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_gryning
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_gryning_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The low-level jet (tools/steer_case/jet.py, wind.profile = low_level_jet) against a finite-difference
    # solution, and the smooth inversion (atmosphere.inversion.shape = smooth) against published fits.
    add_test(NAME steer_jet_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_jet
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_jet_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # A wind from two rasters (tools/steer_case/wind_grid.py, wind.speed_grid and wind.direction_grid) against closed
    # forms, on grids and a parent checkpoint made in the test.
    add_test(NAME steer_wind_grid_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_wind_grid
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_wind_grid_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The mesh presets and the run without a solve (tools/steer_case/presets.py, mesh.preset and
    # solver.mode = mass_consistent).
    add_test(NAME steer_presets_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_presets
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_presets_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Slope winds driven by the sun (tools/steer_case/slope_wind.py, slope_wind in the case description).
    add_test(NAME steer_slope_wind_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_slope_wind
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_slope_wind_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The arriving air from the date, the time and the clouds (tools/steer_case/stability.py, stability in the case description).
    add_test(NAME steer_stability_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_stability
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_stability_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The landscape file (tools/steer_case/lcp.py and landscape.py, surface.landscape) on files made in the test; its
    # GeoTIFF tests and the comparison with GDAL's driver skip without rasterio.
    add_test(NAME steer_landscape_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_landscape
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_landscape_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Heights above the vegetation (tools/steer_case/displacement.py and tools/steer_library/vegetation.py;
    # wind.height_above, build --heights-above) against closed forms, on plotfiles made in the test.
    add_test(NAME steer_vegetation_heights_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_vegetation_heights
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_vegetation_heights_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # Units, void filling, the retry on smoother ground, the stations' KML, time zones and the PDF map
    # (tools/steer_case/quantity.py, voids.py, smooth_retry.py; tools/steer_library/station_kml.py, localtime.py, pdfmap.py).
    add_test(NAME steer_conveniences_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_conveniences
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_conveniences_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # The terrain download (tools/fetch_terrain.py) on tiles made in the test: no network.
    add_test(NAME steer_dem_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_dem
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_dem_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    # What the Windows package adds to the tools (docs/packaging.rst): make_steer_case.py --run, steer_gui.py
    # --run-and-close (skipped without PySide6) and the licence texts, with a stand-in for STEER.
    add_test(NAME steer_package_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_package
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_package_selftest PROPERTIES LABELS unit
                         ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1;QT_QPA_PLATFORM=offscreen")
    # The STEER window (tools/steer_gui.py): what is behind its pages, and the pages, whose tests skip without PySide6
    # (the rest runs); offscreen, so no display is needed.
    add_test(NAME steer_projects_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_projects
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_projects_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    add_test(NAME steer_site_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_site
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_site_selftest PROPERTIES LABELS unit ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    add_test(NAME steer_window_selftest
             COMMAND ${Python3_EXECUTABLE} -m unittest -v test_steer_window
             WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/tools)
    set_tests_properties(steer_window_selftest PROPERTIES LABELS unit
                         ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1;QT_QPA_PLATFORM=offscreen")
    execute_process(COMMAND ${Python3_EXECUTABLE} -c "import PySide6"
                    RESULT_VARIABLE _steer_window_python OUTPUT_QUIET ERROR_QUIET)
    if(NOT _steer_window_python EQUAL 0)
        message(STATUS "STEER: PySide6 not found for ${Python3_EXECUTABLE}; steer_window_selftest "
                       "runs without its window tests (pip install PySide6)")
    endif()
    # Cases written from YAML files and run through their run.sh (a bash
    # script: not on Windows); Tests/Infrastructure/Case_Setup/README.md.
    if(NOT WIN32)
        set(_case_launch "")
        if(STEER_MPI)
            # one string for run.sh's MPI=: the preflags are CMake lists (GPU CI: --gpus-per-task=1;--gpu-bind=none)
            string(JOIN " " _case_launch ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                   ${STEER_MPIEXEC_PREFLAGS})
        endif()
        foreach(case IN ITEMS flat_sweep flat_nest column_target column_axis hill upstream gryning jet
                wind_grid wind_grid_uniform wind_grid_adjust fast landscape stability stability_night)
            set(_case_dir ${CMAKE_CURRENT_BINARY_DIR}/run/rt_case_setup_${case})
            file(MAKE_DIRECTORY ${_case_dir})
            add_test(NAME rt_case_setup_${case}
                     COMMAND ${Python3_EXECUTABLE} ${CASE_SETUP_CASE}/check_case_setup.py ${case}
                             --steer $<TARGET_FILE:steer> --mpi "${_case_launch}" --precision ${STEER_PRECISION}
                             -- ${STEER_TEST_AMREX_FLAGS}
                     WORKING_DIRECTORY ${_case_dir})
            set_tests_properties(rt_case_setup_${case} PROPERTIES LABELS "regression;smoke" PROCESSORS 2
                                 ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
        endforeach()
        # The slope wind on a ridge, added to the first guess and to a solved run's checkpoint;
        # Tests/Infrastructure/Slope_Wind/README.md.
        set(_case_dir ${CMAKE_CURRENT_BINARY_DIR}/run/rt_slope_wind)
        file(MAKE_DIRECTORY ${_case_dir})
        add_test(NAME rt_slope_wind
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Slope_Wind/check_slope_wind.py
                         --steer $<TARGET_FILE:steer> --mpi "${_case_launch}" --precision ${STEER_PRECISION}
                         -- ${STEER_TEST_AMREX_FLAGS}
                 WORKING_DIRECTORY ${_case_dir})
        set_tests_properties(rt_slope_wind PROPERTIES LABELS "regression;smoke" PROCESSORS 2
                             ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
        # Runs started from stations sampled from a known run, matched until its driving wind comes back;
        # Tests/Infrastructure/Station_Matching/README.md.
        foreach(part IN ITEMS one fast spread uniform)
            set(_case_dir ${CMAKE_CURRENT_BINARY_DIR}/run/rt_station_matching_${part})
            file(MAKE_DIRECTORY ${_case_dir})
            add_test(NAME rt_station_matching_${part}
                     COMMAND ${Python3_EXECUTABLE}
                             ${CMAKE_CURRENT_SOURCE_DIR}/Infrastructure/Station_Matching/check_station_matching.py ${part}
                             --steer $<TARGET_FILE:steer> --mpi "${_case_launch}" -- ${STEER_TEST_AMREX_FLAGS}
                     WORKING_DIRECTORY ${_case_dir})
            set_tests_properties(rt_station_matching_${part} PROPERTIES LABELS regression PROCESSORS 2
                                 ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
        endforeach()
        # A wind library from a hill sweep: the blend at 270 of the 260 and 280 runs against the 270 run;
        # Tests/Infrastructure/Library_Hill/README.md.
        set(_case_dir ${CMAKE_CURRENT_BINARY_DIR}/run/rt_library_hill)
        file(MAKE_DIRECTORY ${_case_dir})
        add_test(NAME rt_library_hill
                 COMMAND ${Python3_EXECUTABLE} ${LIBRARY_HILL_CASE}/check_library_hill.py
                         --steer $<TARGET_FILE:steer> --mpi "${_case_launch}" -- ${STEER_TEST_AMREX_FLAGS}
                 WORKING_DIRECTORY ${_case_dir})
        set_tests_properties(rt_library_hill PROPERTIES LABELS regression PROCESSORS 2
                             ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
        # Ensemble statistics and WindNinja-format grids from a georeferenced hill sweep on 4 ranks;
        # Tests/Infrastructure/Library_Ensemble/README.md.
        set(_ensemble_launch "")
        if(STEER_MPI)
            string(JOIN " " _ensemble_launch ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 ${MPIEXEC_PREFLAGS}
                   ${STEER_MPIEXEC_PREFLAGS})
        endif()
        set(_case_dir ${CMAKE_CURRENT_BINARY_DIR}/run/rt_library_ensemble)
        file(MAKE_DIRECTORY ${_case_dir})
        add_test(NAME rt_library_ensemble
                 COMMAND ${Python3_EXECUTABLE} ${LIBRARY_ENSEMBLE_CASE}/check_library_ensemble.py
                         --steer $<TARGET_FILE:steer> --mpi "${_ensemble_launch}" -- ${STEER_TEST_AMREX_FLAGS}
                 WORKING_DIRECTORY ${_case_dir})
        set_tests_properties(rt_library_ensemble PROPERTIES LABELS regression PROCESSORS 4
                             ENVIRONMENT PYTHONDONTWRITEBYTECODE=1)
    endif()
else()
    message(STATUS "STEER: PyYAML or numpy not found for ${Python3_EXECUTABLE}; "
                   "steer_case_selftest, steer_library_selftest, steer_ensemble_selftest, steer_stations_selftest, steer_forecast_selftest, steer_hourly_selftest, steer_station_runs_selftest, steer_atm_selftest, steer_gis_selftest, steer_north_selftest, steer_resume_selftest, steer_fetch_selftest, steer_gryning_selftest, steer_jet_selftest, steer_presets_selftest, steer_slope_wind_selftest, steer_stability_selftest, steer_landscape_selftest, steer_vegetation_heights_selftest, steer_conveniences_selftest, steer_package_selftest, "
                   "steer_dem_selftest, steer_projects_selftest, steer_site_selftest, steer_window_selftest, rt_case_setup_*, rt_slope_wind, rt_station_matching_*, rt_library_ensemble and "
                   "rt_library_hill are not registered")
endif()
