#include "Domain.H"

#include "AblSetup.H"
#include "BoundaryConditions.H"
#include "BuildingLoads.H"
#include "Buildings.H"
#include "BuildingForcing.H"
#include "BuildingTheta.H"
#include "BuildingTke.H"
#include "Canopy.H"
#include "CanopyDrag.H"
#include "Closure.H"
#include "ColumnGuess.H"
#include "ColumnSponge.H"
#include "Convection.H"
#include "Driver.H"
#include "Forcing.H"
#include "GroundHeatFlux.H"
#include "StateIO.H"
#include "Initializer.H"
#include "NestBuildings.H"
#include "PvArray.H"
#include "PvForcing.H"
#include "PvHeat.H"
#include "PvLoads.H"
#include "PvPorous.H"
#include "PvTableWind.H"
#include "NestDefect.H"
#include "NestFaceFlux.H"
#include "NestRelax.H"
#include "NestInject.H"
#include "NestFaces.H"
#include "NestParent.H"
#include "Nests.H"
#include "HybridTerrain.H"
#include "ImmersedTerrain.H"
#include "InflowColumn.H"
#include "Inputs.H"
#include "Mesh.H"
#include "MeshHierarchy.H"
#include "Poisson.H"
#include "PressureGradientField.H"
#include "Sequencing.H"
#include "TimeDriver.H"
#include "TimeTerm.H"
#include "Simplec.H"
#include "SlopeWind.H"
#include "State.H"
#include "SurfaceLayer.H"
#include "TurbulenceOutput.H"
#include "UnsteadyOutput.H"
#include "Vapour.H"
#include "WallDistance.H"
#include "ZLevels.H"

#include <AMReX_Print.H>
#include <AMReX_Utility.H>

#include <algorithm>
#include <cstdio>
#include <memory>
#include <limits>
#include <string>

namespace steer {

std::string run_domain (const DomainRole& role)
{
    // A nest takes the outer deck and replaces what Nests.H derives.
    const NestSpec* const nest = role.nest;
    const std::string role_name = nest != nullptr ? "nest." + nest->name : std::string("outer domain");
    std::string final_chk;
    // The inputs: mesh, terrain, io; with the initializer (init.first_guess =
    // profile) or the SIMPLEC stage (steady.stage = simplec) the boundary
    // conditions (bc.*) and the Poisson controls (solver.poisson_*); with the
    // stage also the closure (turb.*), the forcing (forcing.*), the
    // convection (convection.*), the stage's own (simplec.*) and the driver's
    // (steady.*).
    // The named set-up (AblSetup.H) gives its keys their defaults before any reader.
    const AblSetupOptions abl = read_abl_setup_options();
    if (!abl.errors.empty()) {
        std::string all = "steer: invalid inputs:";
        for (const auto& e : abl.errors) { all += "\n  " + e; }
        amrex::Abort(all);
    }
    apply_abl_setup_defaults(abl);
    Inputs in = parse_inputs();
    if (nest != nullptr) { apply_nest_inputs(*nest, in); }
    // A joint restart (JointRecord.H): a nest restarts from the checkpoint the record names.
    if (nest != nullptr && role.resume != nullptr) { in.io.restart = role.resume->chk; }
    auto err = validate(in);
    // The hybrid mesh's defaults need valid mesh inputs (HybridTerrain.H).
    if (err.empty()) {
        for (const auto& line : apply_hybrid_defaults(in)) { amrex::Print() << "steer: " << line << "\n"; }
    }
    InitOptions iopt = read_init_options();
    SteadyOptions sopt = read_steady_options();
    SequencingOptions seq = read_sequencing_options();
    if (nest != nullptr) {
        // From its parent on level 0; the probes are the outer domain's.
        // The outer deck's init.* keys set up the outer domain's first guess: a nest's
        // field comes from the outer domain, so they are not checked again here
        // (init.projection, alpha_h and alpha_v still apply, value-checked as before).
        iopt.first_guess = role.resume != nullptr ? InitOptions::FirstGuess::none : InitOptions::FirstGuess::nest;
        iopt.given.clear();
        iopt.obrien = false;   // the parent gives w: no O'Brien pass (nor its log line)
        seq.enabled = false;
        seq.given.clear();
        sopt.probes_file.clear();
    }
    const bool initialize = (iopt.first_guess != InitOptions::FirstGuess::none);
    const bool solve = (sopt.stage != StageKind::none);
    // init.slope_wind_file on a restart with no stage: the checkpoint's wind takes the layer and one adjustment
    // (SlopeWind.H), which needs the faces (bc.*) and the Poisson solver (solver.*).
    const bool slope_restart = !iopt.slope_wind_file.empty() && !in.io.restart.empty() && !solve;
    const bool newton = (sopt.stage == StageKind::simplec_newton);
    const bool unsteady = (sopt.stage == StageKind::unsteady);
    // steady.stage = unsteady (TimeDriver.H): the unsteady.* keys; without it every one has no effect.
    UnsteadyOptions uopt;
    if (unsteady) { uopt = read_unsteady_options(); }
    BoundaryInputs bin;
    PoissonOptions popt;
    SurfaceLayerOptions surf;
    ClosureOptions copt;
    ForcingOptions fopt;
    ConvectionInputs cin;
    SimplecOptions simplec;
    std::string frozen_name = "simplec.theta = frozen";   // the value the user gave, for the messages
    NewtonStageOptions newton_opt;
    bool surface_layer = false;
    if (initialize || solve || slope_restart) {
        bin = read_boundary_inputs();
        // Absolute heights from the terrain's zero, as on a mesh that follows the terrain.
        if (in.terrain.ground_immersed()) { bin.height_origin = in.terrain.flat_height; }
        if (nest != nullptr) {
            apply_nest_boundary_inputs(role.parent_chk, in.mesh.is_periodic,
                                       read_nest_options().damping == NestDamping::outer, bin);
        }
        // The first guess uses the profile on any geometry; a restart keeps
        // the deck of the run it continues, inflow keys included.
        // A nest's first guess is its parent's field, not the profile.
        bin.profile_needed = (initialize && iopt.first_guess != InitOptions::FirstGuess::nest) || !in.io.restart.empty();
        popt = read_poisson_options();
        surface_layer = (bin.face[amrex::Orientation(2, amrex::Orientation::low)] == FaceType::surface_layer);
        // The surface layer's options are not used by the initial field; they
        // are read so that their range checks run.
        if (surface_layer) { surf = read_surface_layer_options(); }
    }
    if (solve) {
        copt = read_closure_options();
        for (const auto& line : apply_immersed_closure_defaults(in.terrain, copt, err)) { amrex::Print() << "steer: " << line << "\n"; }
        use_closure_constants(bin, surf, copt.Cmu0, copt.kappa, copt.max_geom_lscale);
        fopt = read_forcing_options();
        // A nest: the forcing and the surface flux the outer run used (OuterOutcome).
        if (role.from_outer != nullptr) { take_outer_forcing(*role.from_outer, fopt, surf); }
        cin = read_convection_options();
        if (cin.hybrid.active() && newton) {
            err.emplace_back("convection.hybrid_sigma_max is not supported with steady.stage = simplec_newton");
        }
        if (cin.hybrid.active() && !(copt.realizability > 0)) {
            err.emplace_back("convection.hybrid_sigma_max needs turb.realizability > 0 (the blend follows the nu_t cap)");
        }
        if (cin.hybrid.active() && unsteady) {
            err.emplace_back("convection.hybrid_sigma_max is not supported with steady.stage = unsteady (the blend "
                             "changes with the inner residual, so the operator would change within and between steps)");
        }
        // isnan first: the ordered comparison traps on NaN (check_closure_options reports it).
        if (unsteady && !std::isnan(copt.nut_relax_end) && copt.nut_relax_end > 0) {
            err.emplace_back("turb.nut_relax_end is not supported with steady.stage = unsteady (the end follows the "
                             "inner residual, so nu_t would change from relaxed to unrelaxed within a physical step)");
        }
        if (cin.hybrid.active() && !in.io.restart.empty()) {
            err.emplace_back("convection.hybrid_sigma_max is not supported with io.restart (the blend is not in the "
                             "checkpoint, so a restart would not continue the run)");
        }
        simplec = read_simplec_options();
        if (simplec.theta_buoyant) { frozen_name = "simplec.theta = frozen_buoyant"; }
        if (newton && simplec.theta_frozen) {
            err.emplace_back(frozen_name + " is not supported with steady.stage = simplec_newton (the Newton stage "
                             "solves theta)");
        }
        if (simplec.theta_frozen && !in.io.restart.empty()) {
            err.emplace_back(frozen_name + " is not supported with io.restart (theta is held at the first guess; restart with "
                             "simplec.theta = solve, or start again from the first guess)");
        }
        if (newton) {
            newton_opt = read_newton_stage_options(sopt, copt);
        } else {
            // The Newton stage's keys, and the switch rules (one stage: nothing to switch to).
            for (const auto& k : sopt.given) {
                if (k == "newton_preconditioner" || k == "newton_fallback_failures" || k == "newton_cfl_max"
                    || k.rfind("switch_", 0) == 0) {
                    err.emplace_back("steady." + k + " has no effect without steady.stage = simplec_newton");
                }
            }
            for (const InputEntry& e : parmparse_entries()) {
                if (e.name.rfind("steady.newton_", 0) == 0 && e.name != "steady.newton_preconditioner"
                    && e.name != "steady.newton_fallback_failures" && e.name != "steady.newton_cfl_max") {
                    err.emplace_back(e.name + " has no effect without steady.stage = simplec_newton");
                }
            }
            if (amrex::ParmParse("turb").contains("frozen_switch")) {
                err.emplace_back("turb.frozen_switch has no effect without steady.stage = simplec_newton");
            }
        }
    } else {
        // Keys of the stage alone have no effect without it.
        for (const InputEntry& e : parmparse_entries()) {
            for (const char* ns : {"forcing.", "convection.", "simplec.", "turb."}) {
                if (e.name.rfind(ns, 0) == 0) { err.emplace_back(e.name + " has no effect without steady.stage = simplec"); }
            }
        }
        if (!in.io.turb_plot_file.empty()) { err.emplace_back("io.turb_plot_file has no effect without steady.stage = simplec"); }
        for (const auto& k : sopt.given) {
            if (k != "stage") { err.emplace_back("steady." + k + " has no effect without steady.stage = simplec"); }
        }
        // The Newton stage's keys that steady.* does not read (Newton.H, Continuation.H).
        for (const InputEntry& e : parmparse_entries()) {
            if (e.name.rfind("steady.newton_", 0) == 0 && e.name != "steady.newton_preconditioner"
                && e.name != "steady.newton_fallback_failures" && e.name != "steady.newton_cfl_max") {
                err.emplace_back(e.name + " has no effect without steady.stage = simplec_newton");
            }
        }
        for (const auto& k : seq.given) { err.emplace_back("steady." + k + " has no effect without steady.stage = simplec"); }
    }
    if (solve) {
        for (auto& e : check_sequencing_options(seq, sopt.criterion, in.mesh)) { err.push_back(std::move(e)); }
    }
    if (sopt.plot_interval > 0) {
        // steady.plot_interval: the plotfiles of the single steady run's loop (below). The other loops
        // (the unsteady run's, a joint run's exchanges, the coarse levels of grid sequencing) do not write them.
        if (unsteady) {
            err.emplace_back("steady.plot_interval has no effect with steady.stage = unsteady (unsteady.plot_interval "
                             "writes the plotfiles of an unsteady run)");
        } else if (solve) {
            if (in.io.write_plotfile != 1) { err.emplace_back("steady.plot_interval > 0 needs io.write_plotfile = 1"); }
            if (seq.enabled) { err.emplace_back("steady.plot_interval > 0 is not supported with steady.sequencing = 1"); }
            if (role.nests != nullptr && nest == nullptr) {
                err.emplace_back("steady.plot_interval > 0 is not supported with nest.names (a joint run)");
            }
        }
    }
    if (unsteady) {
        // The steady stop and its monitors are not the stop of an unsteady run (TimeDriver.H).
        for (const auto& k : sopt.given) {
            if (k == "max_iterations" || k == "residual_drop_orders" || k == "monitor_rel_tol" || k == "monitor_window"
                || k == "confidence" || k == "confidence_height") {
                err.emplace_back("steady." + k + " has no effect with steady.stage = unsteady (each physical step stops at "
                                 "unsteady.inner_drop_orders or unsteady.max_inner)");
            }
        }
        if (!sopt.probes_file.empty()) {
            err.emplace_back("steady.probes_file has no effect with steady.stage = unsteady (unsteady.probes_file names the "
                             "probes of an unsteady run)");
        }
        if (seq.enabled) {
            err.emplace_back("steady.sequencing = 1 is not supported with steady.stage = unsteady yet (the first step "
                             "starts from the first guess or the restart on level 0)");
        }
        if (uopt.checkpoint_interval > 0 && in.io.write_checkpoint != 1) {
            err.emplace_back("unsteady.checkpoint_interval > 0 needs io.write_checkpoint = 1");
        }
        if (uopt.plot_interval > 0 && in.io.write_plotfile != 1) {
            err.emplace_back("unsteady.plot_interval > 0 needs io.write_plotfile = 1");
        }
        if (amrex::ParmParse("io").contains("iteration_log")) {
            err.emplace_back("io.iteration_log has no effect with steady.stage = unsteady (one line per physical step)");
        }
    } else {
        for (const InputEntry& e : parmparse_entries()) {
            if (e.name.rfind("unsteady.", 0) == 0) { err.emplace_back(e.name + " has no effect without steady.stage = unsteady"); }
        }
    }
    // The forest canopy (Canopy.H): read in every run, so that a run without
    // the stage writes the drag field with its plotfile.
    const CanopyOptions canopy_opt = read_canopy_options(in.terrain.idw_neighbors, static_cast<double>(in.terrain.idw_power));
    for (auto& e : check_canopy_options(canopy_opt)) { err.push_back(std::move(e)); }
    // The relaxation towards measured profiles (MastRelaxation.H).
    MastRelaxationOptions mast_opt = read_mast_options();
    {
        MastRelaxationFacts mf;
        mf.solve = solve;
        mf.unsteady = unsteady;
        mf.nests = amrex::ParmParse("nest").contains("names") || role.nest != nullptr;
        mf.ground_immersed = in.terrain.ground_immersed();
        mf.representation = in.terrain.representation;
        auto merr = check_mast_options(mast_opt, mf);
        if (merr.empty() && mast_opt.active()) {   // the files before the mesh is built
            read_stations(mast_opt);
            merr = mast::check_places(mast_opt.stations, in.mesh.prob_lo, in.mesh.prob_hi);
        }
        for (auto& e : merr) { err.push_back(std::move(e)); }
    }
    // The buildings (Buildings.H, BuildingForcing.H): one level and SIMPLEC with z-line sweeps.
    BuildingsOptions buildings_opt = read_buildings_options();
    // The lee options' zone acts with the closure's cap (and the upwind blend, which needs the cap).
    buildings_opt.limiter_zone_acts = buildings_opt.active() && buildings_opt.wall_tke && buildings_opt.limiter_zone > 0
                                      && copt.realizability > 0;
    if (solve && buildings_opt.active() && buildings_opt.limiter_zone > 0 && !(copt.realizability > 0)
        && std::find(buildings_opt.given.begin(), buildings_opt.given.end(), "limiter_zone") != buildings_opt.given.end()) {
        err.emplace_back("buildings.limiter_zone has no effect without turb.realizability > 0 (the zone fades out the "
                         "eddy-viscosity cap and the upwind blend that needs it)");
    }
    for (auto& e : check_buildings_options(buildings_opt)) { err.push_back(std::move(e)); }
    if (!solve && buildings_opt.active() && !buildings_opt.force_file.empty()) {
        err.emplace_back("buildings.force_file has no effect without steady.stage (the force is the residual of a solved state)");
    }
    // mass_inflow_outflow's fixed points are held out of the pressure correction (Simplec.cpp
    // hold_fixed_boundary_faces), which mlmg's operator cannot do.
    if (solve && popt.backend == "mlmg" && bin.mio_inflow_angle < 90
        && std::any_of(bin.face.begin(), bin.face.end(), [] (FaceType t) { return t == FaceType::mass_inflow_outflow; })) {
        err.emplace_back("solver.poisson_backend = mlmg cannot solve with a mass_inflow_outflow face whose normal velocity is "
                         "fixed somewhere (bc.mio_inflow_angle < 90); use gmres_mlmg or gmres_fft");
    }
    if (solve && buildings_opt.active()) {
        if (newton) { err.emplace_back("buildings.type = immersed_forcing is not supported with steady.stage = simplec_newton yet"); }
        if (sopt.sweep != SweepKind::zjacobi) { err.emplace_back("buildings.type = immersed_forcing needs z-line sweeps (steady.sweep) for now"); }
        if (in.mesh.hierarchy_levels > 1) { err.emplace_back("buildings.type = immersed_forcing needs mesh.hierarchy_levels = 1 for now"); }
        if (popt.backend == "mlmg") {
            err.emplace_back("solver.poisson_backend = mlmg cannot solve with buildings (no solid cells in its operator); use gmres_mlmg or gmres_fft");
        }
    }
    // PV panels (PvArray.H, PvForcing.H): one level and SIMPLEC with z-line sweeps, as buildings; without a stage the
    // geometry is written with the plotfile.
    const PvOptions pv_opt = read_pv_options();
    for (auto& e : check_pv_options(pv_opt)) { err.push_back(std::move(e)); }
    // The porous array (PvPorous.H): a solve on one level of the terrain-following mesh.
    if (pv_opt.porous()) {
        const std::string what = "pv.type = porous ";
        if (!solve) { err.emplace_back(what + "needs steady.stage (the slab acts in a solve)"); }
        if (solve && simplec.theta_frozen && pv_opt.has("theta_mode") && pv_opt.theta_mode() != PvThetaMode::none) {
            err.emplace_back("pv.theta_mode = " + pv_opt.theta_mode_name + " has no effect with simplec.theta = frozen (theta is not solved)");
        }
        if (buildings_opt.active()) { err.emplace_back(what + "is not supported with buildings.type yet"); }
        if (newton) { err.emplace_back(what + "is not supported with steady.stage = simplec_newton yet"); }
        if (unsteady) { err.emplace_back(what + "is not supported with steady.stage = unsteady yet"); }
        if (in.terrain.ground_immersed()) {
            err.emplace_back(what + "is not supported with terrain.representation = " + in.terrain.representation
                             + " yet (the slab stands on the terrain-following mesh's ground)");
        }
        if (in.mesh.hierarchy_levels > 1) { err.emplace_back(what + "needs mesh.hierarchy_levels = 1"); }
        if (amrex::ParmParse("nest").contains("names")) { err.emplace_back("nest.names is not supported with pv.type yet"); }
    }
    if (pv_opt.panels()) {
        if (!solve) {
            if (pv_opt.has("z0")) { err.emplace_back("pv.z0 has no effect without steady.stage (the panels' wall law acts in a solve)"); }
            if (pv_opt.has("force_file")) {
                err.emplace_back("pv.force_file has no effect without steady.stage (the load is the residual of a solved state)");
            }
            if (pv_opt.has("table_wind_file")) {
                err.emplace_back("pv.table_wind_file has no effect without steady.stage (the wind is that of a solved state)");
            }
            if (pv_opt.has("theta_mode")) { err.emplace_back("pv.theta_mode has no effect without steady.stage (the panels' heat acts in a solve)"); }
        } else {
            if (simplec.theta_frozen && pv_opt.has("theta_mode") && pv_opt.theta_mode() != PvThetaMode::none) {
                err.emplace_back("pv.theta_mode = " + pv_opt.theta_mode_name + " has no effect with simplec.theta = frozen (theta is not solved)");
            }
            if (buildings_opt.active()) { err.emplace_back("pv.type = panels is not supported with buildings.type yet"); }
            if (newton) { err.emplace_back("pv.type = panels is not supported with steady.stage = simplec_newton yet"); }
            if (unsteady && pv_opt.theta_mode() == PvThetaMode::energy_balance) {
                err.emplace_back("pv.theta_mode = energy_balance is not supported with steady.stage = unsteady yet (the panels have no "
                                 "heat capacity in time)");
            }
            if (unsteady && pv_opt.has("force_file")) {
                err.emplace_back("pv.force_file is not supported with steady.stage = unsteady yet (one row per table at the end of a steady run)");
            }
            if (unsteady && pv_opt.has("table_wind_file")) {
                err.emplace_back("pv.table_wind_file is not supported with steady.stage = unsteady yet (one row per table at the end of a steady run)");
            }
            if (sopt.sweep != SweepKind::zjacobi) { err.emplace_back("pv.type = panels needs z-line sweeps (steady.sweep) for now"); }
            if (popt.backend == "mlmg") {
                err.emplace_back("solver.poisson_backend = mlmg cannot solve with pv.type = panels (no closed faces in its operator); "
                                 "use gmres_mlmg or gmres_fft");
            }
        }
        if (in.terrain.ground_immersed()) {
            err.emplace_back("pv.type = panels is not supported with terrain.representation = " + in.terrain.representation
                             + " yet (panels stand on the terrain-following mesh's ground)");
        }
        if (in.mesh.hierarchy_levels > 1) { err.emplace_back("pv.type = panels needs mesh.hierarchy_levels = 1"); }
        if (!solve && in.io.write_plotfile != 1) {
            err.emplace_back("pv.type = panels needs io.write_plotfile = 1 without steady.stage (the geometry goes to the plotfile)");
        }
        if (amrex::ParmParse("nest").contains("names")) { err.emplace_back("nest.names is not supported with pv.type yet"); }
    }
    // The ground's heat flux per column (GroundHeatFlux.H): the tables' shadow or a file. Immersed and hybrid grounds
    // are neutral (ImmersedTerrain.H), so they refuse both through bc.surface_stability.
    {
        GroundHeatFluxSetting g;
        g.shadow = pv_opt.active() && pv_opt.shadow();
        g.file = !surf.heat_flux_file.empty();
        g.solve = solve;
        g.heat_flux_surface = surface_layer && surf.stability == SurfaceLayerOptions::Stability::heat_flux;
        // bc.surface_stability = obukhov_length: 1/L is the surface's datum. Its map is refused with nests as the flux map is,
        // and a flux map is read by turb.convective only.
        const bool fixed_l = surface_layer && surf.stability == SurfaceLayerOptions::Stability::obukhov_length;
        if (fixed_l && fopt.buoyancy.gravity == 0) {
            err.emplace_back("bc.surface_stability = obukhov_length needs forcing.gravity > 0 (the ground's flux "
                             "-u*^3 theta0 / (kappa g L) is not defined without it); use bc.surface_stability = neutral");
        }
        if (fixed_l && g.shadow) {
            err.emplace_back("pv.sun_zenith is not supported with bc.surface_stability = obukhov_length (the shadow changes the "
                             "ground's flux, which follows from 1/L here); use bc.surface_stability = heat_flux");
        }
        if (fixed_l && !surf.inv_L_file.empty() && !solve) {
            err.emplace_back("bc.surface_inv_obukhov_length_file has no effect without steady.stage (the ground's fluxes act in a solve)");
        }
        if (fixed_l && g.file && copt.convective == ConvectiveMode::none) {
            err.emplace_back("bc.surface_heat_flux_file has no effect with bc.surface_stability = obukhov_length unless turb.convective "
                             "is set (the wall model's flux follows from 1/L and u*; only the convective layer reads the map)");
        }
        if (fixed_l && !g.file && copt.convective != ConvectiveMode::none) {
            err.emplace_back("turb.convective with bc.surface_stability = obukhov_length needs bc.surface_heat_flux_file (the convective "
                             "layer's flux; the wall model's follows from 1/L and u*)");
        }
        if (fixed_l && iopt.first_guess == InitOptions::FirstGuess::column && column_theta_evolves(iopt, surf)) {
            err.emplace_back("init.first_guess = column with a stratified column (init.column_stability) is not supported with "
                             "bc.surface_stability = obukhov_length yet; use bc.surface_stability = heat_flux");
        }
        g.nests = amrex::ParmParse("nest").contains("names") || role.nests != nullptr || nest != nullptr;
        if (fixed_l && !surf.inv_L_file.empty() && g.nests) {
            err.emplace_back("bc.surface_inv_obukhov_length_file is not supported with nests yet");
        }
        // bc.surface_stability = surface_temperature: the ground's theta is the surface's datum; refused as a given
        // 1/L is (the flux follows from the temperature difference).
        const bool skin = surface_layer && surf.stability == SurfaceLayerOptions::Stability::surface_temperature;
        if (skin && fopt.buoyancy.gravity == 0) {
            err.emplace_back("bc.surface_stability = surface_temperature needs forcing.gravity > 0 (the bulk Richardson number "
                             "g d (theta - theta_s) / (theta0 U^2) is not defined without it); use bc.surface_stability = neutral");
        }
        if (skin && g.shadow) {
            err.emplace_back("pv.sun_zenith is not supported with bc.surface_stability = surface_temperature (the shadow changes the "
                             "ground's flux, which follows from the temperature difference here); use bc.surface_stability = heat_flux");
        }
        if (skin && !surf.temperature_file.empty() && !solve) {
            err.emplace_back("bc.surface_temperature_file has no effect without steady.stage (the ground's fluxes act in a solve)");
        }
        if (skin && g.file && copt.convective == ConvectiveMode::none) {
            err.emplace_back("bc.surface_heat_flux_file has no effect with bc.surface_stability = surface_temperature unless "
                             "turb.convective is set (the wall model's flux follows from the temperature difference; only the "
                             "convective layer reads the map)");
        }
        if (skin && !g.file && copt.convective != ConvectiveMode::none) {
            err.emplace_back("turb.convective with bc.surface_stability = surface_temperature needs bc.surface_heat_flux_file (the "
                             "convective layer's flux; the wall model's follows from the temperature difference)");
        }
        if (skin && iopt.first_guess == InitOptions::FirstGuess::column && column_theta_evolves(iopt, surf)) {
            err.emplace_back("init.first_guess = column with a stratified column (init.column_stability) is not supported with "
                             "bc.surface_stability = surface_temperature yet; use bc.surface_stability = heat_flux");
        }
        if (skin && !surf.temperature_file.empty() && g.nests) {
            err.emplace_back("bc.surface_temperature_file is not supported with nests yet");
        }
        g.column_flux = iopt.first_guess == InitOptions::FirstGuess::column
                        && ((iopt.column_stability == InitOptions::ColumnStability::mol && iopt.column_mol != 0)
                            || iopt.column_stability == InitOptions::ColumnStability::surface_cooling);
        for (auto& e : check_ground_heat_flux(g)) { err.push_back(std::move(e)); }
    }
    // The water vapour (Vapour.H): a passive scalar solved on the flow of a steady stage.
    const VapourOptions vapour_opt = read_vapour_options();
    {
        VapourSetting vs;
        vs.solve = solve;
        vs.unsteady = unsteady;
        vs.nests = amrex::ParmParse("nest").contains("names") || role.nests != nullptr || nest != nullptr;
        vs.buildings = buildings_opt.active();
        vs.immersed = in.terrain.ground_immersed();
        vs.panels = pv_opt.active();
        vs.sun = pv_opt.sun();
        vs.transpiration = canopy_opt.active() && canopy_opt.transpiration.on();
        if (solve) {
            vs.open_face = false;
            bool mixed = false;
            for (amrex::OrientationIter oit; oit.isValid(); ++oit) {
                const FaceType ft = bin.face[oit()];
                vs.open_face = vs.open_face || ft == FaceType::inflow || ft == FaceType::outflow;
                mixed = mixed || ft == FaceType::mass_inflow_outflow;
            }
            if (mixed && vapour_opt.type_name != "none") {
                err.emplace_back("vapour.type = passive is not supported with a mass_inflow_outflow face (bc.xlo ... bc.yhi): "
                                 "q_v's faces are inflow or zero gradient");
            }
        }
        for (auto& e : check_vapour_options(vapour_opt, vs)) { err.push_back(std::move(e)); }
        if (!vapour_opt.budget_file.empty() && vapour_opt.budget_file == pv_opt.table_wind_file) {
            err.emplace_back("pv.table_wind_file and vapour.budget_file must be two files (got " + vapour_opt.budget_file + " for both)");
        }
        // The nested patches of nest.names read the outer run's faces as the parent's; the per-point face is not
        // part of that exchange yet.
        if (vs.nests && std::any_of(bin.face.begin(), bin.face.end(), [] (FaceType t) { return t == FaceType::mass_inflow_outflow; })) {
            err.emplace_back("nest.names is not supported with a mass_inflow_outflow face (bc.xlo ... bc.yhi)");
        }
    }
    // The ground immersed in the mesh (ImmersedTerrain.H): the refusals that need other namespaces.
    if (in.terrain.ground_immersed()) {
        ImmersedTerrainFacts itf;
        itf.representation = in.terrain.representation;
        itf.surface_layer = surface_layer;
        itf.neutral = surf.stability == SurfaceLayerOptions::Stability::neutral;
        itf.buildings = buildings_opt.active();
        itf.nests = role.nests != nullptr || nest != nullptr;
        itf.newton = newton;
        // The Poisson backend acts in a stage only.
        itf.poisson_mlmg = solve && popt.backend == "mlmg";
        itf.laminar = copt.kind == ClosureKind::none;
        itf.unsteady = unsteady;
        itf.canopy_heat = canopy_opt.active() && canopy_opt.heat.on();
        {
            amrex::ParmParse ppbc("bc");
            std::vector<amrex::Real> th;
            ppbc.queryarr("theta_profile", th);
            for (const amrex::Real x : th) { itf.stratified = itf.stratified || x != th[0]; }
            itf.zref_given = ppbc.contains("surface_zref");
            itf.floor_given = ppbc.contains("surface_denominator_floor");
            itf.ustar_min_given = ppbc.contains("surface_ustar_min");
        }
        itf.wall_k_source = surf.wall_k == SurfaceLayerOptions::WallK::source;
        itf.column_guess = iopt.first_guess == InitOptions::FirstGuess::column;
        itf.probes = !sopt.probes_file.empty();
        itf.outflow_from_velocity = (initialize || solve) && !bin.outflow_mirror_transport;
        for (auto& e : check_immersed_terrain(itf)) { err.push_back(std::move(e)); }
    }
    // turb.closure = none (laminar, Closure.H): the options that model turbulence, or need the k-L closure, are refused.
    if (solve && copt.kind == ClosureKind::none) {
        if (canopy_opt.active()) { err.emplace_back("canopy.type needs turb.closure = kl (the canopy acts through the k-L closure's k terms)"); }
        if (surface_layer) { err.emplace_back("bc.zlo = surface_layer needs turb.closure = kl (a laminar run has no wall law); use no_slip_wall or slip_wall"); }
        if (iopt.first_guess == InitOptions::FirstGuess::column) {
            err.emplace_back("init.first_guess = column needs turb.closure = kl (the column solves the k-L closure); use profile");
        }
        if (newton) { err.emplace_back("steady.stage = simplec_newton is not supported with turb.closure = none"); }
        if (buildings_opt.active() && buildings_opt.wall_form != BuildingWallForm::drag) {
            err.emplace_back("buildings.wall_form = " + buildings_opt.wall_form_name + " needs turb.closure = kl (a wall law); use drag, "
                             "the no-slip staircase wall, with turb.closure = none");
        }
        if (buildings_opt.active() && buildings_opt.wall_tke) {
            err.emplace_back("buildings.wall_tke = on needs turb.closure = kl (k is passive in a laminar run)");
        }
    }
    if (solve && buildings_opt.active() && simplec.theta_frozen && !buildings_opt.theta_mode_name.empty()
        && buildings_opt.theta_mode != BuildingThetaMode::none) {
        err.emplace_back("buildings.theta_mode = " + buildings_opt.theta_mode_name + " has no effect with " + frozen_name
                         + " (theta is data, not solved; leave the key out or give none)");
    }
    if (solve && canopy_opt.active() && canopy_opt.heat.on() && !simplec.theta_frozen
        && std::find(canopy_opt.given.begin(), canopy_opt.given.end(), "heat_frozen") != canopy_opt.given.end()) {
        err.emplace_back("canopy.heat_frozen has no effect without simplec.theta = frozen (theta is solved, and the leaf "
                         "heat acts in its equation)");
    }
    for (const auto& e : unknown_inputs(parmparse_entries())) {
        // The stage's namespaces were reported above with their reason.
        bool reported = false;
        if (!solve) {
            for (const char* ns : {"'forcing.", "'convection.", "'simplec.", "'turb."}) {
                reported = reported || e.find(ns) != std::string::npos;
            }
        }
        // The Newton keys without the Newton stage: reported above.
        if (!newton) { reported = reported || e.find("'steady.newton_") != std::string::npos; }
        // The unsteady keys without the unsteady stage: reported above.
        if (!unsteady) { reported = reported || e.find("'unsteady.") != std::string::npos; }
        if (!reported) { err.push_back(e); }
    }
    if (solve && !initialize && in.io.restart.empty()) {
        err.emplace_back("steady.stage = " + std::string(newton ? "simplec_newton" : unsteady ? "unsteady" : "simplec") + " needs a first guess: init.first_guess = profile, column or nest "
                         "or io.restart (the state would start at rest with theta = 0)");
    }
    if (initialize && !in.io.restart.empty()) {
        err.emplace_back("init.first_guess and io.restart are exclusive (a restart keeps its state)");
    }
    // The nested patch (NestParent.H, NestFaces.H): the parent, its first guess and the nest faces go together.
    const bool nest_guess = iopt.first_guess == InitOptions::FirstGuess::nest;
    const bool nest_face = has_nest_face(bin);
    for (auto& e : check_nest_run(bin, in, nest_guess, solve && seq.enabled)) { err.push_back(std::move(e)); }
    {
        SlopeWindFacts sw;
        sw.given = std::find(iopt.given.begin(), iopt.given.end(), "slope_wind_file") != iopt.given.end();
        sw.file = iopt.slope_wind_file;
        sw.first_guess = initialize && !nest_guess;
        sw.nest_guess = nest_guess;
        sw.restart = !in.io.restart.empty();
        sw.solve = solve;
        sw.projection = iopt.projection;
        sw.nest_faces = nest_face;
        sw.column_inflow = bin.inflow.kind == InflowProfileOptions::Kind::column;
        sw.immersed_ground = in.terrain.ground_immersed();
        sw.buildings = buildings_opt.active();
        sw.canopy = canopy_opt.active();
        sw.pv = pv_opt.active();
        for (const auto& e : check_slope_wind(sw)) { err.push_back(e); }
    }
    // A patch's frozen theta is the parent run's, which may already carry the leaves' heat; the patch's stage would
    // then blend it again (the same reason as for nest.names, below).
    if (solve && nest == nullptr && nest_guess && simplec.theta_frozen && canopy_opt.active() && canopy_opt.heat.on()
        && canopy_opt.heat.frozen == CanopyFrozenHeat::blend) {
        err.emplace_back("init.first_guess = nest is not supported with " + frozen_name + " and canopy.heat_frozen = "
                         "blend (the parent run's theta may already carry the leaves' heat, and the patch would blend it again; "
                         "use canopy.heat_frozen = skip)");
    }
    // Frozen theta meets the unsteady stage only in a patch (elsewhere it needs grid sequencing, which that stage
    // refuses); it is refused there too.
    if (solve && nest == nullptr && nest_guess && simplec.theta_frozen && unsteady) {
        err.emplace_back(frozen_name + " is not supported with steady.stage = unsteady and init.first_guess = nest "
                         "(a held theta in an unsteady patch is not tested)");
    }
    if (solve) {
        if (nest != nullptr && simplec.theta_buoyant) {
            err.emplace_back("simplec.theta = frozen_buoyant is not supported with nest.names (the nests of one run; it is "
                             "for a patch of a parent run, init.first_guess = nest)");
        } else {
            for (auto& e : check_frozen_buoyant(simplec, nest_guess, fopt.buoyancy.gravity)) { err.push_back(std::move(e)); }
        }
        // A reference by height above the ground is not a function of z alone over terrain: it would add a force.
        if (simplec.theta_buoyant && bin.theta_ref.above_ground) {
            err.emplace_back("simplec.theta = frozen_buoyant is not supported with bc.theta_ref_height = above_ground (over "
                             "terrain that reference adds a force of its own; use absolute)");
        }
        // The columns' layer measures its height from the mesh's lower face, which an immersed ground is not.
        if (!bin.rayleigh_zi_file.empty() && in.terrain.ground_immersed()) {
            err.emplace_back("bc.rayleigh_zi_file is not supported with terrain.representation = " + in.terrain.representation
                             + " (the layer's base is a height above the ground, measured from the mesh's lower face)");
        }
    }
    if (solve) {
        convective::SetupFacts cf;
        cf.mode = copt.convective;
        cf.heat_flux_surface = surface_layer && surf.stability != SurfaceLayerOptions::Stability::neutral;
        cf.theta_frozen = simplec.theta_frozen;
        cf.gravity = fopt.buoyancy.gravity;
        for (const auto& e : convective::check_setup(cf)) { err.push_back(e); }
        PressureGradientFileFacts pgf;
        pgf.file = fopt.pressure_gradient_file;
        pgf.given = std::find(fopt.given.begin(), fopt.given.end(), "pressure_gradient_file") != fopt.given.end();
        pgf.hierarchy_levels = in.mesh.hierarchy_levels;
        pgf.nests = amrex::ParmParse("nest").contains("names") || role.nest != nullptr;
        pgf.column_guess = iopt.first_guess == InitOptions::FirstGuess::column;
        pgf.column_inflow = bin.inflow.kind == InflowProfileOptions::Kind::column;
        pgf.immersed_ground = in.terrain.ground_immersed();
        pgf.buildings = buildings_opt.active();
        pgf.abl_drive = abl.drive != AblSetupOptions::Drive::unset;
        for (const auto& e : check_pressure_gradient_file(pgf)) { err.push_back(e); }
    }
    for (const auto& e : check_column_guess(iopt, sopt, fopt, bin, surf, surface_layer)) { err.push_back(e); }
    for (const auto& e : check_column_sponge(iopt, fopt, bin, !in.io.restart.empty())) { err.push_back(e); }
    for (const auto& e : check_inflow_column(bin, iopt, !in.io.restart.empty(), role.nests != nullptr)) { err.push_back(e); }
    if (nest == nullptr && amrex::ParmParse("io").contains("column_guess_file") && iopt.first_guess != InitOptions::FirstGuess::column) {
        err.emplace_back("io.column_guess_file has no effect without init.first_guess = column");
    }
    for (const auto& e : check_stable_functions(iopt, surf, surface_layer)) { err.push_back(e); }
    // A nest: the outer domain's check covers the deck's set-up.
    if (nest == nullptr) {
        AblSetupFacts facts;
        facts.bc = bin;
        facts.forcing = fopt;
        facts.init = iopt;
        facts.surface = surf;
        facts.simplec = simplec;
        if (solve && abl.active() && bin.inflow.kind == InflowProfileOptions::Kind::file && !bin.inflow.file.empty()) {
            facts.inflow_table_theta = read_inflow_table(bin.inflow.file).theta;
        }
        facts.max_geom_lscale = copt.max_geom_lscale;
        facts.surface_layer = surface_layer;
        facts.restart = !in.io.restart.empty();
        facts.solve = solve;
        facts.canopy_heat = canopy_opt.active() && canopy_opt.heat.on();
        for (auto& e : check_abl_setup(abl, facts)) { err.push_back(std::move(e)); }
    }
    if (role.nests != nullptr) {
        for (const auto& e : role.nests->errors) { err.push_back(e); }
        for (auto& e : check_nests(*role.nests, in.mesh)) { err.push_back(std::move(e)); }
        if (role.nests->damping == NestDamping::outer
            && !(bin.rayleigh_zdamp > 0 && bin.rayleigh_dampcoef > 0
                 && (bin.rayleigh_fields[0] || bin.rayleigh_fields[1] || bin.rayleigh_fields[4]))) {
            err.emplace_back("nest.damping = outer has no effect without a Rayleigh layer on u, v or tke (bc.rayleigh_zdamp > 0, "
                             "bc.rayleigh_dampcoef > 0, bc.rayleigh_fields)");
        }
        // A nest's frozen theta is the parent's, already blended towards the leaves; the nest's stage would blend it
        // again (Simplec.cpp, canopy.heat_frozen = blend takes the theta of its first iteration as the frozen field).
        if (simplec.theta_frozen && canopy_opt.active() && canopy_opt.heat.on()
            && canopy_opt.heat.frozen == CanopyFrozenHeat::blend) {
            err.emplace_back("nest.names is not supported with simplec.theta = frozen and canopy.heat_frozen = blend (a "
                             "nest would blend the outer domain's blended theta again)");
        }
        if (!solve || unsteady) {
            err.emplace_back("nest.names needs steady.stage = simplec or simplec_newton (each nest starts from the outer "
                             "domain's steady state)");
        }
        if (in.terrain.smoothing == 1 && in.terrain.type != "flat") {
            err.emplace_back("nest.names is not supported with terrain.smoothing = 1 over terrain (STF smooths the levels over each "
                             "mesh's own ground, so a nest's heights above the ground differ from the outer domain's at "
                             "its faces): use terrain.smoothing = 0 or 2");
        }
        if (in.io.write_checkpoint != 1) {
            err.emplace_back("nest.names needs io.write_checkpoint = 1 (each nest starts from the outer domain's checkpoint)");
        }
        if (buildings_opt.active()) { err.emplace_back("nest.names is not supported with buildings.type yet"); }
        if (role.nests->feedback != NestFeedback::none) {
            const std::string fbk = std::string("nest.feedback = ") + nest_feedback_name(role.nests->feedback);
            // The joint run (JointRun.H) steps every domain's SIMPLEC driver; the Newton stage's residual differs
            // from the one the source is formed with. io.restart: Run.cpp reads the checkpoint's joint record.
            if (newton) { err.push_back(fbk + " needs steady.stage = simplec (not simplec_newton)"); }
            const bool inject = role.nests->feedback == NestFeedback::inject;
            // The injection holds cells in the pressure correction (Poisson.H, held_fluid); mlmg's operator has none.
            if (inject && popt.backend == "mlmg") {
                err.push_back(fbk + " needs solver.poisson_backend = gmres_mlmg or gmres_fft (mlmg's operator has no "
                                    "held cells)");
            }
            // The restriction coarsens each nest's boxes by 2 2 1 (restrict_patch). A nest has an even number of
            // cells; AMReX's maxSize keeps the boxes even when mesh.max_grid_size is even, not when it is odd.
            if (check_nests(*role.nests, in.mesh).empty()) {
                for (const auto& member : role.nests->nests) {
                    // The source keeps kDefectMargin outer cells from each face (defect_region, NestDefect.cpp):
                    // checked here so a narrow nest stops before the one-way runs, not after them.
                    const MeshInputs nm = nest_mesh(member, in.mesh);
                    for (int d = 0; d < 2; ++d) {
                        if (nm.is_periodic[d] == 0 && nm.n_cell[d] / 2 < 2 * kDefectMargin + 1) {
                            err.push_back(fbk + ": nest." + member.name + " spans "
                                          + std::to_string(nm.n_cell[d] / 2) + " outer cells in "
                                          + (d == 0 ? "x" : "y") + "; it needs at least "
                                          + std::to_string(2 * kDefectMargin + 1) + " (the feedback keeps "
                                          + std::to_string(kDefectMargin) + " cells from each face)");
                        }
                    }
                    // A held region across the whole of a periodic direction cuts the outer fluid in two, each part
                    // with its own pressure level; the masked pressure correction removes one mean only.
                    for (int d = 0; d < 2; ++d) {
                        if (inject && nm.is_periodic[d] != 0) {
                            err.push_back(fbk + ": nest." + member.name + " spans the periodic outer direction "
                                          + (d == 0 ? "x" : "y") + "; the injection needs a nest with faces in x and y");
                        }
                    }
                    if (!make_box_array(nm).coarsenable(amrex::IntVect(2, 2, 1))) {
                        err.push_back(fbk + ": nest." + member.name + " splits into boxes with an odd "
                                      "number of cells in x or y at mesh.max_grid_size: give an even "
                                      "mesh.max_grid_size");
                    }
                }
            }
            // The nests damp w and theta only unless nest.damping = outer (Nests.cpp). Over each footprint the
            // source carries the nest's equations, so an outer Rayleigh term on u, v or k the nests do not have would
            // act outside the footprints and not inside: a jump in the forcing at the footprint's edge above
            // bc.rayleigh_zdamp.
            if (role.nests->damping != NestDamping::outer && bin.rayleigh_zdamp > 0
                && (bin.rayleigh_fields[0] || bin.rayleigh_fields[1] || bin.rayleigh_fields[4])) {
                err.push_back(fbk + " needs bc.rayleigh_fields without u, v and tke (the nests damp w "
                              "and theta only): use bc.rayleigh_fields = w or w theta, or nest.damping = outer");
            }
            if (bin.sponge_width > 0) {
                amrex::Print() << "steer: note: " << fbk << " with bc.sponge_width > 0: the nests have no side "
                                  "sponge, so over a nest's footprint inside the sponge the joint run does not damp "
                                  "(place the nests outside bc.sponge_width)\n";
            }
        }
    }
    const std::string invalid = nest != nullptr ? "steer: invalid inputs for nest." + nest->name + " (the outer deck with "
                                                  "the nest's derived settings, Nests.H):"
                                                : std::string("steer: invalid inputs:");
    if (!err.empty()) {
        std::string all = invalid;
        for (const auto& e : err) { all += "\n  " + e; }
        amrex::Abort(all);
    }

    // The checks that need the geometry and the layout (nothing is allocated): a nest's check-only pass runs them
    // too, so that a nest stops the run before the outer domain starts.
    const amrex::Geometry geom = make_geometry(in.mesh);
    // Buildings in a nested patch keep clear of its nest faces, the relaxation zone and the ground blend (NestBuildings.H).
    if (nest_face && buildings_opt.active()) {
        const auto near = check_nest_buildings(read_building_map(buildings_opt.file, buildings_opt.format), buildings_opt.file,
                                               bin, geom, in.terrain.nest_blend_width);
        if (!near.empty()) {
            std::string all = "steer: invalid inputs:";
            for (const auto& e : near) { all += "\n  " + e; }
            amrex::Abort(all);
        }
    }
    // terrain.representation = immersed_forcing or hybrid (ImmersedTerrain.H, HybridTerrain.H): the inputs are valid,
    // so the ground takes the buildings' wall law from here on, through options of its own; its restart record is its
    // own (immersed_hash).
    const bool immersed = in.terrain.ground_immersed();
    const bool hybrid = in.terrain.representation == "hybrid";
    std::string immersed_hash;
    if (immersed) {
        buildings_opt = immersed_terrain_options(in.terrain, surf.z0, !surf.z0_file.empty());
        immersed_hash = immersed_terrain_hash(in.terrain, surf.z0, surf.z0_file);
        // A restart keeps the checkpoint's representation, so the advice is for a fresh start only.
        const std::string advice = in.io.restart.empty() ? immersed_terrain_advice(in.terrain) : std::string{};
        if (!advice.empty()) { amrex::Print() << "steer: warning: " << advice << "\n"; }
    }
    // With a grid hierarchy, boxes every level coarsens exactly.
    const amrex::BoxArray ba = hierarchy_box_array(in.mesh);
    // Grid sequencing runs the coarse levels on a fresh start only.
    const bool sequencing = solve && seq.enabled && in.io.restart.empty();
    // A nest holds theta at its start: a joint run's nest the outer domain's frozen theta, interpolated; a patch
    // that starts from a parent run (init.first_guess = nest) that run's theta, interpolated, whether the parent
    // solved theta or held it.
    if (simplec.theta_frozen && nest == nullptr && !nest_guess && !(sequencing && in.mesh.hierarchy_levels > 1)) {
        amrex::Abort(invalid + "\n  simplec.theta = frozen needs grid sequencing (steady.sequencing = 1, "
                     "mesh.hierarchy_levels > 1): the frozen theta is set from the inflow profile (or the stratified "
                     "column) on the sequenced levels; or init.first_guess = nest: theta is held at the parent run's");
    }
    if (solve && sopt.sweep == SweepKind::lusgs) {
        // The overlap against the layout (LineSweeps.H), before any work;
        // with sequencing also against every coarse level's boxes.
        std::string lay = check_line_overlap_layout(ba, sopt.line_overlap);
        for (int l = 1; sequencing && lay.empty() && l < in.mesh.hierarchy_levels; ++l) {
            const int r = hierarchy_ratio(l, in.mesh.hierarchy_ratio);
            lay = check_line_overlap_layout(amrex::BoxArray(ba).coarsen(amrex::IntVect(AMREX_D_DECL(r, r, 1))), sopt.line_overlap);
            if (!lay.empty()) { lay += " (on grid hierarchy level " + std::to_string(l) + ", steady.sequencing = 1)"; }
        }
        if (!lay.empty()) { amrex::Abort(invalid + "\n  " + lay); }
    }
    if (role.check_only && (initialize || solve)) {
        // The boundary checks BoundaryConditions runs once the mesh is built, on the z-levels it will have.
        // A nest's pass has the deck's forcing; its run takes the outer run's (OuterOutcome), which these
        // checks do not test (they test the faces and the Coriolis flags, not the forcing values).
        const auto berr = check_boundary_inputs(bin, geom, fopt.coriolis, make_zlevels(in.mesh, geom).back());
        if (!berr.empty()) {
            std::string all = invalid;
            for (const auto& e : berr) { all += "\n  " + e; }
            amrex::Abort(all);
        }
    }
    if (role.after_checks) { role.after_checks(); }
    if (role.check_only) { return final_chk; }
    // The ranks of the boxes. AMReX's default map gives the heaviest boxes to the ranks with the least memory in use,
    // so a nest's map would follow what the outer run holds when the nest is built, which a joint restart changes.
    // A joint run's nest takes the same space-filling-curve map in rank order: the map then depends on the boxes and
    // the rank count alone, and a joint restart sums over the same ranks as the run it continues.
    const amrex::DistributionMapping dm = [&] {
        if (role.nest == nullptr || !role.joint) { return amrex::DistributionMapping(ba); }
        amrex::Vector<amrex::Real> cost(static_cast<std::size_t>(ba.size()));
        for (int i = 0; i < ba.size(); ++i) { cost[static_cast<std::size_t>(i)] = static_cast<amrex::Real>(ba[i].numPts()); }
        return amrex::DistributionMapping::makeSFC(cost, ba, false);
    }();

    if (abl.active()) {
        amrex::Print() << "steer: set-up: abl.drive = " << abl_drive_name(abl.drive) << ", abl.theta = "
                       << abl_theta_name(abl.theta) << "\n";
    }
    amrex::Print() << "steer: " << in.mesh.n_cell << " cells, " << ba.size()
                   << " boxes (each spans the full z column)\n";

    State state;
    state.define(ba, dm, immersed);
    Mesh mesh;
    mesh.define(ba, dm);
    const bool restart = !in.io.restart.empty();
    // The canopy's drag field on level 0's mesh (Canopy.H), once the node heights are there: built from the inputs
    // or, on a restart, after the checkpoint's canopy hash has been checked against them (before the field is
    // built). The column first guess takes the canopy's layer profile (ColumnGuess.H).
    Canopy canopy;
    Buildings buildings;
    PvArray pv;
    // The panels' restart record (PvArray::hash_inputs; empty without panels).
    const std::string pv_hash = PvArray::hash_inputs(pv_opt);
    auto build_canopy = [&] () {
        if (restart) {
            Buildings::check_restart(in.io.restart, buildings_opt.active() && !immersed ? Buildings::hash_inputs(buildings_opt) : "");
            check_immersed_terrain_restart(in.io.restart, immersed_hash);
        }
        if (immersed) {
            const auto& zl = mesh.zlevels();
            const std::string low = check_immersed_terrain_height(in.terrain, static_cast<double>(zl[1]),
                                                                  static_cast<double>(zl[zl.size() - 2]));
            if (!low.empty()) { amrex::Abort("steer: " + low); }
            // The ground's height at the nodes, from the inputs (a restart's too: its record pins them).
            fill_immersed_ground(state.z_phys_nd, geom, in.terrain);
            // A hybrid mesh's layers follow the envelope: the ground against each column's own nodes.
            const std::string out = hybrid ? check_hybrid_ground_extent(state.z_phys_nd, geom)
                                           : check_immersed_ground_extent(state.z_phys_nd, static_cast<double>(zl[1]),
                                                                          static_cast<double>(zl[zl.size() - 2]));
            if (!out.empty()) { amrex::Abort("steer: " + out); }
            const std::string rep = "terrain.representation = " + in.terrain.representation;
            buildings.build_from_surface(buildings_opt, rep, geom, state.z_phys_nd, ba, dm);
            if (hybrid) {
                const HybridGap gap = hybrid_gap(state.z_phys_nd, zl);
                const amrex::IntVect p = hybrid_envelope_nodes(in.terrain.hybrid_half_width, geom);
                amrex::Print() << "steer: hybrid mesh (terrain.hybrid_half_width = " << in.terrain.hybrid_half_width << " m: "
                               << p[0] << " x " << p[1] << " nodes): the mesh follows the terrain's lower envelope; the gap "
                               << "to the ground runs from " << gap.min << " m to " << gap.max
                               << " m, and the layers keep the first one's thickness to " << gap.uniform_top
                               << " m above the mesh's lower face"
                               << (gap.max > gap.uniform_top ? " (the largest gap reaches above them)" : "") << "\n";
                // tools/hybrid_width.py's upper end: a largest gap above 0.2 of the relief cuts many layers.
                const amrex::Real relief = state.z_phys_nd.max(state.z_phys_nd.nComp() - 1)
                                         - state.z_phys_nd.min(state.z_phys_nd.nComp() - 1);
                // The envelope's own gap: the ground's height above the lower face less terrain.flat_height.
                const amrex::Real excess = gap.max - in.terrain.flat_height;
                if (relief > 0 && excess > amrex::Real(0.2) * relief) {
                    amrex::Print() << "steer: warning: the largest gap of the envelope below the terrain (" << excess
                                   << " m) is more than 0.2 of the "
                                   << "ground's height range (" << relief << " m); tools/hybrid_width.py gives the "
                                   << "range of terrain.hybrid_half_width for this terrain and spacing\n";
                }
            }
            amrex::Print() << "steer: immersed terrain (" << rep << ", terrain.type = "
                           << in.terrain.type << ", terrain.flat_height = " << in.terrain.flat_height
                           << " m, terrain.small_volfrac = " << in.terrain.small_volfrac << ", ground from "
                           << state.z_phys_nd.min(state.z_phys_nd.nComp() - 1) << " m to "
                           << state.z_phys_nd.max(state.z_phys_nd.nComp() - 1) << " m): "
                           << buildings.summary(mesh.detJ, geom, true) << "\n"
                           << "steer: immersed terrain: the form 7 wall law with ";
            if (surf.z0_file.empty()) {
                amrex::Print() << "bc.surface_z0 = " << buildings_opt.z0 << " m";
            } else {
                amrex::Print() << "each column's z0 from bc.surface_z0_file";
            }
            amrex::Print() << " at the fluid's mean height above the ground, the wall value of k in the cut cells\n";
        } else if (buildings_opt.active()) {
            buildings.build(buildings_opt, geom, state.z_phys_nd, ba, dm);
            amrex::Print() << "steer: buildings (buildings.type = " << buildings_opt.type_name << "): "
                           << buildings.summary(mesh.detJ, geom) << "\n";
            // The choices as the run takes them, their defaults included.
            amrex::Print() << "steer: buildings: with a stage, buildings.wall_form = " << buildings_opt.wall_form_name;
            if (buildings_opt.wall_form != BuildingWallForm::drag) {
                amrex::Print() << ", buildings.wall_speed = "
                               << (buildings_opt.wall_speed == BuildingWallSpeed::open_faces ? "open_faces" : "all_faces");
            }
            amrex::Print() << ", buildings.wall_tke = " << (buildings_opt.wall_tke ? "on" : "off");
            if (buildings_opt.wall_tke) {
                amrex::Print() << ", buildings.wall_k_bound = "
                               << (buildings_opt.wall_k_bound == BuildingWallKBound::impinging ? "impinging" : "none")
                               << ", buildings.wall_k_speed = "
                               << (buildings_opt.wall_k_speed == BuildingWallKSpeed::cell_mean ? "cell_mean" : "law");
            }
            // theta's terms act where theta is solved: with simplec.theta = frozen it is data. (Reached in
            // a patch of a parent run, init.first_guess = nest: rt_nest_faces_frozen_building. The guards here, in
            // building_heat below and in SimplecStage::compute_norms also serve buildings on sequenced levels.)
            const bool heat = buildings_opt.theta_mode != BuildingThetaMode::none && !simplec.theta_frozen;
            amrex::Print() << ", buildings.theta_mode = "
                           << (!heat ? "none" : buildings_opt.theta_mode == BuildingThetaMode::fixed ? "fixed" : "ambient");
            if (heat && buildings_opt.theta_mode == BuildingThetaMode::fixed) {
                amrex::Print() << " (buildings.theta_surface " << buildings_opt.theta_surface << " K)";
            }
            if (!heat && buildings_opt.theta_mode != BuildingThetaMode::none) { amrex::Print() << " (simplec.theta = frozen)"; }
            amrex::Print() << "\n";
        }
        if (restart) { PvArray::check_restart(in.io.restart, pv_hash); }
        if (pv_opt.panels()) {
            pv.build(pv_opt, geom, state.z_phys_nd, ba, dm);
            amrex::Print() << "steer: pv panels (pv.layout = " << pv_opt.layout << "): " << pv.summary(geom) << "\n";
            if (!solve) { amrex::Print() << "steer: pv: no stage; the geometry goes to the plotfile\n"; }
        }
        if (restart) { Canopy::check_restart(in.io.restart, canopy_opt.active() ? Canopy::hash_inputs(canopy_opt) : ""); }
        if (!canopy_opt.active()) { return; }
        canopy.build(canopy_opt, geom, state.z_phys_nd, ba, dm);
        amrex::Print() << "steer: canopy (canopy.type = " << canopy_opt.type_name << "): " << canopy.summary(mesh.detJ, geom)
                       << "\nsteer: canopy: the drag acts on the momentum equations when a stage runs, "
                          "canopy.drag_diagonal = " << canopy_diagonal_name(canopy_opt.drag_diagonal) << "\n";
        const CanopyTkeOptions& t = canopy_opt.tke;
        if (t.on) {
            amrex::Print() << "steer: canopy: k terms on (canopy.tke): beta_p " << t.beta_p << ", beta_d " << t.beta_d
                           << ", length cap alpha / f with canopy.length_alpha " << t.length_alpha << "\n";
        } else {
            amrex::Print() << "steer: canopy: k terms off (canopy.tke = off): the drag only\n";
        }
        const CanopyHeatOptions& hh = canopy_opt.heat;
        if (!hh.on()) {
            amrex::Print() << "steer: canopy: leaf heat off (canopy.heat = off)\n";
        } else if (!solve) {
            amrex::Print() << "steer: canopy: leaf heat (canopy.heat = fixed, canopy.leaf_theta " << hh.leaf_theta
                           << " K) acts on theta when a stage runs; the leaf area density is written as canopy_lad\n";
        } else if (!simplec.theta_frozen) {
            amrex::Print() << "steer: canopy: leaf heat on (canopy.heat = fixed): theta relaxes towards canopy.leaf_theta "
                           << hh.leaf_theta << " K at the rate 2 a / r_b\n";
        } else if (hh.frozen == CanopyFrozenHeat::skip) {
            amrex::Print() << "steer: WARNING: canopy.heat = fixed with simplec.theta = frozen and canopy.heat_frozen = skip: "
                           << "theta is not solved, so the leaf heat is left out; canopy.heat_frozen = blend sets theta in "
                           << "the canopy from the leaf exchange instead\n";
        } else {
            amrex::Print() << "steer: canopy: leaf heat with theta frozen (canopy.heat_frozen = blend): in the canopy theta = "
                           << "theta_f + w (" << hh.leaf_theta << " K - theta_f), w = lambda k / (eps + lambda k)\n";
        }
    };
    std::unique_ptr<InflowProfile> column;
    // bc.inflow_profile = column (InflowColumn.H): the column the faces take, written with every checkpoint.
    const bool inflow_column = bin.inflow.kind == InflowProfileOptions::Kind::column;
    InflowColumnRecord inflow_column_rec;
    // A nested patch's parent, read once: the first guess, the nest faces' values and the ground blend.
    std::unique_ptr<NestParent> parent;
    std::unique_ptr<NestFaces> nest_faces;
    Mesh::GroundEdit ground_edit;
    Mesh::LevelsEdit levels_edit;
    const bool joint_nest = role.nest != nullptr && static_cast<bool>(role.joint);
    std::string nest_hash;
    if (nest_guess || nest_face) {
        const amrex::Real blend = in.terrain.nest_blend_width;
        if (has_slope_wind(bin.nest_parent)) {
            amrex::Abort("steer: bc.nest_parent = " + bin.nest_parent + " holds a slope wind (init.slope_wind_file), which the "
                         "patch would carry on its faces alone: give the checkpoint of the run it was added to");
        }
        parent = std::make_unique<NestParent>(bin.nest_parent, in.mesh, make_zlevels(in.mesh, geom), ba, dm,
                                              blend > 0 || joint_nest, bin.nest_ratio);
        amrex::Print() << parent->summary();
        // The hill where the parent has it, not in the middle of the patch.
        if (in.terrain.type == "agnesi") { in.terrain.hill_centre = parent->domain_centre(); }
        if (blend > 0) { ground_edit = [&, blend] (amrex::MultiFab& z) { blend_nest_ground(*parent, bin, blend, geom, z); }; }
        // A joint run's nest: its coordinate surfaces follow the parent's aloft (NestFaces.H).
        if (joint_nest) {
            levels_edit = [&] (amrex::MultiFab& z, const amrex::Vector<amrex::Real>& zl) { follow_parent_levels(*parent, geom, zl, z, role_name); };
        }
        if (nest_face) { nest_hash = NestFaces::hash_inputs(*parent, bin, blend, joint_nest); }
    }
    auto build_nest_faces = [&] () {
        if (!nest_face) { return; }
        nest_faces = std::make_unique<NestFaces>(*parent, bin, geom, mesh);
        amrex::Print() << nest_faces->summary();
    };
    bool slope_added = false;   // the wind holds a slope wind (SlopeWind.H): this run's, or the checkpoint's
    if (!restart) {
        mesh.build(in, geom, state.z_phys_nd, ground_edit, levels_edit);
        build_canopy();
        build_nest_faces();
        if (initialize) {
            // The converged column as the profile (ColumnGuess.H), then the
            // mass-consistent initial field (Initializer.H) or the first
            // guess alone (init.projection = 0). With grid sequencing the
            // initializer runs on the coarsest level instead.
            if (iopt.first_guess == InitOptions::FirstGuess::column) {
                // With a canopy the column carries its layer profile (ColumnGuess.H; a canopy that differs between
                // columns stops the run there).
                const ColumnCanopy ccan = canopy.active() ? column_canopy(canopy, geom, in.terrain.type == "flat") : ColumnCanopy();
                if (canopy.active()) {
                    int layers = 0;
                    double fmax = 0;
                    for (double f : ccan.f) { layers += (f > 0) ? 1 : 0; fmax = std::max(fmax, f); }
                    amrex::Print() << "steer: column guess: with the canopy's layer profile (f > 0 in " << layers << " of "
                                   << ccan.f.size() << " layers, largest f " << fmax << " 1/m; the k terms "
                                   << (ccan.tke.on ? "on" : "off")
                                   << (canopy.heat().on() ? "; the leaf heat is not in the column" : "") << ")\n";
                }
                const ColumnGuessResult cg = run_column_guess(in, iopt, sopt, bin, surf, surface_layer, copt, fopt,
                                                            in.io.column_guess_file, ccan);
                char cl[512];
                if (cg.time > 0) {
                    std::snprintf(cl, sizeof(cl), "steer: column guess: marched to t = %.6g s in %d steps (%d steps in %d columns "
                                  "in all, %.3f s)%s, %d levels, u* %.4f m/s, u %.4f v %.4f m/s at the top\n", cg.time,
                                  cg.march_steps, cg.iterations, cg.columns, cg.wall_seconds,
                                  iopt.column_wall_k == InitOptions::ColumnWallK::solved ? " with the first cell's k solved" : "",
                                  static_cast<int>(cg.z.size()) - 1, static_cast<double>(cg.ustar),
                                  static_cast<double>(cg.u.back()), static_cast<double>(cg.v.back()));
                } else {
                    std::snprintf(cl, sizeof(cl), "steer: column guess: converged after %d steps in %d columns (%.3f s), %d levels, "
                                  "u* %.4f m/s, u %.4f v %.4f m/s at the top\n", cg.iterations, cg.columns, cg.wall_seconds,
                                  static_cast<int>(cg.z.size()) - 1, static_cast<double>(cg.ustar),
                                  static_cast<double>(cg.u.back()), static_cast<double>(cg.v.back()));
                }
                amrex::Print() << cl;
                if (iopt.column_stop_theta > 0) {
                    std::snprintf(cl, sizeof(cl), "steer: column guess: the march ended at t = %.6g s, where the first cell's theta "
                                  "%.4f K reached init.column_stop_theta = %.6g K (init.column_time = %.6g s)\n",
                                  cg.time, cg.theta_first_cell_stop, static_cast<double>(iopt.column_stop_theta),
                                  static_cast<double>(iopt.column_time));
                    amrex::Print() << cl;
                }
                if (cg.stop_passes > 0) {
                    std::snprintf(cl, sizeof(cl), "steer: column guess: the stop with the target wind found by bisection "
                                  "on the march's length in %d target solve%s\n", cg.stop_passes,
                                  cg.stop_passes == 1 ? "" : "s");
                    amrex::Print() << cl;
                }
                if (cg.hold_steps > 0) {
                    std::snprintf(cl, sizeof(cl), "steer: column guess: then theta held and u, v, k steady after %d steps "
                                  "(init.column_finish = hold_theta)\n", cg.hold_steps);
                    amrex::Print() << cl;
                }
                if (iopt.column_stability == InitOptions::ColumnStability::surface_cooling) {
                    if (cg.cooling_tries > 0) {
                        std::snprintf(cl, sizeof(cl), "steer: column guess: surface cooling rate %.6g K/h, found for init.column_mol "
                                      "= %g m in %d tries\n", cg.cooling_rate, static_cast<double>(iopt.column_mol), cg.cooling_tries);
                    } else {
                        std::snprintf(cl, sizeof(cl), "steer: column guess: surface cooling rate %.6g K/h\n", cg.cooling_rate);
                    }
                    amrex::Print() << cl;
                }
                if (!surf.z0_file.empty()) {
                    std::snprintf(cl, sizeof(cl), "steer: column guess: z0 %.6g m (init.column_z0); the 3-D run keeps the map of "
                                  "bc.surface_z0_file\n", static_cast<double>(iopt.column_z0));
                    amrex::Print() << cl;
                }
                // What a restart deck needs (init.* keys are refused there and the checkpoint holds the state only).
                std::string restart_lines;
                if (column_theta_evolves(iopt, surf)) {
                    const double L = cg.inv_L != 0 ? 1.0 / static_cast<double>(cg.inv_L) : std::numeric_limits<double>::infinity();
                    if (cg.time > 0) {
                        std::snprintf(cl, sizeof(cl), "steer: column guess: at t = %.6g s: surface heat flux %.4e K m/s, L %.4g m, "
                                      "surface theta %.4f K\n", cg.time, static_cast<double>(cg.heat_flux), L,
                                      static_cast<double>(cg.theta_surface));
                    } else {
                        std::snprintf(cl, sizeof(cl), "steer: column guess: surface heat flux %.4e K m/s, L %.4g m, surface theta %.4f K "
                                      "after %d surface adjustments\n", static_cast<double>(cg.heat_flux), L,
                                      static_cast<double>(cg.theta_surface), cg.flux_iterations);
                    }
                    amrex::Print() << cl;
                    const bool mol = iopt.column_stability == InitOptions::ColumnStability::mol;
                    const bool cooling = iopt.column_stability == InitOptions::ColumnStability::surface_cooling;
                    if (surf.stability == SurfaceLayerOptions::Stability::heat_flux) {
                        if (mol || cooling) {   // the 3-D surface takes the column's flux (check_column_guess)
                            surf.heat_flux = cg.heat_flux;
                            amrex::Print() << "steer: column guess: the run takes this flux as bc.surface_heat_flux\n";
                            std::snprintf(cl, sizeof(cl), "  bc.surface_heat_flux = %.9g\n", static_cast<double>(cg.heat_flux));
                            restart_lines += cl;
                        }
                    } else if (cg.time > 0 && cg.hold_steps > 0) {
                        amrex::Print() << "steer: column guess: the 3-D surface is neutral; the flux above is the held column's\n";
                    } else if (cg.time > 0) {
                        amrex::Print() << "steer: column guess: the 3-D surface is neutral; the flux above is the time-marching "
                                          "column's at init.column_time only\n";
                    } else {
                        amrex::Print() << "steer: column guess: the 3-D surface is neutral; for the same surface set "
                                          "bc.surface_stability = heat_flux"
                                       << (mol ? " (the run then takes this flux)\n"
                                               : " and bc.surface_heat_flux to this flux with init.column_stability = heat_flux\n");
                    }
                }
                if (cg.target_iterations > 0) {
                    // The target wind: the 3-D run takes the forcing the column was adjusted to. With
                    // bc.inflow_profile = column the checkpoint holds it (InflowColumn.H), so a restart needs no lines.
                    if (fopt.coriolis.enabled && fopt.coriolis.geostrophic) {
                        fopt.coriolis.ug = cg.ug;
                        fopt.coriolis.vg = cg.vg;
                        std::snprintf(cl, sizeof(cl), "  forcing.ug = %.9g\n  forcing.vg = %.9g\n", static_cast<double>(cg.ug),
                                      static_cast<double>(cg.vg));
                        if (!inflow_column) { restart_lines += cl; }
                    }
                    fopt.pressure_gradient[0] = cg.pressure_gradient_x;
                    fopt.pressure_gradient[1] = cg.pressure_gradient_y;
                    if (!inflow_column && (cg.pressure_gradient_x != 0 || cg.pressure_gradient_y != 0)) {
                        std::snprintf(cl, sizeof(cl), "  forcing.pressure_gradient = %.9g %.9g %.9g\n",
                                      static_cast<double>(cg.pressure_gradient_x), static_cast<double>(cg.pressure_gradient_y),
                                      static_cast<double>(fopt.pressure_gradient[2]));
                        restart_lines += cl;
                    }
                    std::snprintf(cl, sizeof(cl), "steer: column guess: target wind reached after %d forcing adjustments; the run "
                                  "takes geostrophic wind (%.6g, %.6g) m/s and pressure gradient (%.6g, %.6g) m/s^2\n",
                                  cg.target_iterations - 1, static_cast<double>(cg.ug), static_cast<double>(cg.vg),
                                  static_cast<double>(cg.pressure_gradient_x), static_cast<double>(cg.pressure_gradient_y));
                    amrex::Print() << cl;
                }
                if (!restart_lines.empty()) {
                    amrex::Print() << "steer: column guess: a restart from this run's checkpoints needs these inputs in place of "
                                      "the init.* keys:\n" << restart_lines;
                }
                if (cg.time == 0 && cg.tol > static_cast<double>(iopt.column_tol)) {
                    std::snprintf(cl, sizeof(cl), "steer: column guess: init.column_tol = %.3e lifted to %.3e (100 epsilon of Real)\n",
                                  static_cast<double>(iopt.column_tol), cg.tol);
                    amrex::Print() << cl;
                }
                column = std::make_unique<InflowProfile>(cg.z, cg.u, cg.v, cg.theta, cg.tke, bin.theta_ref);
                if (inflow_column) {
                    // The faces and the damping layers take the converged column, on the column's roughness.
                    inflow_column_rec = make_inflow_column_record(cg, column_roughness(iopt, surf), !surf.z0_file.empty(),
                                                                  fopt.coriolis);
                    use_inflow_column(inflow_column_rec, bin.inflow);
                    for (const auto& w : inflow_column_outflow_rows(inflow_column_rec.table, bin)) {
                        amrex::Print() << "steer: warning: " << w << "\n";
                    }
                    std::snprintf(cl, sizeof(cl), "steer: inflow faces: the converged column (bc.inflow_profile = column), %d rows, "
                                  "z0 %.6g m%s\n", static_cast<int>(cg.z.size()), static_cast<double>(inflow_column_rec.z0),
                                  inflow_column_rec.target ? ", with the target wind's forcing (kept in the checkpoint):" : "");
                    amrex::Print() << cl;
                    if (inflow_column_rec.target) {
                        if (fopt.coriolis.enabled && fopt.coriolis.geostrophic) {
                            std::snprintf(cl, sizeof(cl), "  forcing.ug = %.9g\n  forcing.vg = %.9g\n",
                                          static_cast<double>(fopt.coriolis.ug), static_cast<double>(fopt.coriolis.vg));
                            amrex::Print() << cl;
                        }
                        std::snprintf(cl, sizeof(cl), "  forcing.pressure_gradient = %.9g %.9g %.9g\n",
                                      static_cast<double>(fopt.pressure_gradient[0]), static_cast<double>(fopt.pressure_gradient[1]),
                                      static_cast<double>(fopt.pressure_gradient[2]));
                        amrex::Print() << cl;
                    }
                }
            }
        }
        if (iopt.first_guess == InitOptions::FirstGuess::nest) {
            // The nested patch: the parent at bc.nest_ratio (r r 1), then the initializer's correction.
            parent->interpolate(state);
            // The nest faces' normal velocities after the net flux is removed (NestFaces.H).
            if (nest_faces) { for (int d = 0; d < 2; ++d) { nest_faces->fill(state, d, false); } }
            zero_ground_flux(state, mesh, geom);   // the patch's ground carries no flux, as in first_guess_state
            const InitResult r = correct_initial_state(iopt, bin, popt, mesh, geom, state);
            print_initializer(r, iopt, popt, "");
            if (simplec.theta_frozen && nest == nullptr) {
                // The patch of a parent run: the line the sequenced levels print (reset_frozen_theta, Sequencing.cpp).
                const amrex::Real tmin = state.theta.min(0), tmax = state.theta.max(0);
                const double tmean = static_cast<double>(state.theta.sum(0)) / static_cast<double>(ba.numPts());
                char tl[200];
                std::snprintf(tl, sizeof(tl), "steer: theta frozen at the parent run's theta (bc.nest_parent), interpolated: "
                              "min %.15e, max %.15e, mean %.6f K", static_cast<double>(tmin), static_cast<double>(tmax), tmean);
                amrex::Print() << tl << "\n";
                if (simplec.theta_buoyant) {
                    amrex::Print() << "steer: simplec.theta = frozen_buoyant: the w equation keeps the buoyancy force of the "
                                      "held theta\n";
                }
            }
        } else if (initialize && !iopt.slope_wind_file.empty()) {
            // The slope wind joins the first guess before the adjustment (SlopeWind.H; no stage, so no sequencing).
            const amrex::Real obrien = first_guess_state(iopt, bin, mesh, geom, state, fopt.coriolis, column.get(),
                                                         column_sets_theta(iopt, surf));
            InitResult r = apply_slope_wind(iopt, bin, popt, mesh, geom, false, state);
            r.obrien_top_residual = obrien;
            slope_added = true;
            print_initializer(r, iopt, popt, "");
        } else if (initialize && !sequencing) {
            const InitResult r = initialize_state(iopt, bin, popt, mesh, geom, state, nullptr, fopt.coriolis, column.get(),
                                                  column_sets_theta(iopt, surf));
            print_initializer(r, iopt, popt, "");
        }
    } else {
        // The record of a slope wind (SlopeWind.H): a copy with no stage keeps it. Its run made no solve, so it holds no
        // solver history a stage could go on from.
        slope_added = has_slope_wind(in.io.restart);
        if (slope_added && solve) {
            amrex::Abort("steer: io.restart = " + in.io.restart + " holds a slope wind (init.slope_wind_file), which a solve "
                         "would remove: restart the checkpoint of the solve it was added to");
        }
        read_checkpoint(in.io.restart, state, in.mesh);
        NestFaces::check_restart(in.io.restart, nest_hash);
        // bc.inflow_profile = column: the column and its forcing from the checkpoint (InflowColumn.H). A restart with
        // no stage reads no bc.* keys: it carries the checkpoint's record, if any, into its own checkpoint.
        inflow_column_rec = solve ? read_inflow_column_checkpoint(in.io.restart, inflow_column)
                                  : read_inflow_column_checkpoint_if_present(in.io.restart);
        if (inflow_column) {
            use_inflow_column(inflow_column_rec, bin.inflow);
            const bool geo = fopt.coriolis.enabled && fopt.coriolis.geostrophic;
            const auto rerr = check_inflow_column_restart(inflow_column_rec, fopt, surf, in.io.restart);
            if (!rerr.empty()) {
                std::string m = "steer: the restart deck cannot continue the checkpoint's column:";
                for (const auto& e : rerr) { m += "\n  " + e; }
                amrex::Abort(m);
            }
            apply_inflow_column_forcing(inflow_column_rec, fopt);
            char cl[400];
            std::snprintf(cl, sizeof(cl), "steer: inflow faces: the column of the checkpoint (bc.inflow_profile = column), %d rows, "
                          "z0 %.6g m%s\n", static_cast<int>(inflow_column_rec.table.z.size()),
                          static_cast<double>(inflow_column_rec.z0),
                          !inflow_column_rec.target ? ""
                          : geo ? "; the forcing of its target wind replaces forcing.ug, forcing.vg and forcing.pressure_gradient (x, y)"
                                : "; the forcing of its target wind replaces forcing.pressure_gradient (x, y)");
            amrex::Print() << cl;
        }
        mesh.check_restart(in, geom, state.z_phys_nd, ground_edit, levels_edit);
        amrex::Print() << "steer: restarted from " << in.io.restart
                       << " at step " << state.step << "\n";
        build_canopy();
        build_nest_faces();
        if (slope_restart) {
            if (slope_added) {
                amrex::Abort("steer: init.slope_wind_file: the wind of io.restart = " + in.io.restart + " already holds a "
                             "slope wind; restart the run it was added to");
            }
            const auto berr = check_boundary_inputs(bin, geom, fopt.coriolis, make_zlevels(in.mesh, geom).back());
            if (!berr.empty()) {
                std::string all = "steer: invalid inputs:";
                for (const auto& e : berr) { all += "\n  " + e; }
                amrex::Abort(all);
            }
            const InitResult r = apply_slope_wind(iopt, bin, popt, mesh, geom, true, state);
            slope_added = true;
            print_initializer(r, iopt, popt, "");
        }
    }
    // The parent's images are not needed again: NestFaces holds its own copy on the patch.
    ground_edit = nullptr;
    levels_edit = nullptr;
    if (!role.joint) { parent.reset(); }
    const amrex::MultiFab* canopy_plot = canopy.active() ? &canopy.drag() : nullptr;
    const amrex::MultiFab* lad_plot = (canopy.active() && !canopy.lad().empty()) ? &canopy.lad() : nullptr;
    const amrex::MultiFab* beta_plot = buildings.active() ? &buildings.beta() : nullptr;
    const amrex::MultiFab* wall_plot = buildings.active() ? &buildings.wall() : nullptr;
    // Writing a checkpoint of the same name as the one read would move it to
    // <name>.old.NNNN: refused (checked at the final step, after the solve).
    // The file system decides whether the two paths name one directory
    // (same_directory), on the I/O rank; every rank takes its answer.
    auto check_overwrite = [&] {
        if (!restart || in.io.write_checkpoint != 1) { return; }
        int same = 0;
        if (amrex::ParallelDescriptor::IOProcessor()) {
            same = same_directory(amrex::Concatenate(in.io.chk_file, state.step, 5), in.io.restart) ? 1 : 0;
        }
        amrex::ParallelDescriptor::Bcast(&same, 1, amrex::ParallelDescriptor::IOProcessorNumber());
        if (same != 0) {
            amrex::Abort("steer: io.chk_file = " + in.io.chk_file + " would overwrite io.restart = "
                         + in.io.restart + "; choose another io.chk_file or set io.write_checkpoint = 0");
        }
    };
    if (!solve) { check_overwrite(); }

    amrex::Print() << mesh.quality_report();
    if (solve && simplec.w_vnn_cap > 0 && simplec.w_vnn_cap_slope_margin == 0 && mesh.quality().max_ground_slope_deg > 0
        && mesh.quality().max_aspect_ratio > w_vnn_cap_tested_aspect) {
        // Without the slope margin, the cap can destabilise the pressure
        // correction where thin cells meet slopes (Predictor.H); aspect ratio
        // is the proxy.
        char tested[32];   // two decimals in either precision (50.78, not 50.77999878)
        std::snprintf(tested, sizeof(tested), "%.2f", static_cast<double>(w_vnn_cap_tested_aspect));
        amrex::Print() << "WARNING: simplec.w_vnn_cap = " << simplec.w_vnn_cap << " over terrain with max aspect ratio "
                       << mesh.quality().max_aspect_ratio << ", above the tested " << tested
                       << " (Askervein, 1 m first cell): the cap may make the pressure correction unstable where thin "
                          "cells meet steep slopes with simplec.w_vnn_cap_slope_margin = 0 (docs/solution_algorithm.rst); the "
                          "default margin of " << SimplecOptions{}.w_vnn_cap_slope_margin
                       << " converged on the tested steep cases, and without the cap (simplec.w_vnn_cap = 0) w "
                          "converges slowly on thin first cells\n";
    }

    // The x/y grid hierarchy (mesh.hierarchy_levels > 1): built from level 0's
    // node heights, reported and written with the plotfile. With
    // steady.sequencing = 1 the stage runs on every level, coarse to fine
    // (Sequencing.H); otherwise on level 0 alone.
    std::unique_ptr<MeshHierarchy> hierarchy;
    if (in.mesh.hierarchy_levels > 1) {
        hierarchy = std::make_unique<MeshHierarchy>(in, geom, state.z_phys_nd, mesh);
        amrex::Print() << hierarchy->quality_report();
    }
    auto write_hierarchy = [&] {
        if (!hierarchy) { return; }
        for (const auto& name : hierarchy->write_plotfiles(in.io.plot_file, state.step)) {
            amrex::Print() << "steer: wrote " << name << "\n";
        }
    };

    if (solve) {
        // The run's models on level 0 (Sequencing.H: LevelSolver).
        // After a column guess's adjustments: the values the nests take.
        if (role.outcome != nullptr) { keep_outer_forcing(fopt, surf, *role.outcome); }
        RunSetup setup;
        setup.bin = bin;
        setup.popt = popt;
        setup.surf = surf;
        setup.surface_layer = surface_layer;
        setup.idw_neighbors = in.terrain.idw_neighbors;
        setup.idw_power = in.terrain.idw_power;
        setup.copt = copt;
        setup.fopt = fopt;
        setup.cin = cin;
        setup.simplec = simplec;
        setup.sopt = sopt;
        setup.newton = newton_opt;
        setup.nest = nest_faces.get();
        setup.mast = mast_opt;
        setup.log = iteration_log(in.io.iteration_log);
        // The panels' momentum terms (PvForcing.H), level 0 only (pv.type needs mesh.hierarchy_levels = 1).
        PvForcing pv_forcing;
        if (pv.active()) {
            pv_forcing.build(pv, pv_opt, geom, mesh.detJ);
            setup.pv = &pv_forcing;
            amrex::Print() << "steer: pv: the panels act on momentum: " << pv_forcing.panel_cells()
                           << " panel cells take the wall law of both faces (pv.z0 = " << pv_opt.z0 << " m); blocked faces are fixed rows\n";
        }
        // The panels' theta terms (PvHeat.H): pv.theta_mode, refused with frozen theta.
        PvHeat pv_heat;
        if (pv.active() && pv_opt.theta_mode() != PvThetaMode::none) {
            pv_heat.build(pv_forcing, pv_opt, geom, state.z_phys_nd, mesh.detJ, bin.theta_ref);
            setup.pv_heat = &pv_heat;
            amrex::Print() << "steer: pv: the panels exchange heat with the air (pv.theta_mode = " << pv_opt.theta_mode_name
                           << "); no heat is conducted through a panel\n";
        }
        // The porous array (PvPorous.H), level 0 only: its slab, and its tables for the ground's shadow.
        PvPorous pv_porous;
        std::vector<PvPanel> porous_panels;
        if (pv_opt.porous()) {
            pv_porous.build(pv_opt, read_pv_porous_table(pv_opt), geom, state.z_phys_nd, mesh.detJ, ba, dm);
            setup.pv_porous = &pv_porous;
            for (const PvTable& t : pv_porous.layer().tables) { porous_panels.push_back(make_pv_panel(t)); }
            amrex::Print() << "steer: pv: porous array (pv.porous_table = " << pv_opt.porous_table << "): " << pv_porous.summary()
                           << "; heat: pv.theta_mode = " << pv_opt.theta_mode_name << "\n";
        }
        const std::vector<PvPanel>& shade_panels = pv_opt.porous() ? porous_panels : pv.panels();
        // The ground's heat flux from the tables' shadow (GroundHeatFlux.H), level 0 only; sunlit: bc.surface_heat_flux.
        amrex::MultiFab shade, shadow_q;
        if (pv_opt.active() && pv_opt.shadow()) {
            shaded_fraction(shade_panels, pv_opt.sun_zenith, pv_opt.sun_azimuth, geom, ba, dm, shade);
            shadow_heat_flux(shade, setup.surf.heat_flux, static_cast<amrex::Real>(pv_opt.shaded_heat_flux), shadow_q);
            setup.shadow_heat_flux = &shadow_q;
            amrex::Print() << "steer: pv: the tables shade " << shaded_area(shade, geom) << " m^2 of ground (sun zenith "
                           << pv_opt.sun_zenith << " deg, azimuth " << pv_opt.sun_azimuth << " deg); sunlit flux "
                           << setup.surf.heat_flux << " K m/s (bc.surface_heat_flux), shaded " << pv_opt.shaded_heat_flux
                           << " K m/s; ground heat flux " << heat_flux_summary(shadow_q) << "\n";
        }
        // The water vapour (Vapour.H), level 0 only: solved on the flow once its iterations end (finish below).
        Vapour vapour;
        if (vapour_opt.on()) {
            vapour.build(vapour_opt, geom, mesh, ba, dm);
            set_vapour_ground_flux(vapour, vapour_opt, pv_opt.active() ? &shade_panels : nullptr, pv_opt.sun_zenith, pv_opt.sun_azimuth,
                                   in.terrain.idw_neighbors, static_cast<double>(in.terrain.idw_power), geom, ba, dm);
            if (canopy.active() && canopy.transpiration().on()) {
                vapour.set_transpiration(canopy.lad(), static_cast<amrex::Real>(canopy.heat().leaf_theta),
                                         static_cast<amrex::Real>(canopy.transpiration().stomatal_conductance));
            }
            open_vapour_budget(vapour_opt.budget_file);   // a path that cannot be written stops the run before the solve
            const bool restored = restart && vapour.read_checkpoint(in.io.restart);
            amrex::Print() << "steer: vapour: q_v is a passive scalar (vapour.type = passive), solved after the flow's iterations; "
                           << (restored ? "it starts from the checkpoint's q_v\n"
                                        : "it starts from vapour.inflow_qv = " + std::to_string(vapour_opt.inflow_qv) + " kg/kg\n");
        }
        BuildingForcing building_forcing;
        BuildingTke building_tke;
        BuildingTheta building_theta;
        const bool building_heat = buildings.active() && buildings_opt.theta_mode != BuildingThetaMode::none && !simplec.theta_frozen;
        if (buildings.active()) {
            const amrex::Long sealed = count_sealed_fluid_cells(buildings, geom);
            if (sealed > 0) {
                amrex::Abort("steer: buildings.file = " + buildings_opt.file + ": " + std::to_string(sealed)
                             + " fluid cells are sealed off by buildings; the pressure correction cannot solve there. Open "
                               "the pocket, or fill it in the map");
            }
            building_forcing.build(buildings, buildings_opt, geom, mesh.detJ);
            if (buildings_opt.wall_tke) {
                building_tke.build(buildings, building_forcing, buildings_opt, geom, state.z_phys_nd, closure_constants(copt).tke_floor,
                                   copt.Cmu0);
            }
            if (building_heat) {
                building_theta.build(buildings, building_forcing, buildings_opt, geom, state.z_phys_nd, mesh.detJ, bin.theta_ref);
            }
        }
        // steady.stage = unsteady: the physical time term on level 0 (dt set by the time driver at every step;
        // with unsteady.cfl the first value is a placeholder until the first step).
        std::unique_ptr<TimeTerm> time_term;
        if (unsteady) {
            TimeTermOptions topt;
            topt.dt = uopt.cfl > 0 ? amrex::Real(1) : uopt.dt;
            time_term = std::make_unique<TimeTerm>(topt, ba, dm);
        }
        // nest.feedback = defect: the outer domain's source of its nests (NestDefect.H), zero until the joint run sets it.
        std::unique_ptr<NestDefect> defect;
        // nest.feedback = relax or relax_consistent: the outer domain's relaxation towards its nests (NestRelax.H) in its
        // place.
        std::unique_ptr<NestRelax> relax;
        // nest.feedback_flux = nest: the nests' face fluxes on the rows just outside the source (NestFaceFlux.H).
        std::unique_ptr<NestFaceFlux> face_flux;
        // nest.feedback = inject: the outer domain's injection of its nests (NestInject.H) in its place.
        std::unique_ptr<NestInject> inject;
        if (role.joint && nest == nullptr) {
            if (role.nests->feedback == NestFeedback::relax || role.nests->feedback == NestFeedback::relax_consistent) {
                relax = std::make_unique<NestRelax>(ba, dm, geom, role.nests->feedback_factor,
                                                    role.nests->feedback == NestFeedback::relax_consistent);
            } else if (role.nests->feedback == NestFeedback::inject) {
                inject = std::make_unique<NestInject>(ba, dm, geom, role.nests->feedback_factor);
            } else {
                defect = std::make_unique<NestDefect>(ba, dm);
                if (role.nests->feedback_flux == NestFeedbackFlux::nest) {
                    face_flux = std::make_unique<NestFaceFlux>(ba, dm, mesh, geom);
                }
            }
        }
        LevelSolver level0(setup, mesh, geom, state.z_phys_nd, ba, dm, "", newton, nullptr,
                           canopy.active() ? &canopy : nullptr, nullptr, buildings.active() ? &building_forcing : nullptr,
                           (buildings.active() && buildings_opt.wall_tke) ? &building_tke : nullptr,
                           building_heat ? &building_theta : nullptr, time_term.get(), defect.get(), relax.get(),
                           inject.get());
        if (buildings.active()) {
            // After the wall distance above: its Poisson solve does not see the buildings.
            mesh.set_open_faces(buildings.beta_face(0), buildings.beta_face(1), buildings.beta_face(2), buildings.beta(), geom);
        }
        if (pv.active()) {
            // After the wall distance above, as for buildings: the blocked faces carry no mass flux, no cell is solid.
            amrex::MultiFab no_solid(ba, dm, 1, 0);
            no_solid.setVal(0.0);
            mesh.set_open_faces(pv.blocked(0), pv.blocked(1), pv.blocked(2), no_solid, geom);
        }
        NewtonStage* newton_stage = level0.newton_stage();
        const BoundaryConditions& bc = level0.bc;
        Closure& closure = level0.closure;
        const amrex::MultiFab& dist = level0.dist;
        const ResidualInputs& res_in = level0.res_in;
        const SimplecStage& simplec_stage = level0.stage();
        Driver& driver = level0.driver();
        // buildings.force_file (BuildingLoads.H): the force at the state, its ghost cells filled first.
        std::unique_ptr<BuildingLoads> loads;
        if (buildings.active() && !buildings_opt.force_file.empty()) {
            loads = std::make_unique<BuildingLoads>(buildings_opt.force_file);
            // A steady run starts its file now, so a path that cannot be written stops the run before the solve.
            if (!unsteady) { loads->open(-1.0); }
        }
        // pv.force_file (PvLoads.H): each table's load at the final state of a steady run.
        std::unique_ptr<PvLoads> pv_loads;
        if (pv.active() && !pv_opt.force_file.empty()) {
            pv_loads = std::make_unique<PvLoads>(pv_opt.force_file);
            pv_loads->open(pv_heat.active());   // a path that cannot be written stops the run before the solve, as buildings.force_file
        }
        // pv.table_wind_file (PvTableWind.H): the wind at each table at the final state of a steady run.
        const std::vector<PvPanel>& wind_panels = pv_opt.porous() ? porous_panels : pv.panels();
        std::unique_ptr<PvTableWind> pv_wind;
        if (pv_opt.active() && !pv_opt.table_wind_file.empty()) {
            pv_wind = std::make_unique<PvTableWind>(pv_opt.table_wind_file);
            pv_wind->open(wind_panels, pv_opt.pitch, geom);
        }
        auto force_now = [&] () {
            bc.fill_ghosts(state, res_in.surface, fopt.buoyancy, false, nullptr);
            ResidualInputs fin = res_in;
            if (!simplec_stage.hybrid_sigma().empty()) { fin.hybrid_sigma = &simplec_stage.hybrid_sigma(); }
            return loads->evaluate(state, fin, mesh, geom, buildings);
        };
        if (restart) {
            // The histories: the driver's and the closure's nu_t (both
            // written with the checkpoint; the driver's must exist).
            driver.restore(read_driver_history(in.io.restart), state);
            closure.read_checkpoint(in.io.restart, ba, dm, geom);
            if (newton_stage != nullptr) { newton_stage->read_checkpoint(in.io.restart, ba, dm, geom); }
            // read_checkpoint restores the valid points only (and z_phys_nd's
            // ghost nodes); the stage's init fills the ghosts before the first
            // step (SimplecStage::init, NewtonStage::init).
            amrex::Print() << "steer: driver history restored: " << driver.history().records.size()
                           << " iterations, cfl " << driver.cfl() << ", reference hold " << driver.hold_iterations()
                           << " iterations" << (driver.history().hold == 0 ? " (released: a seeded level of grid sequencing)" : "")
                           << "\n";
            UnsteadyRecord urec;
            if (!unsteady && read_unsteady_record(in.io.restart, urec)) {
                amrex::Print() << "steer: the checkpoint is of an unsteady run at t = " << urec.time
                               << " s; the steady stage takes its state and driver history (its averages are not used)\n";
            }
        }
        amrex::Print() << "steer: SIMPLEC stage: " << sopt.zline_sweeps << " " << sweep_name(sopt.sweep) << " sweeps";
        if (sopt.sweep == SweepKind::lusgs) {
            amrex::Print() << " (ghosts " << line_ghosts_name(sopt.line_ghosts) << ", overlap " << sopt.line_overlap << ", "
                           << line_order_name(sopt.line_order) << " order"
                           << (sopt.line_alternate != 0 ? ", alternating" : "") << ")";
        }
        amrex::Print() << ", pressure " << popt.backend << " reltol "
                       << simplec.pressure_reltol << ", alpha_p " << simplec.alpha_p << ", w_vnn_cap ";
        if (simplec.w_vnn_cap > 0) {
            amrex::Print() << simplec.w_vnn_cap << " (slope margin ";
            if (simplec.w_vnn_cap_slope_margin > 0) { amrex::Print() << simplec.w_vnn_cap_slope_margin; } else { amrex::Print() << "off"; }
            amrex::Print() << ")";
        } else {
            amrex::Print() << "off";
        }
        amrex::Print() << ", cfl0 " << sopt.cfl0
                       << ", cfl_max " << sopt.cfl_max << "\n";
        if (newton) {
            amrex::Print() << "steer: Newton stage after " << sopt.switch_window << " iterations at r <= " << sopt.switch_residual
                           << (sopt.switch_monitor_tol > 0 ? " with the monitors settled" : "") << "; GMRES("
                           << newton_opt.newton.gmres_restart << "), " << newton_preconditioner_name(sopt.newton_preconditioner)
                           << " preconditioner, back to SIMPLEC after " << sopt.newton_fallback_failures << " failed steps\n";
        }
        // Grid sequencing: the coarse levels to the loose stop, then the
        // prolongation into the level-0 state (Sequencing.H).
        std::vector<LevelSummary> levels;
        if (sequencing) {
            amrex::Print() << "steer: grid sequencing over " << hierarchy->num_levels() << " levels: loose stop at "
                           << seq.drop_orders << " orders";
            if (seq.monitor_tol > 0) { amrex::Print() << " or monitors within " << seq.monitor_tol; }
            amrex::Print() << ", strict stop on level 0; "
                           << (seq.hold == 1 ? "every level holds steady.cfl0 for the reference iterations"
                                             : "the seeded levels without the reference hold")
                           << (seq.cfl_previous ? ", starting at the previous level's CFL" : "") << "\n";
            levels = sequence_coarse_levels(*hierarchy, setup, seq, iopt, column.get(), level0, state);
        } else if (solve && seq.enabled) {
            amrex::Print() << "steer: grid sequencing: the restart continues on level 0; the coarse levels are not run"
                           << " (steady.sequencing, sequencing_drop_orders, sequencing_monitor_tol, sequencing_hold and sequencing_cfl_start"
                           << " have no effect; the checkpoint keeps level 0's reference hold)\n";
        }
        SteadyVerdict v = driver.verdict();
        IterationPrinter log(setup.log);
        int done = 0;
        amrex::Real phys_time = 0;   // the plotfile's time: the physical time of an unsteady run
        // The unsteady run's outputs (UnsteadyOutput.H): averages, probes, and the record a checkpoint carries.
        std::unique_ptr<RunningAverages> averages;
        std::unique_ptr<Probes> probes;
        const std::string probes_out = probes_output_file(in.io.plot_file, unsteady ? ProbeAxis::time : ProbeAxis::iteration);
        UnsteadyRecord urec;
        // A checkpoint with everything a restart reads: the state, the histories, the models' fields and,
        // in an unsteady run, its record and the averages.
        auto write_full_checkpoint = [&] (const UnsteadyRecord* rec) {
            check_overwrite();
            const auto name = write_checkpoint(in.io.chk_file, state, in.mesh, &mesh.zlevels());
            write_driver_history(name, driver.history());
            closure.write_checkpoint(name);
            canopy.write_checkpoint(name);
            buildings.write_checkpoint(name);
            pv.write_checkpoint(name, pv_hash);
            if (pv_porous.active()) { PvArray::write_record(name, pv_hash); }
            vapour.write_checkpoint(name);
            write_immersed_terrain_checkpoint(name, immersed_hash);
            NestFaces::write_checkpoint(name, nest_hash);
            if (!inflow_column_rec.table.z.empty()) { write_inflow_column_checkpoint(name, inflow_column_rec); }
            if (newton_stage != nullptr) { newton_stage->write_checkpoint(name); }
            if (rec != nullptr) {
                write_unsteady_record(name, *rec);
                averages->write_checkpoint(name);
            }
            amrex::Print() << "steer: wrote " << name << "\n";
            final_chk = name;
        };
        // A plotfile of the state, with the averages in an unsteady run, at the time t.
        auto write_full_plotfile = [&] (amrex::Real t) {
            amrex::MultiFab avg_fields;
            std::vector<std::string> avg_names;
            if (averages) { averages->plot_fields(avg_fields, avg_names); }
            if (pv.active() || pv_porous.active()) {
                // The panels' geometry, or the porous slab, after the averages (PvArray::plot_fields).
                amrex::MultiFab pv_fields;
                std::vector<std::string> pv_names;
                if (pv.active()) { pv.plot_fields(pv_fields, pv_names); }
                else { pv_porous.plot_fields(pv_fields, pv_names); }
                if (avg_fields.empty()) {
                    avg_fields = std::move(pv_fields);
                    avg_names = std::move(pv_names);
                } else {
                    amrex::MultiFab both(avg_fields.boxArray(), avg_fields.DistributionMap(), avg_fields.nComp() + pv_fields.nComp(), 0);
                    amrex::MultiFab::Copy(both, avg_fields, 0, 0, avg_fields.nComp(), 0);
                    amrex::MultiFab::Copy(both, pv_fields, 0, avg_fields.nComp(), pv_fields.nComp(), 0);
                    avg_fields = std::move(both);
                    avg_names.insert(avg_names.end(), pv_names.begin(), pv_names.end());
                }
            }
            vapour.plot_fields(avg_fields, avg_names);   // "qv" last (Vapour.H)
            const bool extra = !avg_fields.empty();
            const auto name = write_plotfile(in.io.plot_file, state, geom, &mesh.detJ, canopy_plot, lad_plot, beta_plot, wall_plot, t,
                                             extra ? &avg_fields : nullptr, extra ? &avg_names : nullptr);
            amrex::Print() << "steer: wrote " << name << "\n";
        };
        if (unsteady) {
            amrex::Print() << "steer: unsteady: physical steps to t = " << uopt.stop_time << " s, "
                           << (uopt.cfl > 0 ? "dt from unsteady.cfl " + std::to_string(double(uopt.cfl))
                                            : "dt " + std::to_string(double(uopt.dt)) + " s")
                           << "; each step to " << uopt.inner_drop_orders << " orders below its first residual (floor "
                           << "steady.residual_tol " << sopt.criterion.residual_tol << ") or " << uopt.max_inner
                           << " inner iterations\n";
            TimeDriver td(uopt, *time_term, driver, mesh, geom, sopt.criterion.residual_tol, [&] (State& s) {
                bc.fill_ghosts(s, res_in.surface, fopt.buoyancy, false, nullptr);
            });
            averages = std::make_unique<RunningAverages>(uopt.average_start, ba, dm);
            // A checkpoint of an unsteady run: its time, steps and averages go on.
            const bool resumed = restart && read_unsteady_record(in.io.restart, urec);
            if (resumed) {
                if (urec.average_start != double(uopt.average_start)) {
                    char msg[160];
                    std::snprintf(msg, sizeof(msg), "steer: unsteady.average_start = %.17g s differs from the checkpoint's %.17g s",
                                  double(uopt.average_start), urec.average_start);
                    amrex::Abort(std::string(msg) + " (io.restart = " + in.io.restart + "); the averages would mix two starts");
                }
                td.resume(urec.time, urec.steps, urec.dt, urec.anchor_time, urec.anchor_steps);
                averages->read_checkpoint(in.io.restart, urec.weight);
                amrex::Print() << "steer: unsteady: continues from t = " << urec.time << " s after " << urec.steps
                               << " physical steps (averaged over " << urec.weight << " s)\n";
            }
            if (loads) {
                // The first row is the state the run starts from (a restart that kept the file has it).
                if (!loads->open(resumed ? urec.time : -1.0)) { loads->write_row(td.time_exact(), force_now()); }
            }
            if (!uopt.probes_file.empty()) {
                probes = Probes::read(uopt.probes_file, state.z_phys_nd, geom, ProbeAxis::time);
                const bool kept = probes->open(probes_out, uopt.probes_file, resumed ? urec.time : -1.0);
                // The first row is the state the run starts from (a restart that kept the file has the
                // checkpoint's row).
                if (!kept) { probes->write_row(probes_out, td.time_exact(), state); }
                amrex::Print() << "steer: unsteady: " << probes->probes().size() << " probes to " << probes_out << "\n";
            }
            auto record_now = [&] {
                UnsteadyRecord r;
                r.time = td.time_exact();
                r.steps = td.total_steps();
                r.dt = uopt.cfl > 0 ? 0.0 : double(uopt.dt);
                r.average_start = double(uopt.average_start);
                r.weight = averages->weight();
                r.anchor_time = td.anchor_time();
                r.anchor_steps = td.anchor_steps();
                return r;
            };
            while (!td.finished()) {
                const double t0 = td.time_exact();
                const StepRecord& st = td.advance(state);
                done += st.inner;
                state.step += st.inner;
                amrex::Print() << "steer: " << format_step(st) << "\n";
                if (td.diverged()) { break; }
                averages->add(state, t0, td.time_exact());
                if (probes) { probes->write_row(probes_out, td.time_exact(), state); }
                if (loads) { loads->write_row(td.time_exact(), force_now()); }
                // Every so many steps; the last step's outputs are the run's final ones, below.
                const std::int64_t n = td.total_steps();
                if (!td.finished() && uopt.plot_interval > 0 && n % uopt.plot_interval == 0) { write_full_plotfile(td.time()); }
                if (!td.finished() && uopt.checkpoint_interval > 0 && n % uopt.checkpoint_interval == 0) {
                    const UnsteadyRecord r = record_now();
                    write_full_checkpoint(&r);
                }
            }
            urec = record_now();
            v = driver.verdict();
            v.reasons.clear();   // the steady criterion's unmet items are not a stop of the unsteady run
            if (td.diverged()) {
                v.status = SteadyStatus::Diverged;
                v.reasons.emplace_back("a residual became NaN or infinite in physical step " + std::to_string(td.total_steps()));
            }
            phys_time = td.time();
            const int nsteps = static_cast<int>(td.records().size());
            amrex::Print() << "steer: unsteady: " << nsteps << " physical steps to t = " << td.time() << " s, "
                           << td.inner_iterations() << " inner iterations ("
                           << (nsteps > 0 ? double(td.inner_iterations()) / nsteps : 0.0) << " per step), "
                           << td.unconverged_steps() << " steps stopped at unsteady.max_inner\n";
        }
        if (!unsteady && solve && !sopt.probes_file.empty()) {
            // steady.probes_file: a row per iteration of level 0, numbered by the run's iteration count
            // (the history's, which a restart continues). The first row is the state the iterations
            // start from; a restart that kept the file has the checkpoint's row.
            probes = Probes::read(sopt.probes_file, state.z_phys_nd, geom, ProbeAxis::iteration);
            const auto n0 = static_cast<double>(driver.history().records.size());
            if (!probes->open(probes_out, sopt.probes_file, restart ? n0 : -1.0)) { probes->write_row(probes_out, n0, state); }
            amrex::Print() << "steer: steady: " << probes->probes().size() << " probes to " << probes_out << ", a row per iteration\n";
        }
        // A joint restart (DomainRole::resume) joins the joint run at once: its checkpoint is a joint one.
        while (!unsteady && role.resume == nullptr && static_cast<int>(driver.history().records.size()) < sopt.max_iterations) {
            v = driver.step(state);
            ++done;
            ++state.step;
            if (probes) { probes->write_row(probes_out, static_cast<double>(driver.history().records.size()), state); }
            const bool last = (v.status != SteadyStatus::NotSteady
                               || static_cast<int>(driver.history().records.size()) >= sopt.max_iterations);
            log.print(driver, simplec_stage, last, "", newton_stage);
            // steady.plot_interval: the state after this iteration, before the next one starts. The last
            // iteration has the run's own plotfile (finish, below).
            if (sopt.plot_interval > 0 && !last && driver.history().records.size() % sopt.plot_interval == 0) {
                write_full_plotfile(phys_time);
            }
            if (v.status != SteadyStatus::NotSteady) { break; }
        }
        bool joint_pass = false;   // the outputs after the joint run (JointRun.H)
        auto finish = [&] () {
        const char* status = unsteady ? (v.status == SteadyStatus::Diverged ? "diverged" : "unsteady run ended")
                           : (v.status == SteadyStatus::Steady) ? "steady"
                           : (v.status == SteadyStatus::Diverged) ? "diverged" : "not steady";
        std::string reasons;
        for (const auto& r : v.reasons) { reasons += "\n  " + r; }
        amrex::Print() << "steer: " << (joint_pass ? "joint run: " + role_name + " " : std::string()) << status << " after "
                       << done << (joint_pass ? " joint" : "") << " iterations ("
                       << driver.history().records.size() << " over the run)" << reasons << "\n";
        for (const auto& acc : driver.history().accounts) {
            amrex::Print() << "steer: stage account: " << acc.iterations << " iterations, " << acc.wall_seconds
                           << " s, " << acc.au << " AU\n";
        }
        if (!levels.empty() && !joint_pass) { amrex::Print() << sequencing_report(levels, driver.history(), status, sopt.criterion.residual_ref_iterations); }
        if (building_heat && v.status != SteadyStatus::Diverged) {
            // The walls' heat exchange at the final state (its ghost cells and the law's rates at it).
            bc.fill_ghosts(state, res_in.surface, fopt.buoyancy, false, nullptr);
            building_forcing.update(state.u, state.v, state.w);
            amrex::Print() << "steer: buildings: the walls take " << double(building_theta.wall_heat(state.theta))
                           << " K m^3/s of heat from the air (negative: they heat it)\n";
        }
        if (loads && !unsteady && v.status != SteadyStatus::Diverged) {
            const auto F = force_now();
            loads->write_row(0.0, F);
            amrex::Print() << "steer: buildings: force on the buildings (per unit density) " << F[0] << " " << F[1] << " " << F[2]
                           << " m^4/s^2 to " << loads->file() << "\n";
        }
        // The panels' heat at the final state: the loads' residual below refreshes the rates and the tables'
        // temperatures; without pv.force_file they are refreshed here, so the log does not depend on it.
        std::vector<PvTableHeat> heat_t;
        if (pv_heat.active() && !pv_loads && v.status != SteadyStatus::Diverged) {
            bc.fill_ghosts(state, res_in.surface, fopt.buoyancy, false, nullptr);
            pv_forcing.update(state.u, state.v, state.w);
            pv_heat.update(state.theta);
            heat_t = pv_heat.table_heat(state.theta);
        }
        if (pv_loads && v.status != SteadyStatus::Diverged) {
            bc.fill_ghosts(state, res_in.surface, fopt.buoyancy, false, nullptr);
            ResidualInputs fin = res_in;
            if (!simplec_stage.hybrid_sigma().empty()) { fin.hybrid_sigma = &simplec_stage.hybrid_sigma(); }
            const auto loads_t = pv_loads->evaluate(state, fin, mesh, geom, pv_forcing);
            const auto e = pv_mean_wind_direction(state, geom);
            if (pv_heat.active()) { heat_t = pv_heat.table_heat(state.theta); }
            pv_loads->write(loads_t, pv.panels(), e, pv_heat.active() ? &heat_t : nullptr);
            double F[3] = {0, 0, 0};
            for (const auto& l : loads_t) { for (int c = 0; c < 3; ++c) { F[c] += l.F[c]; } }
            amrex::Print() << "steer: pv: load on the " << loads_t.size() << " tables (per unit density) " << F[0] << " " << F[1] << " "
                           << F[2] << " m^4/s^2, drag along the mean wind (" << e[0] << ", " << e[1] << ") "
                           << F[0] * e[0] + F[1] * e[1] << " m^4/s^2, to " << pv_loads->file() << "\n";
        }
        if (pv_heat.active() && v.status != SteadyStatus::Diverged) {
            double total = 0, tmin = 0, tmax = 0;
            bool first = true;
            for (const PvTableHeat& h : heat_t) {
                if (std::isnan(h.theta_panel)) { continue; }   // a table with no cell of its own
                total += h.heat;
                tmin = first ? h.theta_panel : std::min(tmin, h.theta_panel);
                tmax = first ? h.theta_panel : std::max(tmax, h.theta_panel);
                first = false;
            }
            amrex::Print() << "steer: pv: the panels give " << total << " W to the air (negative: they cool it); table panel "
                           << "temperatures " << tmin << " to " << tmax << " K\n";
            if (!first && tmax > kPvHotPanel) {
                amrex::Print() << "steer: pv: warning: a table's panel temperature is above " << kPvHotPanel << " K: with little "
                               << "wind at the panels the log law carries little heat (no free convection); check pv.emissivity "
                               << "and the wind at the tables\n";
            }
        }
        // The porous array's force and heat at the final state (PvPorous::totals).
        if (pv_porous.active() && v.status != SteadyStatus::Diverged) {
            bc.fill_ghosts(state, res_in.surface, fopt.buoyancy, false, nullptr);
            amrex::Print() << pv_porous_report(pv_porous.totals(state.u, state.v, state.w, state.theta), pv_porous.heat(),
                                               pv_porous.angle_lo(), pv_porous.angle_hi());
        }
        if (pv_wind && v.status != SteadyStatus::Diverged) {
            bc.fill_ghosts(state, res_in.surface, fopt.buoyancy, false, nullptr);
            const auto wind_t = pv_table_wind(wind_panels, pv_opt.pitch, geom, state);
            pv_wind->write(wind_t, wind_panels);
            amrex::Print() << pv_wind->report(wind_t);
            if (v.status != SteadyStatus::Steady) {
                amrex::Print() << "steer: pv: warning: the run stopped before the steady state; " << pv_wind->file() << " holds the wind of its last iteration\n";
            }
        }
        if (vapour.active() && v.status == SteadyStatus::Diverged) {
            amrex::Print() << "steer: vapour: warning: the flow diverged; q_v is not solved (the plotfile's qv is its starting "
                           << "field)\n";
        }
        if (vapour.active() && v.status != SteadyStatus::Diverged) {
            if (v.status != SteadyStatus::Steady) {
                amrex::Print() << "steer: vapour: warning: the flow is not steady (steady.max_iterations reached); q_v is solved "
                               << "on it as it is, and a flow that does not conserve mass adds q_v div(U) to the budget\n";
            }
            // q_v on the final flow (Vapour.H): theta's diffusivity and convection, the stage's blend and sweeps.
            bc.fill_ghosts(state, res_in.surface, fopt.buoyancy, false, nullptr);
            ClosureFields vcf;
            closure.evaluate(state, dist, ground_roughness(res_in.surface), fopt.buoyancy, mesh, geom, vcf);
            VapourFlow vf;
            vf.q = &state;
            vf.gamma = &vcf.gamma_theta;
            vf.nu = &vcf.nu;
            vf.face_mean = closure.options().face_mean;
            vf.convection = res_in.theta;
            vf.convection.smooth_eps *= amrex::Real(1.0e-3);   // van Albada's eps in q_v's units: 1e-3 of theta's
            vf.hybrid_sigma = &simplec_stage.hybrid_sigma();
            vf.bc = &bc;
            vf.closed_faces = pv.active();
            vf.sweep = line_sweep_options(sopt);
            vf.sweeps = sopt.zline_sweeps;
            vf.cfl = sopt.cfl_max;
            vf.dtau_floor = sopt.dtau_floor;
            const VapourSolveResult vr = vapour.solve(vf);
            const VapourBudget vb = vapour.budget(vf);
            print_vapour_report(vr, vb, vapour_opt);
            write_vapour_budget(vapour_opt.budget_file, vr, vb);
        }
        check_overwrite();   // the step is final here, before any output
        if (in.io.write_plotfile == 1) {
            write_full_plotfile(phys_time);
            write_hierarchy();
        }
        // The checkpoint first, with the Newton stage as it is (a restart
        // continues it: the frozen k floor, the continuation); then a run that
        // ends in the Newton stage leaves it (the k floor thawed), so the
        // turbulence plotfile sees the run's own closure. A diverged state is
        // not evaluated again.
        if (in.io.write_checkpoint == 1) {
            if (unsteady && v.status == SteadyStatus::Diverged) {
                // Its state is not t^n's (the record's): a restart would not continue the run.
                amrex::Print() << "steer: no checkpoint: the unsteady run diverged\n";
            } else {
                write_full_checkpoint(unsteady ? &urec : nullptr);
            }
        }
        if (newton_stage != nullptr && driver.stage() == 1 && v.status != SteadyStatus::Diverged) { newton_stage->leave(state); }
        if (!in.io.turb_plot_file.empty()) {
            // The closure's fields and the wall state at the final state.
            bc.fill_ghosts(state, res_in.surface, fopt.buoyancy, false, nullptr);
            ClosureFields cf;
            closure.evaluate(state, dist, ground_roughness(res_in.surface), fopt.buoyancy, mesh, geom, cf);
            SurfaceState ss;
            if (surface_layer) { compute_surface_state(state, *res_in.surface, fopt.buoyancy, mesh, geom, ss); }
            ResidualFields R;
            ResidualInputs plot_in = res_in;   // the residual the run converged: with the stage's upwind blend
            if (!simplec_stage.hybrid_sigma().empty()) { plot_in.hybrid_sigma = &simplec_stage.hybrid_sigma(); }
            residual(state, plot_in, mesh, geom, R);
            if (simplec.theta_frozen) { R.theta.setVal(0); }   // theta is data, not an unknown (the stage's R_theta)
            const auto name = write_turbulence_plotfile(in.io.turb_plot_file, state, cf, dist, surface_layer ? &ss : nullptr,
                                                        copt, geom, &R,
                                                        res_in.surface != nullptr ? res_in.surface->z0_map : nullptr);
            amrex::Print() << "steer: wrote " << name << "\n";
        }
        if (v.status == SteadyStatus::Diverged) { amrex::Abort("steer: the run diverged" + reasons); }
        if (role.outcome != nullptr) { role.outcome->steady = (v.status == SteadyStatus::Steady); }
        };
        // A joint restart writes nothing before its joint iterations: its step is the checkpoint's.
        if (role.resume == nullptr) { finish(); }
        if (role.joint && v.status != SteadyStatus::Diverged) {
            // nest.feedback = defect, relax, relax_consistent or inject: this domain joins the joint run (Run.cpp, JointRun.H), which steps it in
            // memory; then its outputs are written again at its new step.
            JointMember m;
            m.name = role_name;
            m.state = &state;
            m.mesh = &mesh;
            m.geom = &geom;
            m.chk = role.resume != nullptr ? in.io.restart : final_chk;
            m.verdict = v;
            m.max_iterations = sopt.max_iterations;
            m.fill_ghosts = [&] (State& s) { bc.fill_ghosts(s, res_in.surface, fopt.buoyancy, false, nullptr); };
            const std::string label = nest != nullptr ? nest->name + " " : std::string("outer ");
            if (nest != nullptr && role.resume == nullptr && v.status != SteadyStatus::Steady) {
                // One value caps the one-way passes and the joint exchanges: a run stopped here and restarted with a
                // larger steady.max_iterations does not repeat a run that went straight through with that value.
                amrex::Print() << "steer: nest." << nest->name << ": its one-way run ended without reaching steady "
                                  "(steady.max_iterations = " << sopt.max_iterations << "); it joins the joint run as it is\n";
            }
            if (role.resume != nullptr) {
                driver.set_cfl_floor(role.resume->cfl_floor);
            } else {
                driver.floor_cfl_at_current();
            }
            m.cfl_floor = driver.cfl_floor();
            m.step = [&, label] () {
                driver.rearm_confidence();
                const SteadyVerdict sv = driver.step(state);
                ++state.step;
                log.print(driver, simplec_stage, sv.status != SteadyStatus::NotSteady, label, newton_stage);
                return sv;
            };
            if (defect || (relax && relax->consistent())) {
                // R_c(q*) for the defect source, or for relax_consistent's added term (NestRelax.H): the residual
                // without the feedback (one of the two pointers is null).
                if (defect) { m.defect = defect.get(); }
                m.residual_without_defect = [&] (const State& q, ResidualFields& R) {
                    ResidualInputs fin = res_in;
                    fin.defect = nullptr;
                    fin.relax = nullptr;
                    if (!simplec_stage.hybrid_sigma().empty()) { fin.hybrid_sigma = &simplec_stage.hybrid_sigma(); }
                    residual(q, fin, mesh, geom, R);
                    // theta is data with simplec.theta = frozen: no theta source, and no theta in the feedback change.
                    if (simplec.theta_frozen) { R.theta.setVal(0); }
                };
            }
            if (relax) { m.relax = relax.get(); }
            if (defect || relax || inject) {
                m.feedback_tol = sopt.criterion.monitor_rel_tol;
                m.feedback_window = sopt.criterion.monitor_window;
                if (defect) {
                    // A source change of residual_tol times the residual scale passes the test at any size.
                    amrex::Real sc[6];
                    residual_scales(res_in.jvp_scales, simplec_stage.norm_height(), sc);
                    const amrex::Real f = sopt.criterion.residual_tol / sopt.criterion.monitor_rel_tol;
                    m.feedback_floor = {f * sc[0], f * sc[1], f * sc[2], f * sc[4], f * sc[5]};
                } else {
                    // The relaxation's target and the injection's target: the jvp scales.
                    const JvpScales& js = res_in.jvp_scales;
                    m.feedback_floor = {js.velocity, js.velocity, js.velocity, js.theta, js.tke};
                }
            }
            if (face_flux) { m.face_flux = face_flux.get(); }
            m.probed_residual = [&] (const State& q, ResidualFields& R, FluxProbe* probe) {
                ResidualInputs fin = res_in;
                fin.defect = nullptr;
                fin.relax = nullptr;
                fin.flux_probe = probe;
                if (!simplec_stage.hybrid_sigma().empty()) { fin.hybrid_sigma = &simplec_stage.hybrid_sigma(); }
                residual(q, fin, mesh, geom, R);
            };
            if (inject) { m.inject = inject.get(); }
            if (nest != nullptr) {
                m.parent = parent.get();
                m.faces = nest_faces.get();
            }
            role.joint(m);
            if (m.iterations > 0) {
                v = m.verdict;
                done = m.iterations;
                joint_pass = true;
                finish();
            }
        }
        return final_chk;
    }

    // No stage: the run writes its state and stops.
    if (in.io.write_plotfile == 1) {
        amrex::MultiFab pv_fields;
        std::vector<std::string> pv_names;
        if (pv.active()) { pv.plot_fields(pv_fields, pv_names); }
        const auto name = write_plotfile(in.io.plot_file, state, geom, &mesh.detJ, canopy_plot, lad_plot, beta_plot, wall_plot, 0,
                                         pv.active() ? &pv_fields : nullptr, pv.active() ? &pv_names : nullptr);
        amrex::Print() << "steer: wrote " << name << "\n";
        write_hierarchy();
    }
    if (in.io.write_checkpoint == 1) {
        const auto name = write_checkpoint(in.io.chk_file, state, in.mesh, &mesh.zlevels());
        canopy.write_checkpoint(name);
        buildings.write_checkpoint(name);
        pv.write_checkpoint(name, pv_hash);
        write_immersed_terrain_checkpoint(name, immersed_hash);
        NestFaces::write_checkpoint(name, nest_hash);
        write_slope_wind_checkpoint(name, slope_added);
        // The column's record: of this run, or carried from the checkpoint of a restart with no stage.
        if (!inflow_column_rec.table.z.empty()) { write_inflow_column_checkpoint(name, inflow_column_rec); }
        amrex::Print() << "steer: wrote " << name << "\n";
        final_chk = name;
    }
    return final_chk;
}

} // namespace steer
