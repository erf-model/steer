// The water vapour scalar (Vapour.H, Vapour_K.H):
//   - the saturation pressure and specific humidity against numbers computed apart from the code (the Bolton
//     formula: 611.2 Pa at 0 C, 2337 Pa at 20 C);
//   - the transpiration rate a / (1.075 r_b + r_s) against a hand value;
//   - the inputs' range checks and refusals, each naming its input;
//   - the ghost fill: the inflow's value outside an inflow face, the mirror cell elsewhere, corners included;
//   - the residual of a uniform q_v in a uniform wind: -E / dz in the ground cells, -rate (q_sat(T_l) - q_v) in the
//     cells with leaves, 0 elsewhere, on one box and on 4 x 4 cell boxes, and nothing where q_v is above the
//     leaves' saturation;
//   - on a slope the ground gives E per unit area of the ground: E dx dy sqrt(1 + z_x^2 + z_y^2) per column, in the
//     residual and in the budget;
//   - blocked faces (a PV panel) carry no diffusive flux: a q_v linear in z leaves K s / dz on the two sides;
//   - the solve: a column of leaves over a ground that takes vapour, K q'' + c (q_s - q) = 0 with -K q'(0) = E
//     and q'(H) = 0, is q_s + A cosh((H - z) / L), L = sqrt(K / c), A = E L / (K sinh(H / L)); the budget closes;
//   - the checkpoint restores the field; a record of another kind stops the restart;
//   - a second solve with another ground flux is measured against its own sources.
#include "Canopy.H"
#include "PvTestHelpers.H"
#include "Vapour.H"
#include "Vapour_K.H"

#include <AMReX_ParallelDescriptor.H>

#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <stdexcept>
#include <functional>
#include <string>
#include <vector>

using namespace steer::pvtest;

namespace {

constexpr double kP = 101325.0;
// theta to temperature at kP, as the module does (vapour_exner).
const double kPi = steer::vapour_exner(kP);

steer::VapourOptions passive ()
{
    steer::VapourOptions o;
    o.type_name = "passive";
    o.given = {"type"};
    return o;
}

steer::VapourSetting solving ()
{
    steer::VapourSetting s;
    s.solve = true;
    return s;
}

bool has (const std::vector<std::string>& err, const std::string& text)
{
    for (const auto& e : err) { if (e.find(text) != std::string::npos) { return true; } }
    return false;
}

// A flat case with a uniform wind (u, 0, 0), uniform diffusivities and the vapour on it.
struct VCase
{
    PCase c;
    steer::lamtest::Laminar lam;
    steer::State q;
    steer::Vapour v;
    steer::VapourFlow f;
    VCase (int nx, int ny, int nz, double Lx, double Ly, double H, bool periodic_x, int mgs, double K, double u,
           const steer::VapourOptions& opt, const std::function<double(double, double)>& ground = {})
        : c(steer::lamtest::flat_case(nx, ny, nz, Lx, Ly, H, periodic_x, true, mgs, ground))
    {
        lam.make(c, K, steer::FaceType::slip_wall, steer::FaceType::slip_wall,
                 periodic_x ? steer::FaceType::periodic : steer::FaceType::inflow,
                 periodic_x ? steer::FaceType::periodic : steer::FaceType::outflow);
        steer::lamtest::define_state(q, c);
        for (amrex::MultiFab* mf : {&q.v, &q.w, &q.p, &q.tke}) { mf->setVal(0); }
        q.u.setVal(static_cast<amrex::Real>(u));
        q.theta.setVal(300);
        v.build(opt, c.geom, c.mesh, c.ba, c.dm);
        f.q = &q;
        f.gamma = &lam.gt;
        f.nu = &lam.nu;
        f.bc = lam.bc.get();
        f.sweeps = 2;
        f.cfl = 8;
    }
};

} // namespace

TEST (Vapour, SaturationFollowsTheBoltonFormula)
{
    EXPECT_NEAR(static_cast<double>(steer::saturation_vapour_pressure(amrex::Real(273.15))), 611.2, 611.2 * rtol);
    // 23.37 hPa at 20 C (Bolton 1980, his table 1), from the formula: 2336.947 Pa.
    EXPECT_NEAR(static_cast<double>(steer::saturation_vapour_pressure(amrex::Real(293.15))), 2336.947123406443, 2337 * 1e-5);
    EXPECT_NEAR(static_cast<double>(steer::saturation_vapour_pressure(amrex::Real(293.15))), 2337.0, 0.1);
    const double r = kDouble ? 1e-12 : 1e-4;
    EXPECT_NEAR(static_cast<double>(steer::saturation_specific_humidity(amrex::Real(293.15), amrex::Real(kP))),
                0.014469110437341967, 0.0145 * r);
    EXPECT_NEAR(static_cast<double>(steer::saturation_specific_humidity(amrex::Real(298.0), amrex::Real(kP))),
                0.019495005081314434, 0.0195 * r);
    // Lower pressure, more vapour per kilogram of air at saturation.
    EXPECT_NEAR(static_cast<double>(steer::saturation_specific_humidity(amrex::Real(313.15), amrex::Real(85000.0))),
                0.055943003744128666, 0.056 * r);
}

TEST (Vapour, TranspirationRateIsTheSeriesResistance)
{
    const double r = kDouble ? 1e-12 : 1e-5;
    // r_b = 100 sqrt(0.05 / 2), r_s = 1e5 / (0.01 x 8.314 x 300).
    EXPECT_NEAR(static_cast<double>(steer::leaf_boundary_resistance(amrex::Real(2))), 15.811388300841896, 16 * r);
    EXPECT_NEAR(static_cast<double>(steer::stomatal_resistance(amrex::Real(1.0e5), amrex::Real(300), amrex::Real(0.01))),
                4009.3015796648224, 4009 * r);
    EXPECT_NEAR(static_cast<double>(steer::transpiration_rate(amrex::Real(1.5), amrex::Real(2), amrex::Real(1.0e5), amrex::Real(300),
                                                              amrex::Real(0.01))),
                0.0003725505895814334, 3.7e-4 * r);
    // Still air: the wind's floor, 0.01 m/s.
    EXPECT_NEAR(static_cast<double>(steer::leaf_boundary_resistance(amrex::Real(0))), 223.60679774997897, 224 * r);
}

TEST (Vapour, OptionsAreChecked)
{
    EXPECT_TRUE(steer::check_vapour_options(steer::VapourOptions(), steer::VapourSetting()).empty());
    EXPECT_TRUE(steer::check_vapour_options(passive(), solving()).empty());
    {
        steer::VapourOptions o;
        o.type_name = "moist";
        EXPECT_TRUE(has(steer::check_vapour_options(o, solving()), "vapour.type must be none or passive (got moist)"));
    }
    {
        // Keys without the scalar, and the leaves' vapour without it.
        steer::VapourOptions o;
        o.given = {"inflow_qv"};
        steer::VapourSetting s = solving();
        s.transpiration = true;
        const auto err = steer::check_vapour_options(o, s);
        EXPECT_TRUE(has(err, "vapour.inflow_qv has no effect with vapour.type = none"));
        EXPECT_TRUE(has(err, "canopy.transpiration = resistance needs vapour.type = passive"));
    }
    {
        steer::VapourSetting s;
        s.unsteady = s.nests = s.buildings = s.immersed = true;
        const auto err = steer::check_vapour_options(passive(), s);
        EXPECT_TRUE(has(err, "vapour.type = passive has no effect without steady.stage"));
        EXPECT_TRUE(has(err, "not supported with steady.stage = unsteady"));
        EXPECT_TRUE(has(err, "not supported with nests"));
        EXPECT_TRUE(has(err, "not supported with buildings.type"));
        EXPECT_TRUE(has(err, "not supported with terrain.representation = immersed_forcing or hybrid"));
        // A ground flux with no inflow or outflow face has no steady state; transpiration alone has one.
        steer::VapourSetting closed = solving();
        closed.open_face = false;
        steer::VapourOptions g = passive();
        g.ground_flux = 1e-5;
        g.given.emplace_back("ground_flux");
        EXPECT_TRUE(has(steer::check_vapour_options(g, closed), "need an inflow or an outflow face"));
        EXPECT_TRUE(steer::check_vapour_options(passive(), closed).empty());
        EXPECT_FALSE(has(steer::check_vapour_options(g, solving()), "need an inflow or an outflow face"));
    }
    {
        steer::VapourOptions o = passive();
        o.inflow_qv = -1e-3;
        o.pressure = 2.0e4;
        o.ground_flux = 2e-3;
        o.max_iterations = 2.5;
        o.tolerance = 1;
        const auto err = steer::check_vapour_options(o, solving());
        EXPECT_TRUE(has(err, "vapour.inflow_qv must be in [0, 0.1] kg/kg"));
        EXPECT_TRUE(has(err, "vapour.pressure must be in [30000, 110000] Pa"));
        EXPECT_TRUE(has(err, "vapour.ground_flux must be finite with |E| <= 0.001 kg/kg m/s"));
        EXPECT_TRUE(has(err, "vapour.max_iterations must be an integer from 1 to 1000000"));
        EXPECT_TRUE(has(err, "vapour.tolerance must be in [1e-12, 1)"));
        EXPECT_EQ(err.size(), 5u);
    }
    {
        // Just past the upper ends.
        steer::VapourOptions o = passive();
        o.inflow_qv = 0.11;
        o.pressure = 1.2e5;
        o.ground_flux = -2e-3;
        const auto err = steer::check_vapour_options(o, solving());
        EXPECT_TRUE(has(err, "vapour.inflow_qv must be in [0, 0.1] kg/kg"));
        EXPECT_TRUE(has(err, "vapour.pressure must be in [30000, 110000] Pa"));
        EXPECT_TRUE(has(err, "vapour.ground_flux must be finite with |E| <= 0.001 kg/kg m/s"));
        EXPECT_EQ(err.size(), 3u);
    }
    {
        // The range's ends are allowed.
        steer::VapourOptions o = passive();
        o.inflow_qv = 0.1;
        o.pressure = 3.0e4;
        o.ground_flux = -1e-3;
        o.max_iterations = 1;
        o.tolerance = 1e-12;
        EXPECT_TRUE(steer::check_vapour_options(o, solving()).empty());
    }
    {
        // The shadow needs the sun and the tables, and excludes the map.
        steer::VapourOptions o = passive();
        o.given = {"type", "shaded_ground_flux", "ground_flux_file", "ground_flux", "budget_file"};
        o.shaded_ground_flux = 5e-3;
        o.ground_flux_file = "e.xyz";
        const auto err = steer::check_vapour_options(o, solving());
        EXPECT_TRUE(has(err, "vapour.shaded_ground_flux must be finite with |E| <= 0.001"));
        EXPECT_TRUE(has(err, "vapour.shaded_ground_flux needs pv.type = panels or porous with pv.sun_zenith and pv.sun_azimuth"));
        EXPECT_TRUE(has(err, "vapour.shaded_ground_flux and vapour.ground_flux_file cannot both be given"));
        EXPECT_TRUE(has(err, "vapour.ground_flux has no effect with vapour.ground_flux_file"));
        EXPECT_TRUE(has(err, "vapour.budget_file must name a file"));
        steer::VapourSetting s = solving();
        s.panels = s.sun = true;
        o.given = {"type", "shaded_ground_flux"};
        o.shaded_ground_flux = 2e-5;
        o.ground_flux_file.clear();
        EXPECT_TRUE(steer::check_vapour_options(o, s).empty());
    }
}

TEST (Vapour, CanopyTranspirationInputsAreChecked)
{
    steer::CanopyOptions o;
    o.type = steer::CanopyType::patches;
    o.type_name = "patches";
    o.file = "none";
    o.transpiration.name = "resistance";
    o.given = {"type", "file", "transpiration"};
    EXPECT_TRUE(has(steer::check_canopy_options(o), "canopy.transpiration = resistance needs canopy.leaf_theta"));
    o.given = {"type", "file", "transpiration", "leaf_theta", "stomatal_conductance"};
    o.heat.leaf_theta = 25;
    o.transpiration.stomatal_conductance = 0;
    EXPECT_TRUE(has(steer::check_canopy_options(o), "canopy.leaf_theta must be in [150, 400] K"));
    EXPECT_TRUE(has(steer::check_canopy_options(o), "canopy.stomatal_conductance must be in (0, 10] mol/(m^2 s)"));
    o.heat.leaf_theta = 298;
    o.transpiration.stomatal_conductance = 10;
    EXPECT_FALSE(has(steer::check_canopy_options(o), "canopy.leaf_theta"));
    EXPECT_FALSE(has(steer::check_canopy_options(o), "canopy.stomatal_conductance"));
    o.transpiration.name = "off";
    EXPECT_TRUE(has(steer::check_canopy_options(o), "canopy.stomatal_conductance has no effect with canopy.transpiration = off"));
    EXPECT_TRUE(has(steer::check_canopy_options(o), "canopy.leaf_theta has no effect with canopy.heat = off"));
    o.transpiration.name = "penman";
    EXPECT_TRUE(has(steer::check_canopy_options(o), "canopy.transpiration must be off or resistance (got penman)"));
}

TEST (Vapour, GhostCellsHoldTheInflowValueAndMirrorElsewhere)
{
    for (const int mgs : {64, 4}) {
        steer::VapourOptions o = passive();
        o.inflow_qv = 0.004;
        VCase t(16, 8, 20, 16, 8, 2, false, mgs, 0.01, 1.0, o);
        // A field that differs in every cell.
        fill(t.v.qv(), [] (int i, int j, int k) { return 1e-3 * (1 + i + 20 * j + 400 * k); });
        t.v.fill_ghosts(*t.lam.bc);
        auto value = [] (int i, int j, int k) { return 1e-3 * (1 + i + 20 * j + 400 * k); };
        // Each rank checks its own boxes; the count of wrong ghosts is summed over the ranks.
        amrex::Long bad = 0, seen = 0;
        for (amrex::MFIter mfi(t.v.qv(), false); mfi.isValid(); ++mfi) {
            const auto a = t.v.qv().const_array(mfi);
            amrex::LoopOnCpu(mfi.fabbox(), [&] (int i, int j, int k) {
                if (i >= 0 && i < 16 && k >= 0 && k < 20) { return; }
                ++seen;
                const int jj = (j + 8) % 8;                       // periodic in y
                const int kk = k < 0 ? -1 - k : (k > 19 ? 39 - k : k);   // the mirror about the ground and the lid
                // The inflow's value at every height (the z fill, which comes last, mirrors what the x fill set);
                // the mirror cell outside the outflow face, the ground and the lid.
                const double want = (i < 0) ? 0.004 : value(i > 15 ? 31 - i : i, jj, kk);
                if (a(i, j, k) != static_cast<amrex::Real>(want)) { ++bad; }
            });
        }
        amrex::ParallelDescriptor::ReduceLongSum(bad);
        amrex::ParallelDescriptor::ReduceLongSum(seen);
        EXPECT_EQ(bad, 0) << "max_grid_size " << mgs;
        EXPECT_GT(seen, 0);
    }
}

TEST (Vapour, ResidualOfAUniformFieldIsTheGroundFluxAndTheTranspiration)
{
    const double E = 2e-5, u = 3.0, gs = 0.02, Tl = 298.0, q0 = 0.006;
    for (const int mgs : {64, 4}) {
        steer::VapourOptions o = passive();
        o.inflow_qv = q0;
        o.ground_flux = E;
        VCase t(16, 8, 20, 16, 8, 2, true, mgs, 0.01, u, o);
        // Leaves in a block of cells, with a density that changes from cell to cell.
        amrex::MultiFab lad(t.c.ba, t.c.dm, 1, 0);
        auto a_of = [] (int i, int j, int k) { return (i >= 3 && i < 9 && j >= 2 && j < 6 && k < 4) ? 0.5 + 0.1 * i + 0.05 * k : 0.0; };
        fill(lad, a_of);
        t.v.set_transpiration(lad, amrex::Real(Tl), amrex::Real(gs));
        amrex::MultiFab R;
        t.v.residual(t.f, R);
        const Gathered g = gather(R, t.c.geom);
        const double qs = static_cast<double>(steer::saturation_specific_humidity(static_cast<amrex::Real>(Tl * kPi), amrex::Real(kP)));
        double worst = 0;
        for (int k = 0; k < 20; ++k) {
            for (int j = 0; j < 8; ++j) {
                for (int i = 0; i < 16; ++i) {
                    const double rate = a_of(i, j, k) > 0
                        ? static_cast<double>(steer::transpiration_rate(static_cast<amrex::Real>(a_of(i, j, k)), amrex::Real(u),
                                                                        amrex::Real(kP), static_cast<amrex::Real>(300 * kPi), amrex::Real(gs)))
                        : 0.0;
                    const double want = (k == 0 ? -E / 0.1 : 0.0) - rate * (qs - q0);
                    worst = std::max(worst, std::abs(g(i, j, k) - want));
                }
            }
        }
        EXPECT_LT(worst, (kDouble ? 1e-13 : 2e-6) * E / 0.1) << "max_grid_size " << mgs;
        // The budget of this state: the ground's flux over 16 m x 8 m, the leaves' source, no flux through the sides.
        const steer::VapourBudget b = t.v.budget(t.f);
        EXPECT_NEAR(b.ground, E * 128, E * 128 * rtol);
        double tr = 0;
        for (int k = 0; k < 4; ++k) {
            for (int j = 2; j < 6; ++j) {
                for (int i = 3; i < 9; ++i) {
                    tr += static_cast<double>(steer::transpiration_rate(static_cast<amrex::Real>(a_of(i, j, k)), amrex::Real(u),
                                                                        amrex::Real(kP), static_cast<amrex::Real>(300 * kPi), amrex::Real(gs)))
                          * (qs - q0) * 0.1;
                }
            }
        }
        EXPECT_NEAR(b.transpiration, tr, tr * (kDouble ? 1e-12 : 1e-4));
        EXPECT_NEAR(b.outflow, 0.0, E * 128 * (kDouble ? 1e-12 : 1e-4));
        EXPECT_NEAR(b.rh_max, q0 / static_cast<double>(steer::saturation_specific_humidity(static_cast<amrex::Real>(300 * kPi), amrex::Real(kP))), 1e-5);
        // Air wetter than the leaves' saturation: the leaves take nothing back.
        t.v.qv().setVal(static_cast<amrex::Real>(qs + 1e-3));
        t.v.residual(t.f, R);
        const Gathered h = gather(R, t.c.geom);
        EXPECT_NEAR(h(5, 3, 2), 0.0, 1e-12);
        EXPECT_NEAR(h(5, 3, 0), -E / 0.1, E / 0.1 * (kDouble ? 1e-12 : 1e-4));
    }
}

TEST (Vapour, SlopedGroundGivesItsFluxPerUnitAreaOfTheGround)
{
    // z = 0.75 x + 0.3 cos(2 pi y / 8): the slope in x is 0.75 everywhere, the slope in y that of each column's faces.
    const double E = 2e-5, pi = 3.14159265358979323846;
    auto ground = [pi] (double x, double y) { return 0.75 * x + 0.3 * std::cos(2 * pi * y / 8); };
    for (const int mgs : {64, 4}) {
        steer::VapourOptions o = passive();
        o.inflow_qv = 0.006;
        o.ground_flux = E;
        VCase t(16, 8, 20, 16, 8, 40, false, mgs, 0.01, 0.0, o, ground);
        double want = 0;
        for (int j = 0; j < 8; ++j) {
            const double zy = 0.3 * (std::cos(2 * pi * (j + 1) / 8) - std::cos(2 * pi * j / 8));
            want += E * 16 * std::sqrt(1 + 0.75 * 0.75 + zy * zy);
        }
        const steer::VapourBudget b = t.v.budget(t.f);
        EXPECT_NEAR(b.ground, want, want * (kDouble ? 1e-12 : 1e-5)) << "max_grid_size " << mgs;
        // A uniform q_v at rest: nothing leaves, so the cells' flux sum is the ground's flux (outflow = sum + ground).
        EXPECT_NEAR(b.outflow, 0.0, want * (kDouble ? 1e-9 : 1e-4)) << "max_grid_size " << mgs;
        EXPECT_GT(want, 1.25 * E * 128);
    }
}

TEST (Vapour, BlockedFacesCarryNoVapour)
{
    const double K = 0.02, s = 1e-3;
    for (const int mgs : {64, 4}) {
        FCase fc({flat_table()}, mgs, 1e-3);
        steer::lamtest::Laminar lam;
        lam.make(fc.c, K, steer::FaceType::slip_wall, steer::FaceType::slip_wall);
        steer::Vapour v;
        v.build(passive(), fc.c.geom, fc.c.mesh, fc.c.ba, fc.c.dm);
        fill(v.qv(), [s] (int, int, int k) { return 0.005 + s * (k + 0.5) * 0.1; });
        steer::VapourFlow f;
        f.q = &fc.q;
        f.gamma = &lam.gt;
        f.bc = lam.bc.get();
        f.closed_faces = true;
        amrex::MultiFab R;
        v.residual(f, R);
        const Gathered g = gather(R, fc.c.geom);
        const Gathered open = gather(fc.c.mesh.open_fraction(2), fc.c.geom);
        // The diffusive flux through the z-faces: K s on an open interior face, 0 on a blocked one, on the ground
        // (E = 0) and on the lid (zero gradient).
        auto G = [&] (int i, int j, int k) { return (k == 0 || k == 20) ? 0.0 : K * s * open(i, j, k); };
        double worst = 0;
        long blocked = 0;
        for (int k = 0; k < 20; ++k) {
            for (int j = 0; j < 8; ++j) {
                for (int i = 0; i < 16; ++i) {
                    worst = std::max(worst, std::abs(g(i, j, k) + (G(i, j, k + 1) - G(i, j, k)) / 0.1));
                    if (k > 0 && open(i, j, k) == 0) { ++blocked; }
                }
            }
        }
        EXPECT_GT(blocked, 0);
        EXPECT_LT(worst, (kDouble ? 1e-12 : 1e-4) * K * s / 0.1) << "max_grid_size " << mgs;
        // Without the closing the panel's faces would conduct: the cells on its two sides then hold no residual.
        f.closed_faces = false;
        v.residual(f, R);
        const Gathered u = gather(R, fc.c.geom);
        EXPECT_NEAR(u(8, 4, 5), 0.0, (kDouble ? 1e-12 : 1e-4) * K * s / 0.1);
        EXPECT_GT(std::abs(g(8, 4, 5)), 0.5 * K * s / 0.1);
    }
}

TEST (Vapour, ColumnWithLeavesAndADownwardGroundFluxIsTheCoshProfile)
{
    const double K = 0.01, E = -1e-5, H = 2, a = 40, gs = 0.01, Tl = 298;
    for (const int mgs : {64, 4}) {
        steer::VapourOptions o = passive();
        o.inflow_qv = 0.004;
        o.ground_flux = E;
        o.tolerance = 1e-10;
        VCase t(8, 8, 40, 8, 8, H, true, mgs, K, 0.0, o);
        amrex::MultiFab lad(t.c.ba, t.c.dm, 1, 0);
        lad.setVal(static_cast<amrex::Real>(a));
        t.v.set_transpiration(lad, amrex::Real(Tl), amrex::Real(gs));
        const steer::VapourSolveResult r = t.v.solve(t.f);
        EXPECT_TRUE(r.converged);
        EXPECT_LT(r.iterations, 200);
        const double c = static_cast<double>(steer::transpiration_rate(amrex::Real(a), amrex::Real(0), amrex::Real(kP), static_cast<amrex::Real>(300 * kPi),
                                                                       amrex::Real(gs)));
        const double qs = static_cast<double>(steer::saturation_specific_humidity(static_cast<amrex::Real>(Tl * kPi), amrex::Real(kP)));
        const double L = std::sqrt(K / c), A = E * L / (K * std::sinh(H / L));
        const Gathered g = gather(t.v.qv(), t.c.geom);
        double worst = 0;
        for (int k = 0; k < 40; ++k) {
            const double z = (k + 0.5) * 0.05;
            worst = std::max(worst, std::abs(g(3, 5, k) - (qs + A * std::cosh((H - z) / L))));
            EXPECT_NEAR(g(3, 5, k), g(6, 1, k), kDouble ? 1e-12 : 1e-6);
        }
        // Second order in dz / L = 0.05: the error is a small part of the profile's size |A| cosh(H / L).
        EXPECT_LT(worst, 2e-3 * std::abs(A) * std::cosh(H / L)) << "max_grid_size " << mgs;
        // The leaves give what the ground takes.
        const steer::VapourBudget b = t.v.budget(t.f);
        EXPECT_NEAR(b.ground, E * 64, std::abs(E) * 64 * rtol);
        EXPECT_NEAR(b.transpiration, -E * 64, std::abs(E) * 64 * (kDouble ? 1e-7 : 1e-3));
        EXPECT_NEAR(b.outflow, 0.0, std::abs(E) * 64 * (kDouble ? 1e-7 : 1e-3));
    }
}

TEST (Vapour, CheckpointRestoresTheField)
{
    const std::string dir = "ut_vapour_chk";
    amrex::UtilCreateCleanDirectory(dir, true);
    amrex::UtilCreateCleanDirectory(dir + "/Level_0", true);
    steer::VapourOptions o = passive();
    o.inflow_qv = 0.004;
    o.ground_flux = -1e-5;
    o.tolerance = kDouble ? 1e-6 : 1e-3;
    VCase t(8, 8, 20, 8, 8, 2, true, 4, 0.01, 0.0, o);
    amrex::MultiFab lad(t.c.ba, t.c.dm, 1, 0);
    lad.setVal(40);
    t.v.set_transpiration(lad, amrex::Real(298), amrex::Real(0.01));
    const steer::VapourSolveResult r = t.v.solve(t.f);
    ASSERT_TRUE(r.converged);
    ASSERT_GT(r.iterations, 0);
    t.v.write_checkpoint(dir);
    // Another object on other boxes: nothing to read in an empty directory, then the checkpoint.
    VCase n(8, 8, 20, 8, 8, 2, true, 8, 0.01, 0.0, o);
    EXPECT_FALSE(n.v.read_checkpoint("ut_vapour_none"));
    ASSERT_TRUE(n.v.read_checkpoint(dir));
    const Gathered a = gather(t.v.qv(), t.c.geom), b = gather(n.v.qv(), n.c.geom);
    double diff = 0;
    for (std::size_t m = 0; m < a.v.size(); ++m) { diff = std::max(diff, std::abs(a.v[m] - b.v[m])); }
    EXPECT_EQ(diff, 0.0);
    // The restored field meets the tolerance against the reference of the same inputs: no iteration.
    amrex::MultiFab lad8(n.c.ba, n.c.dm, 1, 0);
    lad8.setVal(40);
    n.v.set_transpiration(lad8, amrex::Real(298), amrex::Real(0.01));
    const steer::VapourSolveResult again = n.v.solve(n.f);
    EXPECT_TRUE(again.converged);
    EXPECT_EQ(again.iterations, 0);
    EXPECT_NEAR(again.reference, r.reference, 1e-6 * r.reference);
    // A record that is not this version's, or one without its field, stops the restart; no record is no vapour.
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream os(dir + "/Vapour");
        os << "something else\n";
    }
    amrex::ParallelDescriptor::Barrier();
    EXPECT_THROW(n.v.read_checkpoint(dir), std::runtime_error);
}

TEST (Vapour, ASecondSolveWithAnotherFluxIsMeasuredAgainstItsOwnSources)
{
    // A restart with a ground flux 1e4 times smaller (100 times in single precision, where a smaller one adds less
    // than the solve resolves): the tolerance is relative to the new sources, so the budget of the second solve
    // closes as that of a fresh one (a reference kept from the first would stop it that many times early).
    const double ratio = kDouble ? 1e-4 : 1e-2;
    steer::VapourOptions o = passive();
    o.inflow_qv = 0.004;
    o.ground_flux = 1e-3;
    o.tolerance = kDouble ? 1e-4 : 1e-3;
    VCase t(16, 8, 20, 16, 8, 2, false, 8, 0.01, 1.0, o);
    const steer::VapourSolveResult first = t.v.solve(t.f);
    ASSERT_TRUE(first.converged);
    amrex::MultiFab E(steer::ground_slab(t.c.ba), t.c.dm, 1, amrex::IntVect(1, 1, 0));
    E.setVal(static_cast<amrex::Real>(1e-3 * ratio));
    t.v.set_ground_flux(E);
    const steer::VapourSolveResult second = t.v.solve(t.f);
    ASSERT_TRUE(second.converged);
    EXPECT_GT(second.iterations, 0);
    EXPECT_NEAR(second.reference, ratio * first.reference, 1e-3 * ratio * first.reference);
    const steer::VapourBudget b = t.v.budget(t.f);
    EXPECT_NEAR(b.ground, 1e-3 * ratio * 128, 1e-3 * ratio * 128 * (kDouble ? 1e-9 : 1e-4));
    EXPECT_LT(std::abs(b.imbalance), 0.05 * b.ground);
}
