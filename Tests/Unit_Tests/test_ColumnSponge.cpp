// The column's velocity sponge and the low-latitude column (ColumnSponge.H): below init.column_low_latitude_cutoff the
// column has no Coriolis term and is driven by the sponge towards the geostrophic wind G. The column: 64 x 16 m layers
// (top 1024 m) over flat ground (z0 = 0.1 m), a neutral sounding of 300 K, a slip top, no Rayleigh layer, Singapore's
// latitude (1.35 degrees), G = (10, 3) m/s, the sponge from 600 m at 1/60 s.
//
// Closed forms of the steady sponge-driven column (f = 0):
//   no veer:          arg(W(z)) = arg(G) at every height (the equations have no rotation and the only forcing is
//                     along G, so the steady column is G times a real profile);
//   momentum budget:  the ground stress balances the sponge, u*^2 U_1/|U_1| = sum_k c_s (G - W_k) dz_k (slip top).

#include "BoundaryConditions.H"
#include "ColumnGuess.H"
#include "ColumnSponge.H"
#include "Initializer.H"
#include "InflowProfile.H"
#include "SurfaceLayer.H"
#include "TestHelpers.H"
#include "TransportTestHelpers.H"

#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using steer::BoundaryInputs;
using steer::FaceType;
using steer::InitOptions;
using steer::trtest::tol;
using cplx = std::complex<double>;

constexpr double dz = 16, z0 = 0.1, ug = 10, vg = 3, zs = 600, tau = 60;

struct Column
{
    steer::Inputs in;
    InitOptions io;
    steer::SteadyOptions so;
    BoundaryInputs bin;
    steer::SurfaceLayerOptions surf;
    steer::ClosureOptions copt;
    steer::ForcingOptions fopt;
    Column ()
    {
        in.mesh.n_cell = amrex::IntVect(4, 4, 64);
        in.mesh.prob_lo = {0, 0, 0};
        in.mesh.prob_hi = {256, 256, 64 * dz};
        in.mesh.is_periodic = {1, 1, 0};
        in.mesh.max_grid_size = {4, 4};
        in.terrain.type = "flat";
        io.first_guess = InitOptions::FirstGuess::column;
        io.column_velocity_sponge_height = static_cast<amrex::Real>(zs);
        io.column_velocity_sponge_timescale = static_cast<amrex::Real>(tau);
        io.given = {"first_guess", "column_velocity_sponge_height", "column_velocity_sponge_timescale"};
        so.stage = steer::StageKind::simplec;
        bin.face = {FaceType::periodic, FaceType::periodic, FaceType::surface_layer, FaceType::periodic,
                    FaceType::periodic, FaceType::slip_wall};
        bin.inflow.kind = steer::InflowProfileOptions::Kind::log_law;
        bin.inflow.ustar = amrex::Real(0.4);
        bin.inflow.z0 = amrex::Real(z0);
        bin.theta_ref.z = {0};
        bin.theta_ref.theta = {300};
        surf.z0 = amrex::Real(z0);
        fopt.buoyancy.gravity = amrex::Real(9.81);
        fopt.buoyancy.theta0 = 300;
        fopt.coriolis.enabled = true;
        fopt.coriolis.geostrophic = true;
        fopt.coriolis.latitude = amrex::Real(1.35);
        fopt.coriolis.ug = amrex::Real(ug);
        fopt.coriolis.vg = amrex::Real(vg);
    }
    steer::ColumnGuessResult run () const { return steer::run_column_guess(in, io, so, bin, surf, true, copt, fopt); }
};

bool mentions (const std::vector<std::string>& err, const std::string& what)
{
    for (const auto& e : err) { if (e.find(what) != std::string::npos) { return true; } }
    return false;
}

// The largest |arg(W) - arg(G)| over the table's cells (radians; the ground row, at rest, skipped).
double max_veer (const steer::ColumnGuessResult& r, double gu, double gv)
{
    const double a = std::atan2(gv, gu);
    double m = 0;
    for (std::size_t i = 1; i < static_cast<std::size_t>(r.z.size()); ++i) {
        m = std::max(m, std::abs(std::atan2(static_cast<double>(r.v[i]), static_cast<double>(r.u[i])) - a));
    }
    return m;
}

} // namespace

// The sponge's rate: 1/tau at and above the height, 0 below and without a sponge; a height above the top cell centre
// stops the run.
TEST(ColumnSponge, RatesFollowTheHeight)
{
    InitOptions io;
    const std::vector<double> zc = {8, 24, 40, 56};
    for (double c : steer::column_sponge_rates(io, zc)) { EXPECT_EQ(c, 0.0); }
    io.column_velocity_sponge_height = 24;
    io.column_velocity_sponge_timescale = 50;
    const auto cs = steer::column_sponge_rates(io, zc);
    EXPECT_EQ(cs[0], 0.0);
    for (int k = 1; k < 4; ++k) { EXPECT_NEAR(cs[static_cast<std::size_t>(k)], 1.0 / 50, 1e-15); }
    io.column_velocity_sponge_height = 57;
    EXPECT_THROW(steer::column_sponge_rates(io, zc), std::runtime_error);
}

// Singapore (1.35 degrees, below the default cutoff of 5): the column has no veer and its ground stress balances the
// sponge (the closed forms above). With the Coriolis term kept (the mutant of the cutoff) the column veers by degrees.
TEST(ColumnSponge, LowLatitudeColumnIsCouetteLike)
{
    Column c;
    ASSERT_TRUE(steer::column_sponge_driven(c.io, c.fopt));
    EXPECT_TRUE(steer::check_column_sponge(c.io, c.fopt, c.bin, false).empty());
    const steer::ColumnGuessResult r = c.run();
    ASSERT_TRUE(r.steady || r.iterations > 0);
    EXPECT_LT(max_veer(r, ug, vg), tol(1e-6, 1e-3));
    // no target: the forcing is the deck's
    EXPECT_EQ(static_cast<double>(r.ug), ug);
    EXPECT_EQ(static_cast<double>(r.vg), vg);
    // the momentum budget
    const cplx G(ug, vg);
    cplx sponge(0, 0);
    for (std::size_t i = 1; i < static_cast<std::size_t>(r.z.size()); ++i) {
        if (static_cast<double>(r.z[i]) >= zs) {
            sponge += (G - cplx(static_cast<double>(r.u[i]), static_cast<double>(r.v[i]))) * (dz / tau);
        }
    }
    const cplx W1(static_cast<double>(r.u[1]), static_cast<double>(r.v[1]));
    const double us2 = static_cast<double>(r.ustar) * static_cast<double>(r.ustar);
    const cplx stress = us2 * W1 / std::abs(W1);
    EXPECT_GT(us2, 0.05);   // a turbulent column, not one at rest
    EXPECT_LT(std::abs(stress - sponge), tol(1e-5, 2e-3) * us2);
    // below the sponge the wind is slower than G and grows with height; above it it approaches G
    for (std::size_t i = 2; i < static_cast<std::size_t>(r.z.size()); ++i) {
        EXPECT_GT(std::hypot(static_cast<double>(r.u[i]), static_cast<double>(r.v[i])),
                  std::hypot(static_cast<double>(r.u[i - 1]), static_cast<double>(r.v[i - 1])) - 1e-9) << i;
    }
    EXPECT_LT(std::hypot(static_cast<double>(r.u.back()), static_cast<double>(r.v.back())), std::abs(G) * (1 + tol(1e-12, 1e-6)));
}

// Above the cutoff (45 degrees) the sponge keeps the Coriolis term: the column veers (an Ekman layer below the sponge).
TEST(ColumnSponge, SpongeAboveTheCutoffKeepsCoriolis)
{
    Column c;
    c.fopt.coriolis.latitude = 45;
    ASSERT_FALSE(steer::column_sponge_driven(c.io, c.fopt));
    const steer::ColumnGuessResult r = c.run();
    EXPECT_GT(max_veer(r, ug, vg), 5.0 * 3.14159265358979 / 180);
}

// The target wind scales the sponge's top wind: the wind at 100 m is the target (to the loop's 1e-4), and the top
// wind the 3-D run takes is along the target (no veer).
TEST(ColumnSponge, TargetWindScalesTheTopWind)
{
    Column c;
    c.io.column_target_u = 12;
    c.io.column_target_v = 2;
    c.io.column_target_height = 100;
    const steer::ColumnGuessResult r = c.run();
    EXPECT_GT(r.target_iterations, 1);
    EXPECT_NEAR(std::atan2(static_cast<double>(r.vg), static_cast<double>(r.ug)), std::atan2(2.0, 12.0), tol(1e-6, 1e-3));
    EXPECT_GT(std::hypot(static_cast<double>(r.ug), static_cast<double>(r.vg)), std::hypot(12.0, 2.0));
    // the wind at 100 m: linear in ln(z + z0) between the centres 88 and 104 m (the column's interpolation)
    std::size_t i = 1;
    while (static_cast<double>(r.z[i + 1]) < 100) { ++i; }
    const double la = std::log(static_cast<double>(r.z[i]) + z0), lb = std::log(static_cast<double>(r.z[i + 1]) + z0);
    const double t = (std::log(100 + z0) - la) / (lb - la);
    const double u100 = (1 - t) * static_cast<double>(r.u[i]) + t * static_cast<double>(r.u[i + 1]);
    const double v100 = (1 - t) * static_cast<double>(r.v[i]) + t * static_cast<double>(r.v[i + 1]);
    EXPECT_NEAR(u100, 12, 2e-3);
    EXPECT_NEAR(v100, 2, 2e-3);
}

// Latitude 0: geostrophic forcing is allowed only as the low-latitude column's top wind (this run's column, or a
// restart that continues it); the equator column is the 1.35-degree column to round-off (f = 0 in both).
TEST(ColumnSponge, LatitudeZeroOnlyWithTheColumn)
{
    Column c;
    c.fopt.coriolis.latitude = 0;
    BoundaryInputs faces = c.bin;
    faces.face[0] = FaceType::inflow;
    faces.face[3] = FaceType::outflow;
    EXPECT_TRUE(steer::check_column_sponge(c.io, c.fopt, faces, false).empty());
    InitOptions none;
    EXPECT_TRUE(mentions(steer::check_column_sponge(none, c.fopt, c.bin, false), "forcing.latitude = 0"));
    BoundaryInputs b = faces;
    b.inflow.kind = steer::InflowProfileOptions::Kind::column;
    EXPECT_TRUE(steer::check_column_sponge(none, c.fopt, b, true).empty());    // a restart of the column's run
    EXPECT_FALSE(steer::check_column_sponge(none, c.fopt, b, false).empty());  // not a restart: no column
    InitOptions off = c.io;
    off.column_low_latitude_cutoff = 0;
    EXPECT_TRUE(mentions(steer::check_column_sponge(off, c.fopt, c.bin, false), "forcing.latitude = 0"));
    BoundaryInputs periodic = c.bin;   // the 3-D run at f = 0 needs an inflow face
    EXPECT_TRUE(mentions(steer::check_column_sponge(c.io, c.fopt, periodic, false), "needs an inflow face"));
    const steer::ColumnGuessResult r0 = c.run();
    Column s;
    const steer::ColumnGuessResult r1 = s.run();
    ASSERT_EQ(r0.u.size(), r1.u.size());
    for (std::size_t i = 0; i < static_cast<std::size_t>(r0.u.size()); ++i) {
        EXPECT_EQ(r0.u[i], r1.u[i]) << i;
        EXPECT_EQ(r0.v[i], r1.v[i]) << i;
    }
}

// The checks name the keys: below the cutoff without a sponge or without geostrophic forcing, a sponge without
// geostrophic forcing; cutoff 0 keeps Coriolis (no sponge needed); the input ranges abort.
TEST(ColumnSponge, ChecksNameTheKeys)
{
    Column c;
    InitOptions io = c.io;
    io.column_velocity_sponge_height = 0;
    auto e = steer::check_column_sponge(io, c.fopt, c.bin, false);
    EXPECT_TRUE(mentions(e, "init.column_velocity_sponge_height") && mentions(e, "init.column_low_latitude_cutoff"));
    io.column_low_latitude_cutoff = 0;   // Coriolis at every latitude: the column before this option
    EXPECT_FALSE(steer::column_sponge_driven(io, c.fopt));
    EXPECT_TRUE(steer::check_column_sponge(io, c.fopt, c.bin, false).empty());
    steer::ForcingOptions f = c.fopt;
    f.coriolis.geostrophic = false;
    f.coriolis.ug = 0;
    f.coriolis.vg = 0;
    f.pressure_gradient = {amrex::Real(1e-3), 0, 0};
    e = steer::check_column_sponge(c.io, f, c.bin, false);
    EXPECT_TRUE(mentions(e, "needs forcing.geostrophic = 1"));
    EXPECT_TRUE(mentions(e, "set forcing.geostrophic = 1"));
    f.coriolis.latitude = 45;   // above the cutoff: the sponge still needs G
    EXPECT_TRUE(mentions(steer::check_column_sponge(c.io, f, c.bin, false), "needs forcing.geostrophic = 1"));

    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const double v : {-1.0, 30.5, nan}) {
        InitOptions o = c.io;
        o.column_low_latitude_cutoff = static_cast<amrex::Real>(v);
        EXPECT_TRUE(mentions(steer::check_init_options(o), "init.column_low_latitude_cutoff")) << v;
    }
    for (const double v : {0.0, -5.0, nan}) {
        InitOptions o = c.io;
        o.column_velocity_sponge_height = static_cast<amrex::Real>(v);
        EXPECT_TRUE(mentions(steer::check_init_options(o), "init.column_velocity_sponge_height")) << v;
        o = c.io;
        o.column_velocity_sponge_timescale = static_cast<amrex::Real>(v);
        EXPECT_TRUE(mentions(steer::check_init_options(o), "init.column_velocity_sponge_timescale")) << v;
    }
    InitOptions st = c.io;   // a steady stable column driven by the sponge: refused, the march suggested
    st.column_mol = 200;
    EXPECT_TRUE(mentions(steer::check_column_sponge(st, c.fopt, c.bin, false), "init.column_finish = hold_theta"));
    st.column_time = 3600;
    EXPECT_FALSE(mentions(steer::check_column_sponge(st, c.fopt, c.bin, false), "init.column_finish = hold_theta"));
    st.column_time = 0;
    st.column_mol = -100;    // unstable: converges
    EXPECT_FALSE(mentions(steer::check_column_sponge(st, c.fopt, c.bin, false), "init.column_finish = hold_theta"));
    InitOptions cut = c.io;   // the cutoff without Coriolis has no effect
    cut.given.emplace_back("column_low_latitude_cutoff");
    steer::ForcingOptions nocor;
    EXPECT_TRUE(mentions(steer::check_column_sponge(cut, nocor, c.bin, false), "init.column_low_latitude_cutoff has no effect"));
    InitOptions o = c.io;
    o.column_velocity_sponge_height = 0;
    o.given = {"first_guess", "column_velocity_sponge_timescale"};
    EXPECT_TRUE(mentions(steer::check_init_options(o), "init.column_velocity_sponge_timescale has no effect"));
    o = InitOptions{};
    o.first_guess = InitOptions::FirstGuess::profile;
    o.given = {"first_guess", "column_low_latitude_cutoff"};
    EXPECT_TRUE(mentions(steer::check_init_options(o), "init.column_low_latitude_cutoff has no effect"));
    EXPECT_TRUE(steer::check_init_options(c.io).empty());
}
