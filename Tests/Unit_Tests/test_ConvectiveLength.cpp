// The mixing length of a convective layer of given depth (turb.convective, ConvectiveLength.H): the two closed
// forms against numbers worked out apart from the code and against the balance they are derived from; the level's
// fields against those forms on a map with columns of every kind (heated, cooled, no flux, depth above and below
// the domain's top) on several boxes; the closure with the fields against the closure with the same cap as a
// uniform option, and its production of k; and the inputs.
#include "Closure.H"
#include "Closure_K.H"
#include "ConvectiveLength.H"
#include "GroundHeatFlux.H"
#include "TransportTestHelpers.H"
#include "WallDistance.H"

#include <AMReX_ParallelDescriptor.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;
namespace cv = steer::convective;
using steer::ClosureOptions;
using steer::ConvectiveMode;
using steer::Loc;
using steer::PoissonFace;
using steer::ptest::PCase;
using steer::trtest::tol;

constexpr double kKappa = 0.4, kCmu0 = 0.5562, kC = 0.88, kL0 = 100.0, kGth = 9.81 / 300.0;

// zi_balance written out again, in double: K, L, the length wanted, the cap that gives it, the production.
struct Ref
{
    double K, L, target, cap, production;
};
Ref reference (double z, double zi, double q, double l0 = kL0, double c1 = 7 * 0.1 * kKappa)
{
    const double zeta = z / zi, w3 = kGth * q * zi, ws = std::cbrt(c1 * w3);
    Ref r{};
    r.K = kKappa * ws * z * (1 - zeta) * (1 - zeta);
    const double shape = 1 - 1.2 * zeta;
    r.L = std::pow(kCmu0 / kC * r.K / std::cbrt(w3 / zi * std::max(shape, 0.1)), 0.75);
    const double kz = kKappa * z;
    r.target = std::max(l0 * kz / (l0 + kz), std::min(kz, r.L));
    r.cap = r.target < kz * (1 - 1e-6) ? r.target * kz / (kz - r.target) : 1e30;
    r.production = w3 / zi * std::max(shape, 0.0);
    return r;
}

cv::Balance code (double z, double zi, double q, double l0 = kL0, double c1 = 0)
{
    return cv::balance(static_cast<amrex::Real>(z), static_cast<amrex::Real>(zi), static_cast<amrex::Real>(q),
                       static_cast<amrex::Real>(kGth), static_cast<amrex::Real>(kKappa), static_cast<amrex::Real>(kCmu0 / kC),
                       static_cast<amrex::Real>(l0),
                       cv::velocity_scale_c1(static_cast<amrex::Real>(c1), static_cast<amrex::Real>(kKappa)));
}

// A flat mesh, 8 x 8 x 16 cells over 400 m x 400 m x 200 m, 0.5 m first layer, boxes of mgs cells.
PCase flat_case (int mgs)
{
    PCase c;
    c.in.mesh.n_cell = amrex::IntVect(8, 8, 16);
    c.in.mesh.prob_hi = {amrex::Real(400), amrex::Real(400), amrex::Real(200)};
    c.in.mesh.is_periodic = {0, 0, 0};
    c.in.mesh.max_grid_size = {mgs, mgs};
    c.in.mesh.dz0 = amrex::Real(0.5);
    c.in.mesh.stretch_ratio = amrex::Real(1.1);
    c.in.mesh.stretch_ratio_given = true;
    c.in.terrain.smoothing = 0;
    c.make([] (double, double) { return 0.0; });
    return c;
}

amrex::FArrayBox host_copy (const amrex::MultiFab& mf, const amrex::MFIter& mfi)
{
    amrex::FArrayBox f(mf[mfi].box(), mf.nComp(), amrex::The_Pinned_Arena());
    f.copy<amrex::RunOn::Device>(mf[mfi], mf[mfi].box());
    amrex::Gpu::streamSynchronize();
    return f;
}

std::string write_points (const std::string& name, const std::function<double(int, int)>& value)
{
    // In the working directory (each CTest has its own): two tests on the same rank count may run at once.
    const fs::path dir = fs::path("ut_cv_" + std::to_string(amrex::ParallelDescriptor::NProcs()));
    const std::string file = (dir / name).string();
    amrex::ParallelDescriptor::Barrier();   // no rank is still reading the file's last content
    if (amrex::ParallelDescriptor::IOProcessor()) {
        fs::create_directories(dir);
        std::ofstream os(file);
        os.precision(17);
        for (int j = 0; j < 8; ++j) {
            for (int i = 0; i < 8; ++i) { os << 25 + 50 * i << " " << 25 + 50 * j << " " << value(i, j) << "\n"; }
        }
    }
    amrex::ParallelDescriptor::Barrier();
    return file;
}

// The map's values at the cell centres (one neighbour: each column takes its own point).
// The mesh is 18 m deep: the depths run from 3 m to 24 m, so there are cells below, at and above zi.
double zi_of (int i, int j) { return (i == 7 && j == 7) ? 0.0 : 3.0 + 2.0 * i + 1.0 * j; }
constexpr double kL0Map = 2.0;   // turb.max_geom_lscale of the map test, small enough for these depths to matter
double q_of (int i, int) { return 0.02 * (i - 2); }   // cooled for i < 2, none at i = 2, heated beyond

bool mentions (const std::vector<std::string>& err, const std::string& what)
{
    for (const auto& e : err) { if (e.find(what) != std::string::npos) { return true; } }
    return false;
}

struct Worst
{
    double cap{0}, production{0};
    amrex::Long untouched_wrong{0}, changed{0};
};

// The level's fields against the closed forms, every cell of every rank (the lateral ghosts of the cap inside
// the domain are other boxes' cells and are compared through fields filled with one box).
Worst compare (const PCase& c, const steer::ConvectiveLength& cl, const amrex::MultiFab& dist, bool balance, double fraction,
               const std::function<double(int, int)>& q)
{
    Worst w;
    for (amrex::MFIter mfi(cl.cap(), false); mfi.isValid(); ++mfi) {
        const auto cap = host_copy(cl.cap(), mfi), d = host_copy(dist, mfi);
        amrex::FArrayBox pr;
        if (balance) { pr = host_copy(*cl.production(), mfi); }
        amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
            const amrex::IntVect iv(i, j, k);
            const double z = d(iv), zi = zi_of(i, j), qq = q(i, j);
            double want_cap = kL0Map, want_p = 0;
            if (qq > 0 && zi > 0) {
                if (!balance) { want_cap = std::max(kL0Map, fraction * zi); }
                else if (z < zi) { const Ref r = reference(z, zi, qq, kL0Map); want_cap = r.cap; want_p = r.production; }
            }
            const bool same = (want_cap == kL0Map && want_p == 0);
            if (same) {
                if (cap(iv) != amrex::Real(kL0Map) || (balance && pr(iv) != 0)) { ++w.untouched_wrong; }
            } else {
                ++w.changed;
                w.cap = std::max(w.cap, std::abs(cap(iv) - want_cap) / want_cap);
                if (balance) { w.production = std::max(w.production, std::abs(pr(iv) - want_p)); }
            }
        });
    }
    amrex::ignore_unused(c);
    amrex::ParallelDescriptor::ReduceRealMax(w.cap);
    amrex::ParallelDescriptor::ReduceRealMax(w.production);
    amrex::ParallelDescriptor::ReduceLongSum(w.untouched_wrong);
    amrex::ParallelDescriptor::ReduceLongSum(w.changed);
    return w;
}

} // namespace

// Numbers from a separate script (zi 1500 m, q 0.2 K m/s and zi 400 m, q 0.05 K m/s; g/theta_0 = 9.81/300, kappa
// 0.4, epsilon 0.1, Cmu0 0.5562, c 0.88, l0 100 m). Near the ground L > kappa z: no cap. In the bulk the cap is well above l0.
// Near zi K tends to 0 and the length is the one without the option: the cap is l0 again, and the production is 0
// above zi/1.2.
TEST(ConvectiveLength, BalancePublishedProfileNumbers)
{
    struct Pin { double z, zi, q, K, L, cap, production; };
    const Pin pins[] = {{20, 1500, 0.2, 10.9070318, 15.0209692, 1e30, 0.00643536},
                        {300, 1500, 0.2, 107.556559, 89.1643143, 346.991398, 0.0049704},
                        {700, 1500, 0.2, 111.540135, 105.045391, 168.116232, 0.0028776},
                        {1300, 1500, 0.2, 12.9466228, 30.2540952, 100.0, 0},
                        {1450, 1500, 0.2, 0.902528996, 4.10452278, 100.0, 0},
                        {100, 400, 0.05, 12.7769671, 26.0452253, 100.0, 0.0011445},
                        {350, 400, 0.05, 1.24220514, 7.37609983, 100.0, 0}};
    for (const auto& p : pins) {
        const Ref r = reference(p.z, p.zi, p.q);
        EXPECT_NEAR(r.K, p.K, 1e-7 * p.K) << p.z;
        EXPECT_NEAR(r.L, p.L, 1e-7 * p.L) << p.z;
        const cv::Balance b = code(p.z, p.zi, p.q);
        EXPECT_NEAR(b.cap, p.cap, tol(1e-7, 2e-4) * p.cap) << p.z;
        EXPECT_NEAR(b.production, p.production, tol(1e-9, 1e-7)) << p.z;
    }
    // K's shape: kappa w_s z near the ground, its maximum at zi/3, zero at zi.
    const Ref low = reference(1.0, 1500, 0.2), third = reference(500, 1500, 0.2);
    const double ws = std::cbrt(0.28 * kGth * 0.2 * 1500);   // 0.65 w_* (Troen and Mahrt 1986, Eq. 8)
    EXPECT_NEAR(ws / std::cbrt(kGth * 0.2 * 1500), 0.65, 5e-3);
    EXPECT_NEAR(low.K, kKappa * ws * 1.0, 2e-3 * low.K);
    EXPECT_GT(third.K, reference(450, 1500, 0.2).K);
    EXPECT_GT(third.K, reference(550, 1500, 0.2).K);
    // w_*: 2.14 m/s for these numbers (the Deardorff scale of a 1500 m layer with 0.2 K m/s).
    EXPECT_NEAR(std::cbrt(kGth * 0.2 * 1500), 2.1406, 1e-3);
}

// What the cap is for: with it the closure's harmonic length is min(kappa z, L), and with that length and k in
// balance with B (B = eps = Cmu0^3 k^(3/2)/L) the closure's c sqrt(k) L is K.
TEST(ConvectiveLength, BalanceCapGivesTheLengthAndTheViscosity)
{
    for (const double zi : {300.0, 1500.0, 3000.0}) {
        for (const double q : {0.02, 0.2, 0.6}) {
            for (const double zeta : {0.02, 0.1, 0.3, 0.5, 0.7, 0.74}) {
                const double z = zeta * zi, kz = kKappa * z;
                const Ref r = reference(z, zi, q, 1e-3);   // a small l0: the length is min(kappa z, L) alone
                const cv::Balance b = code(z, zi, q, 1e-3);
                const double l = b.cap < 1e29 ? steer::closure::geom_length(static_cast<amrex::Real>(kz), b.cap) : kz;
                EXPECT_NEAR(l, std::min(kz, r.L), tol(1e-9, 2e-4) * kz) << zi << " " << q << " " << zeta;
                if (r.L < kz) {
                    const double B = kGth * q * (1 - 1.2 * zeta);   // above the floor for these heights
                    const double k = std::pow(B * l / (kCmu0 * kCmu0 * kCmu0), 2.0 / 3.0);
                    EXPECT_NEAR(kC * std::sqrt(k) * l, r.K, tol(1e-9, 1e-3) * r.K) << zi << " " << q << " " << zeta;
                }
            }
        }
    }
    // Never below the capped length without the option, whatever L.
    for (const double z : {5.0, 50.0, 500.0, 1400.0, 1499.0}) {
        const cv::Balance b = code(z, 1500, 0.2);
        EXPECT_GE(b.cap, kL0 * (1 - tol(1e-12, 1e-5))) << z;
    }
    // turb.convective_c1: 0 is 7 epsilon kappa; a value is taken as given, and K scales with its cube root
    // (0.6, Holtslag and Boville 1993: K is 1.289 times that of 0.28).
    EXPECT_EQ(cv::velocity_scale_c1(0, amrex::Real(0.41)), 7 * amrex::Real(0.1) * amrex::Real(0.41));
    EXPECT_EQ(cv::velocity_scale_c1(amrex::Real(0.6), amrex::Real(0.41)), amrex::Real(0.6));
    EXPECT_NEAR(reference(300, 1500, 0.2, kL0, 0.6).K / reference(300, 1500, 0.2).K, 1.2892, 1e-4);
    for (const double z : {30.0, 300.0, 700.0}) {
        const Ref r = reference(z, 1500, 0.2, kL0, 0.6);
        const cv::Balance b = code(z, 1500, 0.2, kL0, 0.6);
        EXPECT_NEAR(b.cap, r.cap, tol(1e-9, 2e-4) * r.cap) << z;
        EXPECT_GE(b.cap, code(z, 1500, 0.2).cap) << z;   // a larger K: a longer length
    }
    EXPECT_GT(code(700, 1500, 0.2, kL0, 0.6).cap, 1.2 * code(700, 1500, 0.2).cap);
    EXPECT_EQ(cv::fraction_cap(100, amrex::Real(0.18), 1500), amrex::Real(0.18) * 1500);
    EXPECT_EQ(cv::fraction_cap(100, amrex::Real(0.18), 400), amrex::Real(100));   // 72 m < l0: l0 stays
}

// The level's fields on a map: heated columns take the closed forms, cooled columns, columns without flux and
// the column without a depth keep l0 and gain no production, as do the cells at and above zi with zi_balance.
// The boxes change nothing.
TEST(ConvectiveLength, FieldsMatchClosedFormsOnAMap)
{
    const std::string zi_file = write_points("zi.xyz", zi_of);
    const std::string q_file = write_points("q.xyz", q_of);
    for (const int mgs : {8, 4}) {
        const PCase c = flat_case(mgs);
        amrex::MultiFab dist;
        steer::height_above_ground(c.z, dist);
        amrex::MultiFab qmap;
        steer::read_heat_flux_map(q_file, "bc.surface_heat_flux_file", 1, 2.0, c.geom, c.ba, c.dm, qmap);
        for (const bool balance : {false, true}) {
            for (const bool with_map : {true, false}) {
                ClosureOptions o;
                o.convective = balance ? ConvectiveMode::zi_balance : ConvectiveMode::zi_fraction;
                o.convective_zi_file = zi_file;
                o.convective_fraction = amrex::Real(0.5);
                o.max_geom_lscale = static_cast<amrex::Real>(kL0Map);
                o.kappa = static_cast<amrex::Real>(kKappa);   // not the default 0.41: the option's kappa is the closure's
                cv::LevelInputs in;
                in.g_theta = static_cast<amrex::Real>(kGth);
                in.heat_flux = amrex::Real(0.07);
                in.heat_flux_map = with_map ? &qmap : nullptr;
                in.idw_neighbors = 1;
                steer::ConvectiveLength cl;
                cl.define(o, in, c.geom, c.ba, c.dm, dist);
                ASSERT_TRUE(cl.active());
                EXPECT_EQ(cl.production() != nullptr, balance);
                const auto w = compare(c, cl, dist, balance, 0.5, with_map ? std::function<double(int, int)>(q_of)
                                                                           : [] (int, int) { return 0.07; });
                EXPECT_LT(w.cap, tol(1e-12, 2e-4)) << mgs << balance << with_map;
                EXPECT_LT(w.production, tol(1e-15, 1e-8)) << mgs << balance << with_map;
                EXPECT_EQ(w.untouched_wrong, 0) << mgs << balance << with_map;
                EXPECT_GT(w.changed, 100) << mgs << balance << with_map;   // the comparison is not empty
                // The lateral ghosts of the cap inside the domain hold the neighbour's values.
                if (mgs == 4) {
                    amrex::MultiFab ref(c.ba, c.dm, 1, 1);
                    amrex::MultiFab::Copy(ref, cl.cap(), 0, 0, 1, 0);
                    ref.FillBoundary(c.geom.periodicity());
                    amrex::Long differ = 0;
                    for (amrex::MFIter mfi(ref, false); mfi.isValid(); ++mfi) {
                        const auto a = host_copy(ref, mfi), b = host_copy(cl.cap(), mfi);
                        amrex::Box g = mfi.validbox();
                        g.grow(0, 1);
                        g.grow(1, 1);
                        amrex::LoopOnCpu(g & c.geom.Domain(), [&] (int i, int j, int k) {
                            if (a(amrex::IntVect(i, j, k)) != b(amrex::IntVect(i, j, k))) { ++differ; }
                        });
                    }
                    amrex::ParallelDescriptor::ReduceLongSum(differ);
                    EXPECT_EQ(differ, 0) << balance << with_map;
                }
            }
        }
    }
    ClosureOptions none;
    steer::ConvectiveLength off;
    const PCase c = flat_case(8);
    amrex::MultiFab dist;
    steer::height_above_ground(c.z, dist);
    off.define(none, cv::LevelInputs{}, c.geom, c.ba, c.dm, dist);
    EXPECT_FALSE(off.active());
}

namespace {

// u = a z, theta = 300 (neutral), k uniform.
void fill (steer::State& q, const PCase& c, double a, double k)
{
    q.define(c.ba, c.dm);
    amrex::MultiFab::Copy(q.z_phys_nd, c.z, 0, 0, 1, c.z.nGrow());
    steer::trtest::fill_loc(q.u, Loc::xface, c, [&] (double, double, double z) { return a * z; });
    q.v.setVal(0.0);
    q.w.setVal(0.0);
    q.p.setVal(0.0);
    q.theta.setVal(300.0);
    q.tke.setVal(static_cast<amrex::Real>(k));
}

amrex::Long count_differ (const amrex::MultiFab& a, const amrex::MultiFab& b, double shift = 0)
{
    amrex::Long n = 0;
    for (amrex::MFIter mfi(a, false); mfi.isValid(); ++mfi) {
        const auto x = host_copy(a, mfi), y = host_copy(b, mfi);
        amrex::LoopOnCpu(mfi.validbox(), [&] (int i, int j, int k) {
            const amrex::IntVect iv(i, j, k);
            if (x(iv) != y(iv) + static_cast<amrex::Real>(shift)) { ++n; }
        });
    }
    amrex::ParallelDescriptor::ReduceLongSum(n);
    return n;
}

} // namespace

// turb.convective_c1 reaches the level's fields: 0 gives the fields of 7 epsilon kappa given as a number, bit for bit;
// 0.6 changes the cap in the heated columns and leaves the production (which has no c_1) as it is.
TEST(ConvectiveLength, TheLevelTakesTheVelocityScaleConstant)
{
    const std::string zi_file = write_points("zi.xyz", zi_of);
    const PCase c = flat_case(4);
    amrex::MultiFab dist;
    steer::height_above_ground(c.z, dist);
    steer::ConvectiveLength cl[3];
    const amrex::Real given[3] = {amrex::Real(0), cv::velocity_scale_c1(amrex::Real(0), amrex::Real(kKappa)), amrex::Real(0.6)};
    for (int n = 0; n < 3; ++n) {
        ClosureOptions o;
        o.convective = ConvectiveMode::zi_balance;
        o.convective_zi_file = zi_file;
        o.max_geom_lscale = static_cast<amrex::Real>(kL0Map);
        o.kappa = static_cast<amrex::Real>(kKappa);
        o.convective_c1 = given[n];
        cv::LevelInputs in;
        in.g_theta = static_cast<amrex::Real>(kGth);
        in.heat_flux = amrex::Real(0.07);
        in.idw_neighbors = 1;
        cl[n].define(o, in, c.geom, c.ba, c.dm, dist);
    }
    EXPECT_EQ(count_differ(cl[0].cap(), cl[1].cap()), 0);
    EXPECT_GT(count_differ(cl[0].cap(), cl[2].cap()), 100);
    EXPECT_EQ(count_differ(*cl[0].production(), *cl[2].production()), 0);
}

// The closure with a cap field equals, bit for bit, the closure with that cap as turb.max_geom_lscale; with the
// field at turb.max_geom_lscale it equals the closure without the option; the production field is added to the
// buoyant production of k and to nothing else.
TEST(ConvectiveLength, ClosureTakesTheCapAndTheProduction)
{
    const PCase c = flat_case(4);
    steer::State q;
    fill(q, c, 0.05, 0.8);
    amrex::MultiFab dist;
    steer::height_above_ground(q.z_phys_nd, dist);
    const steer::BuoyancyOptions buoy{};
    const auto run = [&] (amrex::Real lscale, const amrex::MultiFab* cap, const amrex::MultiFab* prod) {
        ClosureOptions o;
        o.max_geom_lscale = lscale;
        steer::Closure closure(o);
        closure.set_convective(cap, prod);
        steer::ClosureFields f;
        closure.evaluate(q, dist, amrex::Real(0.1), buoy, c.mesh, c.geom, f);
        return f;
    };
    amrex::MultiFab cap(c.ba, c.dm, 1, 1), prod(c.ba, c.dm, 1, 0);
    cap.setVal(amrex::Real(350));
    prod.setVal(amrex::Real(0.003));
    const auto plain = run(100, nullptr, nullptr), wide = run(350, nullptr, nullptr);
    const auto with_cap = run(100, &cap, nullptr), with_both = run(100, &cap, &prod);
    EXPECT_GT(count_differ(plain.length, wide.length), 0);   // the cap matters in this state
    EXPECT_EQ(count_differ(with_cap.length, wide.length), 0);
    EXPECT_EQ(count_differ(with_cap.nut, wide.nut), 0);
    EXPECT_EQ(count_differ(with_cap.Ps, wide.Ps), 0);
    EXPECT_EQ(count_differ(with_cap.eps, wide.eps), 0);
    EXPECT_EQ(count_differ(with_cap.Pb, wide.Pb), 0);
    cap.setVal(amrex::Real(100));
    const auto same = run(100, &cap, nullptr);
    EXPECT_EQ(count_differ(same.length, plain.length), 0);
    EXPECT_EQ(count_differ(same.nut, plain.nut), 0);
    // Neutral: the closure's own Pb is 0, so Pb is the added production.
    EXPECT_EQ(count_differ(with_both.Pb, with_cap.Pb, 0.003), 0);
    EXPECT_EQ(count_differ(with_both.nut, with_cap.nut), 0);
    EXPECT_EQ(count_differ(with_both.eps, with_cap.eps), 0);
    EXPECT_EQ(count_differ(with_both.Ps, with_cap.Ps), 0);
}

TEST(ConvectiveLength, InputsAreChecked)
{
    const auto opt = [] (ConvectiveMode m, const std::string& name, const std::string& file) {
        ClosureOptions o;
        o.convective = m;
        o.convective_name = name;
        o.convective_zi_file = file;
        return o;
    };
    // The defaults, and each mode with its map, pass.
    EXPECT_TRUE(steer::check_closure_options(ClosureOptions{}).empty());
    EXPECT_TRUE(steer::check_closure_options(opt(ConvectiveMode::zi_balance, "", "zi.xyq")).empty());
    EXPECT_TRUE(steer::check_closure_options(opt(ConvectiveMode::zi_fraction, "zi_fraction", "zi.xyq")).empty());
    // A mode without the map; the map with none.
    EXPECT_TRUE(mentions(steer::check_closure_options(opt(ConvectiveMode::zi_balance, "zi_balance", "")),
                         "turb.convective = zi_balance needs turb.convective_zi_file"));
    EXPECT_TRUE(mentions(steer::check_closure_options(opt(ConvectiveMode::zi_fraction, "zi_fraction", "")),
                         "turb.convective = zi_fraction needs turb.convective_zi_file"));
    EXPECT_TRUE(mentions(steer::check_closure_options(opt(ConvectiveMode::none, "none", "zi.xyq")),
                         "turb.convective_zi_file has no effect with turb.convective = none"));
    // Each mode's own number is refused with the other mode and without one.
    for (const auto m : {ConvectiveMode::none, ConvectiveMode::zi_balance}) {
        ClosureOptions o = opt(m, "", m == ConvectiveMode::none ? "" : "zi.xyq");
        o.given = {"convective_fraction"};
        EXPECT_TRUE(mentions(steer::check_closure_options(o), "turb.convective_fraction has no effect"));
    }
    for (const auto m : {ConvectiveMode::none, ConvectiveMode::zi_fraction}) {
        ClosureOptions o = opt(m, "", m == ConvectiveMode::none ? "" : "zi.xyq");
        o.given = {"convective_cmu"};
        EXPECT_TRUE(mentions(steer::check_closure_options(o), "turb.convective_cmu has no effect"));
    }
    // Ranges.
    for (const double v : {0.0, -0.1, 1.0001, std::nan(""), std::numeric_limits<double>::infinity()}) {
        ClosureOptions o = opt(ConvectiveMode::zi_fraction, "zi_fraction", "zi.xyq");
        o.convective_fraction = static_cast<amrex::Real>(v);
        EXPECT_TRUE(mentions(steer::check_closure_options(o), "turb.convective_fraction = ")) << v;
    }
    for (const double v : {1e-3, 0.18, 1.0}) {
        ClosureOptions o = opt(ConvectiveMode::zi_fraction, "zi_fraction", "zi.xyq");
        o.convective_fraction = static_cast<amrex::Real>(v);
        o.given = {"convective_fraction"};
        EXPECT_TRUE(steer::check_closure_options(o).empty()) << v;
    }
    for (const double v : {0.0, 0.55, 2.0001, std::nan("")}) {   // below Cmu0 = 0.5562, above 2
        ClosureOptions o = opt(ConvectiveMode::zi_balance, "zi_balance", "zi.xyq");
        o.convective_cmu = static_cast<amrex::Real>(v);
        EXPECT_TRUE(mentions(steer::check_closure_options(o), "turb.convective_cmu = ")) << v;
    }
    for (const double v : {0.049, -0.6, 1.001, std::nan("")}) {
        ClosureOptions o = opt(ConvectiveMode::zi_balance, "zi_balance", "zi.xyq");
        o.convective_c1 = static_cast<amrex::Real>(v);
        EXPECT_TRUE(mentions(steer::check_closure_options(o), "turb.convective_c1 = ")) << v;
    }
    for (const double v : {0.0, 0.05, 0.6, 1.0}) {
        ClosureOptions o = opt(ConvectiveMode::zi_balance, "zi_balance", "zi.xyq");
        o.convective_c1 = static_cast<amrex::Real>(v);
        o.given = {"convective_c1"};
        EXPECT_TRUE(steer::check_closure_options(o).empty()) << v;
    }
    {
        ClosureOptions o = opt(ConvectiveMode::zi_fraction, "zi_fraction", "zi.xyq");
        o.given = {"convective_c1"};
        EXPECT_TRUE(mentions(steer::check_closure_options(o), "turb.convective_c1 has no effect"));
    }
    for (const double v : {0.5562, 0.88, 2.0}) {
        ClosureOptions o = opt(ConvectiveMode::zi_balance, "zi_balance", "zi.xyq");
        o.convective_cmu = static_cast<amrex::Real>(v);
        o.given = {"convective_cmu"};
        EXPECT_TRUE(steer::check_closure_options(o).empty()) << v;
    }
    // A deck without the option is not held to c >= turb.Cmu0: turb.Cmu0 = 0.9 (above the default c, 0.88) passes
    // with no convective key, and is refused, naming the key, with zi_balance.
    {
        ClosureOptions o;
        o.Cmu0 = amrex::Real(0.9);
        EXPECT_FALSE(mentions(steer::check_closure_options(o), "turb.convective"));
        ClosureOptions b = opt(ConvectiveMode::zi_balance, "zi_balance", "zi.xyq");
        b.Cmu0 = amrex::Real(0.9);
        EXPECT_TRUE(mentions(steer::check_closure_options(b), "turb.convective_cmu = "));
    }
}

// A flux so small that w_*^3 is 0 leaves the cell as it is (no 0/0 in K / B^(1/3)): the cap is l0, no production.
TEST(ConvectiveLength, AVanishingFluxChangesNothing)
{
    for (const double q : {0.0, static_cast<double>(std::numeric_limits<amrex::Real>::denorm_min())}) {
        const amrex::Real g = std::numeric_limits<amrex::Real>::min();   // g/theta_0 q zi underflows to 0
        const cv::Balance b = cv::balance(amrex::Real(300), amrex::Real(1500), static_cast<amrex::Real>(q), g, amrex::Real(kKappa),
                                          amrex::Real(kCmu0 / kC), amrex::Real(kL0), amrex::Real(0.28));
        EXPECT_EQ(static_cast<double>(b.cap), kL0) << q;
        EXPECT_EQ(static_cast<double>(b.production), 0.0) << q;
    }
}

// What the option needs from the rest of the deck: a ground with a heat flux, a held theta and gravity, each named
// with the mode; nothing without the option.
TEST(ConvectiveLength, SetupIsChecked)
{
    cv::SetupFacts ok;
    ok.mode = ConvectiveMode::zi_balance;
    ok.heat_flux_surface = true;
    ok.theta_frozen = true;
    ok.gravity = amrex::Real(9.81);
    EXPECT_TRUE(cv::check_setup(ok).empty());
    cv::SetupFacts off;   // none: every need unmet, nothing reported
    EXPECT_TRUE(cv::check_setup(off).empty());
    struct Case
    {
        const char* message;
        void (*set)(cv::SetupFacts&);
    };
    const Case cases[] = {
        {"needs bc.zlo = surface_layer with bc.surface_stability = heat_flux", [] (cv::SetupFacts& f) { f.heat_flux_surface = false; }},
        {"needs simplec.theta = frozen", [] (cv::SetupFacts& f) { f.theta_frozen = false; }},
        {"needs forcing.gravity > 0", [] (cv::SetupFacts& f) { f.gravity = 0; }},
    };
    for (const auto mode : {ConvectiveMode::zi_balance, ConvectiveMode::zi_fraction}) {
        const std::string name = mode == ConvectiveMode::zi_balance ? "zi_balance" : "zi_fraction";
        for (const auto& cs : cases) {
            cv::SetupFacts f = ok;
            f.mode = mode;
            cs.set(f);
            const auto err = cv::check_setup(f);
            EXPECT_EQ(err.size(), 1U) << cs.message;
            EXPECT_TRUE(mentions(err, "turb.convective = " + name + " " + cs.message)) << cs.message;
        }
    }
}
