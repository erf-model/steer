// The PV panels' heat (PvHeat.H) on the PvTestHelpers.H mesh (16 x 8 x 20 cells of 1 m x 1 m x 0.1 m, periodic in x
// and y, one box or 4 x 4 cell boxes) with flat panels 2.8 m x 2.8 m at eta = 0.53 m:
//   - the balance temperature is the root of rho_cp (Lambda T - S) + 2 eps sigma A (T^4 - Ta^4) = absorbed A, against
//     the closed form without longwave and against bisection over a sweep of the inputs;
//   - the heat rate of a flat panel is the log law's on both faces, lambda = 2 A kappa^2 |u_t| / (V ln^2(d / z0)), and
//     at rest the floored speed's;
//   - fixed: R_theta gains lambda (theta - theta_p) in the panel cells and nothing elsewhere; the theta rows' a_P gains
//     lambda and the couplings and diffusive fluxes through blocked faces are closed;
//   - ambient: a state at a reference profile that changes with height exchanges nothing, and a perturbation of it
//     exchanges lambda times the perturbation;
//   - energy_balance: two tables in a sheared wind and a theta that varies along x, on one box and on 4 x 4 cell
//     boxes: each table's T satisfies its balance with Lambda, S, A and Ta summed here from the geometry, so the heat
//     into the air plus the longwave equals the absorbed light; without longwave the heat is the absorbed light
//     itself; a table across the periodic seam holds its whole area;
//   - the loads file gains the theta_panel and heat columns.
#include "ImplicitOperator.H"
#include "PvHeat.H"
#include "PvLoads.H"
#include "PvTestHelpers.H"

#include <AMReX_ParallelDescriptor.H>

#include <gtest/gtest.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <random>
#include <utility>
#include <sstream>
#include <string>
#include <vector>

using namespace steer::pvtest;

namespace {

constexpr double kRhoCp = 1.225 * 1004.5;
constexpr double kSigma = 5.670374419e-8;

double balance_f (const steer::PvTableSums& s, double absorbed, double eps, double t, double rho_cp = kRhoCp)
{
    const double ta = s.area_theta / s.area;
    return rho_cp * (s.lambda_v * t - s.lambda_v_theta) + 2 * eps * kSigma * s.area * (std::pow(t, 4) - std::pow(ta, 4)) - absorbed * s.area;
}

steer::PvOptions heat_options (const std::string& mode)
{
    steer::PvOptions opt;
    opt.type = steer::PvType::panels;
    opt.type_name = "panels";
    opt.z0 = 1e-3;
    opt.theta_mode_name = mode;
    opt.theta_panel = 315;
    opt.poa_irradiance = 800;
    opt.absorptance = 0.9;
    opt.efficiency = 0.2;
    opt.emissivity = 0.85;
    return opt;
}

steer::ReferenceProfile profile (double t0, double gamma)
{
    steer::ReferenceProfile r;
    r.z = {amrex::Real(0), amrex::Real(10)};
    r.theta = {static_cast<amrex::Real>(t0), static_cast<amrex::Real>(t0 + 10 * gamma)};
    return r;
}

} // namespace

TEST (PvHeat, BalanceTemperatureIsTheRootOfTheBalance)
{
    // Without longwave: T = (S + absorbed A / rho_cp) / Lambda, in one step.
    {
        const steer::PvTableSums s{0.4, 0.4 * 301.5, 7.84, 7.84 * 300.2};
        int it = 0;
        const double t = steer::pv_balance_temperature(s, 560, 0, kRhoCp, &it);
        EXPECT_NEAR(t, (s.lambda_v_theta + 560 * s.area / kRhoCp) / s.lambda_v, 1e-12 * t);
        EXPECT_LE(it, 2);
    }
    // A sweep: the root against bisection, from weak to strong exchange, dark to bright, with and without longwave,
    // with the air around the table (Ta) warmer and cooler than the lambda-weighted mean (S / Lambda).
    std::mt19937 gen(7);
    std::uniform_real_distribution<double> u01(0, 1);
    int worst = 0;
    for (int n = 0; n < 2000; ++n) {
        const double area = 0.01 + 20 * u01(gen);
        const double lam = area * std::pow(10, -4 + 3 * u01(gen));   // m^3/s: lambda V
        const double tl = 250 + 70 * u01(gen), ta = tl + 10 * (u01(gen) - 0.5);
        const steer::PvTableSums s{lam, lam * tl, area, area * ta};
        const double absorbed = 1400 * u01(gen), eps = n % 4 == 0 ? 0 : u01(gen);
        int it = 0;
        const double t = steer::pv_balance_temperature(s, absorbed, eps, kRhoCp, &it);
        ASSERT_TRUE(std::isfinite(t)) << n;
        worst = std::max(worst, it);
        double lo = 1, hi = 1e6;
        for (int b = 0; b < 200; ++b) {
            const double m = 0.5 * (lo + hi);
            (balance_f(s, absorbed, eps, m) > 0 ? hi : lo) = m;
        }
        EXPECT_NEAR(t, 0.5 * (lo + hi), 1e-11 * t) << n << " lam " << lam << " area " << area << " eps " << eps;
    }
    EXPECT_LE(worst, 8);   // 6 measured over the sweep
}

TEST (PvHeat, FlatPanelHeatRateIsTheLogLawOnBothFaces)
{
    const double U = 3, V = 1, ut = std::sqrt(U * U + V * V), vol = 0.1;
    for (const double z0 : {1e-4, 1e-2}) {
        for (const double scale : {1.0, 0.0}) {   // 0: at rest, the speed floored at 1e-3 m/s
            FCase fc({flat_table()}, 16, z0);
            fc.q.u.setVal(scale * U);
            fc.q.v.setVal(scale * V);
            fc.f.update(fc.q.u, fc.q.v, fc.q.w);
            const double l = std::log(std::max(0.05, 10 * z0) / z0);
            const double sp = std::max(scale * ut, 1e-3);
            const Gathered r = gather(fc.f.rate(), fc.c.geom);
            for (amrex::BoxIterator it(r.box); it.ok(); ++it) {
                const auto p = it();
                const double e = 2 * flat_area(p[0], p[1], p[2]) * kappa * kappa * sp / (vol * l * l);
                EXPECT_NEAR(r(p[0], p[1], p[2], steer::kPvHeatRate), e, rtol * std::max(e, 1e-3)) << p << " z0 " << z0;
            }
        }
    }
}

TEST (PvHeat, FixedPanelsExchangeWithTheirCellsAndCloseTheirFaces)
{
    for (const int mgs : {16, 4}) {
        FCase fc({steer::PvTable{8, 4, 90, 30, 2.8, 2.8, 0.4}}, mgs, 1e-3);   // tilted: blocked x- and z-faces
        fill(fc.q.u, [] (int, int, int k) { return 1 + 0.3 * k; });
        fill(fc.q.theta, [] (int i, int j, int k) { return 300 + 0.1 * i - 0.05 * j + 0.02 * k; });
        fc.f.update(fc.q.u, fc.q.v, fc.q.w);
        steer::PvHeat h;
        h.build(fc.f, heat_options("fixed"), fc.c.geom, fc.c.z, fc.c.mesh.detJ, profile(300, 0));
        amrex::MultiFab R(fc.c.ba, fc.c.dm, 1, 0);
        R.setVal(0);
        h.add_exchange(fc.q.theta, R);
        const Gathered rr = gather(R, fc.c.geom), lam = gather(fc.f.rate(), fc.c.geom), t = gather(fc.q.theta, fc.c.geom);
        int n = 0;
        for (amrex::BoxIterator it(rr.box); it.ok(); ++it) {
            const auto p = it();
            const double l = lam(p[0], p[1], p[2], steer::kPvHeatRate);
            n += l > 0 ? 1 : 0;
            EXPECT_NEAR(rr(p[0], p[1], p[2]), l * (t(p[0], p[1], p[2]) - 315), rtol * 1e2) << p;
        }
        EXPECT_EQ(static_cast<amrex::Long>(n), fc.f.panel_cells());
        // The implicit rows: a_P += lambda, each coupling times the open part of its face.
        amrex::MultiFab A(fc.c.ba, fc.c.dm, steer::n_implicit_coefs, 0);
        A.setVal(1);
        h.add_to_implicit(fc.open(), A);
        const Gathered a = gather(A, fc.c.geom);
        const Gathered o[3] = {gather(fc.c.mesh.open_fraction(0), fc.c.geom), gather(fc.c.mesh.open_fraction(1), fc.c.geom),
                               gather(fc.c.mesh.open_fraction(2), fc.c.geom)};
        int closed = 0;
        for (amrex::BoxIterator it(a.box); it.ok(); ++it) {
            const auto p = it();
            EXPECT_NEAR(a(p[0], p[1], p[2], steer::coef_P), 1 + lam(p[0], p[1], p[2], steer::kPvHeatRate), rtol * 1e2) << p;
            for (int d = 0; d < 3; ++d) {
                const amrex::IntVect e = amrex::IntVect::TheDimensionVector(d);
                const amrex::IntVect hi = p + e;
                const int ni[3] = {16, 8, 20};
                amrex::IntVect hw = hi;
                if (d < 2) { hw[d] = hi[d] % ni[d]; }   // periodic in x and y; the top z-face is the domain's
                const double olo = o[d](p[0], p[1], p[2]), ohi = o[d](hw[0], hw[1], hw[2]);
                EXPECT_EQ(a(p[0], p[1], p[2], steer::coef_XM + 2 * d), olo) << p << " d " << d;
                EXPECT_EQ(a(p[0], p[1], p[2], steer::coef_XM + 2 * d + 1), ohi) << p << " d " << d;
                closed += olo == 0 ? 1 : 0;
            }
        }
        EXPECT_GT(closed, 0);
        // The diffusive fluxes through blocked faces.
        amrex::Array<amrex::MultiFab, AMREX_SPACEDIM> G;
        for (int d = 0; d < 3; ++d) {
            G[static_cast<std::size_t>(d)].define(fc.c.mesh.open_fraction(d).boxArray(), fc.c.dm, 1, 0);
            G[static_cast<std::size_t>(d)].setVal(2);
        }
        h.close_fluxes(fc.open(), G);
        for (int d = 0; d < 3; ++d) {
            const Gathered g = gather(G[static_cast<std::size_t>(d)], fc.c.geom);
            for (amrex::BoxIterator it(g.box); it.ok(); ++it) {
                const auto p = it();
                EXPECT_EQ(g(p[0], p[1], p[2]), 2 * o[d](p[0], p[1], p[2])) << p << " d " << d;
            }
        }
    }
}

TEST (PvHeat, AmbientPanelsExchangeNothingAtTheProfile)
{
    FCase fc({steer::PvTable{8, 4, 90, 30, 2.8, 2.8, 0.4}}, 4, 1e-3);
    fc.q.u.setVal(2);
    fc.f.update(fc.q.u, fc.q.v, fc.q.w);
    const steer::ReferenceProfile ref = profile(300, 0.05);   // 0.05 K/m: theta_p differs from layer to layer
    steer::PvHeat h;
    h.build(fc.f, heat_options("ambient"), fc.c.geom, fc.c.z, fc.c.mesh.detJ, ref);
    amrex::MultiFab tref(fc.c.ba, fc.c.dm, 1, 1);
    steer::fill_theta_ref(ref, fc.c.z, tref);
    amrex::MultiFab::Copy(fc.q.theta, tref, 0, 0, 1, 0);
    amrex::MultiFab R(fc.c.ba, fc.c.dm, 1, 0);
    R.setVal(0);
    h.add_exchange(fc.q.theta, R);
    for (double x : gather(R, fc.c.geom).v) { EXPECT_EQ(x, 0); }
    // Each panel cell's theta_p is its own height's: one layer above (0.1 m), 0.005 K warmer.
    const Gathered tp = gather(h.panel_theta(), fc.c.geom), lam = gather(fc.f.rate(), fc.c.geom);
    const Gathered tr = gather(tref, fc.c.geom);
    for (amrex::BoxIterator it(tp.box); it.ok(); ++it) {
        const auto p = it();
        if (lam(p[0], p[1], p[2], steer::kPvHeatRate) > 0) { EXPECT_EQ(tp(p[0], p[1], p[2]), tr(p[0], p[1], p[2])) << p; }
    }
    // A perturbation of 0.5 K exchanges lambda times it.
    fc.q.theta.plus(0.5, 0, 1, 0);
    R.setVal(0);
    h.add_exchange(fc.q.theta, R);
    const Gathered rr = gather(R, fc.c.geom);
    for (amrex::BoxIterator it(rr.box); it.ok(); ++it) {
        const auto p = it();
        EXPECT_NEAR(rr(p[0], p[1], p[2]), 0.5 * lam(p[0], p[1], p[2], steer::kPvHeatRate), rtol * 1e2) << p;
    }
}

TEST (PvHeat, EachTableHoldsItsEnergyBalance)
{
    const double xs[2] = {4, 12};
    const double absorbed = (0.9 - 0.2) * 800, area = 2.8 * 2.8;
    std::vector<double> first;
    // (emissivity, air density): with and without longwave, and at a density other than the default.
    for (const auto& [eps, rho] : {std::pair{0.85, 1.225}, std::pair{0.0, 1.225}, std::pair{0.85, 1.0}}) {
        const double rho_cp = rho * 1004.5;
        for (const int mgs : {16, 4}) {
            FCase fc({flat_table(xs[0]), flat_table(xs[1])}, mgs, 1e-3);
            fill(fc.q.u, [] (int, int, int k) { return 1 + 0.3 * k; });
            fill(fc.q.v, [] (int i, int, int) { return 0.2 + 0.05 * i; });
            fill(fc.q.theta, [] (int i, int j, int k) { return 300 + 0.4 * i + 0.1 * j - 0.02 * k; });
            fc.f.update(fc.q.u, fc.q.v, fc.q.w);
            steer::PvOptions opt = heat_options("energy_balance");
            opt.emissivity = eps;
            opt.air_density = rho;
            steer::PvHeat h;
            h.build(fc.f, opt, fc.c.geom, fc.c.z, fc.c.mesh.detJ, profile(300, 0));
            h.update(fc.q.theta);
            const std::vector<double>& T = h.table_temperature();
            ASSERT_EQ(T.size(), 2u);
            // The sums from the geometry here: V = 0.1 m^3 per cell.
            const Gathered lam = gather(fc.f.rate(), fc.c.geom), t = gather(fc.q.theta, fc.c.geom), tp = gather(h.panel_theta(), fc.c.geom);
            const std::vector<steer::PvTableHeat> heat = h.table_heat(fc.q.theta);
            for (int m = 0; m < 2; ++m) {
                steer::PvTableSums s;
                for (amrex::BoxIterator it(lam.box); it.ok(); ++it) {
                    const auto p = it();
                    const double a = flat_area(p[0], p[1], p[2], xs[m]);
                    if (!(a > 0)) { continue; }
                    const double lv = lam(p[0], p[1], p[2], steer::kPvHeatRate) * 0.1, th = t(p[0], p[1], p[2]);
                    s.lambda_v += lv;
                    s.lambda_v_theta += lv * th;
                    s.area += a;
                    s.area_theta += a * th;
                    EXPECT_EQ(tp(p[0], p[1], p[2]), static_cast<double>(static_cast<amrex::Real>(T[static_cast<std::size_t>(m)]))) << p;
                }
                EXPECT_NEAR(s.area, area, 1e-12);
                const double tm = T[static_cast<std::size_t>(m)];
                const double scale = absorbed * area;
                EXPECT_NEAR(balance_f(s, absorbed, eps, tm, rho_cp), 0, (kDouble ? 1e-9 : 1e-3) * scale) << "table " << m << " eps " << eps;
                // The heat into the air, plus the longwave, is the absorbed light.
                const double ta = s.area_theta / s.area;
                const double lw = 2 * eps * kSigma * area * (std::pow(tm, 4) - std::pow(ta, 4));
                EXPECT_NEAR(heat[static_cast<std::size_t>(m)].heat + lw, scale, (kDouble ? 1e-9 : 1e-3) * scale) << m;
                EXPECT_NEAR(heat[static_cast<std::size_t>(m)].theta_panel, tm, (kDouble ? 1e-9 : 1e-6) * tm);   // theta_p is a Real field
            }
            EXPECT_NE(T[0], T[1]);   // the air differs along x
            if (mgs == 16) { first = T; } else { for (int m = 0; m < 2; ++m) { EXPECT_NEAR(T[static_cast<std::size_t>(m)], first[static_cast<std::size_t>(m)], (kDouble ? 1e-10 : 1e-6) * first[0]); } }
        }
    }
    // A table across the periodic seam (x = 0) holds its whole area, as one inside the domain.
    FCase fc({flat_table(0.0)}, 4, 1e-3);
    fc.q.u.setVal(2);
    fc.f.update(fc.q.u, fc.q.v, fc.q.w);
    steer::PvOptions opt = heat_options("energy_balance");
    opt.emissivity = 0;
    steer::PvHeat h;
    h.build(fc.f, opt, fc.c.geom, fc.c.z, fc.c.mesh.detJ, profile(300, 0));
    h.update(fc.q.theta);
    const std::vector<steer::PvTableHeat> heat = h.table_heat(fc.q.theta);
    EXPECT_NEAR(heat[0].heat, absorbed * area, (kDouble ? 1e-9 : 1e-3) * absorbed * area);
}

TEST (PvHeat, LoadsFileCarriesTheHeatColumns)
{
    const std::string file = "ut_pv_heat_loads.csv";
    steer::PvLoads loads(file);
    loads.open(true);
    std::vector<steer::PvTableLoad> l(2);
    l[0].F[0] = 1;
    l[1].F[2] = -2;
    std::vector<steer::PvPanel> panels(2);
    const std::vector<steer::PvTableHeat> heat{{320.5, 1000.25}, {310, -3}};
    loads.write(l, panels, {1.0, 0.0}, &heat);
    amrex::ParallelDescriptor::Barrier();
    std::ifstream is(file);
    std::string header, r1, r2;
    std::getline(is, header);
    std::getline(is, r1);
    std::getline(is, r2);
    EXPECT_EQ(header, "table,x,y,Fx,Fy,Fz,drag,lift,moment,theta_panel,heat");
    EXPECT_EQ(r1.substr(r1.size() - std::string(",320.5,1000.25").size()), ",320.5,1000.25");
    EXPECT_EQ(r2.substr(r2.size() - std::string(",310,-3").size()), ",310,-3");
    amrex::ParallelDescriptor::Barrier();
    if (amrex::ParallelDescriptor::IOProcessor()) { std::remove(file.c_str()); }
}
