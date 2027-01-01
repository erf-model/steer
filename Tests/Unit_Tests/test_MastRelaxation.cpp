// The relaxation towards measured profiles near their stations (mast.*, MastRelaxation.H):
//   rate and target at pinned points of a flat mesh, by hand;
//   rate and target at every u and v point of a mesh over a hill, on uneven boxes, against the closed form with the
//     height above the point's own ground;
//   the source c (q - t) in the u and v rows alone and c on their diagonals alone; the inflow face's rows keep the
//     inflow's value;
//   periodic sides: the nearest image of a station, and the same bits in the two copies of a seam's face;
//   a station that reaches no point, the log's note on the lowest height, the keys as read from the deck;
//   the files' format and each refused input, naming the key.
#include "MastRelaxation.H"
#include "NestFacesTestHelpers.H"

#include <fstream>
#include <iostream>
#include <sstream>

namespace {

using steer::mast::Station;

steer::MastRelaxationOptions options (double tau, double rh, double rz, const std::vector<Station>& st = {})
{
    steer::MastRelaxationOptions o;
    o.files = {"a"};
    o.time_scale = static_cast<amrex::Real>(tau);
    o.horizontal_radius = static_cast<amrex::Real>(rh);
    o.vertical_radius = static_cast<amrex::Real>(rz);
    o.stations = st;
    return o;
}

// Two stations with different heights and winds, off the mesh's points; the second has one height.
std::vector<Station> two_stations ()
{
    return {{"a", -310, 1170, {20, 90, 260}, {3, 5, 11}, {-2, 1, 4}}, {"b", 240, 1420, {150}, {-6}, {9}}};
}

// The rate and the target of component d at (x, y) and the height h, written per station from the profile's
// segments (not as the code: every segment's part is summed). lx, ly: the periods, 0 for none.
void closed_form (const std::vector<Station>& st, double tau, double rh, double rz, int d, double x, double y, double h,
                  double& rate, double& target, double lx = 0, double ly = 0)
{
    double sw = 0, swt = 0;
    for (const auto& s : st) {
        const std::vector<double>& val = (d == 0) ? s.u : s.v;
        double t = val.front(), out = 0;
        if (h < s.z.front()) { out = s.z.front() - h; }
        if (h > s.z.back()) { out = h - s.z.back(); }
        for (std::size_t n = 0; n + 1 < s.z.size(); ++n) {
            t += (val[n + 1] - val[n]) * std::clamp((h - s.z[n]) / (s.z[n + 1] - s.z[n]), 0.0, 1.0);
        }
        double dist2 = kBig;
        for (const int m : {-1, 0, 1}) {
            for (const int n : {-1, 0, 1}) { dist2 = std::min(dist2, std::pow(x - s.x + m * lx, 2) + std::pow(y - s.y + n * ly, 2)); }
        }
        const double r2 = dist2 / (rh * rh) + out * out / (rz * rz);
        if (r2 > 36.0) { continue; }
        sw += std::exp(-r2 / 4);
        swt += std::exp(-r2 / 4) * t;
    }
    rate = std::min(1.0, sw) / tau;
    target = swt / (sw > 0 ? sw : 1.0);   // no 0 / 0 for a compiler that evaluates both sides
}

double value_at (const amrex::MultiFab& mf, int comp, const amrex::IntVect& iv)
{
    double v = -kBig;
    on_host(mf, comp, valid, [&] (int i, int j, int k, double x) { if (amrex::IntVect(i, j, k) == iv) { v = x; } });
    amrex::ParallelAllReduce::Max(v, amrex::ParallelDescriptor::Communicator());
    return v;
}

// Flat ground, 100 m cells from (-1000, 500), first layer 40 m: the u point (5, 6, 0) is at x = -500, y = 1150,
// 20 m above the ground; the v point (4, 7, 0) at x = -550, y = 1200.
TEST (MastRelaxation, PinnedPoints)
{
    NestRun r;
    r.in = parent_inputs(false);
    r.make();
    const double tol = kDouble ? 1.0e-13 : 1.0e-6;
    auto fill = [&] (const std::vector<Station>& st, double tau, double rh, double rz) {
        steer::MastRelaxation m;
        m.define(options(tau, rh, rz, st), r.geom, r.q.z_phys_nd, r.ba, r.dm);
        return m;
    };
    const amrex::IntVect pu(5, 6, 0), pv(4, 7, 0);
    // At the station and between two of its heights: the full rate, halfway between the two winds.
    auto m = fill({{"a", -500, 1150, {10, 30}, {4, 6}, {1, 2}}}, 50, 500, 25);
    EXPECT_NEAR(value_at(m.field(0), 0, pu), 0.02, 0.02 * tol);
    EXPECT_NEAR(value_at(m.field(0), 1, pu), 5.0, 5 * tol);
    // The v point is 50 m west and 50 m north: r^2/R_h^2 = 0.02, exp(-0.005).
    EXPECT_NEAR(value_at(m.field(1), 0, pv), 0.02 * 0.99501247919268232, 0.02 * tol);
    EXPECT_NEAR(value_at(m.field(1), 1, pv), 1.5, 5 * tol);
    // 50 m below the only height with R_z = 25 m: (50/25)^2 = 4, exp(-1); the end value.
    m = fill({{"a", -500, 1150, {70}, {7}, {0}}}, 50, 500, 25);
    EXPECT_NEAR(value_at(m.field(0), 0, pu), 0.02 * 0.36787944117144233, 0.02 * tol);
    EXPECT_NEAR(value_at(m.field(0), 1, pu), 7.0, 7 * tol);
    // Two stations at the point: the weights' sum is 2, the rate stays 1/tau, the target is their mean.
    m = fill({{"a", -500, 1150, {20}, {4}, {0}}, {"b", -500, 1150, {20}, {10}, {0}}}, 50, 500, 25);
    EXPECT_NEAR(value_at(m.field(0), 0, pu), 0.02, 0.02 * tol);
    EXPECT_NEAR(value_at(m.field(0), 1, pu), 7.0, 7 * tol);
    // The cut-off, r^2/R_h^2 = 36: a station 500 m east has weight exp(-6.25) at R_h = 100 m and none at 80 m.
    m = fill({{"a", 0, 1150, {20}, {4}, {0}}}, 50, 100, 25);
    EXPECT_NEAR(value_at(m.field(0), 0, pu), 0.02 * 1.9304541362277093e-3, 0.02 * tol);
    m = fill({{"a", 0, 1150, {20}, {4}, {0}}}, 50, 80, 25);
    EXPECT_EQ(value_at(m.field(0), 0, pu), 0.0);
}

// Over a hill: every point, its height above its own ground.
TEST (MastRelaxation, MatchesTheClosedFormOverAHill)
{
    NestRun r;
    r.in = parent_inputs(true);
    r.make();
    const auto st = two_stations();
    const double tau = 40, rh = 210, rz = 60;
    steer::MastRelaxation m;
    m.define(options(tau, rh, rz, st), r.geom, r.q.z_phys_nd, r.ba, r.dm);
    ASSERT_TRUE(m.active());
    for (int d = 0; d < 2; ++d) {
        const amrex::MultiFab& f = m.field(d);
        const amrex::IndexType t = f.ixType();
        Sum rate, target, zero, partial, raised;
        for (amrex::MFIter mfi(f, false); mfi.isValid(); ++mfi) {
            const amrex::Box bx = mfi.validbox();
            const amrex::Box zb = amrex::surroundingNodes(amrex::enclosedCells(bx));
            amrex::FArrayBox h(bx, 2, amrex::The_Pinned_Arena()), z(zb, 1, amrex::The_Pinned_Arena());
            h.copy<amrex::RunOn::Device>(f[mfi], bx, 0, bx, 0, 2);
            z.copy<amrex::RunOn::Device>(r.q.z_phys_nd[mfi], zb, 0, zb, 0, 1);
            amrex::Gpu::streamSynchronize();
            amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
                const int di = (d == 0) ? 0 : 1, dj = (d == 0) ? 1 : 0;   // the point's other node
                auto col = [&] (int kk) {
                    return 0.5 * (static_cast<double>(z(amrex::IntVect(i, j, kk))) + static_cast<double>(z(amrex::IntVect(i + di, j + dj, kk))));
                };
                const double height = 0.5 * (col(k) + col(k + 1)) - col(0);
                double c = 0, w = 0;
                closed_form(st, tau, rh, rz, d, pos(r.geom, t, i, 0), pos(r.geom, t, j, 1), height, c, w);
                rate.add((static_cast<double>(h(amrex::IntVect(i, j, k), 0)) - c) * tau);
                target.add(static_cast<double>(h(amrex::IntVect(i, j, k), 1)) - w);
                if (c == 0) { ++zero.n; }
                if (c > 0 && c < 0.9 / tau) { ++partial.n; }
                if (c > 0 && col(0) > 20) { ++raised.n; }
            });
        }
        for (Sum* s : {&rate, &target, &zero, &partial, &raised}) { s->reduce(); }
        EXPECT_LT(rate.err, kDouble ? 1.0e-12 : 1.0e-4);
        EXPECT_LT(target.err, kDouble ? 1.0e-11 : 1.0e-3);
        // The stations reach some points and not others, and points on the hill.
        EXPECT_GT(zero.n, 100);
        EXPECT_GT(partial.n, 100);
        EXPECT_GT(raised.n, 100);
    }
}

// Through BoundaryConditions, without another damping layer: R_u and R_v gain c (q - t), the other rows nothing; the
// diagonals gain c, the other rows' nothing; the inflow face's rows stay the inflow's.
TEST (MastRelaxation, SourceAndDiagonal)
{
    NestRun r;
    r.in = parent_inputs(true);
    r.make();
    steer::MastRelaxation m;
    m.define(options(40, 700, 100, two_stations()), r.geom, r.q.z_phys_nd, r.ba, r.dm);
    steer::BoundaryInputs b;
    b.face = {steer::FaceType::inflow, steer::FaceType::slip_wall, steer::FaceType::slip_wall,
              steer::FaceType::outflow, steer::FaceType::slip_wall, steer::FaceType::slip_wall};
    steer::BoundaryConditions bc(b, r.geom, r.mesh, steer::CoriolisOptions{});
    ASSERT_FALSE(bc.damping_on());
    for (auto [mf, c] : fields6(r.q)) {
        const int cc = c;
        set_valid(*mf, [&] (int i, int j, int k) { return 1.0 + cc + 0.3 * i - 0.2 * j + 0.1 * k; });
    }
    steer::ResidualFields plain, R;
    plain.define(r.ba, r.dm);
    R.define(r.ba, r.dm);
    for (auto& f : R.fields()) { f.mf->setVal(amrex::Real(0.5)); }
    bc.add_damping(r.q, R);
    for (auto& f : R.fields()) { EXPECT_EQ(f.mf->min(0), amrex::Real(0.5)); EXPECT_EQ(f.mf->max(0), amrex::Real(0.5)); }

    bc.set_mast(&m);
    bc.add_damping(r.q, R);
    for (const amrex::MultiFab* f : {&R.w, &R.theta, &R.tke}) { EXPECT_EQ(f->min(0), amrex::Real(0.5)); EXPECT_EQ(f->max(0), amrex::Real(0.5)); }
    const steer::Equation eq[5] = {steer::Equation::u, steer::Equation::v, steer::Equation::w, steer::Equation::theta, steer::Equation::tke};
    const steer::Loc loc[5] = {steer::Loc::xface, steer::Loc::yface, steer::Loc::zface, steer::Loc::cell, steer::Loc::cell};
    const amrex::MultiFab* q[5] = {&r.q.u, &r.q.v, &r.q.w, &r.q.theta, &r.q.tke};
    for (int n = 0; n < 5; ++n) {
        amrex::MultiFab A(q[n]->boxArray(), r.dm, steer::n_implicit_coefs, 0);
        A.setVal(amrex::Real(0.25));
        bc.add_damping_to_implicit(eq[n], loc[n], r.q.z_phys_nd, A);
        for (int c = 0; c < steer::n_implicit_coefs; ++c) {
            if (n < 2 && c == steer::coef_P) { continue; }
            EXPECT_EQ(A.min(c), amrex::Real(0.25));
            EXPECT_EQ(A.max(c), amrex::Real(0.25));
        }
        if (n >= 2) { continue; }
        const amrex::MultiFab& res = (n == 0) ? R.u : R.v;
        amrex::MultiFab all(res.boxArray(), r.dm, 5, 0);
        amrex::MultiFab::Copy(all, res, 0, 0, 1, 0);
        amrex::MultiFab::Copy(all, *q[n], 0, 1, 1, 0);
        amrex::MultiFab::Copy(all, A, steer::coef_P, 2, 1, 0);
        amrex::MultiFab::Copy(all, m.field(n), 0, 3, 2, 0);
        Sum src, diag, size;
        for (amrex::MFIter mfi(all, false); mfi.isValid(); ++mfi) {
            const amrex::Box bx = mfi.validbox();
            amrex::FArrayBox h(bx, 5, amrex::The_Pinned_Arena());
            h.copy<amrex::RunOn::Device>(all[mfi], bx, 0, bx, 0, 5);
            amrex::Gpu::streamSynchronize();
            amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
                auto at = [&] (int c) { return static_cast<double>(h(amrex::IntVect(i, j, k), c)); };
                src.add(at(0) - (0.5 + at(3) * (at(1) - at(4))));
                diag.add(at(2) - (0.25 + at(3)));
                size.add(at(3) * (at(1) - at(4)));
            });
        }
        for (Sum* s : {&src, &diag, &size}) { s->reduce(); }
        EXPECT_LT(src.err, kDouble ? 1.0e-14 : 1.0e-6);
        EXPECT_LT(diag.err, kDouble ? 1.0e-15 : 1.0e-7);
        EXPECT_GT(size.err, 0.1);
    }
    // The inflow face: identity rows, whatever the rate there.
    amrex::MultiFab A(r.q.u.boxArray(), r.dm, steer::n_implicit_coefs, 0);
    A.setVal(amrex::Real(0.25));
    bc.apply_to_implicit(steer::Equation::u, steer::Loc::xface, r.q.z_phys_nd, A);
    Sum row;
    on_host(A, steer::coef_P, [&] (const amrex::MFIter& mfi) { return amrex::Box(mfi.validbox()).setSmall(0, 0).setBig(0, 0); },
            [&] (int i, int, int, double v) { if (i == 0) { row.add(v - 1.0); } });
    row.reduce();
    EXPECT_GT(row.n, 0);
    EXPECT_EQ(row.err, 0.0);
}

TEST (MastRelaxation, FileFormat)
{
    const Station s = steer::mast::parse_station("m.txt", "# a mast\n 100.5 -20 # x y\n\n10 1 -2\n  50 3.5 0 # top\n");
    EXPECT_EQ(s.x, 100.5);
    EXPECT_EQ(s.y, -20.0);
    EXPECT_EQ(s.z, (std::vector<double>{10, 50}));
    EXPECT_EQ(s.u, (std::vector<double>{1, 3.5}));
    EXPECT_EQ(s.v, (std::vector<double>{-2, 0}));
    auto message = [] (const std::string& text) { return abort_message([&] { (void) steer::mast::parse_station("m.txt", text); }); };
    const std::vector<std::pair<std::string, std::string>> bad{
        {"", "no height"},
        {"1 2\n", "no height"},
        {"1 2 3\n10 1 1\n", "line 1: the first line must be the station's x and y"},
        {"1 2\n10 1\n", "line 2: a height's line must be"},
        {"1 2\n10 1 1 1\n", "line 2: a height's line must be"},
        {"1 2\n0 1 1\n", "line 2: the height must be above 0"},
        {"1 2\n5001 1 1\n", "line 2: the height must be above 0"},
        {"1 2\n10 1 1\n# c\n10 1 1\n", "line 4: the heights must increase"},
        {"1 2\n10 151 1\n", "line 2: u and v must be"},
        {"1 2\n10 1 -151\n", "line 2: u and v must be"},
        {"1 2\n10 nan 1\n", "line 2: 'nan' is not a finite number"},
        {"1 2\n10 1x 1\n", "line 2: '1x' is not a finite number"},
    };
    for (const auto& [text, what] : bad) {
        const std::string got = message(text);
        EXPECT_NE(got.find("mast.profile_files: m.txt"), std::string::npos) << text;
        EXPECT_NE(got.find(what), std::string::npos) << text << ": " << got;
    }
    EXPECT_NE(abort_message([] { (void) steer::mast::read_station("ut_no_such_mast.txt"); }).find("no such file"), std::string::npos);
}

TEST (MastRelaxation, FileBytes)
{
    // A byte-order mark is skipped, as in the other tables.
    EXPECT_EQ(steer::mast::parse_station("m.txt", "\xEF\xBB\xBF" "1 2\n10 3 4\n").x, 1.0);
    auto read = [] (const std::string& content, Station& st) {
        const std::string name = "ut_mast_null.txt";
        if (amrex::ParallelDescriptor::IOProcessor()) { std::ofstream(name, std::ios::binary) << content; }
        amrex::ParallelDescriptor::Barrier();
        const std::string got = abort_message([&] { st = steer::mast::read_station(name); });
        amrex::ParallelDescriptor::Barrier();
        if (amrex::ParallelDescriptor::IOProcessor()) { std::remove(name.c_str()); }
        return got;
    };
    Station st;
    // A null character between the lines does not end the file.
    EXPECT_NE(read(std::string("1 2\n10 3 4\n") + '\0' + "\n20 5 6\n", st).find("line 3"), std::string::npos);
    // Those at the end are skipped: a read of CR LF lines on Windows leaves them in the buffer.
    EXPECT_EQ(read(std::string("1 2\r\n10 3 4\r\n20 5 6\r\n") + std::string(3, '\0'), st), "");
    EXPECT_EQ(st.z, (std::vector<double>{10, 20}));
}

// Periodic in x and y, stations near and on the high seams: every point against the nearest image's closed form, and
// the two copies of a seam's face with the same bits (one unknown).
TEST (MastRelaxation, PeriodicSides)
{
    NestRun r;
    r.in = parent_inputs(false);
    r.in.mesh.is_periodic = {1, 1, 0};
    r.make();
    const double tau = 40, rh = 90, rz = 60, lx = 2000, ly = 1600;
    const std::vector<Station> st{{"a", 987.3, 1170.1, {20, 90}, {3, 5}, {-2, 1}},
                                  {"b", 1000, 2081.7, {150}, {-6}, {9}},
                                  {"c", -310.9, 2100, {30}, {4}, {2}},
                                  // Places whose distances to the two copies of a seam differ by round-off in double.
                                  {"d", -812.1, 1170, {20}, {8}, {1}},
                                  {"e", 430, 703.1, {20}, {2}, {7}}};
    steer::MastRelaxation m;
    m.define(options(tau, rh, rz, st), r.geom, r.q.z_phys_nd, r.ba, r.dm);
    for (int d = 0; d < 2; ++d) {
        const amrex::MultiFab& f = m.field(d);
        const amrex::IndexType t = f.ixType();
        const int hi = r.geom.Domain().bigEnd(d) + 1;
        Sum rate, target;
        for (const int comp : {0, 1}) {
            // Face, other lateral index, k; the low and the high copy of the seam, gathered from the ranks.
            const int n = r.geom.Domain().length(1 - d), nz = r.geom.Domain().length(2);
            std::vector<double> lo(static_cast<std::size_t>(n * nz), -kBig), up = lo;
            on_host(f, comp, valid, [&] (int i, int j, int k, double v) {
                const int face = (d == 0) ? i : j, other = (d == 0) ? j : i;
                const auto at = static_cast<std::size_t>(k * n + other);
                if (face == 0) { lo[at] = v; }
                if (face == hi) { up[at] = v; }
                // The height above flat ground: half the layer's two node heights.
                double c = 0, w = 0;
                const double h = 0.5 * (static_cast<double>(r.mesh.zlevels()[static_cast<std::size_t>(k)])
                                        + static_cast<double>(r.mesh.zlevels()[static_cast<std::size_t>(k) + 1]));
                closed_form(st, tau, rh, rz, d, pos(r.geom, t, i, 0), pos(r.geom, t, j, 1), h, c, w, lx, ly);
                if (comp == 0) { rate.add((v - c) * tau); } else { target.add(v - w); }
            });
            amrex::ParallelAllReduce::Max(lo.data(), static_cast<int>(lo.size()), amrex::ParallelDescriptor::Communicator());
            amrex::ParallelAllReduce::Max(up.data(), static_cast<int>(up.size()), amrex::ParallelDescriptor::Communicator());
            EXPECT_EQ(lo, up) << d << " " << comp;
            EXPECT_GT(*std::max_element(lo.begin(), lo.end()), comp == 0 ? 0.5 / tau : 1.0);
        }
        for (Sum* s : {&rate, &target}) { s->reduce(); }
        EXPECT_LT(rate.err, kDouble ? 1.0e-11 : 1.0e-3);
        EXPECT_LT(target.err, kDouble ? 1.0e-10 : 1.0e-2);
    }
}

// What report does on a mesh: one of two stations without a point stops the finest level alone; the note on a lowest
// height above the mesh's lowest points (20 m here) follows the heights.
TEST (MastRelaxation, Report)
{
    NestRun r;
    r.in = parent_inputs(false);
    r.make();
    auto make = [&] (const std::vector<Station>& st, double rh) {
        steer::MastRelaxation m;
        m.define(options(50, rh, 25, st), r.geom, r.q.z_phys_nd, r.ba, r.dm);
        return m;
    };
    auto log = [] (const std::function<void()>& fn) {
        std::ostringstream os;
        std::streambuf* old = std::cout.rdbuf(os.rdbuf());
        fn();
        std::cout.rdbuf(old);
        return os.str();
    };
    // The nearest point of any kind to (-480, 1150) at 20 m is the u point 20 m west: exp(-0.25 (20/100)^2).
    const Station near{"near.txt", -480, 1150, {20}, {4}, {0}}, high{"high.txt", -480, 1150, {3000}, {4}, {0}};
    const auto both = make({near, high}, 100);
    EXPECT_NEAR(static_cast<double>(both.largest_weight(0)), 0.99004983374916811, kDouble ? 1e-13 : 1e-6);
    EXPECT_EQ(both.largest_weight(1), amrex::Real(0));
    const auto opt = options(50, 100, 25, {near, high});
    EXPECT_NE(abort_message([&] { both.report(opt, "", true); }).find("high.txt: the station reaches no point of the mesh"), std::string::npos);
    EXPECT_EQ(abort_message([&] { both.report(opt, "level 1: ", false); }), "");
    for (const auto& [z, noted] : std::vector<std::pair<double, bool>>{{39, false}, {41, true}}) {
        const std::vector<Station> st{{"one.txt", -480, 1150, {z}, {4}, {0}}};
        const auto m = make(st, 100);
        const std::string got = log([&] { m.report(options(50, 100, 25, st), "", true); });
        if (amrex::ParallelDescriptor::IOProcessor()) {
            EXPECT_EQ(got.find("NOTE: one.txt: the lowest points of the mesh are 20 m") != std::string::npos, noted) << got;
        }
    }
}

TEST (MastRelaxation, KeysAreRead)
{
    amrex::ParmParse pp("mast");
    pp.addarr("profile_files", std::vector<std::string>{"n.txt", "s.txt"});
    pp.add("time_scale", 41.0);
    pp.add("horizontal_radius", 42.0);
    pp.add("vertical_radius", 43.0);
    const steer::MastRelaxationOptions o = steer::read_mast_options();
    for (const char* k : {"profile_files", "time_scale", "horizontal_radius", "vertical_radius"}) { pp.remove(k); }
    EXPECT_EQ(o.files, (std::vector<std::string>{"n.txt", "s.txt"}));
    EXPECT_EQ(o.time_scale, amrex::Real(41));
    EXPECT_EQ(o.horizontal_radius, amrex::Real(42));
    EXPECT_EQ(o.vertical_radius, amrex::Real(43));
    EXPECT_EQ(o.given.size(), 4U);
}

TEST (MastRelaxation, PlacesAreChecked)
{
    const amrex::Array<amrex::Real, 3> lo{-1000, 500, 0}, hi{1000, 2100, 800};
    auto at = [] (const std::string& f, double x, double y) { return Station{f, x, y, {10}, {1}, {1}}; };
    EXPECT_TRUE(steer::mast::check_places({at("a", -1000, 500), at("b", 1000, 2100), at("c", 1000, 500)}, lo, hi).empty());
    for (const auto& [x, y] : std::vector<std::pair<double, double>>{{-1001, 900}, {1001, 900}, {0, 499}, {0, 2101}}) {
        EXPECT_TRUE(has(steer::mast::check_places({at("far.txt", x, y)}, lo, hi), "far.txt: the station is outside the domain")) << x << " " << y;
    }
    EXPECT_TRUE(has(steer::mast::check_places({at("a", 1, 900), at("c", 1, 901), at("b", 1, 900)}, lo, hi), "a and b are at the same place"));
}

TEST (MastRelaxation, OptionChecks)
{
    const steer::MastRelaxationFacts ok;
    EXPECT_TRUE(steer::check_mast_options(options(30, 500, 25), ok).empty());
    EXPECT_TRUE(steer::check_mast_options(options(1, 1, 1), ok).empty());
    EXPECT_TRUE(steer::check_mast_options(options(1e6, 1e6, 1e4), ok).empty());
    EXPECT_TRUE(steer::check_mast_options(steer::MastRelaxationOptions{}, ok).empty());
    const steer::test::ScopedNoInvalidTrap no_trap;   // the ranges are compared with a NaN
    for (const double bad : {0.5, 2e6, std::nan("")}) {
        EXPECT_TRUE(has(steer::check_mast_options(options(bad, 500, 25), ok), "mast.time_scale ="));
        EXPECT_TRUE(has(steer::check_mast_options(options(30, bad, 25), ok), "mast.horizontal_radius ="));
        EXPECT_TRUE(has(steer::check_mast_options(options(30, 500, bad), ok), "mast.vertical_radius ="));
    }
    EXPECT_TRUE(has(steer::check_mast_options(options(30, 500, 2e4), ok), "mast.vertical_radius ="));
    auto with = [] (const std::function<void(steer::MastRelaxationFacts&)>& set) {
        steer::MastRelaxationFacts f;
        set(f);
        return steer::check_mast_options(options(30, 500, 25), f);
    };
    EXPECT_TRUE(has(with([] (auto& f) { f.solve = false; }), "no effect with steady.stage = none"));
    EXPECT_TRUE(has(with([] (auto& f) { f.unsteady = true; }), "not supported with steady.stage = unsteady"));
    EXPECT_TRUE(has(with([] (auto& f) { f.nests = true; }), "not supported with nest.names"));
    EXPECT_TRUE(has(with([] (auto& f) { f.ground_immersed = true; f.representation = "hybrid"; }), "terrain.representation = hybrid"));
    steer::MastRelaxationOptions o = options(30, 500, 25);
    o.files = {"a", "b", "a"};
    EXPECT_TRUE(has(steer::check_mast_options(o, ok), "a is given twice"));
    o.files = {""};
    EXPECT_TRUE(has(steer::check_mast_options(o, ok), "must not be empty"));
    o.files.clear();
    for (int n = 0; n < 101; ++n) { o.files.push_back(std::to_string(n)); }
    EXPECT_TRUE(has(steer::check_mast_options(o, ok), "at most 100 files"));
    o.files.pop_back();
    EXPECT_TRUE(steer::check_mast_options(o, ok).empty());
    o.files.clear();
    o.given = {"time_scale"};
    EXPECT_TRUE(has(steer::check_mast_options(o, ok), "mast.time_scale has no effect without mast.profile_files"));
}

} // namespace
