// The Rayleigh layer with a base per column (bc.rayleigh_zi_file, RayleighColumn.H) and w's reference
// (bc.rayleigh_parent_w):
//   the column's rate at pinned heights;
//   source and diagonal equal max(fixed layer, columns' layer) at every point of u, v, w, theta and k, with zi at
//     a u or v point the mean of its two columns; w towards 0 with and without the map; the abort while the map
//     is not attached;
//   a point's zi below 1 m or above 20 km is refused; each input check names its key.

#include "NestFacesTestHelpers.H"

namespace {

// ---------------------------------------------------------------------------
// The columns' layer (bc.rayleigh_zi_file, RayleighColumn.H).

// c_col(h) = c sin^2(pi/2 min((h - f zi) / (d zi), 1)) above f zi, 0 at and below it: pinned values.
TEST (RayleighColumn, RateMatchesTheClosedForm)
{
    namespace rc = steer::rayleigh_column;
    const double tol = kDouble ? 1.0e-15 : 1.0e-7;
    auto rate = [] (double c, double zi, double f, double d, double h) {
        return static_cast<double>(rc::rate(static_cast<amrex::Real>(c), static_cast<amrex::Real>(zi), static_cast<amrex::Real>(f),
                                            static_cast<amrex::Real>(d), static_cast<amrex::Real>(h)));
    };
    // zi = 500 m, f = 1, d = 1: the base at 500 m, the full rate from 1000 m.
    EXPECT_EQ(rate(0.2, 500, 1, 1, 400), 0.0);
    EXPECT_EQ(rate(0.2, 500, 1, 1, 500), 0.0);
    EXPECT_NEAR(rate(0.2, 500, 1, 1, 625), 0.029289321881345248, tol);   // 0.2 sin^2(pi/8)
    EXPECT_NEAR(rate(0.2, 500, 1, 1, 750), 0.1, tol);                    // 0.2 sin^2(pi/4)
    EXPECT_NEAR(rate(0.2, 500, 1, 1, 1000), 0.2, tol);
    EXPECT_NEAR(rate(0.2, 500, 1, 1, 5000), 0.2, tol);
    // zi = 400 m, f = 0.8, d = 0.5: the base at 320 m, the full rate from 520 m.
    EXPECT_EQ(rate(0.05, 400, 0.8, 0.5, 320), 0.0);
    EXPECT_NEAR(rate(0.05, 400, 0.8, 0.5, 370), 0.0073223304703363119, tol);   // 0.05 sin^2(pi/8)
    EXPECT_NEAR(rate(0.05, 400, 0.8, 0.5, 420), 0.025, tol);
    EXPECT_NEAR(rate(0.05, 400, 0.8, 0.5, 520), 0.05, tol);
}

namespace {

// zi of the patch's column (i, j), 150 to 1356 m (the mesh is 800 m deep: where 0.8 zi is above the top the
// columns' layer is empty and the fixed layer alone acts); the ghost columns image the nearest column of the domain.
double zi_column (int i, int j)
{
    return 150.0 + 45.0 * std::clamp(i, 0, 23) + 9.0 * std::clamp(j, 0, 19);
}

// One point per column of the patch (with one neighbour each column takes its own point), value(i, j).
std::string write_zi_points (const std::string& dir, const amrex::Geometry& g, const std::function<double(int, int)>& value)
{
    const std::string file = dir + "/zi.xyz";
    amrex::ParallelDescriptor::Barrier();   // no rank is still reading the file's last content
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream os(file);
        os.precision(17);
        const amrex::IndexType cc;
        for (int j = 0; j < 20; ++j) {
            for (int i = 0; i < 24; ++i) { os << pos(g, cc, i, 0) << " " << pos(g, cc, j, 1) << " " << value(i, j) << "\n"; }
        }
    }
    amrex::ParallelDescriptor::Barrier();
    return file;
}

} // namespace

// With the map the rate is max(c_fixed(z), c_col(h)), zi at a u or v point the mean of its two columns, towards the
// parent's value at the point or, for w with bc.rayleigh_parent_w = zero, towards 0; the diagonal is the rate. Flat
// ground on uneven boxes. Without the map, w's reference alone changes.
TEST (NestFaces, RayleighColumnLayerFollowsTheMap)
{
    Case c("ut_nestfaces_rayleigh_column", false);
    const amrex::Geometry& g = c.f.geom;
    const std::string file = write_zi_points(c.dir.name, g, zi_column);
    amrex::MultiFab zi;
    steer::read_rayleigh_zi_map(file, 1, 2.0, g, c.f.ba, c.f.dm, zi);
    EXPECT_EQ(steer::rayleigh_zi_summary(zi), "min 150, max 1356 m");
    const double rc = 0.02, ztop = 800, fac = 0.8, dep = 0.5, pi = 3.14159265358979323846;
    for (const bool use_map : {true, false}) {
        for (const bool w_zero : {false, true}) {
            const double zd = use_map ? 600 : 250;
            steer::BoundaryInputs b = all_nest(c.dir.name);
            b.rayleigh_zdamp = static_cast<amrex::Real>(zd);
            b.rayleigh_dampcoef = static_cast<amrex::Real>(rc);
            b.rayleigh_parent = true;
            b.rayleigh_parent_w_zero = w_zero;
            if (use_map) {
                b.rayleigh_zi_file = file;
                b.rayleigh_zi_factor = static_cast<amrex::Real>(fac);
                b.rayleigh_zi_depth = static_cast<amrex::Real>(dep);
            }
            ASSERT_TRUE(steer::check_boundary_inputs(b, g, steer::CoriolisOptions{}).empty());
            const steer::NestFaces nf(*c.parent, b, g, c.f.mesh);
            steer::BoundaryConditions bc(b, g, c.f.mesh, steer::CoriolisOptions{});
            bc.set_nest_faces(&nf);
            for (auto [mf, m] : fields6(c.f.q)) {
                const int fld = m;
                set_valid(*mf, [&] (int i, int j, int k) { return 3.0 + 0.5 * fld + 0.07 * i - 0.05 * j + 0.11 * k; });
            }
            steer::ResidualFields R;
            R.define(c.f.ba, c.f.dm);
            for (auto& r : R.fields()) { r.mf->setVal(amrex::Real(0)); }
            if (use_map) {
                // The map is needed before the first residual.
                EXPECT_THROW(bc.add_damping(c.f.q, R), std::runtime_error);
                for (auto& r : R.fields()) { r.mf->setVal(amrex::Real(0)); }
                bc.set_rayleigh_zi(&zi);
            }
            bc.add_damping(c.f.q, R);

            const auto& zl = c.f.mesh.zlevels();
            const steer::Equation eqs[5] = {steer::Equation::u, steer::Equation::v, steer::Equation::w, steer::Equation::theta, steer::Equation::tke};
            const steer::Loc locs[5] = {steer::Loc::xface, steer::Loc::yface, steer::Loc::zface, steer::Loc::cell, steer::Loc::cell};
            amrex::MultiFab* qf[5] = {&c.f.q.u, &c.f.q.v, &c.f.q.w, &c.f.q.theta, &c.f.q.tke};
            amrex::MultiFab* rf[5] = {&R.u, &R.v, &R.w, &R.theta, &R.tke};
            const int fld[5] = {0, 1, 2, 4, 5};
            const amrex::Box& dom = g.Domain();
            Sum src, diag, by_column, by_fixed, below, w_src;
            for (int n = 0; n < 5; ++n) {
                const amrex::IndexType t = qf[n]->ixType();
                amrex::MultiFab A(qf[n]->boxArray(), c.f.dm, steer::n_implicit_coefs, 0);
                A.setVal(amrex::Real(0));
                bc.add_damping_to_implicit(eqs[n], locs[n], c.f.q.z_phys_nd, A);
                amrex::MultiFab three(qf[n]->boxArray(), c.f.dm, 3, 0);
                amrex::MultiFab::Copy(three, *qf[n], 0, 0, 1, 0);
                amrex::MultiFab::Copy(three, *rf[n], 0, 1, 1, 0);
                amrex::MultiFab::Copy(three, A, steer::coef_P, 2, 1, 0);
                for (amrex::MFIter mfi(three, false); mfi.isValid(); ++mfi) {
                    const amrex::Box bx = mfi.validbox();
                    amrex::FArrayBox h(bx, 3, amrex::The_Pinned_Arena());
                    h.copy<amrex::RunOn::Device>(three[mfi], bx, 0, bx, 0, 3);
                    amrex::Gpu::streamSynchronize();
                    amrex::LoopOnCpu(bx, [&] (int i, int j, int k) {
                        const amrex::IntVect iv(i, j, k);
                        const double z = (n == 2) ? static_cast<double>(zl[k]) : 0.5 * (static_cast<double>(zl[k]) + static_cast<double>(zl[k + 1]));
                        const double sn = std::sin(0.5 * pi * (z - zd) / (ztop - zd));
                        const double fixed = (z > zd) ? rc * sn * sn : 0.0;
                        double col = 0;
                        if (use_map) {
                            const double zp = (n == 0) ? 0.5 * (zi_column(i - 1, j) + zi_column(i, j))
                                            : (n == 1) ? 0.5 * (zi_column(i, j - 1) + zi_column(i, j)) : zi_column(i, j);
                            const double sc = std::sin(0.5 * pi * std::min((z - fac * zp) / (dep * zp), 1.0));
                            col = (z > fac * zp) ? rc * sc * sc : 0.0;
                        }
                        const double e = std::max(fixed, col);
                        diag.add(h(iv, 2) - e);
                        // The face points' parent values carry the flux correction: not compared (they are Dirichlet rows).
                        const bool on_x = n == 0 && (i == dom.smallEnd(0) || i == dom.bigEnd(0) + 1);
                        const bool on_y = n == 1 && (j == dom.smallEnd(1) || j == dom.bigEnd(1) + 1);
                        if (on_x || on_y) { return; }
                        const double par = (n == 2 && w_zero) ? 0.0 : bilinear(pos(g, t, i, 0), pos(g, t, j, 1), k, fld[n]);
                        src.add(h(iv, 1) - e * (h(iv, 0) - par));
                        if (n == 2 && e > 0) { w_src.sum += std::abs(h(iv, 1)); }
                        if (col > fixed) { ++by_column.n; } else if (fixed > col) { ++by_fixed.n; } else if (!(fixed > 0)) { ++below.n; }
                    });
                }
            }
            for (Sum* s : {&src, &diag, &by_column, &by_fixed, &below, &w_src}) { s->reduce(); }
            EXPECT_EQ(by_column.n > 1000, use_map) << w_zero;
            // Cells where the fixed layer is the larger: the diagonal there fails without the max.
            EXPECT_GT(by_fixed.n, use_map ? 300 : 1000) << w_zero;
            EXPECT_GT(below.n, 1000) << use_map << w_zero;
            EXPECT_LT(src.err, kDouble ? 1.0e-13 : 1.0e-6) << use_map << w_zero;
            EXPECT_LT(diag.err, kDouble ? 1.0e-15 : 1.0e-8) << use_map << w_zero;
            EXPECT_GT(w_src.sum, 1.0) << use_map << w_zero;
        }
    }
}

// The map's reader refuses a zi under 1 m and one above 20 km, naming the key.
TEST (NestFaces, RayleighColumnMapRefusesBadDepths)
{
    Case c("ut_nestfaces_rayleigh_zi_bad", false);
    for (const double bad : {0.5, 0.0, -20.0, 3.0e4}) {
        const std::string file = write_zi_points(c.dir.name, c.f.geom, [&] (int i, int j) { return (i == 5 && j == 3) ? bad : 300.0; });
        amrex::MultiFab zi;
        try {
            // Six neighbours: the bad point is one of six in every column near it, and is refused all the same.
            steer::read_rayleigh_zi_map(file, 6, 2.0, c.f.geom, c.f.ba, c.f.dm, zi);
            ADD_FAILURE() << "zi = " << bad << " was accepted";
        } catch (const std::runtime_error& e) {
            const std::string what = e.what();
            EXPECT_NE(what.find("bc.rayleigh_zi_file"), std::string::npos) << what;
            // The floor's own message below 1 m, the shared reader's above 20 km.
            EXPECT_NE(what.find(bad < 1.0 ? "every zi must be at least 1 m" : "above 20000 m"), std::string::npos) << what;
        }
    }
}

// The columns' layer and w's reference belong to the layer that relaxes towards a parent; each check names its key.
TEST (NestFaces, RayleighColumnChecksNameTheKey)
{
    const steer::Inputs in = patch_inputs(parent_inputs(false));
    const amrex::Geometry g = steer::make_geometry(in.mesh);
    const steer::CoriolisOptions cor;
    steer::BoundaryInputs ok = all_nest("chk");
    ok.rayleigh_zdamp = 500;
    ok.rayleigh_dampcoef = amrex::Real(0.1);
    ok.rayleigh_parent = true;
    ok.rayleigh_zi_file = "zi.xyz";
    ok.rayleigh_parent_w_zero = true;
    ok.given = {"rayleigh_zi_file", "rayleigh_zi_factor", "rayleigh_zi_depth", "rayleigh_parent_w"};
    EXPECT_TRUE(steer::check_boundary_inputs(ok, g, cor).empty());
    struct Fault { const char* message; std::function<void(steer::BoundaryInputs&)> edit; };
    const amrex::Real nan = std::numeric_limits<amrex::Real>::quiet_NaN(), inf = std::numeric_limits<amrex::Real>::infinity();
    const Fault faults[] = {
        {"bc.rayleigh_zi_factor = ", [] (steer::BoundaryInputs& b) { b.rayleigh_zi_factor = 0; }},
        {"bc.rayleigh_zi_factor = ", [] (steer::BoundaryInputs& b) { b.rayleigh_zi_factor = amrex::Real(-0.5); }},
        {"bc.rayleigh_zi_factor = ", [=] (steer::BoundaryInputs& b) { b.rayleigh_zi_factor = nan; }},
        {"bc.rayleigh_zi_depth = ", [] (steer::BoundaryInputs& b) { b.rayleigh_zi_depth = 0; }},
        {"bc.rayleigh_zi_depth = ", [=] (steer::BoundaryInputs& b) { b.rayleigh_zi_depth = inf; }},
        {"bc.rayleigh_zi_factor has no effect without bc.rayleigh_zi_file", [] (steer::BoundaryInputs& b) { b.rayleigh_zi_file.clear(); }},
        {"bc.rayleigh_zi_depth has no effect without bc.rayleigh_zi_file", [] (steer::BoundaryInputs& b) { b.rayleigh_zi_file.clear(); }},
        {"bc.rayleigh_parent_w has no effect without w in bc.rayleigh_fields",
         [] (steer::BoundaryInputs& b) { b.rayleigh_fields = {true, true, false, true, true}; }},
    };
    for (const auto& f : faults) {
        steer::BoundaryInputs b = ok;
        f.edit(b);
        EXPECT_TRUE(has(steer::check_boundary_inputs(b, g, cor), f.message)) << f.message;
    }
    // Towards the profile there is no parent: a patch with an inflow and an outflow face.
    steer::BoundaryInputs p = ok;
    p.rayleigh_parent = false;
    p.face[0] = steer::FaceType::inflow;
    p.face[3] = steer::FaceType::outflow;
    p.inflow.ustar = amrex::Real(0.4);
    const auto errs = steer::check_boundary_inputs(p, g, cor);
    EXPECT_TRUE(has(errs, "bc.rayleigh_zi_file needs bc.rayleigh_reference = parent"));
    EXPECT_TRUE(has(errs, "bc.rayleigh_parent_w has no effect without bc.rayleigh_reference = parent"));
}

} // namespace
