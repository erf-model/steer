// ParmParse parsing of every namespace, including unknown-key
// detection. The abort itself is exercised by the deck tests in Tests/Infrastructure/Input_Validation.
#include "ImmersedTerrain.H"
#include "Inputs.H"

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParmParse.H>

#include <gtest/gtest.h>

#include <algorithm>
#include <cstdio>
#include <fstream>
#include <limits>

namespace {

using steer::InputEntry;

bool any_mentions (const std::vector<std::string>& msgs, const std::string& s)
{
    return std::any_of(msgs.begin(), msgs.end(),
                       [&] (const std::string& m) { return m.find(s) != std::string::npos; });
}

steer::Inputs valid_inputs ()
{
    steer::Inputs in;
    in.mesh.n_cell = amrex::IntVect(16, 12, 8);
    in.mesh.prob_hi = {1600, 1200, 800};
    return in;
}

// Adds keys the way an inputs file does. ParmParse::add() marks an entry as
// used, which would make the unknown-key checks below vacuous; addfile()
// leaves entries unread until something queries them.
void add_inputs_text (const std::string& text)
{
    const std::string fname = "ut_inputs_tmp";
    if (amrex::ParallelDescriptor::IOProcessor()) {
        std::ofstream os(fname);
        os << text;
    }
    amrex::ParallelDescriptor::Barrier();
    amrex::ParmParse::addfile(fname);
    amrex::ParallelDescriptor::Barrier();
    if (amrex::ParallelDescriptor::IOProcessor()) { std::remove(fname.c_str()); }
}

// Removes the keys a test added, so the global ParmParse table is clean
// for the next test.
struct ScopedKeys
{
    std::vector<std::pair<std::string, std::string>> keys; // (prefix, name)
    ~ScopedKeys () {
        for (const auto& [prefix, name] : keys) {
            amrex::ParmParse pp(prefix);
            while (pp.remove(name) > 0) {}
        }
    }
};

TEST (Inputs, OwnedNamespacesAreThoseOfThisVersion)
{
    // The original eight plus the SIMPLEC stage's forcing, convection and simplec, the forest canopy, the buildings, the named set-ups, the time driver, the nests, the PV panels and the water vapour.
    const std::vector<std::string> expect{
        "mesh", "terrain", "init", "turb", "bc", "steady", "solver", "io", "forcing", "convection", "simplec", "canopy", "buildings", "abl",
        "unsteady", "nest", "pv", "vapour", "mast"};
    EXPECT_EQ(steer::owned_namespaces(), expect);
}

TEST (Inputs, ParsesEveryMeshAndIOKey)
{
    ScopedKeys guard;
    add_inputs_text("mesh.n_cell = 24 20 16\n"
                    "mesh.prob_lo = -10 -20 0\n"
                    "mesh.prob_hi = 230 180 1600\n"
                    "mesh.is_periodic = 1 0 0\n"
                    "mesh.max_grid_size = 8 10\n"
                    "io.plot_file = myplt\n"
                    "io.chk_file = mychk\n"
                    "io.restart = mychk00007\n"
                    "io.write_plotfile = 0\n"
                    "io.write_checkpoint = 0\n");
    // Before parsing, every one of them is unread and so reported.
    EXPECT_EQ(steer::unknown_inputs(steer::parmparse_entries()).size(), 10u);
    for (const char* k : {"n_cell", "prob_lo", "prob_hi", "is_periodic", "max_grid_size"}) {
        guard.keys.emplace_back("mesh", k);
    }
    for (const char* k : {"plot_file", "chk_file", "restart", "write_plotfile", "write_checkpoint"}) {
        guard.keys.emplace_back("io", k);
    }

    const auto in = steer::parse_inputs();
    EXPECT_EQ(in.mesh.n_cell, amrex::IntVect(24, 20, 16));
    EXPECT_EQ(in.mesh.prob_lo[0], -10);
    EXPECT_EQ(in.mesh.prob_lo[1], -20);
    EXPECT_EQ(in.mesh.prob_lo[2], 0);
    EXPECT_EQ(in.mesh.prob_hi[0], 230);
    EXPECT_EQ(in.mesh.prob_hi[1], 180);
    EXPECT_EQ(in.mesh.prob_hi[2], 1600);
    EXPECT_EQ(in.mesh.is_periodic[0], 1);
    EXPECT_EQ(in.mesh.is_periodic[1], 0);
    EXPECT_EQ(in.mesh.is_periodic[2], 0);
    EXPECT_EQ(in.mesh.max_grid_size[0], 8);
    EXPECT_EQ(in.mesh.max_grid_size[1], 10);
    EXPECT_EQ(in.io.plot_file, "myplt");
    EXPECT_EQ(in.io.chk_file, "mychk");
    EXPECT_EQ(in.io.restart, "mychk00007");
    EXPECT_EQ(in.io.write_plotfile, 0);
    EXPECT_EQ(in.io.write_checkpoint, 0);
    EXPECT_TRUE(steer::validate(in).empty());

    // parse_inputs has read every key, so none is reported unknown.
    const auto unk = steer::unknown_inputs(steer::parmparse_entries());
    EXPECT_TRUE(unk.empty()) << (unk.empty() ? "" : unk.front());
}

TEST (Inputs, SingleMaxGridSizeAppliesToXAndY)
{
    ScopedKeys guard{{{"mesh", "max_grid_size"}}};
    amrex::ParmParse("mesh").add("max_grid_size", 12);
    const auto in = steer::parse_inputs();
    EXPECT_EQ(in.mesh.max_grid_size[0], 12);
    EXPECT_EQ(in.mesh.max_grid_size[1], 12);
}

TEST (Inputs, WrongValueCountIsAnError)
{
    ScopedKeys guard{{{"mesh", "n_cell"}, {"mesh", "prob_lo"}, {"mesh", "is_periodic"},
                      {"mesh", "max_grid_size"}}};
    amrex::ParmParse mesh("mesh");
    mesh.addarr("n_cell", std::vector<int>{16, 12});
    mesh.addarr("prob_lo", std::vector<amrex::Real>{0, 0});
    mesh.addarr("is_periodic", std::vector<int>{1, 1});
    mesh.addarr("max_grid_size", std::vector<int>{8, 8, 8});
    const auto err = steer::validate(steer::parse_inputs());
    EXPECT_TRUE(any_mentions(err, "mesh.n_cell must be three integers"));
    EXPECT_TRUE(any_mentions(err, "mesh.prob_lo must be three values"));
    EXPECT_TRUE(any_mentions(err, "mesh.is_periodic must be three values"));
    EXPECT_TRUE(any_mentions(err, "mesh.max_grid_size must be one or two integers"));
}

TEST (Inputs, RepeatedKeysAndExtraValuesAreErrors)
{
    ScopedKeys guard{{{"mesh", "n_cell"}, {"io", "write_plotfile"}, {"io", "restart"}}};
    add_inputs_text("mesh.n_cell = 16 12 8\n"
                    "mesh.n_cell = 16 12 4\n"
                    "io.write_plotfile = 1 2\n"
                    "io.restart = chk00000 x\n");
    const auto err = steer::validate(steer::parse_inputs());
    EXPECT_TRUE(any_mentions(err, "mesh.n_cell is given more than once"));
    EXPECT_TRUE(any_mentions(err, "io.write_plotfile takes exactly one value"));
    EXPECT_TRUE(any_mentions(err, "io.restart takes exactly one value"));
}

TEST (Inputs, ValidInputsPass)
{
    EXPECT_TRUE(steer::validate(valid_inputs()).empty());
}

TEST (Inputs, RangeChecksNameTheInput)
{
    struct Case { const char* key; void (*mutate)(steer::Inputs&); };
    const Case cases[] = {
        {"mesh.n_cell",        [] (steer::Inputs& in) { in.mesh.n_cell[1] = 0; }},
        {"mesh.prob_hi",       [] (steer::Inputs& in) { in.mesh.prob_hi[2] = in.mesh.prob_lo[2]; }},
        {"mesh.is_periodic",   [] (steer::Inputs& in) { in.mesh.is_periodic[0] = 2; }},
        {"mesh.is_periodic: z", [] (steer::Inputs& in) { in.mesh.is_periodic[2] = 1; }},
        {"mesh.max_grid_size", [] (steer::Inputs& in) { in.mesh.max_grid_size[1] = 0; }},
        {"io.plot_file",       [] (steer::Inputs& in) { in.io.plot_file.clear(); }},
        {"io.chk_file",        [] (steer::Inputs& in) { in.io.chk_file.clear(); }},
        {"io.column_guess_file must not be empty", [] (steer::Inputs& in) { in.io.column_guess_file.clear(); }},
        {"io.write_plotfile",  [] (steer::Inputs& in) { in.io.write_plotfile = 2; }},
        {"io.write_checkpoint", [] (steer::Inputs& in) { in.io.write_checkpoint = -1; }},
        {"mesh.prob_lo: the z value must be 0", [] (steer::Inputs& in) { in.mesh.prob_lo[2] = 10; }},
        {"mesh.dz0 must be finite and >= 0", [] (steer::Inputs& in) { in.mesh.dz0 = -1; }},
        {"mesh.dz0 must not exceed",        [] (steer::Inputs& in) { in.mesh.dz0 = 101; }},
        {"mesh.stretch_ratio needs mesh.dz0 > 0", [] (steer::Inputs& in) { in.mesh.stretch_ratio = amrex::Real(1.1); }},
        {"mesh.stretch_ratio must be finite and >= 1", [] (steer::Inputs& in) {
             in.mesh.dz0 = 10; in.mesh.stretch_ratio_given = true; }},
        {"terrain.hill_height must be finite and > 0", [] (steer::Inputs& in) {
             in.terrain.type = "agnesi"; in.terrain.hill_half_width = 100; }},
        {"mesh.zlevels_file and mesh.dz0 cannot both", [] (steer::Inputs& in) { in.mesh.dz0 = 10; in.mesh.zlevels_file = "z.txt"; }},
        {"terrain.type must be",            [] (steer::Inputs& in) { in.terrain.type = "hill"; }},
        {"terrain.file is required",        [] (steer::Inputs& in) { in.terrain.type = "xyz"; }},
        {"terrain.smoothing must be",       [] (steer::Inputs& in) { in.terrain.smoothing = 3; }},
        {"terrain.gamma_m must be > 0 and < 1", [] (steer::Inputs& in) { in.terrain.gamma_m = 1; }},
        {"terrain.hill_half_width must be", [] (steer::Inputs& in) { in.terrain.type = "agnesi"; in.terrain.hill_height = 50; }},  // hill_half_width left at 0
        {"terrain.hill_shape must be",      [] (steer::Inputs& in) {
             in.terrain.type = "agnesi"; in.terrain.hill_height = 50; in.terrain.hill_half_width = 100;
             in.terrain.hill_shape = "cone"; }},
        {"terrain.idw_neighbors must be",   [] (steer::Inputs& in) {
             in.terrain.type = "xyz"; in.terrain.file = "t.xyz"; in.terrain.idw_neighbors = 0; }},
        {"terrain.gamma_m has no effect unless terrain.smoothing = 1", [] (steer::Inputs& in) {
             in.terrain.smoothing = 0; in.terrain.given.emplace_back("gamma_m"); }},
        {"terrain.file has no effect",      [] (steer::Inputs& in) { in.terrain.given.emplace_back("file"); }},
        {"terrain.hill_height has no effect", [] (steer::Inputs& in) { in.terrain.given.emplace_back("hill_height"); }},
        {"terrain.idw_power has no effect", [] (steer::Inputs& in) { in.terrain.given.emplace_back("idw_power"); }},
        {"mesh.prob_lo and mesh.prob_hi must be finite",
         [] (steer::Inputs& in) { in.mesh.prob_hi[1] = std::numeric_limits<amrex::Real>::infinity(); }},
    };
    for (const auto& c : cases) {
        auto in = valid_inputs();
        c.mutate(in);
        const auto err = steer::validate(in);
        EXPECT_EQ(err.size(), 1u) << c.key;
        EXPECT_TRUE(any_mentions(err, c.key)) << c.key;
    }
}

TEST (Inputs, UnknownKeysAreReported)
{
    const std::vector<InputEntry> entries{
        {"mesh.n_cell", true},              // read: fine
        {"mesh.ncell", false},              // typo in an owned namespace
        {"turb.Cmu0", false},               // owned namespace, a key that was not read
        {"mehs.n_cell", false},             // unknown namespace
        {"mehs.used_somehow", true},        // unknown namespace, even if read
        {"amrex.fpe_trap_invalid", true},   // AMReX's
        {"amrex.not_read_yet", false},      // left to AMReX
        {"nodot", false},                   // no namespace
    };
    const auto unk = steer::unknown_inputs(entries);
    ASSERT_EQ(unk.size(), 5u);
    EXPECT_TRUE(any_mentions(unk, "'mesh.ncell': not an input of namespace 'mesh'"));
    EXPECT_TRUE(any_mentions(unk, "'turb.Cmu0': not an input of namespace 'turb'"));
    EXPECT_TRUE(any_mentions(unk, "'mehs.n_cell': unknown namespace 'mehs'"));
    EXPECT_TRUE(any_mentions(unk, "'mehs.used_somehow': unknown namespace 'mehs'"));
    EXPECT_TRUE(any_mentions(unk, "'nodot': inputs are namespace.key"));
}

TEST (Inputs, EveryOwnedNamespaceIsChecked)
{
    for (const auto& ns : steer::owned_namespaces()) {
        const auto unk = steer::unknown_inputs({{ns + ".typo", false}});
        EXPECT_EQ(unk.size(), 1u) << ns;
    }
}

TEST (Inputs, ParmParseEntriesSeeUsedAndUnused)
{
    ScopedKeys guard{{{"steady", "probe_used"}, {"steady", "probe_unused"}}};
    add_inputs_text("steady.probe_used = 1\nsteady.probe_unused = 2\n");
    amrex::ParmParse pp("steady");
    int x = 0;
    pp.query("probe_used", x);
    const auto entries = steer::parmparse_entries();
    auto find = [&] (const std::string& n) {
        return std::find_if(entries.begin(), entries.end(),
                            [&] (const InputEntry& e) { return e.name == n; });
    };
    ASSERT_NE(find("steady.probe_used"), entries.end());
    ASSERT_NE(find("steady.probe_unused"), entries.end());
    EXPECT_TRUE(find("steady.probe_used")->used);
    EXPECT_FALSE(find("steady.probe_unused")->used);
}

} // namespace

// terrain.representation = immersed_forcing (ImmersedTerrain.H): a valid flat periodic deck passes;
// each check names its input. The checks that need other namespaces are check_immersed_terrain's
// (test_ImmersedTerrain.cpp).
TEST (Inputs, ImmersedTerrainChecksNameTheInput)
{
    auto immersed = [] () {
        auto in = valid_inputs();
        in.mesh.is_periodic = {1, 1, 0};
        in.terrain.representation = "immersed_forcing";
        in.terrain.flat_height = 10;
        return in;
    };
    EXPECT_TRUE(steer::validate(immersed()).empty());
    {
        // Inflow and outflow faces may cross the immersed ground (the deck's own faces, not periodic).
        auto in = valid_inputs();
        in.terrain.representation = "immersed_forcing";
        in.terrain.flat_height = 10;
        EXPECT_TRUE(in.mesh.is_periodic[0] == 0 || in.mesh.is_periodic[1] == 0);
        EXPECT_TRUE(steer::validate(in).empty());
    }
    {
        // A hill is an immersed ground too.
        auto in = immersed();
        in.terrain.type = "agnesi";
        in.terrain.hill_height = 50;
        in.terrain.hill_half_width = 100;
        EXPECT_TRUE(steer::validate(in).empty());
    }
    struct Case { const char* key; void (*mutate)(steer::Inputs&); };
    const Case cases[] = {
        {"terrain.representation must be body_fitted, immersed_forcing or hybrid", [] (steer::Inputs& in) { in.terrain.representation = "immersed"; }},
        {"terrain.flat_height must be finite and > 0", [] (steer::Inputs& in) { in.terrain.flat_height = 0; }},
        {"terrain.flat_height must be finite and > 0", [] (steer::Inputs& in) {
             in.terrain.flat_height = std::numeric_limits<amrex::Real>::quiet_NaN(); }},
        {"terrain.flat_height must be below mesh.prob_hi z", [] (steer::Inputs& in) { in.terrain.flat_height = 800; }},
        {"terrain.small_volfrac must be >= 1e-4 and < 0.5", [] (steer::Inputs& in) { in.terrain.small_volfrac = amrex::Real(0.5); }},
        {"terrain.small_volfrac must be >= 1e-4 and < 0.5", [] (steer::Inputs& in) { in.terrain.small_volfrac = 0; }},
        {"terrain.smoothing has no effect with terrain.representation = immersed_forcing", [] (steer::Inputs& in) {
             in.terrain.given.emplace_back("smoothing"); }},
        {"terrain.nest_blend_width has no effect with terrain.representation", [] (steer::Inputs& in) {
             in.terrain.given.emplace_back("nest_blend_width"); }},
        {"needs mesh.hierarchy_levels = 1", [] (steer::Inputs& in) { in.mesh.hierarchy_levels = 2; }},
        {"terrain.flat_height has no effect unless terrain.representation = immersed_forcing", [] (steer::Inputs& in) {
             in.terrain.representation = "body_fitted"; in.terrain.given.emplace_back("flat_height"); }},
        {"terrain.small_volfrac has no effect unless", [] (steer::Inputs& in) {
             in.terrain.representation = "body_fitted"; in.terrain.given.emplace_back("small_volfrac"); }},
        {"terrain.lee_turn must be 0 (off) or in (0, 0.25]", [] (steer::Inputs& in) { in.terrain.lee_turn = amrex::Real(-0.1); }},
        {"terrain.lee_turn must be 0 (off) or in (0, 0.25]", [] (steer::Inputs& in) { in.terrain.lee_turn = amrex::Real(0.26); }},
        {"terrain.lee_turn must be 0 (off) or in (0, 0.25]", [] (steer::Inputs& in) {
             in.terrain.lee_turn = std::numeric_limits<amrex::Real>::quiet_NaN(); }},
        {"terrain.lee_turn_ramp must be in (0, 1]", [] (steer::Inputs& in) { in.terrain.lee_turn = amrex::Real(0.25); in.terrain.lee_turn_ramp = 0; }},
        {"terrain.lee_turn_ramp must be in (0, 1]", [] (steer::Inputs& in) {
             in.terrain.lee_turn = amrex::Real(0.25); in.terrain.lee_turn_ramp = amrex::Real(1.5); }},
        {"terrain.lee_turn_ramp has no effect unless terrain.lee_turn > 0", [] (steer::Inputs& in) {
             in.terrain.given.emplace_back("lee_turn_ramp"); }},
        {"terrain.lee_turn has no effect unless terrain.representation = immersed_forcing", [] (steer::Inputs& in) {
             in.terrain.representation = "body_fitted"; in.terrain.given.emplace_back("lee_turn"); }},
        {"terrain.lee_turn has no effect with terrain.type = flat", [] (steer::Inputs& in) {
             in.terrain.lee_turn = amrex::Real(0.25); in.terrain.given.emplace_back("lee_turn"); }},
    };
    for (const auto& c : cases) {
        auto in = immersed();
        c.mutate(in);
        const auto err = steer::validate(in);
        EXPECT_EQ(err.size(), 1u) << c.key;
        EXPECT_TRUE(any_mentions(err, c.key)) << c.key;
    }
    {
        // terrain.lee_turn = 0 may be given on a flat ground (off), and > 0 on a hill.
        auto in = immersed();
        in.terrain.given.emplace_back("lee_turn");
        EXPECT_TRUE(steer::validate(in).empty());
        in.terrain.lee_turn = amrex::Real(0.25);
        in.terrain.type = "agnesi";
        in.terrain.hill_height = 50;
        in.terrain.hill_half_width = 100;
        EXPECT_TRUE(steer::validate(in).empty());
    }
    {
        // The lee turn's ends of range are accepted.
        for (const double c0 : {0.0, 0.1, 0.25}) {
            for (const double eps : {0.05, 1.0}) {
                auto in = immersed();
                in.terrain.lee_turn = static_cast<amrex::Real>(c0);
                in.terrain.lee_turn_ramp = static_cast<amrex::Real>(eps);
                EXPECT_TRUE(steer::validate(in).empty()) << c0 << " " << eps;
            }
        }
    }
}

// terrain.representation = hybrid (HybridTerrain.H): the immersed checks apply, the mesh may be smoothed
// aloft, and terrain.hybrid_half_width is range-checked and refused with another representation.
TEST (Inputs, HybridTerrainChecksNameTheInput)
{
    auto hybrid = [] () {
        auto in = valid_inputs();
        in.mesh.is_periodic = {1, 1, 0};
        in.terrain.representation = "hybrid";
        in.terrain.flat_height = 2;
        in.terrain.given = {"flat_height"};
        in.terrain.hybrid_half_width = 128;
        in.terrain.type = "agnesi";
        in.terrain.hill_height = 50;
        in.terrain.hill_half_width = 100;
        return in;
    };
    EXPECT_TRUE(steer::validate(hybrid()).empty());
    {
        auto in = hybrid();
        in.terrain.hybrid_half_width = 0;   // h_s = h
        in.terrain.given.emplace_back("smoothing");
        in.terrain.given.emplace_back("gamma_m");
        EXPECT_TRUE(steer::validate(in).empty());
    }
    {
        auto in = hybrid();
        in.terrain.given.clear();   // flat_height and hybrid_half_width take their defaults (apply_hybrid_defaults)
        EXPECT_TRUE(steer::validate(in).empty());
    }
    {
        auto in = hybrid();
        in.terrain.flat_height = 0;   // the lower face is the ground where the envelope meets the terrain
        EXPECT_TRUE(steer::validate(in).empty());
    }
    struct Case { const char* key; void (*mutate)(steer::Inputs&); };
    const Case cases[] = {
        {"terrain.hybrid_half_width must be finite, >= 0", [] (steer::Inputs& in) { in.terrain.hybrid_half_width = -1; }},
        {"terrain.hybrid_half_width must be finite, >= 0", [] (steer::Inputs& in) {
             in.terrain.hybrid_half_width = std::numeric_limits<amrex::Real>::quiet_NaN(); }},
        {"terrain.hybrid_half_width must be finite, >= 0", [] (steer::Inputs& in) { in.terrain.hybrid_half_width = 1e7; }},
        {"terrain.flat_height must be finite and >= 0 with terrain.representation = hybrid", [] (steer::Inputs& in) {
             in.terrain.flat_height = -0.5; }},
        {"terrain.flat_height must be finite and >= 0 with terrain.representation = hybrid", [] (steer::Inputs& in) {
             in.terrain.flat_height = std::numeric_limits<amrex::Real>::quiet_NaN(); }},
        {"terrain.nest_blend_width has no effect with terrain.representation = hybrid", [] (steer::Inputs& in) {
             in.terrain.given.emplace_back("nest_blend_width"); }},
        {"terrain.representation = hybrid needs mesh.hierarchy_levels = 1", [] (steer::Inputs& in) { in.mesh.hierarchy_levels = 2; }},
        {"terrain.hybrid_half_width has no effect unless terrain.representation = hybrid", [] (steer::Inputs& in) {
             in.terrain.representation = "immersed_forcing"; in.terrain.given.emplace_back("hybrid_half_width"); }},
        {"terrain.flat_height must be finite and > 0 with terrain.representation = immersed_forcing", [] (steer::Inputs& in) {
             in.terrain.representation = "immersed_forcing"; in.terrain.flat_height = 0; in.terrain.hybrid_half_width = 0; }},
        {"terrain.hybrid_half_width has no effect unless terrain.representation = hybrid", [] (steer::Inputs& in) {
             in.terrain.representation = "body_fitted"; in.terrain.given = {"hybrid_half_width"}; }},
    };
    for (const auto& c : cases) {
        auto in = hybrid();
        c.mutate(in);
        const auto err = steer::validate(in);
        EXPECT_EQ(err.size(), 1u) << c.key;
        EXPECT_TRUE(any_mentions(err, c.key)) << c.key;
    }
}

TEST (Inputs, ParsesTheHybridKeys)
{
    ScopedKeys guard{{{"terrain", "representation"}, {"terrain", "flat_height"}, {"terrain", "hybrid_half_width"}}};
    add_inputs_text("terrain.representation = hybrid\nterrain.flat_height = 2.5\nterrain.hybrid_half_width = 256\n");
    const auto in = steer::parse_inputs();
    EXPECT_EQ(in.terrain.representation, "hybrid");
    EXPECT_EQ(in.terrain.hybrid_half_width, amrex::Real(256));
    EXPECT_EQ(in.terrain.given.size(), 3u);
}

// The three keys are read from an inputs file.
TEST (Inputs, ParsesTheImmersedTerrainKeys)
{
    ScopedKeys guard{{{"terrain", "representation"}, {"terrain", "flat_height"}, {"terrain", "small_volfrac"}}};
    add_inputs_text("terrain.representation = immersed_forcing\nterrain.flat_height = 12.5\nterrain.small_volfrac = 0.01\n");
    const auto in = steer::parse_inputs();
    EXPECT_EQ(in.terrain.representation, "immersed_forcing");
    EXPECT_EQ(in.terrain.flat_height, amrex::Real(12.5));
    EXPECT_EQ(in.terrain.small_volfrac, amrex::Real(0.01));
    EXPECT_EQ(in.terrain.given.size(), 3u);
    const auto unk = steer::unknown_inputs(steer::parmparse_entries());
    EXPECT_TRUE(unk.empty()) << (unk.empty() ? "" : unk.front());
}

// terrain.lee_turn and terrain.lee_turn_ramp are read from an inputs file and reach the immersed ground's options.
TEST (Inputs, ParsesTheLeeTurnKeys)
{
    ScopedKeys guard{{{"terrain", "representation"}, {"terrain", "flat_height"}, {"terrain", "lee_turn"}, {"terrain", "lee_turn_ramp"}}};
    add_inputs_text("terrain.representation = hybrid\nterrain.flat_height = 0\nterrain.lee_turn = 0.25\nterrain.lee_turn_ramp = 0.1\n");
    const auto in = steer::parse_inputs();
    EXPECT_EQ(in.terrain.lee_turn, amrex::Real(0.25));
    EXPECT_EQ(in.terrain.lee_turn_ramp, amrex::Real(0.1));
    const auto unk = steer::unknown_inputs(steer::parmparse_entries());
    EXPECT_TRUE(unk.empty()) << (unk.empty() ? "" : unk.front());
    const steer::BuildingsOptions o = steer::immersed_terrain_options(in.terrain, 0.1);
    EXPECT_EQ(o.ground_lee_turn, 0.25);
    EXPECT_NEAR(o.ground_lee_turn_ramp, 0.1, 1e-7);
    // Off by default.
    steer::TerrainInputs t;
    t.representation = "hybrid";
    EXPECT_EQ(steer::immersed_terrain_options(t, 0.1).ground_lee_turn, 0.0);
}

// terrain.immersed_slope, terrain.immersed_side_walls and terrain.immersed_wall_distance are not inputs: the
// immersed ground has one wall-law form (the height above the ground), no side walls and the fluid's mean height
// as its wall distance. Each key, with its old default value, is an unknown terrain key.
TEST (Inputs, RemovedImmersedTerrainKeysAreUnknown)
{
    const char* const keys[] = {"immersed_slope", "immersed_side_walls", "immersed_wall_distance"};
    const char* const values[] = {"vertical", "off", "mean_height"};
    for (int n = 0; n < 3; ++n) {
        ScopedKeys guard{{{"terrain", "representation"}, {"terrain", "flat_height"}, {"terrain", keys[n]}}};
        add_inputs_text(std::string("terrain.representation = immersed_forcing\nterrain.flat_height = 12.5\nterrain.")
                        + keys[n] + " = " + values[n] + "\n");
        const auto in = steer::parse_inputs();
        EXPECT_EQ(in.terrain.representation, "immersed_forcing") << keys[n];
        const auto unk = steer::unknown_inputs(steer::parmparse_entries());
        ASSERT_EQ(unk.size(), 1u) << keys[n];
        EXPECT_EQ(unk.front(), std::string("unknown input 'terrain.") + keys[n] + "': not an input of namespace 'terrain' in this version")
            << unk.front();
    }
}
