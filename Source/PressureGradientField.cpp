#include "PressureGradientField.H"

#include <AMReX_GpuDevice.H>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>

namespace steer {

std::vector<std::string> check_pressure_gradient_file (const PressureGradientFileFacts& f)
{
    std::vector<std::string> err;
    if (!f.given) { return err; }
    const std::string key = "forcing.pressure_gradient_file ";
    if (f.file.empty()) { err.emplace_back(key + "must name a file"); }
    if (f.hierarchy_levels > 1) { err.emplace_back(key + "needs mesh.hierarchy_levels = 1 (the file is on one mesh)"); }
    if (f.nests) { err.emplace_back(key + "is not supported with nest.names (the file is on one mesh)"); }
    if (f.column_guess) {
        err.emplace_back(key + "is not supported with init.first_guess = column (the column does not carry the force)");
    }
    if (f.column_inflow) {
        err.emplace_back(key + "is not supported with bc.inflow_profile = column (the column does not carry the force)");
    }
    if (f.immersed_ground) { err.emplace_back(key + "is not supported with an immersed ground yet (terrain.representation)"); }
    if (f.buildings) { err.emplace_back(key + "is not supported with buildings.type yet"); }
    if (f.abl_drive) { err.emplace_back(key + "is not supported with abl.drive (the set-up names the run's drive)"); }
    return err;
}

std::string read_pressure_gradient_file (const std::string& file, const amrex::Box& domain, std::vector<double>& values)
{
    values.clear();
    {   // The file is little-endian and read as it is.
        const std::uint32_t one = 1;
        unsigned char first = 0;
        std::memcpy(&first, &one, 1);
        if (first != 1) { amrex::Abort("steer: forcing.pressure_gradient_file is not supported on a big-endian host"); }
    }
    std::ifstream in(file, std::ios::binary);
    if (!in) { return "cannot be opened"; }
    std::int32_t head[3] = {0, 0, 0};
    in.read(reinterpret_cast<char*>(head), sizeof(head));
    if (in.gcount() != static_cast<std::streamsize>(sizeof(head))) { return "is shorter than its header (3 int32: nx ny nz)"; }
    if (head[0] != domain.length(0) || head[1] != domain.length(1) || head[2] != domain.length(2)) {
        return "is for " + std::to_string(head[0]) + " x " + std::to_string(head[1]) + " x " + std::to_string(head[2])
               + " cells; the mesh has " + std::to_string(domain.length(0)) + " x " + std::to_string(domain.length(1)) + " x "
               + std::to_string(domain.length(2));
    }
    const std::size_t n = 2 * static_cast<std::size_t>(domain.numPts());
    values.resize(n);
    const auto bytes = static_cast<std::streamsize>(n * sizeof(double));
    in.read(reinterpret_cast<char*>(values.data()), bytes);
    if (in.gcount() != bytes) {
        values.clear();
        return "is too short: it must hold 2 nx ny nz float64 after the header";
    }
    if (in.peek() != std::ifstream::traits_type::eof()) {
        values.clear();
        return "is too long: it must hold 2 nx ny nz float64 after the header";
    }
    for (const double v : values) {
        // The bits are tested, not the value: a comparison with a signalling NaN would trap.
        std::uint64_t b = 0;
        std::memcpy(&b, &v, sizeof(b));
        if ((b & 0x7ff0000000000000ULL) == 0x7ff0000000000000ULL) {
            values.clear();
            return "holds a value that is not finite";
        }
        if (std::abs(v) > kMaxPressureGradientForce) {
            values.clear();
            return "holds a value above 1 m/s^2 in size";
        }
    }
    return "";
}

void fill_pressure_gradient_field (const std::vector<double>& values, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                                   const amrex::DistributionMapping& dm, amrex::MultiFab& F)
{
    const amrex::Box dom = geom.Domain();
    const amrex::Long nx = dom.length(0), ny = dom.length(1);
    const amrex::Long n = dom.numPts();
    if (static_cast<amrex::Long>(values.size()) != 2 * n) {
        amrex::Abort("steer: fill_pressure_gradient_field: values must hold 2 nx ny nz numbers");
    }
    if (ba.ixType() != amrex::IndexType::TheCellType()) {
        amrex::Abort("steer: fill_pressure_gradient_field: the boxes must be cell-centred");
    }
    const bool px = geom.isPeriodic(0), py = geom.isPeriodic(1);
    F.define(ba, dm, 2, 1);
    for (amrex::MFIter mfi(F); mfi.isValid(); ++mfi) {
        const amrex::Box b = mfi.fabbox();
        amrex::FArrayBox h(b, 2, amrex::The_Pinned_Arena());
        const auto a = h.array();
        for (int c = 0; c < 2; ++c) {
            amrex::LoopOnCpu(b, [&] (int i, int j, int k) {
                // A periodic direction wraps; past any other domain face the nearest cell.
                const amrex::Long ic = px ? ((i - dom.smallEnd(0)) % nx + nx) % nx : std::clamp(i, dom.smallEnd(0), dom.bigEnd(0)) - dom.smallEnd(0);
                const amrex::Long jc = py ? ((j - dom.smallEnd(1)) % ny + ny) % ny : std::clamp(j, dom.smallEnd(1), dom.bigEnd(1)) - dom.smallEnd(1);
                const amrex::Long kc = std::clamp(k, dom.smallEnd(2), dom.bigEnd(2)) - dom.smallEnd(2);
                a(i, j, k, c) = static_cast<amrex::Real>(values[static_cast<std::size_t>(c * n + (kc * ny + jc) * nx + ic)]);
            });
        }
        F[mfi].copy<amrex::RunOn::Device>(h, b, 0, b, 0, 2);
        amrex::Gpu::streamSynchronize();
    }
}

void read_pressure_gradient_field (const std::string& file, const amrex::Geometry& geom, const amrex::BoxArray& ba,
                                   const amrex::DistributionMapping& dm, amrex::MultiFab& F)
{
    std::vector<double> values;
    const std::string err = read_pressure_gradient_file(file, geom.Domain(), values);
    if (!err.empty()) { amrex::Abort("steer: forcing.pressure_gradient_file = " + file + " " + err); }
    fill_pressure_gradient_field(values, geom, ba, dm, F);
}

void subtract_pressure_gradient_field (const amrex::MultiFab* F, amrex::MultiFab& Ru, amrex::MultiFab& Rv)
{
    if (F == nullptr) { return; }
    if (F->nComp() != 2 || F->nGrow() < 1 || Ru.boxArray() != amrex::convert(F->boxArray(), amrex::IntVect(1, 0, 0))
        || Rv.boxArray() != amrex::convert(F->boxArray(), amrex::IntVect(0, 1, 0))
        || Ru.DistributionMap() != F->DistributionMap() || Rv.DistributionMap() != F->DistributionMap()) {
        amrex::Abort("steer: subtract_pressure_gradient_field: F needs 2 components and 1 ghost cell on the cells of Ru and Rv");
    }
    for (amrex::MFIter mfi(Ru, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto f = F->const_array(mfi);
        const auto r = Ru.array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            r(i, j, k) -= amrex::Real(0.5) * (f(i - 1, j, k, 0) + f(i, j, k, 0));
        });
    }
    for (amrex::MFIter mfi(Rv, amrex::TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto f = F->const_array(mfi);
        const auto r = Rv.array(mfi);
        amrex::ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            r(i, j, k) -= amrex::Real(0.5) * (f(i, j - 1, k, 1) + f(i, j, k, 1));
        });
    }
}

} // namespace steer
