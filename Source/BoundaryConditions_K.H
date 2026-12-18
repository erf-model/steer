#ifndef STEER_BOUNDARY_CONDITIONS_K_H_
#define STEER_BOUNDARY_CONDITIONS_K_H_

// Internal to the boundary-condition files (BoundaryConditions.cpp and
// BoundaryDamping.cpp) and to NestFaces.cpp: the field numbering of the fills,
// the inflow profile's value per field and the ghost slabs of a face.

#include "Heights_K.H"
#include "InflowProfile.H"
#include "Stencil_K.H"

#include <AMReX_Box.H>
#include <AMReX_Extension.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <algorithm>
#include <cmath>

namespace steer::bc_detail {

//! The fields the fills act on, in the order of State::fields.
enum Field : int { f_u = 0, f_v, f_w, f_p, f_theta, f_tke, n_fields };

//! The inflow profile's value for field f at height h (0 when homogeneous).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real profile_value (const InflowProfile::View& p, int f, amrex::Real h) noexcept
{
    amrex::Real u, v, t, k, nut;
    p.eval(h, u, v, t, k, nut);
    switch (f) {
    case f_u: return u;
    case f_v: return v;
    case f_theta: return t;
    case f_tke: return k;
    default: return 0;
    }
}

//! mass_inflow_outflow: whether the inflow profile enters the domain through
//! the lateral face (d, lo), d = 0 or 1, at height h above the ground: its
//! normal component points inwards (u > 0 on xlo, u < 0 on xhi, likewise v);
//! a component of 0 counts as leaving. The role does not depend on the
//! solution, so the homogeneous fill and the implicit folds take the same one.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool profile_enters (const InflowProfile::View& p, int d, bool lo, amrex::Real h) noexcept
{
    amrex::Real u, v, t, k, nut;
    p.eval(h, u, v, t, k, nut);
    const amrex::Real un = (d == 0) ? u : v;
    return lo ? un > 0 : un < 0;
}

//! mass_inflow_outflow: whether the profile enters through face (d, lo) at
//! height h at an angle steeper than the one whose sine is sin_min
//! (bc.mio_inflow_angle): its inward normal component exceeds sin_min |U|.
//! There the normal velocity is fixed to the profile (a Dirichlet row, no
//! pressure-correction flux); at the other entering points it is free. sin_min
//! = 0 fixes every entering point; sin_min = 1 none.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool profile_fixes (const InflowProfile::View& p, int d, bool lo, amrex::Real h, amrex::Real sin_min) noexcept
{
    amrex::Real u, v, t, k, nut;
    p.eval(h, u, v, t, k, nut);
    const amrex::Real un = ((d == 0) ? u : v) * (lo ? 1 : -1);
    return un > 0 && un > sin_min * std::sqrt(u * u + v * v);
}

//! The height above the ground of point (i, j, k) of location type t
//! (stencil::CC, XF, YF or ZF).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real point_height (int t, const NodeZ& nz, int i, int j, int k, int klo) noexcept
{
    if (t == stencil::XF) { return height_above_ground<stencil::XF>(nz, i, j, k, klo); }
    if (t == stencil::YF) { return height_above_ground<stencil::YF>(nz, i, j, k, klo); }
    if (t == stencil::ZF) { return height_above_ground<stencil::ZF>(nz, i, j, k, klo); }
    return height_above_ground<stencil::CC>(nz, i, j, k, klo);
}

//! The ghost slab of layer L (1 or 2) outside face (d, lo) of a box, grown
//! over the other directions as fill_bc_ghosts: fully over the directions
//! already filled (e < d), and over later ones only where values exist
//! (inside the domain, or across periodic faces).
inline amrex::Box ghost_slab (const amrex::Box& vb, const amrex::Box& dom, const amrex::Geometry& geom, int d, bool lo,
                              int layer, int ng)
{
    const bool nodal_d = vb.type(d) == amrex::IndexType::NODE;
    const int edge = lo ? dom.smallEnd(d) : (nodal_d ? dom.bigEnd(d) + 1 : dom.bigEnd(d));
    amrex::Box gb = vb;
    for (int e = 0; e < AMREX_SPACEDIM; ++e) {
        if (e == d) { continue; }
        gb.grow(e, ng);
        if (e > d && !geom.isPeriodic(e)) {
            const bool nodal_e = vb.type(e) == amrex::IndexType::NODE;
            gb.setSmall(e, std::max(gb.smallEnd(e), dom.smallEnd(e)));
            gb.setBig(e, std::min(gb.bigEnd(e), nodal_e ? dom.bigEnd(e) + 1 : dom.bigEnd(e)));
        }
    }
    const int g = lo ? edge - layer : edge + layer;
    gb.setSmall(d, g);
    gb.setBig(d, g);
    return gb;
}

//! Whether box vb touches the domain face (d, lo).
inline bool touches (const amrex::Box& vb, const amrex::Box& dom, int d, bool lo)
{
    const bool nodal_d = vb.type(d) == amrex::IndexType::NODE;
    return lo ? vb.smallEnd(d) == dom.smallEnd(d) : vb.bigEnd(d) == (nodal_d ? dom.bigEnd(d) + 1 : dom.bigEnd(d));
}

} // namespace steer::bc_detail

#endif
