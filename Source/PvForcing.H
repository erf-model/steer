#ifndef STEER_PV_FORCING_H_
#define STEER_PV_FORCING_H_

// How PV panels act on momentum (PvArray.H has the geometry; docs/pv_arrays.rst):
//
// - a blocked face (PvArray::blocked(d) = 1: a panel cuts the link between its two cells' centroids) is a fixed
//   row, u_d = 0: R = u and the identity in the implicit rows, d = 0 in SIMPLEC, as the faces of buildings
//   (BuildingForcing.H). Its mass flux is closed (Mesh::set_open_faces with the blocked faces as the solid part), so
//   the pressure correction sees no flux through a panel. A blocked face is never on a domain face that is not
//   periodic, nor on the ground (the panels' clearance is > 0), so no row of the boundary conditions is replaced.
// - the viscous flux of a velocity component through a blocked face normal to another direction is closed, in
//   the residual and in the implicit couplings: the panel's stress below replaces the shear across it.
// - each cell a panel passes through (PvArray::cells() area A > 0) takes the wall stress of the panel's two faces:
//     u_t = U - (n . U) n,   u* = kappa |u_t| / ln(d / z0),   d = max(Delta_n / 2, 10 z0),
//     S = -r u_t,   r = 2 A u*^2 / (V |u_t|),
//   U the cell's velocity (each component the mean of its two faces, a blocked face and the ground's w left out:
//   open_face_mean), n
//   the normal of the panel with the largest area in the cell, Delta_n = |n_x| dx + |n_y| dy + |n_z| dz the
//   cell's thickness along n (dz = J dzeta), V = J dx dy dzeta, z0 = pv.z0. The factor 2 counts the panel's two
//   faces, which share the cell's one velocity. Each cell gives its stress to its open faces of component c with
//   their weights h in the cell's mean (pv_face_weight: 1/2 with both faces open, 1 when the other face is blocked,
//   0 on a blocked face), so the faces that move take the cell's whole stress:
//     S_c = -sum_cells r h (u_c - n_c (n . U)),
//   and a_P gains its derivative with r and n frozen, sum r h (1 - n_c^2 h). r stays out of the
//   local pseudo-time step. |u_t| below kPvMinSpeed does not divide the rate: u*^2 / |u_t| is finite at rest.
// - the heat rate of the same law on both faces (PvHeat.H, pv.theta_mode), kept with the rates:
//     lambda = 2 A u*_h / (V ln(d / z0)) kappa,   u*_h = kappa max(|u_t|, kPvMinSpeed) / ln(d / z0),
//   d as above, so R_theta gains lambda (theta - theta_p) for a panel at theta_p (the form 7 heat of buildings,
//   BuildingTheta.H, neutral). The speed is floored as the rate's denominator: at rest the panel still exchanges
//   heat, as at 1e-3 m/s (no free convection otherwise).
// - k does not see the panels in this version (no wall value of k): its diffusive flux crosses a panel; its
//   convective flux through it is 0 with the mass flux. theta sees them only with pv.theta_mode (PvHeat.H).
//
// Areas and normals are those of (x, y, eta), eta the height above the ground (PvArray.H): on a slope they
// differ from the physical ones by the slope's cosine.

#include "PvArray.H"

#include <AMReX_Geometry.H>
#include <AMReX_MultiFab.H>

#include <array>

namespace steer {

//! The components of PvForcing::rate(): the rate r (1/s), n . U at the cell (m/s), u*^2 (m^2/s^2), and the heat rate
//! lambda (1/s, PvHeat.H).
enum PvRateComp { kPvRate = 0, kPvNormalSpeed, kPvUstar2, kPvHeatRate, kNumPvRates };

//! Speeds below this do not divide the rate (m/s), as kBuildingMinSpeed for buildings.
inline constexpr amrex::Real kPvMinSpeed = amrex::Real(1.0e-3);

//! The panels' u*^2 at a cell: the log law at the tangential speed ut and the distance d (floored at 10 z0).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pv_ustar2 (amrex::Real ut, amrex::Real d, amrex::Real z0, amrex::Real kappa) noexcept
{
    const amrex::Real us = kappa * ut / std::log(amrex::max(d, amrex::Real(10) * z0) / z0);
    return us * us;
}

//! The rate r = 2 A u*^2 / (V max(ut, umin)) of a cell with panel area A and volume V.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pv_rate (amrex::Real area, amrex::Real vol, amrex::Real ut, amrex::Real us2, amrex::Real umin) noexcept
{
    return amrex::Real(2) * area * us2 / (vol * amrex::max(ut, umin));
}

//! The heat rate lambda = 2 A kappa^2 max(ut, umin) / (V ln^2(d / z0)) of a cell (d floored at 10 z0): both faces'
//! form 7 heat exchange, theta* = kappa (theta - theta_p) / ln(d / z0), times u*_h at the floored speed, over V.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pv_heat_rate (amrex::Real area, amrex::Real vol, amrex::Real ut, amrex::Real d, amrex::Real z0, amrex::Real kappa,
                          amrex::Real umin) noexcept
{
    const amrex::Real l = std::log(amrex::max(d, amrex::Real(10) * z0) / z0);
    return amrex::Real(2) * area * kappa * kappa * amrex::max(ut, umin) / (vol * l * l);
}

//! A face's weight in its cell's mean of a component (open_face_mean): self and other the weights (1 open, 0 blocked)
//! of the face and of the cell's other face of that component: 1/2 with both open, 1 when the other is blocked, 0 on
//! a blocked face.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pv_face_weight (amrex::Real self, amrex::Real other) noexcept
{
    return self / amrex::max(self + other, amrex::Real(1));
}

//! One cell's sink on a face of component c: r (x - n_c (n . U)), x the face's value (PvForcing::add_sink gives it
//! the face's weight in the cell, pv_face_weight).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pv_cell_sink (amrex::Real rate, amrex::Real nc, amrex::Real normal_speed, amrex::Real x) noexcept
{
    return rate * (x - nc * normal_speed);
}

//! The momentum terms of one level's panels.
class PvForcing
{
public:
    //! From the geometry (pv.active()) and pv.z0. detJ: the mesh's, with one ghost layer. Both must outlive this object.
    void build (const PvArray& pv, const PvOptions& opt, const amrex::Geometry& geom, const amrex::MultiFab& detJ);

    [[nodiscard]] bool active () const { return m_pv != nullptr; }
    [[nodiscard]] const PvArray& geometry () const { return *m_pv; }
    //! The rates of the last update (PvRateComp), one ghost layer (periodic images, else 0).
    [[nodiscard]] const amrex::MultiFab& rate () const { return m_rate; }
    //! The faces' weights of component c in the cells' means: 0 on a blocked face and on the ground's w, else 1; one
    //! ghost layer (periodic images, else 1).
    [[nodiscard]] const amrex::MultiFab& weight (int c) const { return m_weight[static_cast<std::size_t>(c)]; }
    //! The cells with a panel, and those among them whose distance Delta_n / 2 is below 10 z0 (all ranks).
    [[nodiscard]] amrex::Long panel_cells () const { return m_cells; }
    [[nodiscard]] amrex::Long cells_below_floor () const { return m_below_floor; }

    //! The rates at the state (u, v, w on their faces; valid faces read).
    void update (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w);
    //! R_c += 1/2 sum over the row's two cells of r (q_c - n_c (n . U)), with the rates of update.
    void add_sink (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w, amrex::MultiFab& Ru,
                   amrex::MultiFab& Rv, amrex::MultiFab& Rw) const;
    //! G[c][d] *= the open part of the d-faces of the two cells of c's row, for d != c. open[d]: Mesh::open_fraction(d).
    void close_viscous_fluxes (const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open,
                               amrex::Array<amrex::Array<amrex::MultiFab, AMREX_SPACEDIM>, AMREX_SPACEDIM>& G) const;
    //! R_c = q_c on the blocked faces (last: they replace every other row).
    void apply_rows (const amrex::MultiFab& u, const amrex::MultiFab& v, const amrex::MultiFab& w, amrex::MultiFab& Ru,
                     amrex::MultiFab& Rv, amrex::MultiFab& Rw) const;
    //! Component c's rows: a_P gains the sink's derivative, the couplings through blocked faces go, and the blocked
    //! faces become identity rows.
    void add_to_implicit (int c, const amrex::Array<const amrex::MultiFab*, AMREX_SPACEDIM>& open, amrex::MultiFab& A) const;
    //! mask = 1 on the blocked faces of component c as well.
    void add_fixed_rows (int c, amrex::MultiFab& mask) const;

private:
    const PvArray* m_pv{nullptr};
    amrex::Geometry m_geom;
    const amrex::MultiFab* m_detJ{nullptr};
    amrex::Real m_z0{1.0e-4};
    amrex::MultiFab m_rate;
    std::array<amrex::MultiFab, 3> m_weight;   //!< weight(c)
    amrex::Long m_cells{0}, m_below_floor{0};
};

} // namespace steer

#endif
