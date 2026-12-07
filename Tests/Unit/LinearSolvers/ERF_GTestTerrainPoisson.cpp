#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include <ERF_TerrainPoisson_3D_K.H>

#ifdef ERF_USE_FFT
#include <AMReX_GMRES.H>
#include <AMReX_MultiFab.H>
#include <ERF_TerrainPoisson.H>
#include <ERF_Utils.H>
#endif

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>

using namespace amrex;

// The terrain Poisson operator that FFT-preconditioned GMRES applies on a terrain-fitted
// mesh (erf-model/ERF#4272).  A Neumann face of the solve region -- a coarse/fine face of a
// refined level, or a wall or inflow face of the domain -- used to get an even mirror of
// the solution in its ghost cell only.  That zeroes the normal-gradient part of the face
// flux but not the terrain cross term (h_xi/h_zeta times the vertical difference), so on
// sloping terrain the operator let flux through the face: the sum of dJ * (A x) over the
// region is then not zero, a right-hand side with zero dJ-weighted mean (what ERF hands the
// solver) is outside the operator's range, and GMRES cannot converge.
// The operator now sets the whole flux through those faces to zero; the tests below keep the
// mask-free form of terrpoisson_adotx (zf = 0) as the earlier operator to compare against.

namespace {

Real tol (Real scale) { return scale * (sizeof(Real) == 8 ? Real(1.e-12) : Real(1.e-4)); }

constexpr int NX = 8, NY = 6, NZ = 6;
constexpr Real DX = Real(80.0), DY = Real(60.0), DZ = Real(40.0);
constexpr Real ZTOP = NZ * DZ;

// A hill off the center on a tilted plane: the terrain slopes, in x and in y, at every
// lateral face of the region
AMREX_GPU_HOST_DEVICE inline Real terrain (Real x, Real y, Real hmax)
{
    const Real xr = (x - Real(250.0)) / Real(300.0);
    const Real yr = (y - Real(200.0)) / Real(250.0);
    return hmax * (Real(1.0) / (Real(1.0) + xr*xr + yr*yr) + Real(0.05) * x / DX + Real(0.02) * y / DY);
}

// A smooth field that varies in every direction
inline Real field (int i, int j, int k)
{
    return std::sin(Real(0.7)*Real(i) + Real(0.3)) * std::cos(Real(0.5)*Real(j) - Real(0.2))
         + Real(0.3) * std::cos(Real(0.9)*Real(k) + Real(0.1)*Real(i*j)) + Real(0.05) * Real(i + 2*j - k);
}

// One region of NX x NY x NZ cells with the metrics ERF builds (make_J, make_areas) on
// host-accessible memory, and the ghost cells that TerrainPoisson::apply_bcs fills: an even
// mirror on the lateral faces, and linear extrapolation below the bottom and above the top
// (x first, then y, then z, as apply_bcs does).
struct Region
{
    int K0;  // the region's lowest cell; above 0 its bottom is a coarse/fine face
    Box cells;
    FArrayBox zp, ax, ay, az, dJ, x, y;
    FArrayBox mf_ux, mf_vy;   // map factors m_x on x-faces and m_y on y-faces (2D)
    bool use_mf = false;      // pass them to the operator (else null, i.e. one)
    Dim3 dlo, dhi;

    explicit Region (Real hmax, int k0 = 0)
        : K0(k0),
          cells(IntVect(0, 0, k0), IntVect(NX-1, NY-1, k0+NZ-1)),
          zp(grow(convert(cells, IntVect(1)), 2), 1, The_Pinned_Arena()),
          ax(grow(surroundingNodes(cells, 0), 1), 1, The_Pinned_Arena()),
          ay(grow(surroundingNodes(cells, 1), 1), 1, The_Pinned_Arena()),
          az(grow(surroundingNodes(cells, 2), 1), 1, The_Pinned_Arena()),
          dJ(grow(cells, 1), 1, The_Pinned_Arena()),
          x(grow(cells, 1), 1, The_Pinned_Arena()),
          y(cells, 1, The_Pinned_Arena()),
          mf_ux(grow(Box(IntVect(0,0,0), IntVect(NX,NY-1,0)), IntVect(1,1,0)), 1, The_Pinned_Arena()),
          mf_vy(grow(Box(IntVect(0,0,0), IntVect(NX-1,NY,0)), IntVect(1,1,0)), 1, The_Pinned_Arena()),
          dlo{0, 0, k0}, dhi{NX-1, NY-1, k0+NZ-1}
    {
        auto z = zp.array();
        const Box& nb = zp.box();
        for (int k = nb.smallEnd(2); k <= nb.bigEnd(2); ++k) {
        for (int j = nb.smallEnd(1); j <= nb.bigEnd(1); ++j) {
        for (int i = nb.smallEnd(0); i <= nb.bigEnd(0); ++i) {
            const Real h = terrain(Real(i)*DX, Real(j)*DY, hmax);
            const Real zeta = Real(k) * DZ;
            z(i,j,k) = zeta + h * (Real(1.0) - zeta / ZTOP);   // basic terrain following
        }}}
        const Real dzinv = Real(1.0) / DZ;
        auto a = ax.array();
        for (int k = ax.box().smallEnd(2); k <= ax.box().bigEnd(2); ++k) {
        for (int j = ax.box().smallEnd(1); j <= ax.box().bigEnd(1); ++j) {
        for (int i = ax.box().smallEnd(0); i <= ax.box().bigEnd(0); ++i) {
            a(i,j,k) = Real(0.5) * dzinv * (z(i,j,k+1) + z(i,j+1,k+1) - z(i,j,k) - z(i,j+1,k));
        }}}
        auto b = ay.array();
        for (int k = ay.box().smallEnd(2); k <= ay.box().bigEnd(2); ++k) {
        for (int j = ay.box().smallEnd(1); j <= ay.box().bigEnd(1); ++j) {
        for (int i = ay.box().smallEnd(0); i <= ay.box().bigEnd(0); ++i) {
            b(i,j,k) = Real(0.5) * dzinv * (z(i,j,k+1) + z(i+1,j,k+1) - z(i,j,k) - z(i+1,j,k));
        }}}
        az.setVal<RunOn::Host>(Real(1.0));
        auto J = dJ.array();
        for (int k = dJ.box().smallEnd(2); k <= dJ.box().bigEnd(2); ++k) {
        for (int j = dJ.box().smallEnd(1); j <= dJ.box().bigEnd(1); ++j) {
        for (int i = dJ.box().smallEnd(0); i <= dJ.box().bigEnd(0); ++i) {
            J(i,j,k) = Real(0.25) * dzinv * (z(i,j,k+1) + z(i+1,j,k+1) + z(i,j+1,k+1) + z(i+1,j+1,k+1)
                                            -z(i,j,k  ) - z(i+1,j,k  ) - z(i,j+1,k  ) - z(i+1,j+1,k  ));
        }}}
    }

    // Map factors m_x on the x-faces and m_y on the y-faces: one value m, or (vary) ones that
    // vary in x and y and differ from each other
    void set_mapfac (Real m, bool vary = false)
    {
        use_mf = true;
        auto u = mf_ux.array();
        auto v = mf_vy.array();
        for (int j = mf_ux.box().smallEnd(1); j <= mf_ux.box().bigEnd(1); ++j) {
        for (int i = mf_ux.box().smallEnd(0); i <= mf_ux.box().bigEnd(0); ++i) {
            u(i,j,0) = (!vary) ? m : Real(1.1) + Real(0.2)*std::sin(Real(0.6)*Real(i) + Real(0.3)*Real(j));
        }}
        for (int j = mf_vy.box().smallEnd(1); j <= mf_vy.box().bigEnd(1); ++j) {
        for (int i = mf_vy.box().smallEnd(0); i <= mf_vy.box().bigEnd(0); ++i) {
            v(i,j,0) = (!vary) ? m : Real(0.9) + Real(0.15)*std::cos(Real(0.4)*Real(i) - Real(0.5)*Real(j));
        }}
    }
    Array4<Real const> mfu () const { return use_mf ? mf_ux.const_array() : Array4<Real const>{}; }
    Array4<Real const> mfv () const { return use_mf ? mf_vy.const_array() : Array4<Real const>{}; }

    // top_mirror: the ghost above the top as before erf-model/ERF#5522, an even mirror
    void set_field (bool constant, bool top_mirror = false)
    {
        auto f = x.array();
        for (int k = K0; k < K0+NZ; ++k) {
        for (int j = 0; j < NY; ++j) {
        for (int i = 0; i < NX; ++i) {
            f(i,j,k) = constant ? Real(3.5) : field(i,j,k);
        }}}
        // ghost cells, in the order of TerrainPoisson::apply_bcs
        for (int k = K0; k < K0+NZ; ++k) {
        for (int j = 0; j < NY; ++j) {
            f(-1,j,k) = f(0,j,k);   f(NX,j,k) = f(NX-1,j,k);
        }}
        for (int k = K0; k < K0+NZ; ++k) {
        for (int i = -1; i <= NX; ++i) {
            f(i,-1,k) = f(i,0,k);   f(i,NY,k) = f(i,NY-1,k);
        }}
        // the ghosts below the bottom and above the top are extrapolated linearly, as apply_bcs
        // does (#5507, #5522)
        for (int j = -1; j <= NY; ++j) {
        for (int i = -1; i <= NX; ++i) {
            f(i,j,K0-1) = Real(2.0)*f(i,j,K0) - f(i,j,K0+1);
            f(i,j,K0+NZ) = top_mirror ? f(i,j,K0+NZ-1) : Real(2.0)*f(i,j,K0+NZ-1) - f(i,j,K0+NZ-2);
        }}
    }

    // A x as TerrainPoisson::apply does it with face mask zf (0 = the old operator)
    void apply (int zf)
    {
        auto ya = y.array();
        auto xa = x.const_array();
        auto zpa = zp.const_array(); auto axa = ax.const_array(); auto aya = ay.const_array();
        auto aza = az.const_array(); auto dJa = dJ.const_array();
        for (int k = K0; k < K0+NZ; ++k) {
        for (int j = 0; j < NY; ++j) {
        for (int i = 0; i < NX; ++i) {
            terrpoisson_adotx(i, j, k, ya, xa, axa, aya, aza, dJa, zpa,
                              Real(1.0)/DX, Real(1.0)/DY, Real(1.0)/DZ, dlo, dhi, zf, mfu(), mfv());
        }}}
    }

    // The same operator assembled independently, face by face from terrpoisson_flux_x/y/z
    // (which take the mask for the slope terms at the z-faces and for the z-face fluxes next
    // to a masked x- or y-face) with the masked faces' fluxes set to zero, into yref
    void assemble (int zf, FArrayBox& yref) const
    {
        auto ya = yref.array();
        auto xa = x.const_array();
        auto zpa = zp.const_array(); auto axa = ax.const_array(); auto aya = ay.const_array();
        auto aza = az.const_array(); auto J = dJ.const_array();
        const Real dxi = Real(1.0)/DX, dyi = Real(1.0)/DY, dzi = Real(1.0)/DZ;
        for (int k = K0; k < K0+NZ; ++k) {
        for (int j = 0; j < NY; ++j) {
        for (int i = 0; i < NX; ++i) {
            Real fxl = terrpoisson_flux_x(i  ,j,k,xa,zpa,dxi,dlo,dhi,zf);
            Real fxh = terrpoisson_flux_x(i+1,j,k,xa,zpa,dxi,dlo,dhi,zf);
            Real fyl = terrpoisson_flux_y(i,j  ,k,xa,zpa,dyi,dlo,dhi,zf);
            Real fyh = terrpoisson_flux_y(i,j+1,k,xa,zpa,dyi,dlo,dhi,zf);
            Real fzl = terrpoisson_flux_z(i,j,k  ,xa,zpa,dxi,dyi,mfu(),mfv(),dlo,dhi,zf);
            Real fzh = terrpoisson_flux_z(i,j,k+1,xa,zpa,dxi,dyi,mfu(),mfv(),dlo,dhi,zf);
            if ((zf & tp_face_xlo) && i == 0)    { fxl = 0; }
            if ((zf & tp_face_xhi) && i == NX-1) { fxh = 0; }
            if ((zf & tp_face_ylo) && j == 0)    { fyl = 0; }
            if ((zf & tp_face_yhi) && j == NY-1) { fyh = 0; }
            if ((zf & tp_face_zlo) && k == K0 && K0 > 0) { fzl = 0; }
            if ((zf & tp_face_zhi) && k == K0+NZ-1) { fzh = 0; }
            // A x = -div(flux) / J
            ya(i,j,k) = -( (axa(i+1,j,k)*fxh - axa(i,j,k)*fxl) * dxi
                          +(aya(i,j+1,k)*fyh - aya(i,j,k)*fyl) * dyi
                          +(aza(i,j,k+1)*fzh - aza(i,j,k)*fzl) * dzi ) / J(i,j,k);
        }}}
    }

    // sum of dJ * (A x) * cell volume over the region, and the sum of its magnitudes
    std::pair<Real,Real> weighted_sum () const
    {
        auto ya = y.const_array(); auto J = dJ.const_array();
        Real s = 0, sa = 0;
        for (int k = K0; k < K0+NZ; ++k) {
        for (int j = 0; j < NY; ++j) {
        for (int i = 0; i < NX; ++i) {
            const Real v = J(i,j,k) * ya(i,j,k) * DX * DY * DZ;
            s += v; sa += std::abs(v);
        }}}
        return {s, sa};
    }
};

// The mask of TerrainPoisson on a walled region: every face that ERF solves with a Neumann
// condition, four lateral faces and the top (the ground flux is zero in both operators), and
// the extrapolated ghost cells at the bottom and at the top
constexpr int ALL_NEUMANN = tp_face_xlo | tp_face_xhi | tp_face_ylo | tp_face_yhi | tp_face_zhi
                          | tp_ext_zlo | tp_ext_zhi;

} // namespace

// With zero flux through every Neumann face the operator is a sum of flux differences
// that telescopes to nothing: sum dJ (A x) dV = 0 for any x (the discrete Gauss theorem,
// with dJ the operator's left null vector, #3487).  The old operator misses it by the
// terrain cross-term flux through the faces, which the second half recomputes face by face
// from terrpoisson_flux_x/y/z: the leak is that flux and nothing else.
TEST(TerrainPoisson, ZeroFluxOperatorConservesOnSlopes)
{
    Region r(Real(60.0));
    r.set_field(false);

    r.apply(ALL_NEUMANN);
    auto [s_zf, mag_zf] = r.weighted_sum();
    EXPECT_GT(mag_zf, Real(1.0));
    EXPECT_LE(std::abs(s_zf), tol(mag_zf)) << "sum dJ A x = " << s_zf << " of " << mag_zf;

    r.apply(0);
    auto [s_old, mag_old] = r.weighted_sum();
    // Measured: about 2 % of the magnitude sum on this hill; the old operator is not conservative
    EXPECT_GT(std::abs(s_old), Real(1.e-3) * mag_old) << "sum dJ A x = " << s_old << " of " << mag_old;

    // The leak is the flux the mirror leaves on the region's Neumann faces
    auto xa = r.x.const_array(); auto zpa = r.zp.const_array();
    auto axa = r.ax.const_array(); auto aya = r.ay.const_array(); auto aza = r.az.const_array();
    Real leak = 0;
    for (int k = 0; k < NZ; ++k) {
    for (int j = 0; j < NY; ++j) {
        leak += -axa(NX,j,k) * terrpoisson_flux_x(NX,j,k,xa,zpa,Real(1.0)/DX) * DY * DZ
                +axa(0 ,j,k) * terrpoisson_flux_x(0 ,j,k,xa,zpa,Real(1.0)/DX) * DY * DZ;
    }}
    for (int k = 0; k < NZ; ++k) {
    for (int i = 0; i < NX; ++i) {
        leak += -aya(i,NY,k) * terrpoisson_flux_y(i,NY,k,xa,zpa,Real(1.0)/DY) * DX * DZ
                +aya(i,0 ,k) * terrpoisson_flux_y(i,0 ,k,xa,zpa,Real(1.0)/DY) * DX * DZ;
    }}
    for (int j = 0; j < NY; ++j) {
    for (int i = 0; i < NX; ++i) {
        leak += -aza(i,j,NZ) * terrpoisson_flux_z(i,j,NZ,xa,zpa,Real(1.0)/DX,Real(1.0)/DY) * DX * DY;
    }}
    EXPECT_NEAR(s_old, leak, tol(Real(10.0) * mag_old));
}

// Next to one masked face, the zero-flux form differs from the old operator by that face's
// flux and by that face's part of the z-face fluxes of the same cells (erf-model/ERF#5522),
// and by nothing else; both are not zero on the slope (the comparison is not vacuous).
TEST(TerrainPoisson, OnlyTheMaskedFaceChanges)
{
    Region r(Real(60.0));
    r.set_field(false);
    r.apply(0);
    FArrayBox y_old(r.cells, 1, The_Pinned_Arena());
    y_old.copy<RunOn::Host>(r.y);
    const int zf = tp_face_xlo;
    r.apply(zf);

    auto xa = r.x.const_array(); auto zpa = r.zp.const_array();
    auto axa = r.ax.const_array(); auto aza = r.az.const_array(); auto J = r.dJ.const_array();
    auto yo = y_old.const_array(); auto yn = r.y.const_array();
    const Real dxi = Real(1.0)/DX, dyi = Real(1.0)/DY, dzi = Real(1.0)/DZ;
    // the change of the z-face flux at (0,j,k) that the mask makes; the ground flux is zero
    auto dfz = [&] (int j, int k) {
        if (k == 0) { return Real(0.0); }
        return terrpoisson_flux_z(0,j,k,xa,zpa,dxi,dyi,{},{},r.dlo,r.dhi,zf)
             - terrpoisson_flux_z(0,j,k,xa,zpa,dxi,dyi);
    };
    Real dfz_max = 0;
    for (int k = 0; k < NZ; ++k) {
    for (int j = 0; j < NY; ++j) {
        const Real f = terrpoisson_flux_x(0,j,k,xa,zpa,dxi);
        EXPECT_GT(std::abs(f), Real(1.e-6)) << "no cross-term flux at (0," << j << "," << k << ")";
        const Real expected = yo(0,j,k) - axa(0,j,k) * f * dxi / J(0,j,k)
                            - (aza(0,j,k+1) * dfz(j,k+1) - aza(0,j,k) * dfz(j,k)) * dzi / J(0,j,k);
        dfz_max = amrex::max(dfz_max, std::abs(dfz(j,k+1)));
        EXPECT_NEAR(yn(0,j,k), expected, tol(Real(10.0) * std::abs(yo(0,j,k)) + std::abs(f)));
        for (int i = 1; i < NX; ++i) {
            EXPECT_EQ(yn(i,j,k), yo(i,j,k)) << "cell (" << i << "," << j << "," << k << ") changed";
        }
    }}
    EXPECT_GT(dfz_max, Real(1.e-6)) << "the mask does not change the z-face fluxes next to the face";
}

// terrpoisson_adotx sets the masked faces' fluxes to zero in its own (inlined) stencil.
// Assembled independently from terrpoisson_flux_x/y/z with those fluxes set to zero, the
// operator must be the same at every cell, with and without masked faces.
TEST(TerrainPoisson, ZeroFluxFormMatchesFaceByFaceAssembly)
{
    Region r(Real(60.0));
    r.set_field(false);
    FArrayBox yref(r.cells, 1, The_Pinned_Arena());
    for (int zf : {0, ALL_NEUMANN, int(tp_face_xlo | tp_face_yhi), int(tp_ext_zlo), int(tp_ext_zhi | tp_face_zhi)}) {
        r.apply(zf);
        r.assemble(zf, yref);
        auto ya = r.y.const_array(); auto yr = yref.const_array();
        for (int k = 0; k < NZ; ++k) {
        for (int j = 0; j < NY; ++j) {
        for (int i = 0; i < NX; ++i) {
            EXPECT_NEAR(ya(i,j,k), yr(i,j,k), tol(Real(100.0) * (std::abs(yr(i,j,k)) + Real(1.e-3))))
                << "mask " << zf << ", cell (" << i << "," << j << "," << k << ")";
        }}}
    }
}

// On flat terrain the cross term is zero, the mirror already gives zero flux, and the two
// operators agree bit for bit: the old one with mirrored ghost cells (the bottom ghost enters
// only the cross term), and the zero-flux one with the ghost cells of apply_bcs.  A constant
// is in the null space of the zero-flux operator.
TEST(TerrainPoisson, FlatTerrainAndConstants)
{
    Region flat(Real(0.0));
    flat.set_field(false, true);
    flat.apply(0);
    FArrayBox y_old(flat.cells, 1, The_Pinned_Arena());
    y_old.copy<RunOn::Host>(flat.y);
    flat.set_field(false);
    flat.apply(ALL_NEUMANN);
    auto yo = y_old.const_array(); auto yn = flat.y.const_array();
    for (int k = 0; k < NZ; ++k) {
    for (int j = 0; j < NY; ++j) {
    for (int i = 0; i < NX; ++i) {
        EXPECT_EQ(yn(i,j,k), yo(i,j,k)) << "cell (" << i << "," << j << "," << k << ")";
    }}}

    Region hill(Real(60.0));
    hill.set_field(true);
    hill.apply(ALL_NEUMANN);
    auto yc = hill.y.const_array();
    for (int k = 0; k < NZ; ++k) {
    for (int j = 0; j < NY; ++j) {
    for (int i = 0; i < NX; ++i) {
        EXPECT_NEAR(yc(i,j,k), Real(0.0), tol(Real(1.0)));
    }}}
}

// A refined region that starts above the ground (its bottom is a coarse/fine face) and stops
// below the top: with zero flux through all six faces the operator conserves again; leaving
// the bottom face out of the mask leaks through it, and the face-by-face assembly agrees.
TEST(TerrainPoisson, RegionAboveTheGroundConserves)
{
    Region r(Real(60.0), 3);
    r.set_field(false);
    const int all = ALL_NEUMANN | tp_face_zlo;
    r.apply(all);
    auto [s_zf, mag_zf] = r.weighted_sum();
    EXPECT_GT(mag_zf, Real(1.0));
    EXPECT_LE(std::abs(s_zf), tol(mag_zf)) << "sum dJ A x = " << s_zf << " of " << mag_zf;

    r.apply(ALL_NEUMANN);
    auto [s_open, mag_open] = r.weighted_sum();
    EXPECT_GT(std::abs(s_open), Real(1.e-3) * mag_open) << "sum dJ A x = " << s_open;

    FArrayBox yref(r.cells, 1, The_Pinned_Arena());
    r.apply(all);
    r.assemble(all, yref);
    auto ya = r.y.const_array(); auto yr = yref.const_array();
    for (int k = r.K0; k < r.K0+NZ; ++k) {
    for (int j = 0; j < NY; ++j) {
    for (int i = 0; i < NX; ++i) {
        EXPECT_NEAR(ya(i,j,k), yr(i,j,k), tol(Real(100.0) * (std::abs(yr(i,j,k)) + Real(1.e-3))));
    }}}
}

#ifdef ERF_USE_FFT
namespace {

// Height of node level k: uniform, or (ratio != 1) each layer ratio times the one below
AMREX_GPU_HOST_DEVICE inline Real level (int k, Real ratio)
{
    return (ratio == Real(1.0)) ? Real(k) * DZ
                                : DZ * (std::pow(ratio, Real(k)) - Real(1.0)) / (ratio - Real(1.0));
}

// Node heights of the hill (a free function: CUDA does not allow a device lambda in a constructor).
// With flat_top the hill's shape decays to nothing at the top, as ERF's terrain-following meshes
// do; otherwise half of it is left there, so the top face slopes too.  ratio stretches the mesh
// in z; the ghost nodes follow the same mapping.
void fill_heights (MultiFab& zp, bool flat_top, Real ratio)
{
    const Real decay = flat_top ? Real(1.0) : Real(0.5);
    const Real ztop = level(NZ, ratio);
    for (MFIter mfi(zp); mfi.isValid(); ++mfi) {
        auto z = zp.array(mfi);
        ParallelFor(mfi.fabbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real h = terrain(Real(i)*DX, Real(j)*DY, Real(60.0));
            const Real zeta = level(k, ratio);
            z(i,j,k) = zeta + h * (Real(1.0) - decay * zeta / ztop);
        });
    }
}

// The same hill on a MultiFab split into boxes, with the metrics from make_J/make_areas,
// and a TerrainPoisson on a region with slip walls on every side
struct ClassCase
{
    Geometry geom;
    BoxArray ba;
    DistributionMapping dm;
    MultiFab zp, ax, ay, az, dJ;
    Array<std::string,2*AMREX_SPACEDIM> bcs;
    Gpu::DeviceVector<Real> dz_d;

    // k0 > 0 puts the region's bottom above the ground, as on a refined level; ratio != 1
    // stretches the mesh in z
    explicit ClassCase (bool flat_top = true, int k0 = 0, Real ratio = Real(1.0))
    {
        const Box domain(IntVect(0, 0, k0), IntVect(NX-1, NY-1, k0+NZ-1));
        RealBox rb({Real(0.0), Real(0.0), k0*DZ}, {NX*DX, NY*DY, (k0+NZ)*DZ});
        geom.define(domain, rb, 0, {0, 0, 0});
        ba.define(domain);
        ba.maxSize(IntVect(4, 3, NZ));
        dm.define(ba);
        zp.define(convert(ba, IntVect(1)), dm, 1, 2);
        ax.define(convert(ba, IntVect(1,0,0)), dm, 1, 1);
        ay.define(convert(ba, IntVect(0,1,0)), dm, 1, 1);
        az.define(convert(ba, IntVect(0,0,1)), dm, 1, 1);
        dJ.define(ba, dm, 1, 1);
        fill_heights(zp, flat_top, ratio);
        make_J(geom, zp, dJ);
        make_areas(geom, zp, ax, ay, az);
        for (auto& s : bcs) { s = "SlipWall"; }
        dz_d.resize(k0+NZ);
        Gpu::HostVector<Real> dz_h(k0+NZ, DZ);
        for (int k = 0; k < k0+NZ; ++k) { dz_h[k] = level(k+1, ratio) - level(k, ratio); }
        Gpu::copy(Gpu::hostToDevice, dz_h.begin(), dz_h.end(), dz_d.begin());
        Gpu::streamSynchronize();
    }

    void set_field (MultiFab& phi) const
    {
        for (MFIter mfi(phi); mfi.isValid(); ++mfi) {
            auto f = phi.array(mfi);
            ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                f(i,j,k) = std::sin(Real(0.7)*Real(i) + Real(0.3)) * std::cos(Real(0.5)*Real(j) - Real(0.2))
                         + Real(0.3) * std::cos(Real(0.9)*Real(k) + Real(0.1)*Real(i*j))
                         + Real(0.05) * Real(i + 2*j - k);
            });
        }
    }
};

// The earlier operator on the same region, for comparison: terrpoisson_adotx without masked
// faces (zf = 0), with the ghost cells of x filled as TerrainPoisson fills them
void apply_unmasked (ClassCase const& c, TerrainPoisson& tp, MultiFab& x, MultiFab& y)
{
    tp.apply_bcs(x);
    auto const& dxinv = c.geom.InvCellSizeArray();
    auto const& xa = x.const_arrays();
    auto const& ya = y.arrays();
    auto const& zpa = c.zp.const_arrays();
    auto const& axa = c.ax.const_arrays();
    auto const& aya = c.ay.const_arrays();
    auto const& aza = c.az.const_arrays();
    auto const& dJa = c.dJ.const_arrays();
    ParallelFor(y, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    {
        terrpoisson_adotx(i, j, k, ya[b], xa[b], axa[b], aya[b], aza[b], dJa[b], zpa[b],
                          dxinv[0], dxinv[1], dxinv[2]);
    });
    Gpu::streamSynchronize();
}

// terrpoisson_flux_x/y/z on every face, none set to zero.  The mask zf enters their slope terms
// at the z-faces and the z-face fluxes next to a masked x- or y-face (0: the kernels' defaults).
void fluxes_unmasked (ClassCase const& c, TerrainPoisson& tp, MultiFab& x, Array<MultiFab,AMREX_SPACEDIM>& f,
                      int zf)
{
    tp.apply_bcs(x);
    const Dim3 dlo = lbound(c.geom.Domain());
    const Dim3 dhi = ubound(c.geom.Domain());
    auto const& dxinv = c.geom.InvCellSizeArray();
    auto const& xa = x.const_arrays();
    auto const& zpa = c.zp.const_arrays();
    auto const& fx = f[0].arrays();
    auto const& fy = f[1].arrays();
    auto const& fz = f[2].arrays();
    ParallelFor(f[0], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    { fx[b](i,j,k) = terrpoisson_flux_x(i,j,k,xa[b],zpa[b],dxinv[0],dlo,dhi,zf); });
    ParallelFor(f[1], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    { fy[b](i,j,k) = terrpoisson_flux_y(i,j,k,xa[b],zpa[b],dxinv[1],dlo,dhi,zf); });
    ParallelFor(f[2], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    { fz[b](i,j,k) = terrpoisson_flux_z(i,j,k,xa[b],zpa[b],dxinv[0],dxinv[1],{},{},dlo,dhi,zf); });
    Gpu::streamSynchronize();
}

// phi = z, the physical height of the cell centers (the mean of the eight corner heights)
void fill_cell_heights (MultiFab const& zp, MultiFab& x)
{
    for (MFIter mfi(x); mfi.isValid(); ++mfi) {
        auto f = x.array(mfi);
        auto z = zp.const_array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            f(i,j,k) = Real(0.125) * ( z(i,j,k  ) + z(i+1,j,k  ) + z(i,j+1,k  ) + z(i+1,j+1,k  )
                                     + z(i,j,k+1) + z(i+1,j,k+1) + z(i,j+1,k+1) + z(i+1,j+1,k+1) );
        });
    }
    Gpu::streamSynchronize();
}

// The x- and y-fluxes with the ground ghost that apply_bcs used to fill: an even mirror
void fluxes_with_ground_mirror (ClassCase const& c, TerrainPoisson& tp, MultiFab& x,
                                Array<MultiFab,AMREX_SPACEDIM>& f)
{
    tp.apply_bcs(x);
    for (MFIter mfi(x); mfi.isValid(); ++mfi) {
        auto a = x.array(mfi);
        const int kb = c.geom.Domain().smallEnd(2);
        if (mfi.validbox().smallEnd(2) != kb) { continue; }
        Box gb = grow(mfi.validbox(), IntVect(1,1,0));
        gb.setSmall(2, kb); gb.setBig(2, kb);
        ParallelFor(gb, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        { a(i,j,k-1) = a(i,j,k); });
    }
    Gpu::streamSynchronize();
    auto const& dxinv = c.geom.InvCellSizeArray();
    auto const& xa = x.const_arrays();
    auto const& zpa = c.zp.const_arrays();
    auto const& fx = f[0].arrays();
    auto const& fy = f[1].arrays();
    ParallelFor(f[0], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    { fx[b](i,j,k) = terrpoisson_flux_x(i,j,k,xa[b],zpa[b],dxinv[0]); });
    ParallelFor(f[1], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    { fy[b](i,j,k) = terrpoisson_flux_y(i,j,k,xa[b],zpa[b],dxinv[1]); });
    Gpu::streamSynchronize();
}

// The x- and y-fluxes with an even mirror in the ghost cell above the top (side 1), on top of
// the ghost cells of apply_bcs, and with the kernels' default mask
void fluxes_with_top_mirror (ClassCase const& c, TerrainPoisson& tp, MultiFab& x,
                             Array<MultiFab,AMREX_SPACEDIM>& f)
{
    tp.apply_bcs(x);
    for (MFIter mfi(x); mfi.isValid(); ++mfi) {
        auto a = x.array(mfi);
        const int kt = c.geom.Domain().bigEnd(2);
        if (mfi.validbox().bigEnd(2) != kt) { continue; }
        Box gb = grow(mfi.validbox(), IntVect(1,1,0));
        gb.setSmall(2, kt); gb.setBig(2, kt);
        ParallelFor(gb, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        { a(i,j,k+1) = a(i,j,k); });
    }
    Gpu::streamSynchronize();
    auto const& dxinv = c.geom.InvCellSizeArray();
    auto const& xa = x.const_arrays();
    auto const& zpa = c.zp.const_arrays();
    auto const& fx = f[0].arrays();
    auto const& fy = f[1].arrays();
    ParallelFor(f[0], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    { fx[b](i,j,k) = terrpoisson_flux_x(i,j,k,xa[b],zpa[b],dxinv[0]); });
    ParallelFor(f[1], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept
    { fy[b](i,j,k) = terrpoisson_flux_y(i,j,k,xa[b],zpa[b],dxinv[1]); });
    Gpu::streamSynchronize();
}

// For lateral direction d: the largest |flux| over the faces of cell row krow that are not on
// the walls, and the largest slope of the coordinate surface at z-node knode over the same faces
std::pair<Real,Real> row_flux_and_slope (ClassCase const& c, MultiFab const& f, int d, int krow, int knode)
{
    Real fmax = 0, smax = 0;
    const Real hinv = (d == 0) ? Real(1.0)/DX : Real(1.0)/DY;
    for (MFIter mfi(f); mfi.isValid(); ++mfi) {
        const Box& b = mfi.validbox();
        FArrayBox fh(b, 1, The_Pinned_Arena());
        fh.copy<RunOn::Device>(f[mfi]);
        const Box& zb = c.zp[mfi].box();
        FArrayBox zh(zb, 1, The_Pinned_Arena());
        zh.copy<RunOn::Device>(c.zp[mfi]);
        Gpu::streamSynchronize();
        auto fa = fh.const_array();
        auto z = zh.const_array();
        for (int j = b.smallEnd(1); j <= b.bigEnd(1); ++j) {
        for (int i = b.smallEnd(0); i <= b.bigEnd(0); ++i) {
            const int n = (d == 0) ? i : j;
            if (n == 0 || n == ((d == 0) ? NX : NY)) { continue; }   // zero-flux walls
            const Real s = (d == 0)
                ? Real(0.25) * (z(i+1,j,knode) + z(i+1,j+1,knode) - z(i-1,j,knode) - z(i-1,j+1,knode)) * hinv
                : Real(0.25) * (z(i,j+1,knode) + z(i+1,j+1,knode) - z(i,j-1,knode) - z(i+1,j-1,knode)) * hinv;
            fmax = amrex::max(fmax, std::abs(fa(i,j,krow)));
            smax = amrex::max(smax, std::abs(s));
        }}
    }
    ParallelDescriptor::ReduceRealMax(fmax);
    ParallelDescriptor::ReduceRealMax(smax);
    return std::make_pair(fmax, smax);
}

// The largest |f + 1| of a z-face flux f over the z-faces inside the region (not the bottom,
// not the top): in the cell columns next to a wall (wall = true) or in all the others
Real zflux_error (ClassCase const& c, MultiFab const& fz, bool wall)
{
    Real emax = 0;
    const Box& dom = c.geom.Domain();
    for (MFIter mfi(fz); mfi.isValid(); ++mfi) {
        const Box& b = mfi.validbox();
        FArrayBox fh(b, 1, The_Pinned_Arena());
        fh.copy<RunOn::Device>(fz[mfi]);
        Gpu::streamSynchronize();
        auto fa = fh.const_array();
        for (int k = amrex::max(b.smallEnd(2), dom.smallEnd(2)+1); k <= amrex::min(b.bigEnd(2), dom.bigEnd(2)); ++k) {
        for (int j = b.smallEnd(1); j <= b.bigEnd(1); ++j) {
        for (int i = b.smallEnd(0); i <= b.bigEnd(0); ++i) {
            const bool at_wall = (i == 0 || i == NX-1 || j == 0 || j == NY-1);
            if (at_wall == wall) { emax = amrex::max(emax, std::abs(fa(i,j,k) + Real(1.0))); }
        }}}
    }
    ParallelDescriptor::ReduceRealMax(emax);
    return emax;
}

} // namespace

// The class: its mask names the Neumann faces of the region (not the ground), apply conserves
// (dot product with dJ is zero) where the earlier operator, terrpoisson_adotx without the mask,
// does not, and getFluxes gives zero on those faces and the kernels' fluxes everywhere else.
TEST(TerrainPoisson, ClassMaskApplyAndFluxes)
{
    // A flat top (as ERF's meshes have) and a sloping one, so the top face's mask is exercised too
    for (bool flat_top : {true, false}) {
        ClassCase c(flat_top);
        TerrainPoisson tp(c.geom, c.geom, c.ba, c.dm, c.bcs, c.dz_d, c.ax, c.ay, c.az, c.dJ, &c.zp, false);
        EXPECT_EQ(tp.zeroFluxFaces(), ALL_NEUMANN);

        MultiFab x(c.ba, c.dm, 1, 1), y(c.ba, c.dm, 1, 0);
        c.set_field(x);
        tp.apply(y, x);
        const Real s_zf = MultiFab::Dot(c.dJ, 0, y, 0, 1, 0);
        const Real mag = y.norm1(0) * c.dJ.max(0);
        EXPECT_LE(std::abs(s_zf), tol(mag)) << "dJ . A x = " << s_zf;
        apply_unmasked(c, tp, x, y);
        const Real s_old = MultiFab::Dot(c.dJ, 0, y, 0, 1, 0);
        EXPECT_GT(std::abs(s_old), Real(1.e-3) * mag) << "dJ . A x = " << s_old;

        Array<MultiFab,AMREX_SPACEDIM> f_zf, f_old;
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            f_zf[d].define(convert(c.ba, IntVect::TheDimensionVector(d)), c.dm, 1, 0);
            f_old[d].define(convert(c.ba, IntVect::TheDimensionVector(d)), c.dm, 1, 0);
        }
        tp.getFluxes(x, f_zf);
        fluxes_unmasked(c, tp, x, f_old, tp.zeroFluxFaces());
        const int dhi[3] = {NX, NY, NZ};
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
            Real on_face_zf = 0, on_face_old = 0, inside_diff = 0, inside_max = 0;
            for (MFIter mfi(f_zf[d]); mfi.isValid(); ++mfi) {
                const Box& b = mfi.validbox();
                FArrayBox ah(b, 1, The_Pinned_Arena()), oh(b, 1, The_Pinned_Arena());
                ah.copy<RunOn::Device>(f_zf[d][mfi]);
                oh.copy<RunOn::Device>(f_old[d][mfi]);
                Gpu::streamSynchronize();
                auto a = ah.const_array();
                auto o = oh.const_array();
                for (int k = b.smallEnd(2); k <= b.bigEnd(2); ++k) {
                for (int j = b.smallEnd(1); j <= b.bigEnd(1); ++j) {
                for (int i = b.smallEnd(0); i <= b.bigEnd(0); ++i) {
                    const int n = (d == 0) ? i : ((d == 1) ? j : k);
                    const bool masked = (d < 2 && (n == 0 || n == dhi[d])) || (d == 2 && n == dhi[d]);
                    if (masked) {
                        on_face_zf  = amrex::max(on_face_zf , std::abs(a(i,j,k)));
                        on_face_old = amrex::max(on_face_old, std::abs(o(i,j,k)));
                    } else {
                        inside_diff = amrex::max(inside_diff, std::abs(a(i,j,k) - o(i,j,k)));
                        inside_max  = amrex::max(inside_max , std::abs(o(i,j,k)));
                    }
                }}}
            }
            EXPECT_EQ(on_face_zf, Real(0.0)) << "direction " << d;
            // the same flux functions compiled in two files: equal up to contraction into FMAs
            EXPECT_LE(inside_diff, tol(inside_max)) << "direction " << d;
            if (d < 2 || !flat_top) {
                EXPECT_GT(on_face_old, Real(1.e-6)) << "direction " << d << ": no slope at the faces";
            }
        }
    }
}

// The ground ghost (erf-model/ERF#5507).  phi = z, the physical height of the cell centers,
// has no horizontal gradient at constant height, so the x- and y-fluxes of the first row of
// cells must be small next to the ground slope, as they are in the rows above.  The x-flux is
// -(dphi/dxi - h_xi/h_zeta dphi/dzeta), and the slope term averages dphi/dzeta over the edges
// above and below the cell center.  With an even mirror in the ground ghost, as before, the
// lower edge gets dphi/dzeta = 0: half of the slope term is lost, and the first-row flux is
// about half of the ground slope.
TEST(TerrainPoisson, GroundGhostKeepsTheSlopeTerm)
{
  // The ground, and the bottom of a region that starts above it (a refined level)
  for (int k0 : {0, 2}) {
    ClassCase c(true, k0);
    TerrainPoisson tp(c.geom, c.geom, c.ba, c.dm, c.bcs, c.dz_d, c.ax, c.ay, c.az, c.dJ, &c.zp, false);

    MultiFab x(c.ba, c.dm, 1, 1);
    fill_cell_heights(c.zp, x);

    Array<MultiFab,AMREX_SPACEDIM> f;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        f[d].define(convert(c.ba, IntVect::TheDimensionVector(d)), c.dm, 1, 0);
    }

    // For each lateral direction: the largest |flux| over the interior faces of row k, and the
    // largest ground slope over the same faces
    auto row_max = [&] (int d, int krow) {
        Real fmax = 0, smax = 0;
        const Real hinv = (d == 0) ? Real(1.0)/DX : Real(1.0)/DY;
        for (MFIter mfi(f[d]); mfi.isValid(); ++mfi) {
            const Box& b = mfi.validbox();
            FArrayBox fh(b, 1, The_Pinned_Arena());
            fh.copy<RunOn::Device>(f[d][mfi]);
            const Box& zb = c.zp[mfi].box();
            FArrayBox zh(zb, 1, The_Pinned_Arena());
            zh.copy<RunOn::Device>(c.zp[mfi]);
            Gpu::streamSynchronize();
            auto fa = fh.const_array();
            auto z = zh.const_array();
            for (int j = b.smallEnd(1); j <= b.bigEnd(1); ++j) {
            for (int i = b.smallEnd(0); i <= b.bigEnd(0); ++i) {
                const int n = (d == 0) ? i : j;
                if (n == 0 || n == ((d == 0) ? NX : NY)) { continue; }   // zero-flux walls
                const Real s = (d == 0)
                    ? Real(0.25) * (z(i+1,j,k0) + z(i+1,j+1,k0) - z(i-1,j,k0) - z(i-1,j+1,k0)) * hinv
                    : Real(0.25) * (z(i,j+1,k0) + z(i+1,j+1,k0) - z(i,j-1,k0) - z(i+1,j-1,k0)) * hinv;
                fmax = amrex::max(fmax, std::abs(fa(i,j,krow)));
                smax = amrex::max(smax, std::abs(s));
            }}
        }
        ParallelDescriptor::ReduceRealMax(fmax);
        ParallelDescriptor::ReduceRealMax(smax);
        return std::make_pair(fmax, smax);
    };

    tp.getFluxes(x, f);
    for (int d = 0; d < 2; ++d) {
        const auto [f0, s0] = row_max(d, k0);
        const auto [f1, s1] = row_max(d, k0+1);
        ASSERT_GT(s0, Real(0.1)) << "k0 " << k0 << " direction " << d << ": the bottom does not slope";
        EXPECT_LT(f0, Real(0.05) * s0) << "k0 " << k0 << " direction " << d << ": first row";
        EXPECT_LT(f1, Real(0.05) * s0) << "k0 " << k0 << " direction " << d << ": second row";
    }

    // The earlier ground ghost, an even mirror, on the same field
    fluxes_with_ground_mirror(c, tp, x, f);
    for (int d = 0; d < 2; ++d) {
        const auto [f0, s0] = row_max(d, k0);
        EXPECT_GT(f0, Real(0.3) * s0) << "k0 " << k0 << " direction " << d << ": the mirror keeps the slope term";
    }
  }
}

// The top face (erf-model/ERF#5522).  A wall top, or the top of a refined region that stops
// below the model top, is a Neumann face like the ground, and where the coordinate surfaces
// slope there the same half of the slope term was lost with an even mirror in the ghost cell
// above it.  phi = z again: the x- and y-fluxes of the last row of cells must be small next
// to the slope of the top surface.
TEST(TerrainPoisson, TopGhostKeepsTheSlopeTerm)
{
    ClassCase c(false);   // half of the hill is left at the top
    TerrainPoisson tp(c.geom, c.geom, c.ba, c.dm, c.bcs, c.dz_d, c.ax, c.ay, c.az, c.dJ, &c.zp, false);
    EXPECT_TRUE(tp.zeroFluxFaces() & tp_ext_zhi);

    MultiFab x(c.ba, c.dm, 1, 1);
    fill_cell_heights(c.zp, x);
    Array<MultiFab,AMREX_SPACEDIM> f;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        f[d].define(convert(c.ba, IntVect::TheDimensionVector(d)), c.dm, 1, 0);
    }

    tp.getFluxes(x, f);
    for (int d = 0; d < 2; ++d) {
        const auto [f0, s0] = row_flux_and_slope(c, f[d], d, NZ-1, NZ);
        const auto [f1, s1] = row_flux_and_slope(c, f[d], d, NZ-2, NZ);
        ASSERT_GT(s0, Real(0.05)) << "direction " << d << ": the top does not slope";
        EXPECT_LT(f0, Real(0.05) * s0) << "direction " << d << ": last row";
        EXPECT_LT(f1, Real(0.05) * s0) << "direction " << d << ": the row below";
    }

    // The earlier top ghost, an even mirror, on the same field
    fluxes_with_top_mirror(c, tp, x, f);
    for (int d = 0; d < 2; ++d) {
        const auto [f0, s0] = row_flux_and_slope(c, f[d], d, NZ-1, NZ);
        EXPECT_GT(f0, Real(0.3) * s0) << "direction " << d << ": the mirror keeps the slope term";
    }
}

// A mesh stretched in z (erf-model/ERF#5522): each layer is 1.5 times the one below.  The
// slope term on the bottom (top) edge is the difference of the two cells inside, which for
// phi = z is the distance between their centers; divided by that distance (the mask's
// tp_ext_* bits) it is exact.  Divided by h_zeta at the boundary node, as before, it is off by
// the ratio of the two, and the first-row (last-row) flux is not small: measured 0.25 and
// 0.17 of the slope here, where the ghost nodes follow the stretching (with ERF's linearly
// extrapolated ghost nodes below the ground it is (r-1)/4 of the slope, r the layer ratio).
TEST(TerrainPoisson, StretchedMeshUsesTheCentreSpacing)
{
    ClassCase c(false, 0, Real(1.5));
    TerrainPoisson tp(c.geom, c.geom, c.ba, c.dm, c.bcs, c.dz_d, c.ax, c.ay, c.az, c.dJ, &c.zp, false);

    MultiFab x(c.ba, c.dm, 1, 1);
    fill_cell_heights(c.zp, x);
    Array<MultiFab,AMREX_SPACEDIM> f;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        f[d].define(convert(c.ba, IntVect::TheDimensionVector(d)), c.dm, 1, 0);
    }

    tp.getFluxes(x, f);
    for (int d = 0; d < 2; ++d) {
        const auto [fb, sb] = row_flux_and_slope(c, f[d], d, 0, 0);
        const auto [ft, st] = row_flux_and_slope(c, f[d], d, NZ-1, NZ);
        ASSERT_GT(sb, Real(0.1)) << "direction " << d;
        ASSERT_GT(st, Real(0.05)) << "direction " << d;
        EXPECT_LT(fb, Real(0.05) * sb) << "direction " << d << ": first row";
        EXPECT_LT(ft, Real(0.05) * st) << "direction " << d << ": last row";
    }

    // The same ghost cells, with h_zeta of the boundary edges from their own nodes (mask 0)
    fluxes_unmasked(c, tp, x, f, 0);
    for (int d = 0; d < 2; ++d) {
        const auto [fb, sb] = row_flux_and_slope(c, f[d], d, 0, 0);
        const auto [ft, st] = row_flux_and_slope(c, f[d], d, NZ-1, NZ);
        EXPECT_GT(fb, Real(0.1) * sb) << "direction " << d << ": first row";
        EXPECT_GT(ft, Real(0.1) * st) << "direction " << d << ": last row";
    }
}

// The Neumann side faces (erf-model/ERF#5522).  The z-face flux holds the gradient at constant
// height on the x- and y-faces either side of the cell column.  On a wall that gradient is zero
// as a whole; the mirrored ghost cell zeroes its d(phi)/d(xi) but keeps its slope term, which
// then stays in the z-face flux of the cells next to the wall.  phi = z has no gradient at
// constant height anywhere and its z-face flux is -1: with the masked faces left out the
// columns next to the walls are as accurate as the others, and with the mirror alone they are
// off by about half of the wall slope squared.
TEST(TerrainPoisson, NeumannSideFacesGiveNothingToTheZFlux)
{
    ClassCase c;
    TerrainPoisson tp(c.geom, c.geom, c.ba, c.dm, c.bcs, c.dz_d, c.ax, c.ay, c.az, c.dJ, &c.zp, false);

    MultiFab x(c.ba, c.dm, 1, 1);
    fill_cell_heights(c.zp, x);
    Array<MultiFab,AMREX_SPACEDIM> f;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        f[d].define(convert(c.ba, IntVect::TheDimensionVector(d)), c.dm, 1, 0);
    }

    tp.getFluxes(x, f);
    const Real e_wall = zflux_error(c, f[2], true);
    const Real e_in   = zflux_error(c, f[2], false);
    fluxes_unmasked(c, tp, x, f, 0);
    const Real e_wall_old = zflux_error(c, f[2], true);
    const Real e_in_old   = zflux_error(c, f[2], false);
    // Measured: 3.4e-5 next to the walls and 7.6e-5 elsewhere; 8.8e-3 next to the walls with
    // the mirror alone.  The other columns do not change.
    EXPECT_LT(e_wall, Real(1.e-3));
    EXPECT_LT(e_in, Real(1.e-3));
    EXPECT_GT(e_wall_old, Real(5.e-3));
    EXPECT_EQ(e_in, e_in_old);
}

// The singular solve ERF makes on a refined level or a walled domain: a right-hand side with
// zero dJ-weighted mean.  It is in the range of the zero-flux operator, and FFT-preconditioned
// GMRES converges to 1e-10 (14 iterations).  The earlier operator's range is not orthogonal to
// dJ (ClassMaskApplyAndFluxes), so that system had no solution: GMRES reported 5e-11 after 35
// iterations while the solution grew to 8e17 and the true residual was 0.92.  Hence the true
// residual and the size of the solution are checked here, not GMRES's own estimate.
TEST(TerrainPoisson, SingularSolveConvergesWithZeroFlux)
{
    ClassCase c;
    MultiFab rhs(c.ba, c.dm, 1, 0);
    c.set_field(rhs);
    const Real mean = MultiFab::Dot(c.dJ, 0, rhs, 0, 1, 0) / c.dJ.sum(0);
    rhs.plus(-mean, 0, 1, 0);

    TerrainPoisson tp(c.geom, c.geom, c.ba, c.dm, c.bcs, c.dz_d, c.ax, c.ay, c.az, c.dJ, &c.zp, false);
    GMRES<MultiFab, TerrainPoisson> gmres;
    gmres.define(tp);
    gmres.setRestartLength(50);
    gmres.setMaxIters(200);
    tp.usePrecond(true);
    MultiFab phi(c.ba, c.dm, 1, 1);
    phi.setVal(0.0);
    const Real rel = (sizeof(Real) == 8) ? Real(1.e-10) : Real(1.e-5);
    gmres.solve(phi, rhs, rel, Real(0.0));
    MultiFab Ax(c.ba, c.dm, 1, 0);
    tp.apply(Ax, phi);
    MultiFab::Subtract(Ax, rhs, 0, 0, 1, 0);
    const Real res = Ax.norm2() / rhs.norm2();
    EXPECT_LE(res, Real(1.01) * rel) << gmres.getNumIters() << " iterations";
    EXPECT_LE(phi.norm0(), Real(1.e6)) << gmres.getNumIters() << " iterations";
}
#endif

// ---------------------------------------------------------------------------------------
// Map factors (erf-model/ERF#5359).  The projection corrects u by m_x G_x phi and v by
// m_y G_y phi, and Omega = w - m_x h_xi u - m_y h_eta v (OmegaFromW), so the slope terms of
// the z-face flux carry m_x^2 and m_y^2.  The operator applies them in terrpoisson_flux_z
// (getFluxes) and in its own inlined stencil (apply); the two must agree.
// ---------------------------------------------------------------------------------------

// The inlined stencil of terrpoisson_adotx and the face-by-face assembly from
// terrpoisson_flux_x/y/z give the same operator with map factors that vary in x and y
// (m_x != m_y), with and without masked faces; and with them the zero-flux operator still
// conserves (sum dJ (A x) dV = 0), since the map factors only change the face fluxes.
TEST(TerrainPoisson, MapFactorsInlinedStencilMatchesFaceByFace)
{
    Region r(Real(60.0));
    r.set_mapfac(Real(0.0), true);
    r.set_field(false);
    FArrayBox yref(r.cells, 1, The_Pinned_Arena());
    for (int zf : {0, ALL_NEUMANN, int(tp_face_xlo | tp_face_yhi), int(tp_ext_zlo), int(tp_ext_zhi | tp_face_zhi)}) {
        r.apply(zf);
        r.assemble(zf, yref);
        auto ya = r.y.const_array(); auto yr = yref.const_array();
        for (int k = 0; k < NZ; ++k) {
        for (int j = 0; j < NY; ++j) {
        for (int i = 0; i < NX; ++i) {
            EXPECT_NEAR(ya(i,j,k), yr(i,j,k), tol(Real(100.0) * (std::abs(yr(i,j,k)) + Real(1.e-3))))
                << "mask " << zf << ", cell (" << i << "," << j << "," << k << ")";
        }}}
    }

    r.apply(ALL_NEUMANN);
    auto [s, mag] = r.weighted_sum();
    ASSERT_GT(mag, Real(0.0));
    EXPECT_NEAR(s, Real(0.0), tol(Real(100.0) * mag));
}

// Unit map factors give the operator without map factors (null arrays) bit for bit, and on
// a sloping mesh map factors other than one change it
TEST(TerrainPoisson, UnitMapFactorsAreBitForBit)
{
    Region r(Real(60.0));
    r.set_field(false);
    r.apply(ALL_NEUMANN);
    FArrayBox y_none(r.cells, 1, The_Pinned_Arena());
    y_none.copy<RunOn::Host>(r.y);

    r.set_mapfac(Real(1.0));
    r.apply(ALL_NEUMANN);
    auto yn = y_none.const_array(); auto y1 = r.y.const_array();
    for (int k = 0; k < NZ; ++k) {
    for (int j = 0; j < NY; ++j) {
    for (int i = 0; i < NX; ++i) {
        EXPECT_EQ(y1(i,j,k), yn(i,j,k)) << "cell (" << i << "," << j << "," << k << ")";
    }}}

    r.set_mapfac(Real(0.0), true);
    r.apply(ALL_NEUMANN);
    Real maxdiff = 0;
    for (int k = 0; k < NZ; ++k) {
    for (int j = 0; j < NY; ++j) {
    for (int i = 0; i < NX; ++i) {
        maxdiff = std::max(maxdiff, std::abs(r.y.const_array()(i,j,k) - yn(i,j,k)));
    }}}
    EXPECT_GT(maxdiff, Real(0.0));
}

// With one map factor m on every face, the z-face flux is its vertical part plus m^2 times
// its slope terms: F(m) = F(0) + m^2 (F(1) - F(0)), at every interior z-face
TEST(TerrainPoisson, ZFluxSlopeTermsScaleWithMSquared)
{
    Region r(Real(60.0));
    r.set_field(false);
    const Real m = Real(0.7);
    auto flux = [&] (Real mf) {
        r.set_mapfac(mf);
        FArrayBox f(surroundingNodes(r.cells, 2), 1, The_Pinned_Arena());
        auto fa = f.array(); auto xa = r.x.const_array(); auto zpa = r.zp.const_array();
        for (int k = 1; k < NZ; ++k) {
        for (int j = 0; j < NY; ++j) {
        for (int i = 0; i < NX; ++i) {
            fa(i,j,k) = terrpoisson_flux_z(i,j,k,xa,zpa,Real(1.0)/DX,Real(1.0)/DY,r.mfu(),r.mfv());
        }}}
        return f;
    };
    // m = 0 leaves the vertical part alone
    const FArrayBox f0 = flux(Real(0.0));
    const FArrayBox f1 = flux(Real(1.0));
    const FArrayBox fm = flux(m);
    auto a0 = f0.const_array(); auto a1 = f1.const_array(); auto am = fm.const_array();
    Real slope_max = 0;
    for (int k = 1; k < NZ; ++k) {
    for (int j = 0; j < NY; ++j) {
    for (int i = 0; i < NX; ++i) {
        const Real expected = a0(i,j,k) + m*m * (a1(i,j,k) - a0(i,j,k));
        slope_max = std::max(slope_max, std::abs(a1(i,j,k) - a0(i,j,k)));
        EXPECT_NEAR(am(i,j,k), expected, tol(Real(100.0) * (std::abs(a1(i,j,k)) + std::abs(a0(i,j,k)))))
            << "face (" << i << "," << j << "," << k << ")";
    }}}
    EXPECT_GT(slope_max, Real(0.0));   // the mesh slopes, so the test sees the slope terms
}
