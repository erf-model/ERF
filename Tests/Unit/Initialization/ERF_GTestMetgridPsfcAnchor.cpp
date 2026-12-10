#include <gtest/gtest.h>

#include <cmath>

#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include "ERF_BaseStateParams.H"
#include "ERF_Constants.H"
#include "ERF_EOS.H"
#include "ERF_IndexDefines.H"
#include "ERF_MetgridUtils.H"

// Motivation: with erf.terrain_reconstruction = lim4 or average, ERF's ground (the
// four-node average of the nodes) is not the file's ground, HGT_M, and the two can differ
// by hundreds of meters.  The file's PSFC is the pressure at HGT_M, so the first
// hydrostatic step of each Metgrid column runs from HGT_M to the first cell center: up
// where ERF's ground is above HGT_M, down where it is below.  In a dry isothermal
// atmosphere the pressure is PSFC exp(-g (z - HGT_M) / (R_d T)) exactly; anchoring at
// ERF's ground instead would put every level off by about rho g (HGT_M - z_sfc).

namespace metgrid_psfc_anchor_test {

constexpr int nz = 20;
constexpr amrex::Real kDz    = amrex::Real(100.0);
constexpr amrex::Real kT     = amrex::Real(280.0);
constexpr amrex::Real kPsfc  = amrex::Real(95000.0);
constexpr amrex::Real kHgtM  = amrex::Real(500.0);
// ERF's ground in the two columns: 150 m below HGT_M, so the first step goes down 100 m,
// and 150 m above it, so the first step goes up 200 m
constexpr amrex::Real kSfc[2] = { kHgtM - amrex::Real(150.0), kHgtM + amrex::Real(150.0) };

amrex::Real
isothermal_p (amrex::Real z)
{
    return kPsfc * std::exp(-CONST_GRAV * (z - kHgtM) / (R_d * kT));
}

amrex::Real
z_cc (int i, int k)
{
    return kSfc[i] + (amrex::Real(k) + amrex::Real(0.5)) * kDz;
}

} // namespace metgrid_psfc_anchor_test

using namespace metgrid_psfc_anchor_test;

TEST(MetgridPsfcAnchor, IsothermalColumnsMatchPsfcAtHgtM)
{
    amrex::Arena* arena = amrex::The_Arena();
#ifdef AMREX_USE_GPU
    arena = amrex::The_Pinned_Arena();
#endif

    // Two columns, side by side in x, each spanning the domain in z
    const amrex::Box valid_bx(amrex::IntVect(0,0,0), amrex::IntVect(1,0,nz-1));
    const amrex::Box grown_bx = amrex::grow(valid_bx, 1);
    const amrex::Box nd_bx    = amrex::surroundingNodes(grown_bx);
    const amrex::Box sfc_bx(amrex::IntVect(0,0,0), amrex::IntVect(1,0,0));
    const amrex::Real rdOcp = R_d / Cp_d;

    amrex::FArrayBox state(grown_bx, NVAR_max, arena);
    amrex::FArrayBox r_hse(grown_bx, 1, arena), p_hse(grown_bx, 1, arena),
                     pi_hse(grown_bx, 1, arena), th_hse(grown_bx, 1, arena),
                     qv_hse(grown_bx, 1, arena);
    amrex::FArrayBox z_nd(nd_bx, 1, arena), z_cc_fab(grown_bx, 1, arena);
    amrex::FArrayBox psfc(sfc_bx, 1, arena), hgt(sfc_bx, 1, arena);
    state.setVal<amrex::RunOn::Host>(amrex::Real(0.0));

    // Heights: ERF's ground is flat in each column, so its nodes all sit at kSfc[i]
    for (amrex::BoxIterator bit(nd_bx); bit.ok(); ++bit) {
        const amrex::IntVect iv = bit();
        const int i = std::max(0, std::min(iv[0], 1));
        z_nd(iv) = kSfc[i] + amrex::Real(iv[2]) * kDz;
    }
    for (amrex::BoxIterator bit(grown_bx); bit.ok(); ++bit) {
        const amrex::IntVect iv = bit();
        const int i = std::max(0, std::min(iv[0], 1));
        z_cc_fab(iv) = z_cc(i, iv[2]);
    }

    // The state holds theta (the call multiplies it by the density it finds); here theta
    // is that of the isothermal atmosphere at each cell center
    for (int i = 0; i <= 1; ++i) {
        psfc(amrex::IntVect(i,0,0)) = kPsfc;
        hgt (amrex::IntVect(i,0,0)) = kHgtM;
        for (int k = 0; k < nz; ++k) {
            const amrex::Real p = isothermal_p(z_cc(i,k));
            state(amrex::IntVect(i,0,k), RhoTheta_comp) = getThgivenTandP(kT, p, rdOcp);
        }
    }

    BaseStateParams bsp;
    bsp.set_layer_interfaces();

    amrex::Gpu::DeviceScalar<int> failed(0);
    init_base_state_from_metgrid(false, false, rdOcp, valid_bx, valid_bx, 1, state,
                                 r_hse, p_hse, pi_hse, th_hse, qv_hse, z_nd, z_cc_fab,
                                 psfc, hgt, failed.dataPtr(), bsp);
    amrex::Gpu::streamSynchronize();
    ASSERT_EQ(failed.dataValue(), 0);

    // The first step is first order in its length (up to 200 m against a scale height of
    // 8.2 km), about 30 Pa; anchoring at ERF's ground would be off by about 1700 Pa
    const amrex::Real tol = amrex::Real(100.0);
    for (int i = 0; i <= 1; ++i) {
        for (int k = 0; k < nz; ++k) {
            const amrex::IntVect iv(i,0,k);
            const amrex::Real p = getPgivenRTh(state(iv, RhoTheta_comp));
            EXPECT_NEAR(p, isothermal_p(z_cc(i,k)), tol) << "column " << i << ", k = " << k;
        }
    }
}
