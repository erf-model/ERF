#ifndef ERF_MYNNEDMF_LENGTH_H_
#define ERF_MYNNEDMF_LENGTH_H_

/**
 * Mixing length of MYNN-EDMF (WRF v4.6.1 phys/module_bl_mynn.F: boulac_length,
 * mym_length).
 */

#include "ERF_MYNNEDMFColumn.H"

namespace mynnedmf {

constexpr int boulac_length_nwork = 2;
constexpr int mym_length_nwork    = 4 + boulac_length_nwork;

/**
 * BouLac (Bougeault and Lacarrere 1989) length scales: the distances a parcel with the
 * TKE qtke can travel up (dlu) and down (dld) against the stratification of theta.
 *
 * @param[out] lb1  minimum of the up and down distances
 * @param[out] lb2  geometric mean of the up and down distances
 */
AMREX_GPU_HOST_DEVICE inline
void boulac_length (int nz, MYNNCol zw, MYNNCol dz, MYNNCol qtke, MYNNCol theta,
                    MYNNCol lb1, MYNNCol lb2, const MYNNConstants& c, MYNNWorkspace& ws) noexcept
{
    MYNNWorkspaceScope scope(ws);
    MYNNCol dlu = ws.get();
    MYNNCol dld = ws.get();

    constexpr Real Lmax = Real(2000.);  // soft limit
    const int kte = nz - 1;
    const Real beta = c.gtr();          // buoyancy coefficient (g/tref)

    for (int iz = 0; iz <= kte; ++iz) {
        // Integrate upward
        Real zup = Real(0.);
        dlu(iz) = zw(kte+1) - zw(iz) - dz(iz)*Real(0.5);
        Real zzz = Real(0.);
        Real zup_inf = Real(0.);
        if (iz < kte) {  // can't integrate upwards from the highest level
            int izz = iz;
            while (izz < kte) {
                const Real dzt = dz(izz);                                   // layer depth above
                zup = zup - beta*theta(iz)*dzt;                             // initial PE the parcel has at iz
                zup = zup + beta*(theta(izz+1) + theta(izz))*dzt*Real(0.5); // PE gained by lifting to izz+1
                zzz = zzz + dzt;                                            // depth of layer iz to izz+1
                if (qtke(iz) < zup && qtke(iz) >= zup_inf) {
                    const Real bbb = (theta(izz+1) - theta(izz))/dzt;
                    Real tl;
                    if (bbb != Real(0.)) {
                        const Real bt = beta*(theta(izz) - theta(iz));
                        tl = (-bt + std::sqrt(amrex::max(Real(0.), bt*bt +
                              Real(2.)*bbb*beta*(qtke(iz) - zup_inf))))/bbb/beta;
                    } else if (theta(izz) != theta(iz)) {
                        tl = (qtke(iz) - zup_inf)/(beta*(theta(izz) - theta(iz)));
                    } else {
                        tl = Real(0.);
                    }
                    dlu(iz) = zzz - dzt + tl;
                    break;
                }
                zup_inf = zup;
                ++izz;
            }
        }

        // Integrate downward
        Real zdo = Real(0.);
        Real zdo_sup = Real(0.);
        dld(iz) = zw(iz);
        zzz = Real(0.);
        if (iz > 0) {  // can't integrate downwards from the lowest level
            int izz = iz;
            while (izz > 0) {
                const Real dzt = dz(izz-1);
                zdo = zdo + beta*theta(iz)*dzt;
                zdo = zdo - beta*(theta(izz-1) + theta(izz))*dzt*Real(0.5);
                zzz = zzz + dzt;
                if (qtke(iz) < zdo && qtke(iz) >= zdo_sup) {
                    const Real bbb = (theta(izz) - theta(izz-1))/dzt;
                    Real tl;
                    if (bbb != Real(0.)) {
                        const Real bt = beta*(theta(izz) - theta(iz));
                        tl = (bt + std::sqrt(amrex::max(Real(0.), bt*bt +
                              Real(2.)*bbb*beta*(qtke(iz) - zdo_sup))))/bbb/beta;
                    } else if (theta(izz) != theta(iz)) {
                        tl = (qtke(iz) - zdo_sup)/(beta*(theta(izz) - theta(iz)));
                    } else {
                        tl = Real(0.);
                    }
                    dld(iz) = zzz - dzt + tl;
                    break;
                }
                zdo_sup = zdo;
                --izz;
            }
        }

        dld(iz) = amrex::min(dld(iz), zw(iz+1));  // only matters in the free atmosphere
        lb1(iz) = amrex::min(dlu(iz), dld(iz));   // minimum
        dlu(iz) = amrex::max(Real(0.1), amrex::min(dlu(iz), Real(1000.)));
        dld(iz) = amrex::max(Real(0.1), amrex::min(dld(iz), Real(1000.)));
        lb2(iz) = std::sqrt(dlu(iz)*dld(iz));     // average, biased toward the smaller

        lb1(iz) = lb1(iz)/(Real(1.) + (lb1(iz)/Lmax));
        lb2(iz) = lb2(iz)/(Real(1.) + (lb2(iz)/Lmax));

        if (iz == kte) {
            lb1(kte) = lb1(kte-1);
            lb2(kte) = lb2(kte-1);
        }
    }
}

namespace detail {
    // Integral length scale elt of the qkw profile below zlim (with the floor qdz_min and
    // cap qdz_max on qkw).  WRF does not bound the integration by the column top; here
    // it stops at the highest interior face.
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void integral_length (int nz, MYNNCol zw, MYNNCol dz, MYNNCol qkw, Real zlim,
                          Real qdz_min, Real qdz_max, Real& elt, Real& vsc) noexcept
    {
        elt = Real(1.0e-5);
        vsc = Real(1.0e-5);
        int k = 1;
        Real zwk = zw(k);
        while (k <= nz-1 && zwk <= zlim) {
            const Real dzk = Real(0.5)*(dz(k) + dz(k-1));
            const Real qdz = amrex::min(amrex::max(qkw(k) - closure::qmin, qdz_min), qdz_max)*dzk;
            elt = elt + qdz*zwk;
            vsc = vsc + qdz;
            ++k;
            zwk = zw(k);
        }
    }

    // Surface-layer length scale
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Real surface_length (Real zwk, Real rmo, Real cns, Real alp4, Real karman) noexcept
    {
        if (rmo > Real(0.0)) {
            return karman*zwk/(Real(1.0) + cns*amrex::min(zwk*rmo, Real(closure::zmax)));
        } else {
            return karman*zwk*std::pow(Real(1.0) - alp4*zwk*rmo, Real(0.2));
        }
    }
}

/**
 * Master mixing length el on the faces k = 1..nz-1 (el(0) = 0), and qkw = sqrt(qke)
 * interpolated to the faces (k = 0..nz-1).
 *
 * mixlength 0: original MYNN (NN09); 1: RAP/HRRR, blending to BouLac above the PBL;
 * 2: mostly local, with a mass-flux component.
 */
AMREX_GPU_HOST_DEVICE inline
void mym_length (int nz, Real /*xland*/, MYNNCol dz, Real /*dx*/, MYNNCol zw,
                 Real rmo, Real flt, Real fltv, Real flq,
                 MYNNCol vt, MYNNCol vq, MYNNCol u1, MYNNCol v1, MYNNCol qke,
                 MYNNCol dtv, MYNNCol el, Real zi, MYNNCol theta, MYNNCol qkw,
                 Real psig_bl, MYNNCol /*cldfra_bl1d*/, int mixlength,
                 MYNNCol edmf_w1, MYNNCol edmf_a1,
                 const MYNNConstants& c, MYNNWorkspace& ws) noexcept
{
    using closure::qkemin;
    MYNNWorkspaceScope scope(ws);
    MYNNCol qtke    = ws.get();
    MYNNCol elBLmin = ws.get();
    MYNNCol elBLavg = ws.get();
    MYNNCol thetaw  = ws.get();

    constexpr Real mindz = Real(300.);       // min (half) transition layer depth
    constexpr Real maxdz = Real(750.);       // max (half) transition layer depth
    constexpr Real qke_elb_min = Real(0.018);
    constexpr Real ctau = Real(1000.);       // constant for tau_cloud
    constexpr Real onethird = Real(1.)/Real(3.);

    const int kte = nz - 1;
    const Real gtr = c.gtr();
    const Real karman = c.karman;

    if (mixlength == 0) {
        // Original MYNN mixing length
        constexpr Real cns = Real(2.7), alp1 = Real(0.23), alp2 = Real(1.0), alp3 = Real(5.0);
        constexpr Real alp4 = Real(100.);

        const Real zi2 = amrex::min(Real(10000.), zw(kte-2));  // integrated to 10 km at most
        Real h1 = amrex::max(Real(0.3)*zi2, mindz);
        h1 = amrex::min(h1, maxdz);                               // 1/2 transition layer depth

        qkw(0) = std::sqrt(amrex::max(qke(0), Real(qkemin)));
        for (int k = 1; k <= kte; ++k) {
            const Real afk = dz(k)/(dz(k) + dz(k-1));
            const Real abk = Real(1.0) - afk;
            qkw(k) = std::sqrt(amrex::max(qke(k)*abk + qke(k-1)*afk, Real(qkemin)));
        }

        Real elt, vsc;
        detail::integral_length(nz, zw, dz, qkw, zi2 + h1, Real(0.03), std::numeric_limits<Real>::max(), elt, vsc);
        elt = alp1*elt/vsc;
        const Real vflx = (vt(0) + Real(1.0))*flt + (vq(0) + c.tv0())*flq;
        vsc = std::pow(gtr*elt*amrex::max(vflx, Real(0.0)), onethird);

        el(0) = Real(0.0);
        for (int k = 1; k <= kte; ++k) {
            const Real zwk = zw(k);
            Real elb, elf;
            if (dtv(k) > Real(0.0)) {
                const Real bv = std::sqrt(gtr*dtv(k));
                elb = alp2*qkw(k)/bv*(Real(1.0) + alp3/alp2*std::sqrt(vsc/(bv*elt)));
                elf = alp2*qkw(k)/bv;
            } else {
                elb = Real(1.0e10);
                elf = elb;
            }
            const Real els = detail::surface_length(zwk, rmo, cns, alp4, karman);
            el(k) = amrex::min(elb/(elb/elt + elb/els + Real(1.0)), elf);
        }

    } else if (mixlength == 1) {
        // Nonlocal (BouLac) form
        const Real ugrid = std::sqrt(u1(0)*u1(0) + v1(0)*v1(0));
        constexpr Real uonset = Real(15.);
        const Real wt_u = (Real(1.0) - amrex::min(amrex::max(ugrid - uonset, Real(0.0))/Real(30.0), Real(0.5)));
        constexpr Real cns = Real(3.5), alp1 = Real(0.23), alp2 = Real(0.3);
        const Real alp3 = Real(2.5)*wt_u;  // taper off buoyancy enhancement in shear-driven PBLs
        constexpr Real alp4 = Real(5.0), alp5 = Real(0.3), alp6 = Real(50.);

        const Real zi2 = amrex::max(zi, Real(300.));
        Real h1 = amrex::max(Real(0.3)*zi2, Real(300.));
        h1 = amrex::min(h1, Real(600.));  // 1/2 transition layer depth
        const Real h2 = h1/Real(2.0);     // 1/4 transition layer depth

        qtke(0)   = amrex::max(Real(0.5)*qke(0), Real(0.5)*qkemin);  // TKE at the faces
        thetaw(0) = theta(0);                                         // theta at the faces
        qkw(0)    = std::sqrt(amrex::max(qke(0), Real(qkemin)));
        for (int k = 1; k <= kte; ++k) {
            const Real afk = dz(k)/(dz(k) + dz(k-1));
            const Real abk = Real(1.0) - afk;
            qkw(k)    = std::sqrt(amrex::max(qke(k)*abk + qke(k-1)*afk, Real(qkemin)));
            qtke(k)   = amrex::max(Real(0.5)*(qkw(k)*qkw(k)), Real(0.005));  // q -> TKE
            thetaw(k) = theta(k)*abk + theta(k-1)*afk;
        }

        Real elt, vsc;
        detail::integral_length(nz, zw, dz, qkw, zi2 + h1, Real(0.01), Real(30.0), elt, vsc);
        elt = amrex::min(amrex::max(alp1*elt/vsc, Real(8.)), Real(400.));
        const Real vflx = fltv;
        vsc = std::pow(gtr*elt*amrex::max(vflx, Real(0.0)), onethird);

        el(0) = Real(0.0);
        boulac_length(nz, zw, dz, qtke, thetaw, elBLmin, elBLavg, c, ws);

        for (int k = 1; k <= kte; ++k) {
            const Real zwk = zw(k);
            Real elb, elf;
            if (dtv(k) > Real(0.0)) {
                const Real bv = amrex::max(std::sqrt(gtr*dtv(k)), Real(0.0001));
                elb = amrex::max(alp2*amrex::max(qkw(k), qke_elb_min),
                                 alp6*edmf_a1(k-1)*edmf_w1(k-1))/bv
                    * (Real(1.0) + alp3*std::sqrt(vsc/(bv*elt)));
                elb = amrex::min(elb, zwk);
                elf = Real(1.0)*amrex::max(qkw(k), qke_elb_min)/bv;
                elBLavg(k) = amrex::max(elBLavg(k), alp6*edmf_a1(k-1)*edmf_w1(k-1)/bv);
            } else {
                elb = Real(1.0e10);
                elf = elb;
            }
            const Real els = detail::surface_length(zwk, rmo, cns, alp4, karman);

            // Blend toward BouLac above the PBL
            const Real wt = Real(.5)*std::tanh((zwk - (zi2 + h1))/h2) + Real(.5);
            el(k) = std::sqrt(els*els/(Real(1.) + (els*els/(elt*elt))));
            el(k) = amrex::min(el(k), elb);
            el(k) = amrex::min(el(k), elf);
            el(k) = el(k)*(Real(1.) - wt) + alp5*elBLavg(k)*wt;
            el(k) = el(k)*psig_bl;
        }

    } else {
        // Local (mostly) mixing length
        constexpr Real cns = Real(3.5), alp1 = Real(0.22), alp2 = Real(0.30), alp3 = Real(2.0);
        constexpr Real alp4 = Real(5.0), alp5 = alp2, alp6 = Real(50.0);

        const Real zi2 = amrex::max(zi, Real(300.));
        Real h1 = amrex::max(Real(0.3)*zi2, Real(300.));
        h1 = amrex::min(h1, Real(600.));
        const Real h2 = h1*Real(0.5);  // 1/4 transition layer depth

        qtke(0) = amrex::max(Real(0.5)*qke(0), Real(0.5)*qkemin);
        qkw(0)  = std::sqrt(amrex::max(qke(0), Real(qkemin)));
        for (int k = 1; k <= kte; ++k) {
            const Real afk = dz(k)/(dz(k) + dz(k-1));
            const Real abk = Real(1.0) - afk;
            qkw(k)  = std::sqrt(amrex::max(qke(k)*abk + qke(k-1)*afk, Real(qkemin)));
            qtke(k) = Real(0.5)*(qkw(k)*qkw(k));  // qkw -> TKE
        }

        const Real pblh_plus_ent = amrex::max(zi + h1, Real(100.));
        Real elt, vsc;
        detail::integral_length(nz, zw, dz, qkw, pblh_plus_ent, Real(0.03), Real(30.0), elt, vsc);
        elt = amrex::min(amrex::max(alp1*elt/vsc, Real(10.)), Real(400.));
        const Real vflx = fltv;
        vsc = std::pow(gtr*elt*amrex::max(vflx, Real(0.0)), onethird);

        el(0) = Real(0.0);
        for (int k = 1; k <= kte; ++k) {
            const Real zwk = zw(k);
            const Real dzk = Real(0.5)*(dz(k) + dz(k-1));
            Real elb, elf, elb_mf;
            const Real wstar = Real(1.25)*std::pow(gtr*zi*amrex::max(vflx, Real(1.0e-4)), onethird);
            const Real wt = Real(.5)*std::tanh((zwk - (zi2 + h1))/h2) + Real(.5);
            if (dtv(k) > Real(0.0)) {
                const Real bv = amrex::max(std::sqrt(gtr*dtv(k)), Real(0.001));
                elb_mf = amrex::max(alp2*qkw(k), alp6*edmf_a1(k-1)*edmf_w1(k-1))/bv
                       * (Real(1.0) + alp3*std::sqrt(vsc/(bv*elt)));
                elb = amrex::min(amrex::max(alp5*qkw(k), alp6*edmf_a1(k)*edmf_w1(k))/bv, zwk);
                Real tau_cloud = amrex::min(amrex::max(ctau*wstar/c.grav, Real(30.)), Real(150.));
                tau_cloud = tau_cloud*(Real(1.) - wt) + Real(50.)*wt;
                elf = amrex::min(amrex::max(tau_cloud*std::sqrt(amrex::min(qtke(k), Real(40.))),
                                            alp6*edmf_a1(k)*edmf_w1(k)/bv), zwk);
            } else {
                Real tau_cloud = amrex::min(amrex::max(ctau*wstar/c.grav, Real(50.)), Real(200.));
                tau_cloud = tau_cloud*(Real(1.) - wt) + amrex::max(Real(100.), dzk*Real(0.25))*wt;
                elb = amrex::min(tau_cloud*std::sqrt(amrex::min(qtke(k), Real(40.))), zwk);
                elf = elb;
                elb_mf = elb;
            }
            elf    = elf/(Real(1.) + (elf/Real(800.)));  // bound free-atmosphere length to < 800 m
            elb_mf = amrex::max(elb_mf, Real(0.01));     // avoid divide-by-zero below
            const Real els = detail::surface_length(zwk, rmo, cns, alp4, karman);

            el(k) = std::sqrt(els*els/(Real(1.) + (els*els/(elt*elt)) + (els*els/(elb_mf*elb_mf))));
            el(k) = el(k)*(Real(1.) - wt) + elf*wt;

            // Scale-aware blend with an LES length scale
            const Real el_les = amrex::min(els/(Real(1.) + (els/Real(12.))), elb_mf);
            el(k) = el(k)*psig_bl + (Real(1.) - psig_bl)*el_les;
        }
    }
}

} // namespace mynnedmf

#endif
