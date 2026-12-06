/**
 * \file ERF_TerrainPoisson.cpp
 */
#ifdef ERF_USE_FFT

#include "ERF_TerrainPoisson.H"
#include "ERF_SolverUtils.H"

using namespace amrex;

/**
 * @brief Construct a terrain-following Poisson operator.
 *
 * @param[in] geom Geometry defining the domain.
 * @param[in] lev_geom Geometry of the level, used to determine the FFT boundary conditions.
 * @param[in] ba BoxArray for the grid hierarchy.
 * @param[in] dm Distribution mapping for the grid.
 * @param[in] domain_bcs_type Boundary condition types for the domain.
 * @param[in] stretched_dz_lev_d Device vector of stretched vertical grid spacings.
 * @param[in] ax Metric term ax.
 * @param[in] ay Metric term ay.
 * @param[in] az Metric term az.
 * @param[in] dJ Jacobian of the coordinate transformation.
 * @param[in] z_phys_nd Nodal physical height field.
 * @param[in] use_real_bcs Flag to use real boundary conditions.
 * @param[in] mf_ux Map factor m_x on x-faces (null: one).
 * @param[in] mf_vy Map factor m_y on y-faces (null: one).
 */
TerrainPoisson::TerrainPoisson (Geometry const& geom, Geometry const& lev_geom,
                                BoxArray const& ba,
                                DistributionMapping const& dm,
                                Array<std::string,2*AMREX_SPACEDIM>& domain_bcs_type,
                                Gpu::DeviceVector<Real>& stretched_dz_lev_d,
                                const MultiFab& ax, const MultiFab& ay,
                                const MultiFab& az, const MultiFab& dJ,
                                MultiFab const* z_phys_nd,
                                bool use_real_bcs,
                                MultiFab const* mf_ux,
                                MultiFab const* mf_vy)
    : m_geom(geom),
      m_grids(ba),
      m_dmap(dm),
      m_domain_bcs_type(domain_bcs_type),
      m_stretched_dz_d(stretched_dz_lev_d),
      m_ax(ax),
      m_ay(ay),
      m_az(az),
      m_dJ(dJ),
      m_zphys(z_phys_nd),
      m_mf_ux(mf_ux),
      m_mf_vy(mf_vy)
{
    if (!m_2D_fft_precond) {
        Box bounding_box = ba.minimalBox();
        bc_fft = get_fft_bc(lev_geom,domain_bcs_type,bounding_box,use_real_bcs);
        m_2D_fft_precond = std::make_unique<FFT::PoissonHybrid<MultiFab>>(geom,bc_fft);
    }

    // The Neumann faces of the solve region (FFT::Boundary::even): its faces inside the domain
    // and the Neumann faces of the domain.  The whole flux through them is zero, terrain cross
    // term included (erf-model/ERF#4272); the ghost cells alone would not make it zero.  The
    // ground (k = 0) is left out: its flux is zero already.
    const Box& region = m_geom.Domain();
    if (bc_fft[0].first  == FFT::Boundary::even) { m_zero_flux_faces |= tp_face_xlo; }
    if (bc_fft[0].second == FFT::Boundary::even) { m_zero_flux_faces |= tp_face_xhi; }
    if (bc_fft[1].first  == FFT::Boundary::even) { m_zero_flux_faces |= tp_face_ylo; }
    if (bc_fft[1].second == FFT::Boundary::even) { m_zero_flux_faces |= tp_face_yhi; }
    if (bc_fft[2].first  == FFT::Boundary::even && region.smallEnd(2) > 0) {
        m_zero_flux_faces |= tp_face_zlo;
    }
    if (bc_fft[2].second == FFT::Boundary::even) { m_zero_flux_faces |= tp_face_zhi; }

    // The z-faces whose ghost cell apply_bcs extrapolates: the bottom, and a Neumann top, of a
    // region more than one cell tall.  The slope term on the edges of such a face takes its
    // h_zeta from the next edge inside (TerrainPoissonFaceBit; erf-model/ERF#5522).
    if (region.length(2) > 1) {
        m_zero_flux_faces |= tp_ext_zlo;
        if (bc_fft[2].second == FFT::Boundary::even) { m_zero_flux_faces |= tp_ext_zhi; }
    }
}

void TerrainPoisson::usePrecond (bool use_precond_in)
{
    m_use_precond = use_precond_in;
}

void TerrainPoisson::apply (MultiFab& lhs, MultiFab const& rhs)
{
    AMREX_ASSERT(rhs.nGrowVect().allGT(0));

    MultiFab& xx = const_cast<MultiFab&>(rhs);

    auto const& dxinv = m_geom.InvCellSizeArray();

    auto const& y = lhs.arrays();
    auto const& zpa = m_zphys->const_arrays();
    auto const& axa = m_ax.const_arrays();
    auto const& aya = m_ay.const_arrays();
    auto const& aza = m_az.const_arrays();
    auto const& dJa = m_dJ.const_arrays();
    auto const& mfu = (m_mf_ux) ? m_mf_ux->const_arrays() : MultiArray4<Real const>{};
    auto const& mfv = (m_mf_vy) ? m_mf_vy->const_arrays() : MultiArray4<Real const>{};

    apply_bcs(xx);

    auto const& xc = xx.const_arrays();
    const int zf = m_zero_flux_faces;
    const Dim3 dlo = lbound(m_geom.Domain());
    const Dim3 dhi = ubound(m_geom.Domain());
    ParallelFor(rhs, [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
    {
        // no flux through the zero-flux faces of the region
        terrpoisson_adotx(i, j, k, y[b], xc[b], axa[b], aya[b], aza[b], dJa[b], zpa[b],
                          dxinv[0], dxinv[1], dxinv[2], dlo, dhi, zf,
                          (mfu) ? mfu[b] : Array4<Real const>{},
                          (mfv) ? mfv[b] : Array4<Real const>{});
    });
}

void TerrainPoisson::apply_bcs (MultiFab& phi)
{
    auto domlo = lbound(m_geom.Domain());
    auto domhi = ubound(m_geom.Domain());

    phi.FillBoundary(m_geom.periodicity());

    if (!m_geom.isPeriodic(0)) {
        for (MFIter mfi(phi,true); mfi.isValid(); ++mfi)
        {
            Box bx = mfi.tilebox();
            const Array4<Real>& phi_arr = phi.array(mfi);
            if (bx.smallEnd(0) <= domlo.x) {
                if (bc_fft[0].first == FFT::Boundary::even) {
                    ParallelFor(makeSlab(bx,0,domlo.x), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i-1,j,k) =  phi_arr(i,j,k);
                    });
                } else if (bc_fft[0].first == FFT::Boundary::odd) {
                    ParallelFor(makeSlab(bx,0,domlo.x), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i-1,j,k) =  -phi_arr(i,j,k);
                    });
                }
            } // lo x
            if (bx.bigEnd(0) >= domhi.x) {
                if (bc_fft[0].second == FFT::Boundary::even) {
                    ParallelFor(makeSlab(bx,0,domhi.x), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i+1,j,k) =  phi_arr(i,j,k);
                    });
                } else if (bc_fft[0].second == FFT::Boundary::odd) {
                    ParallelFor(makeSlab(bx,0,domhi.x), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i+1,j,k) =  -phi_arr(i,j,k);
                    });
                }
            } // hi x
        } // mfi
    } // not periodic in x

    if (!m_geom.isPeriodic(1)) {
        for (MFIter mfi(phi,true); mfi.isValid(); ++mfi)
        {
            Box bx = mfi.tilebox();
            Box bx2(bx); bx2.grow(0,1);
            const Array4<Real>& phi_arr = phi.array(mfi);
            if (bx.smallEnd(1) <= domlo.y) {
                if (bc_fft[1].first == FFT::Boundary::even) {
                    ParallelFor(makeSlab(bx2,1,domlo.y), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i,j-1,k) =  phi_arr(i,j,k);
                    });
                } else if (bc_fft[1].first == FFT::Boundary::odd) {
                    ParallelFor(makeSlab(bx2,1,domlo.y), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i,j-1,k) =  -phi_arr(i,j,k);
                    });
                }
            } // lo y
            if (bx.bigEnd(1) >= domhi.y) {
                if (bc_fft[1].second == FFT::Boundary::even) {
                    ParallelFor(makeSlab(bx2,1,domhi.y), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i,j+1,k) =  phi_arr(i,j,k);
                    });
                } else if (bc_fft[1].second == FFT::Boundary::odd) {
                    ParallelFor(makeSlab(bx2,1,domhi.y), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i,j+1,k) =  -phi_arr(i,j,k);
                    });
                }
            } // hi y

        } // mfi
    } // not periodic in y

    // The ghost below the region bottom (the ground, or a coarse/fine face of a refined level)
    // enters only the terrain cross term of the first-row x- and y-face fluxes; the normal flux
    // through the bottom is zero in the operator.  It is extrapolated linearly, so that the
    // cross term keeps dphi/dzeta of the cells above (an even mirror made it zero next to the
    // bottom; erf-model/ERF#5507, docs subsec:TerrainGround).  A Neumann top (a wall, or the
    // coarse/fine face of a refined level that stops below the model top) is the same face
    // upside down and gets the same treatment (erf-model/ERF#5522); an Outflow or Open top keeps
    // its sign change.  A region one cell tall keeps the mirror on both.  The extrapolation runs
    // only on columns whose cells are filled (the region's own and those across periodic or box
    // faces); across a non-periodic face of the region the ghost row then gets that face's
    // rule, x first and then y, as above.
    const bool extrap = (domhi.z > domlo.z);
    const bool per_x = m_geom.isPeriodic(0);
    const bool per_y = m_geom.isPeriodic(1);
    const auto bc_zhi = bc_fft[2].second;
    for (MFIter mfi(phi,true); mfi.isValid(); ++mfi)
    {
        Box bx = mfi.tilebox();
        Box gbx(bx); gbx.grow(0,1); gbx.grow(1,1);
        const Array4<Real>& phi_arr = phi.array(mfi);

        // side 0: the bottom (ghost at kb-1); side 1: the top (ghost at kb+1)
        for (int side = 0; side < 2; ++side)
        {
            const int kb = (side == 0) ? domlo.z : domhi.z;
            const int dk = (side == 0) ? -1 : 1;
            if (side == 0 && bx.smallEnd(2) > domlo.z) { continue; }
            if (side == 1 && bx.bigEnd(2)   < domhi.z) { continue; }

            if (side == 1 && bc_zhi == FFT::Boundary::odd) {
                ParallelFor(makeSlab(gbx,2,kb), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    phi_arr(i,j,k+1) = -phi_arr(i,j,k);
                });
                continue;
            }
            if (side == 1 && bc_zhi != FFT::Boundary::even) { continue; }

            Box cbx(gbx);
            if (!per_x) {
                cbx.setSmall(0, amrex::max(cbx.smallEnd(0), domlo.x));
                cbx.setBig  (0, amrex::min(cbx.bigEnd(0)  , domhi.x));
            }
            if (!per_y) {
                cbx.setSmall(1, amrex::max(cbx.smallEnd(1), domlo.y));
                cbx.setBig  (1, amrex::min(cbx.bigEnd(1)  , domhi.y));
            }
            if (extrap) {
                ParallelFor(makeSlab(cbx,2,kb), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    phi_arr(i,j,k+dk) = Real(2.0)*phi_arr(i,j,k) - phi_arr(i,j,k-dk);
                });
            } else {
                ParallelFor(makeSlab(cbx,2,kb), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                {
                    phi_arr(i,j,k+dk) = phi_arr(i,j,k);
                });
            }

            // The ghost row beyond the face, at the non-periodic faces of the region
            const Box row = makeSlab(cbx, 2, kb+dk);
            if (!per_x) {
                if (bx.smallEnd(0) <= domlo.x && bc_fft[0].first != FFT::Boundary::periodic) {
                    const Real sgn = (bc_fft[0].first == FFT::Boundary::odd) ? Real(-1.0) : Real(1.0);
                    ParallelFor(makeSlab(row,0,domlo.x), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i-1,j,k) = sgn * phi_arr(i,j,k);
                    });
                }
                if (bx.bigEnd(0) >= domhi.x && bc_fft[0].second != FFT::Boundary::periodic) {
                    const Real sgn = (bc_fft[0].second == FFT::Boundary::odd) ? Real(-1.0) : Real(1.0);
                    ParallelFor(makeSlab(row,0,domhi.x), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i+1,j,k) = sgn * phi_arr(i,j,k);
                    });
                }
            }
            if (!per_y) {
                Box rowy(row);
                rowy.setSmall(0, gbx.smallEnd(0));
                rowy.setBig  (0, gbx.bigEnd(0));
                if (bx.smallEnd(1) <= domlo.y && bc_fft[1].first != FFT::Boundary::periodic) {
                    const Real sgn = (bc_fft[1].first == FFT::Boundary::odd) ? Real(-1.0) : Real(1.0);
                    ParallelFor(makeSlab(rowy,1,domlo.y), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i,j-1,k) = sgn * phi_arr(i,j,k);
                    });
                }
                if (bx.bigEnd(1) >= domhi.y && bc_fft[1].second != FFT::Boundary::periodic) {
                    const Real sgn = (bc_fft[1].second == FFT::Boundary::odd) ? Real(-1.0) : Real(1.0);
                    ParallelFor(makeSlab(rowy,1,domhi.y), [=] AMREX_GPU_DEVICE (int i, int j, int k)
                    {
                        phi_arr(i,j+1,k) = sgn * phi_arr(i,j,k);
                    });
                }
            }
        } // side
    } // mfi

    phi.FillBoundary(m_geom.periodicity());
}

void TerrainPoisson::getFluxes (MultiFab& phi,
                                Array<MultiFab,AMREX_SPACEDIM>& fluxes)
{
    auto const& dxinv = m_geom.InvCellSizeArray();

    auto const& x   = phi.const_arrays();
    auto const& zpa = m_zphys->const_arrays();

    apply_bcs(phi);

    // The mask of apply: the z-faces with an extrapolated ghost cell, and the Neumann x- and
    // y-faces, which give nothing to the z-face fluxes next to them
    const int zf = m_zero_flux_faces;
    const Dim3 dlo = lbound(m_geom.Domain());
    const Dim3 dhi = ubound(m_geom.Domain());

    auto const& fx = fluxes[0].arrays();
    ParallelFor(fluxes[0], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
    {
        fx[b](i,j,k) = terrpoisson_flux_x(i,j,k,x[b],zpa[b],dxinv[0],dlo,dhi,zf);
    });

    auto const& fy = fluxes[1].arrays();
    ParallelFor(fluxes[1], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
    {
        fy[b](i,j,k) = terrpoisson_flux_y(i,j,k,x[b],zpa[b],dxinv[1],dlo,dhi,zf);
    });

    auto const& fz = fluxes[2].arrays();
    auto const& mfu = (m_mf_ux) ? m_mf_ux->const_arrays() : MultiArray4<Real const>{};
    auto const& mfv = (m_mf_vy) ? m_mf_vy->const_arrays() : MultiArray4<Real const>{};
    ParallelFor(fluxes[2], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
    {
        fz[b](i,j,k) = terrpoisson_flux_z(i,j,k,x[b],zpa[b],dxinv[0],dxinv[1],
                                          (mfu) ? mfu[b] : Array4<Real const>{},
                                          (mfv) ? mfv[b] : Array4<Real const>{},
                                          dlo,dhi,zf);
    });

    // No flux through the zero-flux faces, as in apply
    if (zf != 0) {
        ParallelFor(fluxes[0], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
        {
            if (((zf & tp_face_xlo) && i == dlo.x) || ((zf & tp_face_xhi) && i == dhi.x+1)) {
                fx[b](i,j,k) = zero;
            }
        });
        ParallelFor(fluxes[1], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
        {
            if (((zf & tp_face_ylo) && j == dlo.y) || ((zf & tp_face_yhi) && j == dhi.y+1)) {
                fy[b](i,j,k) = zero;
            }
        });
        ParallelFor(fluxes[2], [=] AMREX_GPU_DEVICE (int b, int i, int j, int k)
        {
            if (((zf & tp_face_zlo) && k == dlo.z) || ((zf & tp_face_zhi) && k == dhi.z+1)) {
                fz[b](i,j,k) = zero;
            }
        });
    }
}

void TerrainPoisson::assign (MultiFab& lhs, MultiFab const& rhs)
{
    MultiFab::Copy(lhs, rhs, 0, 0, 1, 0);
}

void TerrainPoisson::scale (MultiFab& lhs, Real fac)
{
    lhs.mult(fac);
}

Real TerrainPoisson::dotProduct (MultiFab const& v1, MultiFab const& v2)
{
    return MultiFab::Dot(v1, 0, v2, 0, 1, 0);
}

void TerrainPoisson::increment (MultiFab& lhs, MultiFab const& rhs, Real a)
{
    MultiFab::Saxpy(lhs, a, rhs, 0, 0, 1, 0);
}

void TerrainPoisson::linComb (MultiFab& lhs, Real a, MultiFab const& rhs_a,
                              Real b, MultiFab const& rhs_b)
{
    MultiFab::LinComb(lhs, a, rhs_a, 0, b, rhs_b, 0, 0, 1, 0);
}


MultiFab TerrainPoisson::makeVecRHS ()
{
    return MultiFab(m_grids, m_dmap, 1, 0);
}

MultiFab TerrainPoisson::makeVecLHS ()
{
    return MultiFab(m_grids, m_dmap, 1, 1);
}

Real TerrainPoisson::norm2 (MultiFab const& v)
{
    return v.norm2();
}

void TerrainPoisson::precond (MultiFab& lhs, MultiFab const& rhs)
{
#ifdef ERF_USE_FFT
    if (m_use_precond)
    {
        // Make a version that isn't constant
        MultiFab& rhs_tmp = const_cast<MultiFab&>(rhs);

        lhs.setVal(0.);
        m_2D_fft_precond->solve(lhs, rhs_tmp, m_stretched_dz_d);

#if 0
        AMREX_ASSERT(m_zphys_fft.local_size() <= 1);
        FArrayBox const* zfab = nullptr;
        if (m_zphys_fft.local_size() == 1) {
            zfab = m_zphys_fft.fabPtr(m_zphys_fft.IndexArray()[0]);
        }
        auto za = zfab ? zfab->const_array() : Array4<Real const>{};
        auto dxinv = m_geom.InvCellSize(0);
        auto dyinv = m_geom.InvCellSize(1);
        m_2D_fft_precond->solve(lhs, rhs,
            [=] AMREX_GPU_DEVICE (int ii, int jj, int k) -> Real
            {
                int i = 0; int j = 0;
                Real hzeta_inv_on_cc = Real(4.0) / ( (za(i,j,k+1) + za(i+1,j,k+1) + za(i,j+1,k+1) + za(i+1,j+1,k+1))
                                                    -(za(i,j,k  ) + za(i+1,j,k  ) + za(i,j+1,k  ) + za(i+1,j+1,k  )) );
                eal hzeta_inv_on_zlo = Real(8.0) / ( (za(i,j,k+1) + za(i+1,j,k+1) + za(i,j+1,k+1) + za(i+1,j+1,k+1))
                                                    -(za(i,j,k-1) + za(i+1,j,k-1) + za(i,j+1,k-1) + za(i+1,j+1,k-1)) );
                Real h_xi_on_zlo  = myhalf * (za(i+1,j+1,k  ) + za(i+1,j,k  ) - za(i,j+1,k  ) - za(i,j,k  )) * dxinv;
                Real h_eta_on_zlo = myhalf * (za(i+1,j+1,k  ) + za(i,j+1,k  ) - za(i+1,j,k  ) - za(i,j,k  )) * dyinv;
                return hzeta_inv_on_cc * (one + h_xi_on_zlo*h_xi_on_zlo + h_eta_on_zlo*h_eta_on_zlo) * hzeta_inv_on_zlo;
            },
            [=] AMREX_GPU_DEVICE (int ii, int jj, int k) -> Real
            {
                Real hzeta_inv_on_cc = Real(4.0) / ( (za(i,j,k+1) + za(i+1,j,k+1) + za(i,j+1,k+1) + za(i+1,j+1,k+1))
                                                    -(za(i,j,k  ) + za(i+1,j,k  ) + za(i,j+1,k  ) + za(i+1,j+1,k  )) );
                Real hzeta_inv_on_zhi = Real(8.0) / ( (za(i,j,k+2) + za(i+1,j,k+2) + za(i,j+1,k+2) + za(i+1,j+1,k+2))
                                                     -(za(i,j,k  ) + za(i+1,j,k  ) + za(i,j+1,k  ) + za(i+1,j+1,k  )) );
                Real h_xi_on_zhi  = myhalf * (za(i+1,j+1,k+1) + za(i+1,j,k+1) - za(i,j+1,k+1) - za(i,j,k+1)) * dxinv;
                Real h_eta_on_zhi = myhalf * (za(i+1,j+1,k+1) + za(i,j+1,k+1) - za(i+1,j,k+1) - za(i,j,k+1)) * dyinv;
                return hzeta_inv_on_cc * (one + h_xi_on_zhi*h_xi_on_zhi + h_eta_on_zhi*h_eta_on_zhi) * hzeta_inv_on_zhi;
            });
#endif
    } else
#endif
    {
        MultiFab::Copy(lhs, rhs, 0, 0, 1, 0);
    }
}

void TerrainPoisson::setToZero (MultiFab& v)
{
    v.setVal(0);
}
#endif
