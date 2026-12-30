#include <ERF_EOS.H>
#include <ERF_TileNoZ.H>

#include "ERF_DataStruct.H"
#include "ERF_Kessler.H"
#include "ERF_KesslerUtils.H"

#include <cmath>
#include <sstream>

using namespace amrex;

/**
 * Compute Precipitation-related Microphysics quantities.
 */

void Kessler::AdvanceKessler (const SolverChoice &solverChoice)
{
    BL_PROFILE("Kessler::AdvanceKessler()");
    bool do_cond = m_do_cond;
    const SatMethod sat_method = solverChoice.saturation_method;
    auto tabs    = mic_fab_vars[MicVar_Kess::tabs];
    auto domain  = m_geom.Domain();
    int k_lo = domain.smallEnd(2);
    int k_hi = domain.bigEnd(2);

    // The moisture tags move with the water they belong to: each transfer between vapor,
    // cloud water and rain takes from every tag its share of the species the water leaves
    // (its tagged fraction there) and gives it to the same tag of the species it enters
    const bool has_tags = static_cast<bool>(m_tag_q);
    const int n_tags = m_tags.n_tags;
    const int n_sp   = m_tags.n_species;
    const int sp_v   = m_tag_sp_v;
    const int sp_c   = m_tag_sp_c;
    const int sp_r   = m_tag_sp_r;
    if (solverChoice.moisture_type == MoistureType::Kessler)
    {
        MultiFab fz;
        auto ba    = tabs->boxArray();
        auto dm    = tabs->DistributionMap();
        fz.define(convert(ba, IntVect(0,0,1)), dm, 1, 0); // No ghost cells

        Real dtn  = dt;
        // NOTE: coef carries only the reference vertical spacing. The physical
        //       spacing is supplied by the inverse Jacobian in the tendency below,
        //       since detJ = dz_phys/CellSize(2). Dividing by dz_phys here as well
        //       would apply the vertical metric twice.
        Real coef = dtn * m_geom.InvCellSize(2);

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(*tabs,TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto qv_array    = mic_fab_vars[MicVar_Kess::qv]->array(mfi);
            auto qc_array    = mic_fab_vars[MicVar_Kess::qcl]->array(mfi);
            auto qp_array    = mic_fab_vars[MicVar_Kess::qp]->array(mfi);
            auto qt_array    = mic_fab_vars[MicVar_Kess::qt]->array(mfi);
            auto tabs_array  = mic_fab_vars[MicVar_Kess::tabs]->array(mfi);
            auto pres_array  = mic_fab_vars[MicVar_Kess::pres]->array(mfi);
            auto theta_array = mic_fab_vars[MicVar_Kess::theta]->array(mfi);
            auto rho_array   = mic_fab_vars[MicVar_Kess::rho]->array(mfi);
            auto tag_array   = (has_tags) ? m_tag_q->array(mfi) : Array4<Real>{};

            auto tbx = mfi.tilebox();

            Real d_fac_cond = m_fac_cond;

            ParallelFor(tbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
            {
                qv_array(i,j,k) = std::max(Real(0), qv_array(i,j,k));
                qc_array(i,j,k) = std::max(Real(0), qc_array(i,j,k));
                qp_array(i,j,k) = std::max(Real(0), qp_array(i,j,k));
                const Real qv_old = qv_array(i,j,k);
                const Real qc_old = qc_array(i,j,k);
                const Real qp_old = qp_array(i,j,k);

                Real qsat_local, dtqsat_local;
                Real pressure = pres_array(i,j,k);
                // Kessler stores pressure in mbar / hPa for the qsat helpers.
                erf_qsatw_dtqsatw(tabs_array(i,j,k), pressure, qsat_local, dtqsat_local, sat_method);

                if (qsat_local <= Real(0)) {
                    amrex::Warning("qsat computed as non-positive; setting to Real(0)!");
                    qsat_local = Real(0);
                }

                const KesslerSourceTerms source_terms = kessler_warm_rain_sources(
                    qv_array(i,j,k), qc_array(i,j,k), qp_array(i,j,k), rho_array(i,j,k),
                    pressure, qsat_local, dtqsat_local, dtn, do_cond, d_fac_cond);

                qv_array(i,j,k) += -source_terms.dq_vapor_to_cloud
                                 +  source_terms.dq_cloud_to_vapor
                                 +  source_terms.dq_rain_to_vapor;
                qc_array(i,j,k) +=  source_terms.dq_vapor_to_cloud
                                 -  source_terms.dq_cloud_to_vapor
                                 -  source_terms.dq_cloud_to_rain;
                qp_array(i,j,k) +=  source_terms.dq_cloud_to_rain
                                 -  source_terms.dq_rain_to_vapor;

                Real theta_over_T = theta_array(i,j,k)/tabs_array(i,j,k);
                theta_array(i,j,k) += theta_over_T * d_fac_cond
                    * (source_terms.dq_vapor_to_cloud
                       - source_terms.dq_cloud_to_vapor
                       - source_terms.dq_rain_to_vapor);

                qv_array(i,j,k) = std::max(Real(0), qv_array(i,j,k));
                qc_array(i,j,k) = std::max(Real(0), qc_array(i,j,k));
                qp_array(i,j,k) = std::max(Real(0), qp_array(i,j,k));

                qt_array(i,j,k) = qv_array(i,j,k) + qc_array(i,j,k);

                if (has_tags) {
                    // The saturation adjustment and rain evaporation draw on the water as
                    // it was; the conversion to rain draws on the cloud water once adjusted
                    const Real qc_adj = qc_old + source_terms.dq_vapor_to_cloud
                                               - source_terms.dq_cloud_to_vapor;
                    for (int t = 0; t < n_tags; ++t) {
                        Real& tv = tag_array(i,j,k,t*n_sp+sp_v);
                        Real& tc = tag_array(i,j,k,t*n_sp+sp_c);
                        Real& tr = tag_array(i,j,k,t*n_sp+sp_r);
                        const Real dvc = source_terms.dq_vapor_to_cloud * moisture_tag_share(tv, qv_old);
                        const Real dcv = source_terms.dq_cloud_to_vapor * moisture_tag_share(tc, qc_old);
                        const Real drv = source_terms.dq_rain_to_vapor  * moisture_tag_share(tr, qp_old);
                        tv += -dvc + dcv + drv;
                        tc +=  dvc - dcv;
                        tr += -drv;
                        const Real dcr = source_terms.dq_cloud_to_rain * moisture_tag_share(tc, qc_adj);
                        tc -= dcr;
                        tr += dcr;
                    }
                    moisture_tag_limit_cell(tag_array, i, j, k, n_tags, n_sp, sp_v, qv_array(i,j,k));
                    moisture_tag_limit_cell(tag_array, i, j, k, n_tags, n_sp, sp_c, qc_array(i,j,k));
                    moisture_tag_limit_cell(tag_array, i, j, k, n_tags, n_sp, sp_r, qp_array(i,j,k));
                }
            });
        }

        // Sedimentation couples cells only within a column. The one value read from another
        // box is the donor qp of a box's top face: the cell just above the box, a ghost cell
        // whenever the box ends below the domain top and another box sits on it. (qp at k-1
        // is not used, and rho does not change here.) The warm-rain sources above have just
        // updated qp in valid cells only, so refresh its z ghosts before the face fluxes and
        // the fall Courant number that sizes the substeps are computed; the substep loop
        // refreshes them again as the rain falls. No lateral ghost is read. When every box
        // spans the domain in z, no box sits on another, the only ghost above a box is above
        // the domain top (the top face takes no rain from it), and the fills are skipped.
        const bool fill_qp_z_ghosts = sedimentation_needs_z_ghost_fill(ba, k_lo, k_hi);
        if (fill_qp_z_ghosts) {
            mic_fab_vars[MicVar_Kess::qp]->FillBoundary(IntVect(0,0,1), m_geom.periodicity());
            if (has_tags) { m_tag_q->FillBoundary(IntVect(0,0,1), m_geom.periodicity()); }
        }

        // The rain of each tag set falls with the rain: through each face, the rain flux
        // times the tagged fraction of the rain of the cell it drains
        MultiFab fz_tag;
        if (has_tags) { fz_tag.define(fz.boxArray(), fz.DistributionMap(), n_tags, 0); }

        auto const& ma_rho_arr = mic_fab_vars[MicVar_Kess::rho]->const_arrays();
        auto const& ma_qp_arr = mic_fab_vars[MicVar_Kess::qp]->const_arrays();
        // The sedimentation CFL uses fall speed, not precipitating mass flux.
        // fz holds rho * Vt * qp only once the substep loop below fills it, so the
        // reduction computes Vt from the same face state that loop uses. Each face is checked
        // against the physical height of the cell it drains, as the limiter below is, so
        // fast rain aloft in tall cells is not sized by the thinnest cell near the ground.
        // A face inside the domain is also checked against the cell below it, the one its
        // rain falls into (kessler_sizing_detJ): the count is fixed here, at the start of
        // the step, while the cells below the rain front are still dry, and this covers the
        // first cell the front enters.  Beyond that the donor cap in the substep loop
        // (kessler_limit_precip_flux) is the backstop and keeps qp non-negative.  At the
        // bottom of a box that does not touch the ground the cell below is a ghost cell;
        // detJ_cc has one, filled by make_J.
        // On an EB mesh detJ is the volume fraction, not a cell height, so the sizing uses
        // the reference dz there (J = 1).  The limiter and the tendency below still use the
        // volume fraction, so small cut cells can be donor-capped.
        const auto ma_dJ = (m_detJ_cc && solverChoice.terrain_type != TerrainType::EB)
                         ? m_detJ_cc->const_arrays() : MultiArray4<const Real>{};
        const Real dz_ref = m_geom.CellSize(2);
        const Real dt_full = dt;
        GpuTuple<Real> max_courant_tuple = ParReduce(TypeList<ReduceOpMax>{},
                                                         TypeList<Real>{},
                                                         fz, IntVect(0),
                                                         [=] AMREX_GPU_DEVICE (int box_no, int i, int j, int k) noexcept
                                                         -> GpuTuple<Real>
                                                         {
                                                             const auto& rho_arr = ma_rho_arr[box_no];
                                                             const auto& qp_arr = ma_qp_arr[box_no];
                                                             const Real rho_km1 = (k == k_lo) ? rho_arr(i,j,k) : rho_arr(i,j,k-1);
                                                             const Real rho_k = (k == k_hi+1) ? rho_arr(i,j,k-1) : rho_arr(i,j,k);
                                                             const Real qp_km1 = (k == k_lo) ? qp_arr(i,j,k) : qp_arr(i,j,k-1);
                                                             const Real qp_k = (k == k_hi+1) ? qp_arr(i,j,k-1) : qp_arr(i,j,k);
                                                             const KesslerFaceState face_state =
                                                                 kessler_face_state(k, k_lo, k_hi, rho_km1, rho_k, qp_km1, qp_k);
                                                             const int donor_k = kessler_face_donor_k(k, k_hi);
                                                             const Real detJ_donor = (ma_dJ) ? ma_dJ[box_no](i,j,donor_k) : Real(1);
                                                             const Real detJ_below = (ma_dJ && k > k_lo) ? ma_dJ[box_no](i,j,k-1) : detJ_donor;
                                                             return { kessler_fall_courant(
                                                                 kessler_terminal_velocity(face_state.rho, face_state.qp),
                                                                 dt_full, dz_ref,
                                                                 kessler_sizing_detJ(k, k_lo, k_hi, detJ_donor, detJ_below)) };
                                                         });
        Real max_courant = get<0>(max_courant_tuple);
        //
        // ParReduce over a MultiFab gives the local rank maximum here.  Every rank must
        //    arrive at the SAME substep count: otherwise different parts of the domain
        //    advance with different effective timesteps, the answer depends on the number
        //    of ranks, and the ranks make different numbers of the collective FillBoundary
        //    calls in the substep loop below.  A rank owning no boxes would also see
        //    ReduceOpMax's lowest() initial value here.  (SAM's PrecipFall does this same
        //    reduction for the same reasons.)
        //
        ParallelDescriptor::ReduceRealMax(max_courant);

        //
        // A NaN or infinite Courant number, or one that asks for more substeps than any
        //    healthy state does, means the rain or density handed in is not usable; name
        //    the cause here rather than casting it to an int.
        //
        if (!std::isfinite(max_courant) ||
            max_courant > kessler_sedimentation_cfl_max * Real(kessler_max_sedimentation_substeps)) {
            std::ostringstream message;
            message.precision(17);
            message << "Kessler: cannot size the rain sedimentation substeps: the largest fall"
                    << " Courant number is " << max_courant << " (dt=" << dt
                    << ", dz=" << dz_ref << "), which would need more than "
                    << kessler_max_sedimentation_substeps << " substeps."
                    << " The rain or density handed to the sedimentation is not usable.";
            Abort(message.str());
        }

        int n_substep = kessler_num_sedimentation_substeps(max_courant);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(n_substep >= 1,
                                         "Kessler: Number of precipitation substeps must be greater than 0!");
        coef /= Real(n_substep);
        dtn  /= Real(n_substep);

        for (int nsub(0); nsub<n_substep; ++nsub)
        {
            BL_PROFILE("Kessler::sedimentation_substep");
            // Each substep updates qp in valid cells only, so refresh its z ghosts before the
            // next one; otherwise the two boxes sharing a z face compute different fluxes
            // through it and the column budget does not close. The fill above serves the
            // first substep.
            if (fill_qp_z_ghosts && nsub > 0) {
                mic_fab_vars[MicVar_Kess::qp]->FillBoundary(IntVect(0,0,1), m_geom.periodicity());
                if (has_tags) { m_tag_q->FillBoundary(IntVect(0,0,1), m_geom.periodicity()); }
            }

#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
            for ( MFIter mfi(*tabs, TileNoZ()); mfi.isValid(); ++mfi ){
                auto rho_array = mic_fab_vars[MicVar_Kess::rho]->array(mfi);
                auto qp_array  = mic_fab_vars[MicVar_Kess::qp]->array(mfi);
                auto rain_accum_array = mic_fab_vars[MicVar_Kess::rain_accum]->array(mfi);
                auto fz_array  = fz.array(mfi);
                auto sed_array = m_sed.down->array(mfi);
                const auto inflow_array = (m_sed_inflow) ? m_sed_inflow->const_array(mfi)
                                                         : Array4<const Real>{};
                const int inflow_flag = m_sed.inflow_flag_comp();
                const Real inv_dt = Real(1) / dt;

                const auto dJ_array = (m_detJ_cc) ? m_detJ_cc->const_array(mfi) : Array4<const Real>{};
                const auto tag_array = (has_tags) ? m_tag_q->array(mfi) : Array4<Real>{};
                const auto fzt_array = (has_tags) ? fz_tag.array(mfi) : Array4<Real>{};
                const auto tag_accum_array = (m_tag_accum) ? m_tag_accum->array(mfi) : Array4<Real>{};

                const Box& tbx = mfi.tilebox();
                const Box& tbz = mfi.tilebox(IntVect(0,0,1),IntVect(0));

                ParallelFor(tbz, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                {
                    const Real rho_km1 = (k == k_lo) ? rho_array(i,j,k) : rho_array(i,j,k-1);
                    const Real rho_k = (k == k_hi+1) ? rho_array(i,j,k-1) : rho_array(i,j,k);
                    const Real qp_km1 = (k == k_lo) ? qp_array(i,j,k) : qp_array(i,j,k-1);
                    const Real qp_k = (k == k_hi+1) ? qp_array(i,j,k-1) : qp_array(i,j,k);
                    const int donor_k = kessler_face_donor_k(k, k_hi);
                    const KesslerFaceState face_state =
                        kessler_face_state(k, k_lo, k_hi, rho_km1, rho_k, qp_km1, qp_k);

                    const Real terminal_velocity = kessler_terminal_velocity(face_state.rho, face_state.qp);
                    const Real donor_rho = rho_array(i,j,donor_k);
                    const Real donor_qp = std::max(Real(0), qp_array(i,j,donor_k));
                    const Real donor_detJ = (dJ_array) ? dJ_array(i,j,donor_k) : Real(1);
                    // The face flux uses face rho and donor qp. The limiter uses donor rho,
                    // donor qp, and donor detJ because it caps how much rain can leave the donor
                    // cell in this substep.
                    // Cap outgoing flux by the donor cell's detJ-weighted available rain water:
                    // F * dt / dz <= rho_donor * qp_donor * detJ_donor.
                    // This keeps compressed cells from losing more rain than they contain.
                    fz_array(i,j,k) = kessler_limit_precip_flux(
                        kessler_precip_flux(face_state.rho, terminal_velocity, face_state.qp),
                        donor_rho, donor_qp, donor_detJ, coef);

                    // At the top of a fine patch the rain coming in is the coarse level's
                    // flux through that face, not one built from interpolated ghost cells
                    if (inflow_array && inflow_array(i,j,k,inflow_flag) > Real(0.5)) {
                        fz_array(i,j,k) = inflow_array(i,j,k,0) * inv_dt;
                    }

                    if (has_tags) {
                        const bool inflow_face = inflow_array && inflow_array(i,j,k,inflow_flag) > Real(0.5);
                        const Real share_qp = std::max(Real(0), qp_array(i,j,donor_k));
                        for (int t = 0; t < n_tags; ++t) {
                            fzt_array(i,j,k,t) = (inflow_face)
                                ? inflow_array(i,j,k,1+t) * inv_dt
                                : fz_array(i,j,k) * moisture_tag_share(tag_array(i,j,donor_k,t*n_sp+sp_r), share_qp);
                        }
                    }

                    // Record the flux the cell update below uses, after its small-value cutoff
                    if (!kessler_is_small_sedimentation_value(fz_array(i,j,k))) {
                        sed_array(i,j,k,0) += fz_array(i,j,k) * dtn;
                        if (has_tags) {
                            for (int t = 0; t < n_tags; ++t) { sed_array(i,j,k,1+t) += fzt_array(i,j,k,t) * dtn; }
                        }
                    }

                    if(k==k_lo){
                        // Surface accumulation stores the bottom-face precipitation mass per area
                        // increment converted to liquid-water depth.
                        rain_accum_array(i,j,k) = rain_accum_array(i,j,k)
                                                + kessler_rain_accumulation_increment(fz_array(i,j,k) * dtn);
                        // and each tag set's share of it, from the tagged flux
                        if (tag_accum_array) {
                            for (int t = 0; t < n_tags; ++t) {
                                tag_accum_array(i,j,k,t) += kessler_rain_accumulation_increment(fzt_array(i,j,k,t) * dtn);
                            }
                        }
                    }
                });

                ParallelFor(tbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
                {
                    Real dJinv = (dJ_array) ? Real(1)/dJ_array(i,j,k) : Real(1);

                    // Threshold local face-flux copies only. Neighboring cells share fz
                    // faces, so the cell update must not mutate fz while applying the
                    // small-value cutoff.
                    Real f_hi = fz_array(i,j,k+1);
                    Real f_lo = fz_array(i,j,k  );

                    if (kessler_is_small_sedimentation_value(f_hi)) {
                        f_hi = Real(0);
                    }
                    if (kessler_is_small_sedimentation_value(f_lo)) {
                        f_lo = Real(0);
                    }
                    Real dq_sed = kessler_sedimentation_tendency(
                        f_hi, f_lo, rho_array(i,j,k), dJinv, coef);
                    if (kessler_is_small_sedimentation_value(dq_sed)) {
                        dq_sed = Real(0);
                    }

                    qp_array(i,j,k) +=  dq_sed;
                    qp_array(i,j,k)  = std::max(Real(0), qp_array(i,j,k));

                    // The tags take the same fluxes, cut off where the rain's are
                    if (has_tags && dq_sed != Real(0)) {
                        const bool hi_on = (f_hi != Real(0));
                        const bool lo_on = (f_lo != Real(0));
                        for (int t = 0; t < n_tags; ++t) {
                            tag_array(i,j,k,t*n_sp+sp_r) += kessler_sedimentation_tendency(
                                hi_on ? fzt_array(i,j,k+1,t) : Real(0),
                                lo_on ? fzt_array(i,j,k  ,t) : Real(0),
                                rho_array(i,j,k), dJinv, coef);
                        }
                    }
                    if (has_tags) {
                        moisture_tag_limit_cell(tag_array, i, j, k, n_tags, n_sp, sp_r, qp_array(i,j,k));
                    }
                });
            }
        }
    }

    if (solverChoice.moisture_type == MoistureType::Kessler_NoRain) {
        if (!do_cond) { return; }
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
        for ( MFIter mfi(*tabs,TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            auto qv_array    = mic_fab_vars[MicVar_Kess::qv]->array(mfi);
            auto qc_array    = mic_fab_vars[MicVar_Kess::qcl]->array(mfi);
            auto qt_array    = mic_fab_vars[MicVar_Kess::qt]->array(mfi);
            auto tabs_array  = mic_fab_vars[MicVar_Kess::tabs]->array(mfi);
            auto theta_array = mic_fab_vars[MicVar_Kess::theta]->array(mfi);
            auto pres_array  = mic_fab_vars[MicVar_Kess::pres]->array(mfi);
            auto tag_array   = (has_tags) ? m_tag_q->array(mfi) : Array4<Real>{};

            auto tbx = mfi.tilebox();

            Real d_fac_cond = m_fac_cond;

            ParallelFor(tbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
            {
                qc_array(i,j,k) = std::max(Real(0), qc_array(i,j,k));
                const Real qv_old = qv_array(i,j,k);
                const Real qc_old = qc_array(i,j,k);

                Real qsat, dtqsat;

                Real pressure = pres_array(i,j,k);
                // Kessler stores pressure in mbar / hPa for the qsat helpers.
                erf_qsatw_dtqsatw(tabs_array(i,j,k), pressure, qsat, dtqsat, sat_method);

                const KesslerSaturationAdjustment saturation_adjustment =
                    kessler_saturation_adjustment(qv_array(i,j,k), qc_array(i,j,k), qsat, dtqsat,
                                                  do_cond, d_fac_cond);

                qv_array(i,j,k) += -saturation_adjustment.dq_vapor_to_cloud
                                 +  saturation_adjustment.dq_cloud_to_vapor;
                qc_array(i,j,k) +=  saturation_adjustment.dq_vapor_to_cloud
                                 -  saturation_adjustment.dq_cloud_to_vapor;

                Real theta_over_T = theta_array(i,j,k)/tabs_array(i,j,k);
                theta_array(i,j,k) += theta_over_T * d_fac_cond
                    * (saturation_adjustment.dq_vapor_to_cloud - saturation_adjustment.dq_cloud_to_vapor);

                qv_array(i,j,k) = std::max(Real(0), qv_array(i,j,k));
                qc_array(i,j,k) = std::max(Real(0), qc_array(i,j,k));

                qt_array(i,j,k) = qv_array(i,j,k) + qc_array(i,j,k);

                if (has_tags) {
                    for (int t = 0; t < n_tags; ++t) {
                        Real& tv = tag_array(i,j,k,t*n_sp+sp_v);
                        Real& tc = tag_array(i,j,k,t*n_sp+sp_c);
                        const Real dvc = saturation_adjustment.dq_vapor_to_cloud * moisture_tag_share(tv, qv_old);
                        const Real dcv = saturation_adjustment.dq_cloud_to_vapor * moisture_tag_share(tc, qc_old);
                        tv += -dvc + dcv;
                        tc +=  dvc - dcv;
                    }
                    moisture_tag_limit_cell(tag_array, i, j, k, n_tags, n_sp, sp_v, qv_array(i,j,k));
                    moisture_tag_limit_cell(tag_array, i, j, k, n_tags, n_sp, sp_c, qc_array(i,j,k));
                }
            });
        }
    }
}
