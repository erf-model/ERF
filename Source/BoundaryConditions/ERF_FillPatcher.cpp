#include <ERF_FillPatcher.H>
#include <AMReX_Arena.H>
#include <AMReX_InterpFaceReg_3D_C.H>

#include <cmath>

using namespace amrex;

namespace {

/**
 * Whether the coarse face of direction idim at (ic,jc,kc) lies between two coarse cells that the
 * fine level covers (cov holds 1 in them): two-way coupling replaces such a face by the average of
 * the fine faces over it, which the fine level has itself projected.  Never, when skip is false.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool cf_crse_face_covered (Array4<int const> const& cov, bool skip, int ic, int jc, int kc, int idim) noexcept
{
    if (!skip) { return false; }
    const int il = ic - ((idim == 0) ? 1 : 0);
    const int jl = jc - ((idim == 1) ? 1 : 0);
    const int kl = kc - ((idim == 2) ? 1 : 0);
    if (!cov.contains(ic,jc,kc) || !cov.contains(il,jl,kl)) { return false; }
    return (cov(ic,jc,kc) != 0) && (cov(il,jl,kl) != 0);
}

/**
 * interp_face_reg (AMReX_InterpFaceReg_3D_C.H) for one component, except that with skip (two-way
 * coupling) a tangential slope is not taken from a coarse face the fine level covers on both
 * sides.  The fine faces over a coarse face would then depend on what the two-way average-down
 * puts into the covered coarse faces -- at a re-entrant corner of the fine level, where the plane
 * of a coarse/fine face runs on into the region the level covers -- and the coarse/fine faces it
 * fills at the start of a coarse step would differ from the ones the fine level was projected with
 * at the end of the last.  There the slope in that direction is left out, as interp_face_reg does
 * at the edge of the domain.  With one-way coupling the covered coarse faces keep the coarse
 * level's own values, the fill is consistent from one step to the next, and nothing is left out.
 * Everywhere else this is interp_face_reg, bit for bit.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void cf_interp_face_reg (int i, int j, int k, IntVect const& rr, Array4<Real> const& fine,
                         Array4<Real const> const& crse, Array4<int const> const& cov, bool skip,
                         Box const& domface, int idim) noexcept
{
    const int ic = amrex::coarsen(i,rr[0]);
    const int jc = amrex::coarsen(j,rr[1]);
    const int kc = amrex::coarsen(k,rr[2]);
    fine(i,j,k,0) = crse(ic,jc,kc,0);

    const int fidx[3] = {i, j, k};
    const int cidx[3] = {ic, jc, kc};
    for (int t = 0; t < AMREX_SPACEDIM; ++t) {
        if (t == idim || rr[t] <= 1) { continue; }
        if (cidx[t] == domface.smallEnd(t) || cidx[t] == domface.bigEnd(t)) { continue; }
        const int dt[3] = {(t == 0) ? 1 : 0, (t == 1) ? 1 : 0, (t == 2) ? 1 : 0};
        const int ip = ic+dt[0], jp = jc+dt[1], kp = kc+dt[2];
        const int im = ic-dt[0], jm = jc-dt[1], km = kc-dt[2];
        if (cf_crse_face_covered(cov, skip, ip, jp, kp, idim) ||
            cf_crse_face_covered(cov, skip, im, jm, km, idim)) { continue; }

        const Real cp = crse(ip,jp,kp,0);
        const Real c0 = crse(ic,jc,kc,0);
        const Real cm = crse(im,jm,km,0);
        Real sf = Real(1.0);
        const Real dc = Real(0.5) * (cp - cm);
        const Real df = Real(2.0) * (cp - c0);
        const Real db = Real(2.0) * (c0 - cm);
        Real sl = (df*db >= Real(0.0)) ? amrex::min(std::abs(df),std::abs(db)) : Real(0.);
        sl = std::copysign(Real(1.),dc)*amrex::min(sl,std::abs(dc));
        if (dc != Real(0.0)) {
            sf = amrex::min(sf, sl / dc);
        }
        const Real off = (static_cast<Real>(fidx[t] - cidx[t]*rr[t]) + Real(0.5)) / Real(rr[t]) - Real(0.5);
        fine(i,j,k,0) += off * dc * sf;
    }
}

/**
 * Whether the face between the cells (i,j,k) and (i-di,j-dj,k-dk) touches a fully solid cell
 * (solid fraction one). Plain functions, not lambdas, so the kernels below can call them.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool cf_face_solid (Array4<Real const> const& tb, int i, int j, int k, int di, int dj, int dk) noexcept
{
    return (tb(i,j,k) >= Real(1.0)) || (tb(i-di,j-dj,k-dk) >= Real(1.0));
}

/**
 * Height of the immersed surface in column (i,j): the bottom of cell klo, plus one cell height per
 * fully solid cell from klo up, plus the solid fraction of the first cell that is not fully solid.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real cf_wall_height (Array4<Real const> const& tb, int i, int j, int klo, int khi, Real zlo, Real dz) noexcept
{
    Real h = Real(0.0);
    for (int k = klo; k <= khi; ++k) {
        const Real b = tb(i,j,k);
        if (b >= Real(1.0)) { h += Real(1.0); }
        else { h += amrex::max(b, Real(0.0)); break; }
    }
    return zlo + dz * (static_cast<Real>(klo) + h);
}

/**
 * Integral of ln(1 + z/z0) over the fluid part of a face spanning [zb, zb + dz], with z the height
 * above the surface zs: I(Z) = (z0 + Z) ln(1 + Z/z0) - Z between Z = max(zs, zb) - zs and
 * Z = zb + dz - zs. This is the flux a log profile puts through the fluid part of the face, so the
 * weight carries the fluid area fraction of a partly solid face as well as the profile's shape.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real cf_loglaw_weight (Real zs, Real zb, Real dz, Real z0) noexcept
{
    const Real za = amrex::max(amrex::max(zs, zb) - zs, Real(0.0));
    const Real zt = amrex::max(zb + dz - zs, Real(0.0));
    if (!(zt > za)) { return Real(0.0); }
    const Real It = (z0 + zt) * std::log(Real(1.0) + zt / z0) - zt;
    const Real Ia = (z0 + za) * std::log(Real(1.0) + za / z0) - za;
    return It - Ia;
}

} // namespace

/**
 * Fill valid and ghost data with the "state data" at the given time
 *
 * @param[in] fba        BoxArray of data to be filled at fine level
 * @param[in] fdm        DistributionMapping of data to be filled at fine level
 * @param[in] fgeom      container of geometry information at fine level
 * @param[in] cba        BoxArray of data to be filled at coarse level
 * @param[in] cdm        DistributionMapping of data to be filled at coarse level
 * @param[in] cgeom      container of geometry information at coarse level
 * @param[in] nghost     number of ghost cells to be filled
 * @param[in] nghost_set number of ghost cells in the set region
 * @param[in] ncomp      number of components to be filled
 * @param[in] interp     interpolation operator to be used
 */

ERFFillPatcher::ERFFillPatcher (BoxArray const& fba, DistributionMapping const& fdm,
                                Geometry const& fgeom,
                                BoxArray const& cba, DistributionMapping const& cdm,
                                Geometry const& cgeom,
                                int nghost, int nghost_set,
                                int ncomp, InterpBase* interp)
    : m_fba(fba),
      m_cba(cba),
      m_fdm(fdm),
      m_cdm(cdm),
      m_fgeom(fgeom),
      m_cgeom(cgeom)
{
    AMREX_ALWAYS_ASSERT(fba.ixType() == cba.ixType());

    // Vector to hold times for coarse data
    m_crse_times.resize(2);

    // Define the coarse and fine MFs
    Define(fba, fdm, fgeom, cba, cdm, cgeom,nghost, nghost_set, ncomp, interp);
}


/**
 * Redefine the coarse and fine patch MultiFabs.
 *
 * @param[in] fba        BoxArray of data to be filled at fine level
 * @param[in] fdm        DistributionMapping of data to be filled at fine level
 * @param[in] fgeom      container of geometry information at fine level
 * @param[in] cba        BoxArray of data to be filled at coarse level
 * @param[in] cdm        DistributionMapping of data to be filled at coarse level
 * @param[in] cgeom      container of geometry information at coarse level
 * @param[in] nghost     number of ghost cells to be filled
 * @param[in] nghost_set number of ghost cells in the set region
 * @param[in] ncomp      number of components to be filled
 * @param[in] interp     interpolation operator to be used
 */
void ERFFillPatcher::Define (BoxArray const& fba, DistributionMapping const& fdm,
                             Geometry const& fgeom,
                             BoxArray const& cba, DistributionMapping const& cdm,
                             Geometry const& cgeom,
                             int nghost, int nghost_set,
                             int ncomp, InterpBase* interp)
{
    AMREX_ALWAYS_ASSERT(nghost <= 0);
    AMREX_ALWAYS_ASSERT(nghost_set <= 0);
    AMREX_ALWAYS_ASSERT(nghost <= nghost_set);

    // Set data members
    m_fba = fba; m_cba = cba;
    m_fdm = fdm; m_cdm = cdm;
    m_fgeom  = fgeom;  m_cgeom = cgeom;
    m_nghost = nghost; m_nghost_subset = nghost_set;
    m_ncomp  = ncomp;  m_interp = interp;

    // Delete old MFs if they exist
    if (m_cf_crse_data_old) m_cf_crse_data_old.reset();
    if (m_cf_crse_data_new) m_cf_crse_data_new.reset();
    if (m_cf_mask) m_cf_mask.reset();
    if (m_crse_covered) m_crse_covered.reset();

    // Index type for the BL/BA
    IndexType m_ixt = fba.ixType();

    // Refinement ratios
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        m_ratio[idim] = m_fgeom.Domain().length(idim) / m_cgeom.Domain().length(idim);
    }

    // Coarse box list
    // NOTE: if we use face_cons_linear_interp then CoarseBox returns the grown box
    //       so we don't need to manually grow it here
    BoxList cbl;
    cbl.set(m_ixt);
    cbl.reserve(fba.size());
    for (int i(0); i < fba.size(); ++i) {
        Box coarse_box(interp->CoarseBox(fba[i], m_ratio));
        cbl.push_back(coarse_box);
    }

    // Box arrays for the coarse data
    BoxArray cf_cba(std::move(cbl));

    // Two coarse patches to hold the data to be interpolated
    m_cf_crse_data_old = std::make_unique<MultiFab> (cf_cba, fdm, m_ncomp, 0);
    m_cf_crse_data_new = std::make_unique<MultiFab> (cf_cba, fdm, m_ncomp, 0);

    // Which coarse cells the fine level covers, on the coarse boxes as cells grown by one, so that
    //    InterpFace can tell the coarse faces between two covered cells (cf_interp_face_reg)
    {
        const BoxArray cf_cells = amrex::convert(cf_cba, IntVect(0));
        m_crse_covered = std::make_unique<iMultiFab> (cf_cells, fdm, 1, 1);
        m_crse_covered->setVal(0);
        BoxArray covered_ba = amrex::convert(fba, IntVect(0));
        covered_ba.coarsen(m_ratio);
        const std::vector<IntVect> pshifts = m_cgeom.periodicity().shiftIntVect();
        for (MFIter mfi(*m_crse_covered); mfi.isValid(); ++mfi) {
            const Box& gbx = mfi.fabbox();
            const Array4<int>& cv = m_crse_covered->array(mfi);
            for (const auto& sh : pshifts) {
                for (const auto& is : covered_ba.intersections(gbx + sh)) {
                    const Box b = is.second - sh;
                    ParallelFor(b, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { cv(i,j,k) = 1; });
                }
            }
        }
    }

    // Integer masking array
    m_cf_mask = std::make_unique<iMultiFab> (fba, fdm, 1, 0);

    // Populate mask array.  BuildMask(fba, n, val) sets val in every cell farther than
    //    -n cells (n <= 0) from the coarse-fine boundary, so after these three steps the band
    //    of width -nghost_set holds m_set_mask, the band out to -nghost holds m_relax_mask,
    //    and the rest of the fine level holds 0
    //
    // NOTE: the relax band is not currently used.  Nothing calls FillRelax, and
    //    ERF::ReadParameters requires cf_width = 0 with two-way coupling, so the band is
    //    empty there; with one-way coupling a cf_width > 0 builds it but nothing reads it.
    //    It is kept so that relaxation can be re-enabled.
    m_cf_mask->setVal(m_set_mask);
    BuildMask(fba,nghost_set,m_relax_mask);
    BuildMask(fba,nghost,0);
}

/**
 * Build the coarse-fine mask for set and relax regions.
 *
 * @param[in] fba      BoxArray of data to be filled at fine level
 * @param[in] nghost   number of ghost cells defining the region width
 * @param[in] mask_val value assigned to selected mask cells
 */
void ERFFillPatcher::BuildMask (BoxArray const& fba,
                                int nghost,
                                int mask_val)
{
    // Minimal bounding box of fine BA plus a halo cell
    Box fba_bnd = grow(fba.minimalBox(), IntVect(1,1,1));

    BoxArray fba_per;
    Box fdomain = m_fgeom.Domain();
    // Here we add additional boxes that are periodic wraparounds of existing boxes
    if (m_fgeom.isAnyPeriodic())
    {
        Box domain_cc(fdomain); domain_cc.enclosedCells();
        BoxList bl_mf = fba.boxList();
        BoxList bl_mf_new;
        for (auto& b : bl_mf) {
            Box bcc(b); bcc.enclosedCells();

            // Per direction, collect the periodic shifts that can bring this box back
            // into the bounding box.  A box only has an image across a face it actually
            // touches, and a box that spans the domain in a direction touches both.
            int shift[AMREX_SPACEDIM][3];
            int nshift[AMREX_SPACEDIM];
            for (int dim = 0; dim < AMREX_SPACEDIM; dim++) {
                int ns = 0;
                shift[dim][ns++] = 0;                       // the box where it already is
                if (m_fgeom.isPeriodic(dim)) {
                    int n = domain_cc.length(dim);
                    if (bcc.smallEnd(dim) == domain_cc.smallEnd(dim)) { shift[dim][ns++] =  n; }
                    if (bcc.bigEnd(dim)   == domain_cc.bigEnd(dim)  ) { shift[dim][ns++] = -n; }
                }
                nshift[dim] = ns;
            }

            // Every *combination* of those shifts, not one direction at a time.  In a
            // multiply periodic domain a fine patch sitting in a periodic corner also
            // has diagonal images, e.g. (+Lx,+Ly); shifting along single axes alone
            // never generates those, and complementIn then reports the corner cells as
            // uncovered coarse-fine boundary.
            for (int kk(0); kk < nshift[2]; ++kk) {
            for (int jj(0); jj < nshift[1]; ++jj) {
            for (int ii(0); ii < nshift[0]; ++ii) {
                if (ii == 0 && jj == 0 && kk == 0) { continue; }  // already in bl_mf
                Box bb(b);
                bb.shift(IntVect(shift[0][ii],shift[1][jj],shift[2][kk]));
                bb &= fba_bnd;
                if (bb.ok()) { bl_mf_new.push_back(bb); }
            }}} // shift combinations
        } // bl_mf

        for (auto& b : bl_mf_new) {
            bl_mf.push_back(b);
        } // bl_mf
        fba_per.define(std::move(bl_mf));

    } else {
        fba_per = fba;
    }

    // BoxList and BoxArray to store complement
    BoxList com_bl; BoxArray com_ba;

    // Compute the complement
    fba_per.complementIn(com_bl,fba_bnd);

    // com_bl cannot be null since we grew with halo cells
    AMREX_ALWAYS_ASSERT(com_bl.size() > 0);

    // A band of width -nghost fine cells inside every coarse/fine face, including the top and
    // bottom faces of a level that does not reach the top or bottom of the domain (issue 4303)
    IntVect box_grow_vect(-nghost,-nghost,-nghost);

    // In z, only those coarse/fine faces start a band: drop the part of the complement that lies
    // above or below a non-periodic domain, so a level that does reach the top or bottom gets no
    // band at the physical boundary (in x and y the complement is used as it is)
    Box zdomain = convert(m_fgeom.Domain(), fba.ixType());
    zdomain.setRange(0, fba_bnd.smallEnd(0), fba_bnd.length(0));
    zdomain.setRange(1, fba_bnd.smallEnd(1), fba_bnd.length(1));
    const bool clip_z = (nghost != 0) && !m_fgeom.isPeriodic(2);

    // cf_set_width = cf_width = 0 is a special case
    // In this case we set only the normal velocities
    // (not any cell-centered quantities) and only
    // on the coarse-fine boundary itself
    if (nghost == 0) {
        if (fba.ixType()[0] == IndexType::NODE) {
            box_grow_vect = IntVect(1,0,0);
        } else if (fba.ixType()[1] == IndexType::NODE) {
            box_grow_vect = IntVect(0,1,0);
        } else if (fba.ixType()[2] == IndexType::NODE) {
            box_grow_vect = IntVect(0,0,1);
        }
    }

    // Grow the complement boxes and trim with the bounding box
    BoxList grown_bl(fba.ixType());
    for (Box bx : com_bl) {
        if (clip_z) {
            bx &= zdomain;
            if (!bx.ok()) { continue; }
        }
        bx.grow(box_grow_vect);
        bx &= fba_bnd;
        grown_bl.push_back(bx);
    }
    com_bl = std::move(grown_bl);


    // Do second complement with the grown boxes
    com_ba.define(std::move(com_bl));
    com_ba.complementIn(com_bl, fba_bnd);

    // Fill mask based upon the com_bl BoxList
    for (MFIter mfi(*m_cf_mask); mfi.isValid(); ++mfi) {
        const Box& vbx = mfi.validbox();
        const Array4<int>& mask_arr = m_cf_mask->array(mfi);

        for (auto const& b : com_bl) {
            Box com_bx = vbx & b;
            ParallelFor(com_bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                mask_arr(i,j,k) = mask_val;
            });
        }
    }
}

/**
 * Register the coarse data to be used by the ERFFillPatcher
 *
 * @param[in] crse_data data at old and new time at coarse level
 * @param[in] crse_time times at which crse_data is defined
 */

void ERFFillPatcher::RegisterCoarseData (Vector<MultiFab const*> const& crse_data,
                                         Vector<double> const& crse_time)
{
    AMREX_ALWAYS_ASSERT(crse_data.size() == 2); // old and new
    AMREX_ALWAYS_ASSERT(crse_time[1] >= crse_time[0]);

    // NOTE: CoarseBox grows the coarsened fine box by one cell in each direction whose
    //       refinement ratio is > 1 (and, for face_cons_linear_interp, that is cell-centered).
    //       Where the fine level touches the domain boundary, the grown box reaches past the
    //       coarse domain (e.g. in z when the vertical ratio is > 1), so include the ghost
    //       cells of crse_data in the copy
    IntVect src_ng = crse_data[0]->nGrowVect();
    IntVect dst_ng = m_cf_crse_data_old->nGrowVect();

    m_cf_crse_data_old->ParallelCopy(*(crse_data[0]), 0, 0, m_ncomp,
                                    src_ng, dst_ng, m_cgeom.periodicity()); // old data
    m_cf_crse_data_new->ParallelCopy(*(crse_data[1]), 0, 0, m_ncomp,
                                    src_ng, dst_ng, m_cgeom.periodicity()); // new data

    m_crse_times[0] = crse_time[0]; // time of "old" coarse data
    m_crse_times[1] = crse_time[1]; // time of "new" coarse data

    m_dt_crse = crse_time[1] - crse_time[0];
}

/**
 * Interpolate coarse data to fine face-centered data selected by the mask.
 *
 * @param[in,out] fine     fine-level data to fill
 * @param[in]     crse     coarse-level data to interpolate from
 * @param[in]     mask_val mask value selecting cells to fill
 */
void ERFFillPatcher::InterpFace (MultiFab& fine,
                                 MultiFab const& crse,
                                 int mask_val)
{
    IntVect ratio = m_ratio;

    //
    // This box is only used to make sure we don't look outside
    //     the domain for computing the slopes in the interpolation
    // We need it to be of the type of the faces being filled
    //
    // IndexType ixt = fine.boxArray().ixType();
    // Box const& domface = convert(m_cgeom.Domain(), ixt);

    // We don't need to worry about face-based domain because this is only used in the tangential interpolation
    Box per_grown_domain = m_cgeom.Domain();
    for (int dim = 0; dim < AMREX_SPACEDIM; dim++) {
        if (m_cgeom.isPeriodic(dim)) {
            per_grown_domain.grow(dim,1);
        }
    }

    for (MFIter mfi(fine); mfi.isValid(); ++mfi)
    {
        Box const& fbx = mfi.validbox();

        Array4<Real> const&       fine_arr = fine.array(mfi);
        Array4<Real const> const& crse_arr = crse.const_array(mfi);
        Array4<int const> const&  mask_arr = m_cf_mask->const_array(mfi);
        Array4<int const> const&   cov_arr = m_crse_covered->const_array(mfi);
        const bool                    skip = m_skip_covered_slopes;

        if (fbx.type(0) == IndexType::NODE) // x-faces
        {
            // Here do interpolation in the tangential directions
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D_FLAG(RunOn::Gpu,fbx,i,j,k,
            {
                if (mask_arr(i,j,k) == mask_val) { // x-faces
                    const int ii = coarsen(i,ratio[0]);
                    if (i-ii*ratio[0] == 0) {
                        cf_interp_face_reg(i,j,k,ratio,fine_arr,crse_arr,cov_arr,skip,per_grown_domain,0);
                    }
                }
            });

            // Here do interpolation in the normal direction
            //    using the fine values that have already been filled
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D_FLAG(RunOn::Gpu,fbx,i,j,k,
            {
                if (mask_arr(i,j,k) == mask_val) {
                    const int ii = coarsen(i,ratio[0]);
                    if (i-ii*ratio[0] != 0) {
                        Real const w = static_cast<Real>(i-ii*ratio[0]) * (Real(1.0)/Real(ratio[0]));
                        fine_arr(i,j,k,0) = (Real(1.0)-w) * fine_arr(ii*ratio[0],j,k,0) + w * fine_arr((ii+1)*ratio[0],j,k,0);
                    }
                }
            });

        }
        else if (fbx.type(1) == IndexType::NODE) // y-faces
        {
            // Here do interpolation in the tangential directions
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D_FLAG(RunOn::Gpu,fbx,i,j,k,
            {
                if (mask_arr(i,j,k) == mask_val) {
                    const int jj = coarsen(j,ratio[1]);
                    if (j-jj*ratio[1] == 0) {
                        cf_interp_face_reg(i,j,k,ratio,fine_arr,crse_arr,cov_arr,skip,per_grown_domain,1);
                    }
                }
            });

            // Here do interpolation in the normal direction
            //    using the fine values that have already been filled
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D_FLAG(RunOn::Gpu,fbx,i,j,k,
            {
                if (mask_arr(i,j,k) == mask_val) {
                    const int jj = coarsen(j,ratio[1]);
                    if (j-jj*ratio[1] != 0) {
                        Real const w = static_cast<Real>(j-jj*ratio[1]) * (Real(1.0)/Real(ratio[1]));
                        fine_arr(i,j,k,0) = (Real(1.0)-w) * fine_arr(i,jj*ratio[1],k,0) + w * fine_arr(i,(jj+1)*ratio[1],k,0);
                    }
                }
            });
        }
        else // z-faces
        {
            // Here do interpolation in the tangential directions
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D_FLAG(RunOn::Gpu,fbx,i,j,k,
            {
                if (mask_arr(i,j,k) == mask_val) {
                    const int kk = coarsen(k,ratio[2]);
                    if (k-kk*ratio[2] == 0) {
                        cf_interp_face_reg(i,j,k,ratio,fine_arr,crse_arr,cov_arr,skip,per_grown_domain,2);
                    }
                }
            });

            // Here do interpolation in the normal direction
            //    using the fine values that have already been filled
            AMREX_HOST_DEVICE_PARALLEL_FOR_3D_FLAG(RunOn::Gpu,fbx,i,j,k,
            {
                if (mask_arr(i,j,k) == mask_val) {
                    const int kk = coarsen(k,ratio[2]);
                    if (k-kk*ratio[2] != 0) {
                        Real const w = static_cast<Real>(k-kk*ratio[2]) * (Real(1.0)/Real(ratio[2]));
                        fine_arr(i,j,k,0) = (Real(1.0)-w) * fine_arr(i,j,kk*ratio[2],0) + w * fine_arr(i,j,(kk+1)*ratio[2],0);
                    }
                }
            });
        } // IndexType::NODE

        // Log-law fill (erf.cf_loglaw_fill), lateral faces of a box that reaches the ground only.
        // The coarse face value next to a wall is a mean of a log profile, but the linear fill
        // above spreads it over the fine sub-faces with a slope that does not know the wall: the
        // fine sub-face at the wall gets too much flow and, at a surface-layer bottom (where the
        // slope is limited to about zero), the one above it too little. Share the flux F of the
        // first coarse face above the wall among its fine sub-faces in proportion to the integral
        // of ln(1 + z/z0) over the fluid part of each (cf_loglaw_weight), so a half-solid sub-face
        // carries its fluid share too. F is the sum of the sub-face values the linear fill put
        // there, the solid ones included, and the share returns F exactly, so the average down
        // of the c/f faces gives back the coarse values (moving flux between coarse faces would
        // drive a circulation in the coarse cells next to the fine box). The wall is the top of
        // the solid stack at the bottom of the column (the solid fraction, averaged over the two
        // cells of the face), or the bottom of the domain. A wall coarse face with no fluid
        // sub-face (the two columns' walls differ by a coarse cell or more) keeps the linear fill.
        // The option is set only around the set fills (ERF::set_cf_fill_options), so the relax
        // band keeps the linear fill.
        const int ldir = (fbx.type(0) == IndexType::NODE) ? 0 : ((fbx.type(1) == IndexType::NODE) ? 1 : 2);
        if (m_loglaw && ldir < 2 && fbx.smallEnd(2) == m_fgeom.Domain().smallEnd(2))
        {
            const int di = (ldir == 0), dj = (ldir == 1);
            const int rz = ratio[2];
            const Real dzf = m_fgeom.CellSize(2);
            const Real zlo = m_fgeom.ProbLo(2);
            const Real z0  = m_loglaw_z0;
            const int klo = fbx.smallEnd(2), khi = fbx.bigEnd(2);
            const bool have_tb = (m_loglaw_tblank != nullptr);
            if (have_tb) {
                // the solid fraction is read with the face array's MFIter: same boxes and ranks
                AMREX_ALWAYS_ASSERT(m_loglaw_tblank->DistributionMap() == fine.DistributionMap() &&
                                    m_loglaw_tblank->boxArray().size() == fine.boxArray().size());
            }
            Array4<Real const> const tb = have_tb ? m_loglaw_tblank->const_array(mfi) : Array4<Real const>{};
            Box colbx = fbx; colbx.setRange(2, klo);
            ParallelFor(colbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                // the surface height of the face (the mean of its two columns; the neighbor
                // column across the coarse/fine boundary is a ghost cell of the fine blanking,
                // which holds the geometry there), and the wall cell: the first cell up the
                // column whose face is not next to a fully solid cell, found in integer
                // arithmetic so that a wall on a cell face does not round to the cell below
                const Real zs = have_tb ? Real(0.5) * (cf_wall_height(tb,i,j,klo,khi,zlo,dzf) +
                                                       cf_wall_height(tb,i-di,j-dj,klo,khi,zlo,dzf))
                                        : zlo + dzf * static_cast<Real>(klo);
                int kf = klo;
                if (have_tb) {
                    while (kf <= khi && cf_face_solid(tb,i,j,kf,di,dj,0)) { ++kf; }
                }
                const int kc0 = coarsen(kf, rz) * rz;
                if (kc0 < klo || kc0 + rz - 1 > khi) { return; }
                for (int kk = kc0; kk < kc0+rz; ++kk) {
                    if (mask_arr(i,j,kk) != mask_val) { return; }
                }
                Real F = Real(0.0), W = Real(0.0);
                for (int kk = kc0; kk < kc0+rz; ++kk) {
                    F += fine_arr(i,j,kk,0);
                    if (have_tb && cf_face_solid(tb,i,j,kk,di,dj,0)) { continue; }
                    const Real zb = zlo + dzf * static_cast<Real>(kk);
                    W += cf_loglaw_weight(zs, zb, dzf, z0);
                }
                if (W <= Real(0.0)) { return; }
                // the solid sub-faces of the wall face carry nothing; the fluid ones share the
                // whole flux of the coarse face
                for (int kk = kc0; kk < kc0+rz; ++kk) {
                    if (have_tb && cf_face_solid(tb,i,j,kk,di,dj,0)) { fine_arr(i,j,kk,0) = Real(0.0); continue; }
                    const Real zb = zlo + dzf * static_cast<Real>(kk);
                    fine_arr(i,j,kk,0) = F * cf_loglaw_weight(zs, zb, dzf, z0) / W;
                }
            });
        }
    } // MFiter
}

/**
 * Interpolate coarse data to fine cell-centered data selected by the mask.
 *
 * @param[in,out] fine     fine-level data to fill
 * @param[in]     crse     coarse-level data to interpolate from
 * @param[in]     bcr      boundary-condition records used by the interpolater
 * @param[in]     mask_val mask value selecting cells to fill
 */
void ERFFillPatcher::InterpCell (MultiFab& fine,
                                 MultiFab const& crse,
                                 Vector<BCRec> const& bcr,
                                 int mask_val)
{
    int ncomp = m_ncomp;
    IntVect ratio = m_ratio;
    IndexType m_ixt = fine.boxArray().ixType();
    Box const& cdomain = convert(m_cgeom.Domain(), m_ixt);

    for (MFIter mfi(fine); mfi.isValid(); ++mfi) {
        Box const& fbx = mfi.validbox();

        Array4<Real> const&       fine_arr = fine.array(mfi);
        Array4<Real const> const& crse_arr = crse.const_array(mfi);
        Array4<int const> const&  mask_arr = m_cf_mask->const_array(mfi);

        bool run_on_gpu = Gpu::inLaunchRegion();
        amrex::ignore_unused(run_on_gpu);

        amrex::ignore_unused(m_fgeom);

        const Box& crse_region = m_interp->CoarseBox(fbx,ratio);
        Box cslope_bx(crse_region);
        for (int dim = 0; dim < AMREX_SPACEDIM; dim++) {
            if (ratio[dim] > 1) {
                cslope_bx.grow(dim,-1);
            }
        }

        FArrayBox ccfab(cslope_bx, ncomp*AMREX_SPACEDIM, The_Async_Arena());
        Array4<Real> const& tmp = ccfab.array();
        Array4<Real const> const& ctmp = ccfab.const_array();

#ifdef AMREX_USE_GPU
        AsyncArray<BCRec> async_bcr(bcr.data(), (run_on_gpu) ? ncomp : 0);
        BCRec const* bcrp = (run_on_gpu) ? async_bcr.data() : bcr.data();
#else
        BCRec const* bcrp = bcr.data();
#endif

        AMREX_HOST_DEVICE_PARALLEL_FOR_4D_FLAG(RunOn::Gpu, cslope_bx, ncomp, i, j, k, n,
        {
            mf_cell_cons_lin_interp_mcslope(i,j,k,n, tmp, crse_arr, 0, ncomp,
                                            cdomain, ratio, bcrp);
        });

        AMREX_HOST_DEVICE_PARALLEL_FOR_4D_FLAG(RunOn::Gpu, fbx, ncomp, i, j, k, n,
        {
            if (mask_arr(i,j,k) == mask_val) mf_cell_cons_lin_interp(i,j,k,n, fine_arr, 0, ctmp,
                                                                     crse_arr, 0, ncomp, ratio);
        });
    } // MFIter
}
