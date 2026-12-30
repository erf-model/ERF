#include "ERF_MoistureTagInterp.H"

using namespace amrex;

MoistureTagInterp::MoistureTagInterp (const MoistureTagLayout& layout, const int scomp,
                                      const int ncomp, const IntVect& ratio)
    : m_layout(layout), m_scomp(scomp), m_ncomp(ncomp), m_ratio(ratio)
{
    for (int t = 0; t < layout.n_comps(); ++t) {
        if (fills(layout.first_comp + t)) { m_active = true; }
    }
}

bool
MoistureTagInterp::fills (const int n) const
{
    if (!m_layout.is_tag(n)) { return false; }
    const int pc = m_layout.parent_comp[(n - m_layout.first_comp) % m_layout.n_species];
    return n  >= m_scomp && n  < m_scomp + m_ncomp &&
           pc >= m_scomp && pc < m_scomp + m_ncomp;
}

void
MoistureTagInterp::save (const MultiFab& crse_patch)
{
    if (!m_active) { return; }
    const MoistureTagLayout L = m_layout;
    const int scomp = m_scomp;
    const int ncomp = m_ncomp;
    const int ntag  = L.n_comps();
    m_crse_ratio = std::make_unique<MultiFab>(crse_patch.boxArray(), crse_patch.DistributionMap(),
                                              ntag, crse_patch.nGrowVect());
    for (MFIter mfi(crse_patch); mfi.isValid(); ++mfi) {
        const Box bx = crse_patch[mfi].box();
        const Array4<const Real> s = crse_patch.const_array(mfi);
        const Array4<Real> r = m_crse_ratio->array(mfi);
        ParallelFor(bx, ntag, [=] AMREX_GPU_DEVICE (int i, int j, int k, int t) noexcept
        {
            const int n  = L.first_comp + t;
            const int pc = L.parent_comp[t % L.n_species];
            if (n < scomp || n >= scomp + ncomp || pc < scomp || pc >= scomp + ncomp) {
                r(i,j,k,t) = Real(0);
                return;
            }
            Real f = moisture_tag_fraction(s(i,j,k,n-scomp), s(i,j,k,pc-scomp));
            if (f < Real(0)) {
                // No water in the cell: the fraction of the water around it, so that tags
                // labelling all the water still add up to it where the fine cells have some
                Real st = Real(0), sq = Real(0);
                for (int kk = amrex::max(k-1, bx.smallEnd(2)); kk <= amrex::min(k+1, bx.bigEnd(2)); ++kk) {
                for (int jj = amrex::max(j-1, bx.smallEnd(1)); jj <= amrex::min(j+1, bx.bigEnd(1)); ++jj) {
                for (int ii = amrex::max(i-1, bx.smallEnd(0)); ii <= amrex::min(i+1, bx.bigEnd(0)); ++ii) {
                    const Real q = s(ii,jj,kk,pc-scomp);
                    if (q > Real(0)) {
                        st += amrex::max(s(ii,jj,kk,n-scomp), Real(0));
                        sq += q;
                    }
                }}}
                f = moisture_tag_fraction(st, sq);
            }
            r(i,j,k,t) = (f < Real(0)) ? Real(0) : f;
        });
    }
}

void
MoistureTagInterp::apply (MultiFab& fine_patch, const IntVect& ng, const Box& region)
{
    if (!m_active) { return; }
    AMREX_ALWAYS_ASSERT(m_crse_ratio &&
                        m_crse_ratio->size() == fine_patch.size() &&
                        m_crse_ratio->DistributionMap() == fine_patch.DistributionMap());
    const MoistureTagLayout L = m_layout;
    const int scomp = m_scomp;
    const int ncomp = m_ncomp;
    const int ntag  = L.n_comps();
    const IntVect rr = m_ratio;
    for (MFIter mfi(fine_patch); mfi.isValid(); ++mfi) {
        const Box bx = amrex::grow(mfi.validbox(), ng) & region;
        if (bx.isEmpty()) { continue; }
        const Box cbx = (*m_crse_ratio)[mfi].box();
        const Array4<Real> s = fine_patch.array(mfi);
        const Array4<const Real> r = m_crse_ratio->const_array(mfi);
        ParallelFor(bx, ntag, [=] AMREX_GPU_DEVICE (int i, int j, int k, int t) noexcept
        {
            const int n  = L.first_comp + t;
            const int pc = L.parent_comp[t % L.n_species];
            if (n < scomp || n >= scomp + ncomp || pc < scomp || pc >= scomp + ncomp) { return; }
            IntVect ic = amrex::coarsen(IntVect(AMREX_D_DECL(i,j,k)), rr);
            ic = amrex::max(amrex::min(ic, cbx.bigEnd()), cbx.smallEnd());
            s(i,j,k,n-scomp) = s(i,j,k,pc-scomp) * r(ic, t);
        });
    }
    m_crse_ratio.reset();
}
