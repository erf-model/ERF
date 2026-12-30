#include "ERF_WSM6.H"
#include "ERF_EOS.H"

using namespace amrex;

void
WSM6::Copy_Micro_to_State (MultiFab& cons)
{
    for (MFIter mfi(cons, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto& box3d = mfi.tilebox();
        auto states = cons.array(mfi);

        auto rho = mic_fab_vars[MicVar_WSM6::rho]->array(mfi);
        auto theta = mic_fab_vars[MicVar_WSM6::theta]->array(mfi);
        auto tabs = mic_fab_vars[MicVar_WSM6::tabs]->array(mfi);
        auto pres = mic_fab_vars[MicVar_WSM6::pres]->const_array(mfi);

        auto qv = mic_fab_vars[MicVar_WSM6::qv]->array(mfi);
        auto qc = mic_fab_vars[MicVar_WSM6::qc]->array(mfi);
        auto qi = mic_fab_vars[MicVar_WSM6::qi]->array(mfi);
        auto qr = mic_fab_vars[MicVar_WSM6::qr]->array(mfi);
        auto qs = mic_fab_vars[MicVar_WSM6::qs]->array(mfi);
        auto qg = mic_fab_vars[MicVar_WSM6::qg]->array(mfi);
        const Real rdOcp = m_rdOcp;
        const bool use_anelastic_reference_pressure =
            m_use_anelastic_reference_pressure;

        ParallelFor(box3d, [=]
                    AMREX_GPU_DEVICE(int i, int j, int k) {
            wsm6_copy_micro_to_state_cell(
                states, theta, rho, tabs, pres, qv, qc, qi, qr, qs, qg,
                use_anelastic_reference_pressure, rdOcp, i, j, k);
        });

        if (m_tag_q) {
            // The water written to the state is clipped at zero: keep the tags within it
            const auto tags = m_tag_q->array(mfi);
            const int first = m_tags.first_comp;
            const int n_tags = m_tags.n_tags;
            const int n_sp = m_tags.n_species;
            int sp[WSM6Tag::NumSpecies];
            for (int m = 0; m < WSM6Tag::NumSpecies; ++m) { sp[m] = m_tag_sp[m]; }
            const int sp_v = sp[0], sp_c = sp[1], sp_i = sp[2], sp_r = sp[3], sp_s = sp[4], sp_g = sp[5];
            ParallelFor(box3d, [=] AMREX_GPU_DEVICE (int i, int j, int k)
            {
                moisture_tag_limit_cell(tags, i, j, k, n_tags, n_sp, sp_v, qv(i,j,k));
                moisture_tag_limit_cell(tags, i, j, k, n_tags, n_sp, sp_c, qc(i,j,k));
                moisture_tag_limit_cell(tags, i, j, k, n_tags, n_sp, sp_i, qi(i,j,k));
                moisture_tag_limit_cell(tags, i, j, k, n_tags, n_sp, sp_r, qr(i,j,k));
                moisture_tag_limit_cell(tags, i, j, k, n_tags, n_sp, sp_s, qs(i,j,k));
                moisture_tag_limit_cell(tags, i, j, k, n_tags, n_sp, sp_g, qg(i,j,k));
                for (int n = 0; n < n_tags * n_sp; ++n) {
                    states(i,j,k,first+n) = rho(i,j,k) * tags(i,j,k,n);
                }
            });
        }
    }

    cons.FillBoundary(m_geom.periodicity());
}
