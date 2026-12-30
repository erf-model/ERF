#include <AMReX_GpuContainers.H>
#include "ERF_Kessler.H"
#include "ERF_IndexDefines.H"
#include "ERF_EOS.H"
#include "ERF_TileNoZ.H"

using namespace amrex;


/**
 * Initializes the Microphysics module.
 *
 * @param[in] cons_in Conserved variables input
 * @param[in] qc_in Cloud variables input
 * @param[in,out] qv_in Vapor variables input
 * @param[in] qi_in Ice variables input
 * @param[in] grids The boxes on which we will evolve the solution
 * @param[in] geom Geometry associated with these MultiFabs and grids
 * @param[in] dt_advance Timestep for the advance
 */
void Kessler::Init (const MultiFab& cons_in,
                    const BoxArray& /*grids*/,
                    const Geometry& geom,
                    const Real& dt_advance,
                    std::unique_ptr<MultiFab>& z_phys_nd,
                    std::unique_ptr<MultiFab>& detJ_cc)
{
    dt = dt_advance;
    m_geom = geom;

    m_z_phys_nd = z_phys_nd.get();
    m_detJ_cc   = detJ_cc.get();

    MicVarMap.resize(m_qmoist_size);
    MicVarMap = {MicVar_Kess::rain_accum};

    // initialize microphysics variables
    for (auto ivar = 0; ivar < MicVar_Kess::NumVars; ++ivar) {
        mic_fab_vars[ivar] = std::make_shared<MultiFab>(cons_in.boxArray(), cons_in.DistributionMap(),
                                                        1, cons_in.nGrowVect());
        mic_fab_vars[ivar]->setVal(0.);
    }

    // The rain of each tag set falls with the rain, and its flux is recorded beside it
    Vector<int> sed_comps{RhoQ3_comp};
    if (m_tag_sp_r >= 0) {
        for (int t = 0; t < m_tags.n_tags; ++t) { sed_comps.push_back(m_tags.tag_comp(t, m_tag_sp_r)); }
    }
    m_sed.define(cons_in.boxArray(), cons_in.DistributionMap(), sed_comps);

    if (m_tags.active()) {
        m_tag_q = std::make_shared<MultiFab>(cons_in.boxArray(), cons_in.DistributionMap(),
                                             m_tags.n_comps(), cons_in.nGrowVect());
        m_tag_q->setVal(0.);
    } else {
        m_tag_q.reset();
    }

    // The aliases first, then the data they alias
    m_tag_accum_comp.clear();
    m_tag_accum.reset();
    if (n_tag_accum() > 0) {
        m_tag_accum = std::make_shared<MultiFab>(cons_in.boxArray(), cons_in.DistributionMap(),
                                                 n_tag_accum(), cons_in.nGrowVect());
        m_tag_accum->setVal(0.);
        for (int t = 0; t < n_tag_accum(); ++t) {
            m_tag_accum_comp.push_back(std::make_shared<MultiFab>(*m_tag_accum, amrex::make_alias, t, 1));
        }
    }

    // Set class data members
    for ( MFIter mfi(cons_in, TileNoZ()); mfi.isValid(); ++mfi) {
        const auto& box3d = mfi.tilebox();

        const auto& lo = lbound(box3d);
        const auto& hi = ubound(box3d);

        nlev = box3d.length(2);
        zlo  = lo.z;
        zhi  = hi.z;
    }
}


/**
 * Initializes the Microphysics module.
 *
 * @param[in] cons_in Conserved variables input
 */
void Kessler::Copy_State_to_Micro (const MultiFab& cons_in)
{
    Copy_State_to_Micro(cons_in, nullptr);
}

void Kessler::Copy_State_to_Micro (const MultiFab& cons_in,
                                   const MultiFab* base_state)
{
    assert_base_state_available(base_state);
    const bool use_anelastic_reference_pressure =
        m_use_anelastic_reference_pressure;

    // Get the temperature, density, theta, qt and qp from input
#ifdef _OPENMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
    for ( MFIter mfi(cons_in,TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const auto& box3d = mfi.growntilebox();

        auto states_array = cons_in.array(mfi);

        auto qt_array    = mic_fab_vars[MicVar_Kess::qt]->array(mfi);
        auto qv_array    = mic_fab_vars[MicVar_Kess::qv]->array(mfi);
        auto qc_array    = mic_fab_vars[MicVar_Kess::qcl]->array(mfi);

        auto qp_array    = mic_fab_vars[MicVar_Kess::qp]->array(mfi);

        auto rho_array   = mic_fab_vars[MicVar_Kess::rho]->array(mfi);
        auto theta_array = mic_fab_vars[MicVar_Kess::theta]->array(mfi);
        auto tabs_array  = mic_fab_vars[MicVar_Kess::tabs]->array(mfi);
        auto pres_array  = mic_fab_vars[MicVar_Kess::pres]->array(mfi);
        const auto base_array = base_state ? base_state->const_array(mfi) : Array4<Real const>{};
        const Real rdOcp = m_rdOcp;

        ParallelFor( box3d, [=] AMREX_GPU_DEVICE (int i, int j, int k)
        {
            kessler_copy_state_to_micro_cell(
                states_array, base_array, rho_array, theta_array, qv_array,
                qc_array, qp_array, qt_array, tabs_array, pres_array, rdOcp,
                use_anelastic_reference_pressure, i, j, k);
        });

        if (m_tag_q) {
            const auto tag_array = m_tag_q->array(mfi);
            const int first = m_tags.first_comp;
            ParallelFor(box3d, m_tags.n_comps(), [=] AMREX_GPU_DEVICE (int i, int j, int k, int n)
            {
                tag_array(i,j,k,n) = states_array(i,j,k,first+n) / states_array(i,j,k,Rho_comp);
            });
        }
    }
}

void Kessler::Update_Micro_Vars (MultiFab& cons_in,
                                 const MultiFab* base_state)
{
    Copy_State_to_Micro(cons_in, base_state);
}
