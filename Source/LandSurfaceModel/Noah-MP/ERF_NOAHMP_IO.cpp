/*
 * Driver-owned I/O for the ERF Noah-MP interface: the per-step land plotfile
 * and checkpoint/restart of the full Noah-MP prognostic state (plus the precip
 * snapshots).
 */

#include <cstdio>
#include <string>
#include <memory>

#include <AMReX_VisMF.H>
#include <AMReX_Utility.H>

#include <ERF_NOAHMP.H>
#include <ERF_ReadCheckpointMF.H>

using namespace amrex;

// See ERF_NOAHMP.H.
void
NOAHMP::with_land_comm (const std::function<void(NoahmpIO_type&, bool, bool, int)>& fn) const
{
    auto& blocks = const_cast<NoahmpIO_vector&>(noahmpio_vect);
    if (m_num_nests <= 1) {
#ifdef AMREX_USE_MPI
        const int color = blocks.empty() ? MPI_UNDEFINED : 1;
        MPI_Comm land_comm = MPI_COMM_NULL;
        MPI_Comm_split(ParallelDescriptor::Communicator(), color,
                       ParallelDescriptor::MyProc(), &land_comm);
        if (land_comm == MPI_COMM_NULL) return; // land-free rank
        const int land_comm_f = static_cast<int>(MPI_Comm_c2f(land_comm));
        const std::size_t nblk = blocks.size();
        for (std::size_t i = 0; i < nblk; ++i) {
            const int saved = blocks[i].comm;
            blocks[i].comm  = land_comm_f;
            fn(blocks[i], i == 0, i + 1 == nblk, -1);
            blocks[i].comm  = saved;
        }
        MPI_Comm_free(&land_comm);
#else
        const std::size_t nblk = blocks.size();
        for (std::size_t i = 0; i < nblk; ++i) {
            fn(blocks[i], i == 0, i + 1 == nblk, -1);
        }
#endif
        return;
    }

    for (int nest = 0; nest < m_num_nests; ++nest) {
        amrex::Vector<std::size_t> local_ids;
        for (std::size_t i = 0; i < blocks.size(); ++i) {
            if (i < static_cast<std::size_t>(m_block_nest_id.size()) &&
                m_block_nest_id[i] == nest) {
                local_ids.push_back(i);
            }
        }
#ifdef AMREX_USE_MPI
        const int color = local_ids.empty() ? MPI_UNDEFINED : 1;
        MPI_Comm nest_comm = MPI_COMM_NULL;
        MPI_Comm_split(ParallelDescriptor::Communicator(), color,
                       ParallelDescriptor::MyProc(), &nest_comm);
        if (nest_comm == MPI_COMM_NULL) continue; // rank owns no boxes in this nest
        const int nest_comm_f = static_cast<int>(MPI_Comm_c2f(nest_comm));
        const std::size_t nloc = local_ids.size();
        for (std::size_t k = 0; k < nloc; ++k) {
            NoahmpIO_type& blk = blocks[local_ids[k]];
            const int saved = blk.comm;
            blk.comm        = nest_comm_f;
            fn(blk, k == 0, k + 1 == nloc, nest);
            blk.comm        = saved;
        }
        MPI_Comm_free(&nest_comm);
#else
        const std::size_t nloc = local_ids.size();
        for (std::size_t k = 0; k < nloc; ++k) {
            fn(blocks[local_ids[k]], k == 0, k + 1 == nloc, nest);
        }
#endif
    }
}

// Per-step NetCDF land output; cadence owned by the caller. Fans out over the local
// boxes (per nest when multiple sibling nests share this level).
void
NOAHMP::Plot_Landfile (const int& nstep)
{
    if (m_has_nc_file) {
        char buf[64];
        std::snprintf(buf, sizeof(buf), "lnd%05d", nstep);
        if (ParallelDescriptor::IOProcessor()) {
            amrex::UtilCreateDirectory(std::string(buf), 0755);
        }
        ParallelDescriptor::Barrier();
    }
    with_land_comm([nstep](NoahmpIO_type& noahmpio, bool is_first, bool is_last, int nest_idx) {
        noahmpio.WriteLand(nstep, is_first, is_last, nest_idx);
    });
}

// Write/read the full NoahMP prognostic state to/from a NetCDF restart dir so a
// restart reproduces a cold-start trajectory bitwise (#3255).
void
NOAHMP::Write_Lsm_Restart (const std::string& dir) const
{
    // NetCDF (land-owning ranks) and VisMF below (full communicator) are separate
    // collective scopes; a land-free early `return` here would skip the VisMF call.
    with_land_comm([&dir](NoahmpIO_type& noahmpio, bool is_first, bool is_last, int nest_idx) {
        noahmpio.WriteRestart(dir, is_first, is_last, nest_idx);
    });

    // Also save the precip snapshots so the next land call after restart differences
    // against the same baseline (no precip dropped or double-counted).
    if (m_lev < int(m_precip_accum_prev.size())) {
        for (int s(0); s < NoahmpPrecipSlot::NumSlots; ++s) {
            if (m_precip_accum_prev[m_lev][s]) {
                amrex::VisMF::Write(*m_precip_accum_prev[m_lev][s],
                                    m_precip_snapshot_name(dir, m_lev, s));
            }
        }
    }
}

void
NOAHMP::Read_Lsm_Restart (const std::string& dir)
{
    Read_Lsm_Restart(dir, amrex::Vector<int>{});
}

void
NOAHMP::Read_Lsm_Restart (const std::string& dir, const amrex::Vector<int>& nest_file_slots)
{
    // Same collective-scope split as Write_Lsm_Restart. When nest_file_slots is
    // provided (from identity-validated Manifest matching), map each current nest
    // to its recorded checkpoint slot rather than assuming list-position order.
    with_land_comm([&dir, &nest_file_slots, this](NoahmpIO_type& noahmpio, bool is_first, bool is_last, int nest_idx) {
        int slot_to_read = nest_idx;
        if (!nest_file_slots.empty()) {
            const int cur = (m_num_nests <= 1) ? 0 : nest_idx;
            AMREX_ALWAYS_ASSERT(cur >= 0 && cur < static_cast<int>(nest_file_slots.size()));
            slot_to_read = nest_file_slots[cur];
        }
        noahmpio.ReadRestart(dir, is_first, is_last, slot_to_read);
    });

    // Read saved precip snapshots into a staging store; the first Advance copies them
    // into the live snapshots. Legacy checkpoints lack the files -> Advance cold-seeds.
    for (int s(0); s < NoahmpPrecipSlot::NumSlots; ++s) {
        const std::string name = m_precip_snapshot_name(dir, m_lev, s);
        if (erf_checkpoint::file_exists_on_io(name + "_H")) {
            auto mf = std::make_unique<amrex::MultiFab>();
            amrex::VisMF::Read(*mf, name);
            m_precip_accum_restored[s] = std::move(mf);
        }
    }
}
