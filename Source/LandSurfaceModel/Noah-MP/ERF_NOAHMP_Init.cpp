/*
 * NOAHMP::Init: builds the surface (lsm) geometry and coupling MultiFabs, sizes
 * and initializes one NoahmpIO_type per box, and broadcasts the firing parameters.
 */

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <system_error>
#include <vector>
#include <limits>

#include <AMReX.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Utility.H>

#include <ERF_NOAHMP.H>
#include <ERF_NOAHMP_HostThreads.H>
#include <ERF_NOAHMP_LevelDriver.H>
#include <ERF_Constants.H>
#ifdef ERF_USE_NETCDF
#include <ERF_NCInterface.H>
#endif
#include <NoahmpFatal.H>

using namespace amrex;

namespace {

bool
is_ident_char (char c)
{
    return std::isalnum(static_cast<unsigned char>(c)) || c == '_';
}

//
// Find the value of the last assignment to `key` inside the first `&group` record of a
// Fortran namelist file, the way the driver's single READ(nml=group) sees it: everything
// before the group header, after the group's terminating '/', or inside a group with
// another name is invisible to that READ and must not be scanned (a stale assignment in
// a leftover block would otherwise be reported against a file the driver accepts).
// Within the group, keys are case-insensitive and may appear anywhere on a line, several
// assignments may share a line, '!' starts a comment outside a string, and a string
// value may be delimited by either quote (a doubled quote inside is a literal one) or,
// as gfortran accepts, not delimited at all. Returns false if the key is not assigned
// in that group (including when the group itself is absent).
//
bool
namelist_string_value (const std::string& file, const std::string& group,
                       const std::string& key, std::string& value)
{
    std::ifstream in(file);
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const std::size_t n = text.size();

    auto iequal = [] (const std::string& a, const std::string& b) {
        if (a.size() != b.size()) { return false; }
        for (std::size_t k = 0; k < a.size(); ++k) {
            if (std::toupper(static_cast<unsigned char>(a[k])) !=
                std::toupper(static_cast<unsigned char>(b[k]))) { return false; }
        }
        return true;
    };
    // Read a quoted string starting at the opening quote text[i]; returns one past the
    // closing quote (or n if it is unterminated).
    auto read_quoted = [&] (std::size_t i, std::string* out) {
        const char q = text[i++];
        while (i < n) {
            if (text[i] == q) {
                if (i + 1 < n && text[i+1] == q) {
                    if (out) { out->push_back(q); }
                    i += 2;
                    continue;
                }
                return i + 1;
            }
            if (out) { out->push_back(text[i]); }
            ++i;
        }
        return n;
    };

    bool found = false;
    bool in_group = false;
    std::size_t i = 0;
    while (i < n) {
        const char c = text[i];
        if (!in_group) {
            // Skip records until the group header, honoring comments so a commented-out
            // '&group' does not open the scan. '&' starts a group in list-directed
            // namelist input; '$' is the pre-standard spelling gfortran also accepts.
            if (c == '!') {
                while (i < n && text[i] != '\n') { ++i; }
            } else if (c == '&' || c == '$') {
                const std::size_t start = ++i;
                while (i < n && is_ident_char(text[i])) { ++i; }
                in_group = iequal(text.substr(start, i - start), group);
            } else {
                ++i;
            }
            continue;
        }
        if (c == '\'' || c == '"') {
            i = read_quoted(i, nullptr);
        } else if (c == '!') {
            while (i < n && text[i] != '\n') { ++i; }
        } else if (c == '/' || c == '&' || c == '$') {
            // '/' terminates the group ('&end'/'$end' are pre-standard spellings of the
            // same thing), and the READ consumes exactly one group: stop scanning.
            break;
        } else if (is_ident_char(c)) {
            const std::size_t start = i;
            while (i < n && is_ident_char(text[i])) { ++i; }
            if (!iequal(text.substr(start, i - start), key)) { continue; }
            std::size_t j = i;
            while (j < n && std::isspace(static_cast<unsigned char>(text[j]))) { ++j; }
            if (j >= n || text[j] != '=') { continue; }
            ++j;
            while (j < n && std::isspace(static_cast<unsigned char>(text[j]))) { ++j; }
            std::string v;
            if (j < n && (text[j] == '\'' || text[j] == '"')) {
                j = read_quoted(j, &v);
            } else {
                while (j < n && !std::isspace(static_cast<unsigned char>(text[j])) &&
                       text[j] != ',' && text[j] != '/' && text[j] != '!') {
                    v.push_back(text[j++]);
                }
            }
            // A later assignment overrides an earlier one, as in a Fortran namelist read.
            found = true;
            value = v;
            i = j;
        } else {
            ++i;
        }
    }

    // Trim, since Fortran pads its character variables with blanks.
    const auto first = value.find_first_not_of(' ');
    const auto last  = value.find_last_not_of(' ');
    value = (first == std::string::npos) ? std::string{} : value.substr(first, last - first + 1);
    return found;
}

//
// Check, before the Fortran driver runs, every file it is about to open.
//
// The driver reports a missing file with a Fortran WRITE on rank 0 and then calls
// NoahmpIO_abort(), which reaches amrex::Abort through the handler installed in
// NOAHMP::Init with no message at all. The user sees only "Noah-MP fatal error" -- for
// a missing namelist.erf, a missing NoahmpTable.TBL and a missing land setup file alike
// -- with the one line that says which file it wanted lost with the Fortran unit. So
// look for them here and name the missing one.
//
// The driver reads its setup file from ERF_SETUP_FILE_01/02/03 in namelist.erf for
// levels 0/1/2 (NoahmpReadNamelistMod.F90) and has no fourth. This is a diagnostic, not
// a second namelist reader: it aborts only on something that is certainly wrong (a file
// that does not exist) and only warns when it cannot find the setup-file entry, since
// the driver itself is the authority on what namelist.erf says.
//
// For a run initialized from wrfinput files, wrfinput_file is the level's
// erf.nc_init_file_<lev>, and the setup file is expected to be that same file, so that the
// land state and ERF's terrain and land mask come from one source; a different file is
// allowed (a land state spun up separately, for example) but warned about.  If namelist.erf
// names no setup file for the level, NOAHMP::Init hands the driver wrfinput_file instead
// (SetSetupFileIfUnset), and this says so.
//
// On a finer level started from WRF or metgrid nest files, each file in
// erf.nc_init_file_<lev> is the setup file of the boxes inside its footprint (SetSetupFile
// in NOAHMP::Init), so those files are checked instead of the namelist entry.
//
// Called on every rank; the file system is checked on the I/O rank only and the others
// wait at the barrier, so they do not run ahead into the driver while it is checked.
//
void
noahmp_preflight (int lev,
                  const Vector<std::string>& level_init_files,
                  bool idealized_init,
                  const std::string& wrfinput_file)
{
    if (ParallelDescriptor::IOProcessor()) {
        const std::string namelist = "namelist.erf";
        const std::string table    = "NoahmpTable.TBL";

        if (!amrex::FileExists(namelist)) {
            amrex::Abort("Noah-MP: " + namelist + " was not found in the run directory. The "
                         "Noah-MP driver reads its physics options and the name of its land "
                         "setup file from it; a template is in "
                         "Submodules/Noah-MP/drivers/erf/tests/namelist.erf.");
        }
        if (!amrex::FileExists(table)) {
            amrex::Abort("Noah-MP: " + table + " was not found in the run directory. Copy "
                         "it from Submodules/Noah-MP/parameters/NoahmpTable.TBL.");
        }

        // amrex::FileExists is a stat-style test: it is also true for a directory and
        // for a file this rank cannot read, and namelist_string_value would then scan
        // an empty string and misreport the problem below as a missing key. Say
        // "unreadable" distinctly. (peek() forces the first read, which is what fails
        // on a directory; an empty namelist.erf is reported here too, since the driver
        // cannot read its group from one either.)
        {
            std::ifstream probe(namelist);
            if (!probe || probe.peek() == std::char_traits<char>::eof()) {
                amrex::Abort("Noah-MP: " + namelist + " exists but cannot be read (or is "
                             "empty). Check that it is a regular, readable file and "
                             "contains the &NOAHLSM_OFFLINE namelist group.");
            }
        }
        if (lev > 2) {
            amrex::Abort("Noah-MP: the driver reads a land setup file for levels 0-2 only "
                         "(ERF_SETUP_FILE_01..03 in namelist.erf); level " + std::to_string(lev) +
                         " has none. Limit amr.max_level to 2.");
        }

        // The driver rejects ZLVL (the reference height is now staged per column as DZ8W),
        // but says so with a WRITE that is usually lost, so a namelist.erf carried over from
        // an older setup would stop with only the generic message.
        // The driver reads exactly one group from namelist.erf: NOAHLSM_OFFLINE
        // (NoahmpReadNamelistMod.F90); scan only that group, as its READ does.
        const std::string group = "NOAHLSM_OFFLINE";

        std::string zlvl;
        if (namelist_string_value(namelist, group, "ZLVL", zlvl)) {
            amrex::Abort("Noah-MP: " + namelist + " sets ZLVL, which is no longer a Noah-MP "
                         "namelist option: ERF passes the reference height to Noah-MP for every "
                         "column (DZ8W). Remove ZLVL from " + namelist + ".");
        }

        if (!idealized_init && lev > 0 && !level_init_files.empty()) {
            for (const std::string& fname : level_init_files) {
                if (!amrex::FileExists(fname)) {
                    amrex::Abort("Noah-MP: the WRF nest land setup file '" + fname +
                                 "' from erf.nc_init_file_" + std::to_string(lev) +
                                 " does not exist.");
                }
            }
        } else {
            const std::string key = "ERF_SETUP_FILE_0" + std::to_string(lev + 1);
            std::string setup_file;
            if ((!namelist_string_value(namelist, group, key, setup_file) || setup_file.empty())
                && !wrfinput_file.empty()) {
                amrex::Print() << "Noah-MP: " << namelist << " names no " << key << ", so level "
                               << lev << " takes its land setup file from erf.nc_init_file_" << lev
                               << " ('" << wrfinput_file << "')\n";
            } else if (setup_file.empty()) {
                amrex::Print() << "WARNING: Noah-MP: could not find " << key << " in " << namelist
                               << ". It names the wrfinput-format NetCDF file Noah-MP reads its "
                                  "land state from at level " << lev << " (soil and vegetation "
                                  "type, soil temperature and moisture, and the WRF grid "
                                  "attributes); if it is missing the driver will stop.\n";
            } else if (!amrex::FileExists(setup_file)) {
                amrex::Abort("Noah-MP: the land setup file '" + setup_file + "' named by " + key +
                             " in " + namelist + " does not exist.");
            } else if (!wrfinput_file.empty()) {
                std::error_code ec;
                const bool same = std::filesystem::equivalent(setup_file, wrfinput_file, ec);
                if (!same) {
                    amrex::Print() << "WARNING: Noah-MP: " << key << " in " << namelist << " names '"
                                   << setup_file << "', but ERF starts level " << lev << " from '"
                                   << wrfinput_file << "'. Noah-MP takes its land state from the "
                                      "first and ERF its terrain and land mask from the second; "
                                      "they are expected to be the same file.\n";
                }
            }
        }
    }
    ParallelDescriptor::Barrier();
}

//
// Whether namelist.erf names a land setup file for level lev (ERF_SETUP_FILE_0<lev+1>; the
// driver has entries for levels 0-2 only). Read on the I/O rank and broadcast, so every
// rank takes the same branch in Init. A missing or unreadable namelist reads as "no",
// which leaves the level on interp_from_lev0; noahmp_preflight reports such a file
// whenever a level does run the driver.
//
bool
namelist_names_setup_file (int lev)
{
    int named = 0;
    if (ParallelDescriptor::IOProcessor() && lev >= 0 && lev <= 2) {
        const std::string namelist = "namelist.erf";
        std::string setup_file;
        if (amrex::FileExists(namelist) &&
            namelist_string_value(namelist, "NOAHLSM_OFFLINE",
                                  "ERF_SETUP_FILE_0" + std::to_string(lev + 1), setup_file) &&
            !setup_file.empty()) {
            named = 1;
        }
    }
    ParallelDescriptor::Bcast(&named, 1, ParallelDescriptor::IOProcessorNumber());
    return named != 0;
}

} // namespace

void
NOAHMP::noahmp_abort (const char* msg)
{
    // The driver's own aborts pass no message: it WRITEs the reason to standard output
    // on rank 0 first, and that line is usually lost when the job is killed. NOAHMP::Init
    // checks the files the driver opens beforehand (noahmp_preflight); what reaches
    // this default is a problem inside one of them, so point at the likely ones.
    amrex::Abort((msg && *msg) ? msg :
        "Noah-MP fatal error in the Fortran driver. Its explanation is written to "
        "standard output on rank 0 and is usually lost when the job stops; check for a "
        "malformed namelist.erf (every *_TIMESTEP and *_OPTION is an integer), a "
        "NoahmpTable.TBL that does not match the land-use scheme (MMINLU), or a land "
        "setup file missing one of the fields Noah-MP reads.");
}

void
NOAHMP::Init (const int& lev,
              const MultiFab& cons_in,
              const Geometry& geom,
              const Geometry& geom0,
              Vector<BCRec>& domain_bcs_type,
              IntVect& refRatio,
              const Real& dt,
              Vector<Vector<std::string>>& nc_init_file)
{
    // Install Noah-MP's fatal-error handler once: route NoahmpIO_fatal() through
    // amrex::Abort so a fatal error propagates via MPI_Abort. See NoahmpFatal.H.
    static const bool noahmp_fatal_installed = []() {
        NoahmpIO_set_fatal_handler([](const char* msg){
            // On a helper thread (erf.noahmp_host_threads) this does not return: the thread
            // that started it aborts instead
            erf_noahmp::park_failed_helper(msg);
            noahmp_abort(msg);
        });
        return true;
    }();
    amrex::ignore_unused(noahmp_fatal_installed);

    // Noah-MP's own physics checks end the run with a bare Fortran STOP (27 of them, e.g.
    // "Error: Solar radiation budget problem in NoahMP LSM"), which exits with status 0.
    // main() installs an atexit trap that turns any exit() while AMReX is still
    // initialized into a failure status; see install_exit_trap in main.cpp.

    // dt is a placeholder: ERF::make_lsm_at_level passes zero, because the level's step is
    // not known yet when the level is built. Nothing here may depend on it; the step is
    // checked against NOAH_TIMESTEP in Advance_With_State, where it is real.
    amrex::ignore_unused(dt);

    m_lev   = lev;
    m_interp_pending = true;
    m_geom  = geom;
    m_geom0 = geom0;

    // Init runs again when a level is rebuilt (a regrid, including the one a restart
    // can trigger), and the setVal below re-installs the lsm_undefined sentinel in the
    // radiation inputs; make Advance_With_State re-check them rather than trust a
    // verdict from before the wipe, and let it see that this is a rebuild.
    m_checked_radiation_inputs = false;
    m_warned_radiation_inputs  = false;
    m_checked_land_mask        = false;
    m_first_advance_nstep      = -1;

    // Likewise drop the precip snapshots: they carry the BoxArray and DistributionMapping
    // of the accumulators at the time they were allocated, and a rebuilt level's
    // accumulators may have new ones. prepare_precip_snapshots re-seeds them on the next
    // driver call, from the checkpoint (m_precip_accum_restored) or from the current values.
    m_precip_accum_prev.clear();

    m_domain_bcs_type = domain_bcs_type;
    m_refRatio = refRatio;

    Box domain = geom.Domain();

    // Resolve NSOIL from erf.lsm_nsoil before building the collective LSM fabs (same
    // value the parent used via Lsm_Data_Size()); namelist NSOIL asserted below.
    m_ensure_nsoil_resolved();

    // The fixed 2D fields are identity-mapped; their names mirror the enum order.
    LsmDataMap.resize(m_lsm_data_size);
    LsmDataName.resize(m_lsm_data_size);
    for (int i(0); i < LsmData_NOAHMP::NumVars; ++i) { LsmDataMap[i] = i; }
    {
        // Names from the same registry as the enum, so they cannot drift.
        const std::vector<std::string> fixed_names = {
            NOAHMP_LSMDATA_FIELDS(NOAHMP_QUOTE)
        };
        AMREX_ALWAYS_ASSERT(int(fixed_names.size()) == LsmData_NOAHMP::NumVars);
        for (int i(0); i < LsmData_NOAHMP::NumVars; ++i) { LsmDataName[i] = fixed_names[i]; }
    }
    // Per-layer soil profile: 3 groups of m_nsoil, layer index 1-based (WRF SMOIS_k).
    {
        const char* group[m_num_soil_groups] = {"smois", "sh2o", "tslb"};
        for (int g(0); g < m_num_soil_groups; ++g) {
            for (int k(0); k < m_nsoil; ++k) {
                int idx = soil_data_idx(g,k);
                LsmDataMap[idx]  = idx;
                LsmDataName[idx] = std::string(group[g]) + "_" + std::to_string(k+1);
            }
        }
    }

    LsmFluxMap  = {LsmFlux_NOAHMP::t_flux         , LsmFlux_NOAHMP::q_flux         ,
                   LsmFlux_NOAHMP::tau13          , LsmFlux_NOAHMP::tau23          };
    LsmFluxName = {"t_flux"         , "q_flux"         ,
                   "tau13"          , "tau23"          };

    // NOTE: relies on all boxes in ba spanning zlo..zhi; otherwise dm/ba no longer
    //       line up and lsm data/flux vars can't be copied directly in a parfor.

    // Set 2D box array for lsm data
    IntVect ng(1,1,0);
    BoxArray ba = cons_in.boxArray();
    DistributionMapping dm = cons_in.DistributionMap();
    BoxList bl_lsm = ba.boxList();
    for (auto& b : bl_lsm) { b.setRange(2,0); }
    BoxArray ba_lsm(std::move(bl_lsm));

    // Set up lsm geometry
    const RealBox& dom_rb = m_geom.ProbDomain();
    const Real*    dom_dx = m_geom.CellSize();
    RealBox lsm_rb = dom_rb;
    Real lsm_dx[AMREX_SPACEDIM] = {AMREX_D_DECL(dom_dx[0],dom_dx[1],m_dz_lsm)};
    Real lsm_z_hi = dom_rb.lo(2);
    Real lsm_z_lo = lsm_z_hi - Real(m_nz_lsm)*lsm_dx[2];
    lsm_rb.setHi(2,lsm_z_hi); lsm_rb.setLo(2,lsm_z_lo);
    m_lsm_geom.define( ba_lsm.minimalBox(), lsm_rb, m_geom.Coord(), m_geom.isPeriodic() );

    // Create the data (CC), runtime-sized (fixed 2D fields + 3*m_nsoil) so soil scales
    // with NSOIL. lsm_lev0_data pointers are populated later by the parent.
    lsm_fab_data.resize(m_lsm_data_size);
    lsm_lev0_data.resize(m_lsm_data_size, nullptr);
    for (auto ivar = 0; ivar < m_lsm_data_size; ++ivar) {
        lsm_fab_data[ivar] = std::make_shared<MultiFab>(ba_lsm, dm, 1, ng);
        lsm_fab_data[ivar]->setVal(lsm_undefined);
    }

    // Create the fluxes (CC with ghost cells for averaging)
    for (auto ivar = 0; ivar < LsmFlux_NOAHMP::NumVars; ++ivar) {
        lsm_fab_flux[ivar] = std::make_shared<MultiFab>(ba_lsm, dm, 1, ng);
        lsm_fab_flux[ivar]->setVal(lsm_undefined);
    }

    // Level 0 always runs the Noah-MP driver: the driver reads its land state from the
    // file ERF_SETUP_FILE_01 in namelist.erf names, whatever ERF's own initialization is,
    // and there is no coarser level for the other branch (interp_from_lev0) to take it
    // from. This used to follow only from ERF::nc_init_file's static default being
    // {{""}} -- one empty string at level 0, so the vector below is never empty there,
    // with or without erf.nc_init_file_0 -- which is how an idealized run could use
    // Noah-MP at all. Say it outright so it does not rest on that placeholder.
    //
    // A finer level runs the driver if it has a land setup file of its own. A run
    // initialized from WRF or metgrid files names it with erf.nc_init_file_<lev>, which also
    // supplies that level's atmosphere. An idealized run has no such file -- its atmosphere
    // comes from the sounding or the problem setup -- so there the namelist's
    // ERF_SETUP_FILE_0<lev+1> alone decides: a nested land file whose I_PARENT_START,
    // J_PARENT_START and PARENT_GRID_RATIO place it in its parent's (the driver reads those
    // in NoahmpReadLandHeader). Without one, the level takes its land state from level 0
    // (interp_from_lev0) and the radiation written to its own inputs goes unused. The rule
    // is noahmp_level_runs_driver. The namelist is read only where it decides, on every
    // rank alike: the conditions do not depend on the rank, and its broadcast is collective.
    const bool has_init_file = !nc_init_file[lev].empty();
    const bool namelist_names_setup = (lev > 0 && !has_init_file && m_idealized_init)
                                    ? namelist_names_setup_file(lev) : false;
    m_has_nc_file = noahmp_level_runs_driver(lev, has_init_file, m_idealized_init,
                                             namelist_names_setup);
    if (lev > 0 && m_land_from_level0) { m_has_nc_file = false; }
    // ERF passes elapsed time since the level-0 file, while this driver begins its
    // ITIMESTEP sequence when ERF creates the finer level from its own file. Sibling
    // nests at one level share that one ITIMESTEP, so they must start together: a later
    // sibling would remake the level, which a level running its own driver refuses.
    m_time_origin = 0.0;
    if (lev > 0 && m_wrfinput_init && m_has_nc_file && m_nest_start_times &&
        lev < static_cast<int>(m_nest_start_times->size()) &&
        !(*m_nest_start_times)[lev].empty()) {
        const auto& starts = (*m_nest_start_times)[lev];
        m_time_origin = starts[0];
        for (int i = 1; i < static_cast<int>(starts.size()); ++i) {
            if (!noahmp_same_start_time(starts[i], m_time_origin)) {
                amrex::Abort("Noah-MP at level " + std::to_string(lev) + ": sibling nests in "
                             "erf.nc_init_file_" + std::to_string(lev) + " start at t = " +
                             std::to_string(m_time_origin) + " s (entry 0) and t = " +
                             std::to_string(starts[i]) + " s (entry " + std::to_string(i) +
                             "). The level's land model keeps one ITIMESTEP clock, so its "
                             "nests must have the same Times.");
            }
        }
    }
    if (lev > 0) {
        Print() << "Noah-MP at level " << lev << ": "
                << (m_has_nc_file ? "runs the land model on its own setup file"
                                  : "takes its land state from level 0") << std::endl;
    }
    m_nest_identities.clear();
    if (m_has_nc_file) {
        Print() << "Noah-MP initialization started" << std::endl;

        noahmp_preflight(lev, nc_init_file[lev], m_idealized_init,
                         (m_wrfinput_init && has_init_file) ? nc_init_file[lev][0]
                                                            : std::string());

        const bool use_wrf_hierarchy = (!m_idealized_init && m_wrf_hierarchy != nullptr &&
                                        m_wrf_hierarchy->has_level(lev));
        const bool multi_nest = (!m_idealized_init && nc_init_file[lev].size() > 1);
        m_num_nests = multi_nest ? static_cast<int>(nc_init_file[lev].size()) : 1;

        std::vector<NoahmpNestFootprint> nest_footprints;
        if (use_wrf_hierarchy && lev > 0) {
            const auto& nodes = m_wrf_hierarchy->levels[lev];
            nest_footprints.reserve(nodes.size());
            for (const auto& node : nodes) {
                nest_footprints.push_back({node.lo_x, node.lo_y, node.hi_x, node.hi_y});
            }
            if (multi_nest) {
                Print() << "Noah-MP at level " << lev << ": initializing " << m_num_nests
                        << " sibling WRF nests from erf.nc_init_file_" << lev << std::endl;
            }
        } else if (multi_nest) {
            amrex::Abort("Noah-MP: multiple sibling WRF init files at level " +
                         std::to_string(lev) + " require a validated WRF nest hierarchy.");
        }

        // Size noahmpio_vect to the local boxes. A rank owning no boxes leaves it
        // empty and relies on the class-level m_itimestep/m_dtbl instead.
        if (cons_in.local_size() > 0) {
            noahmpio_vect.resize(cons_in.local_size(), lev);
        }
        m_block_nest_id.assign(cons_in.local_size(), 0);

        // Pinned buffer space for all the boxes
        noahmp_input_tmp.resize(cons_in.local_size());
        noahmp_output_tmp.resize(cons_in.local_size());

        int klo = domain.smallEnd(2);

        // Iterate over the multifab and noahmpio objects together, using the
        // multifab to set the per-box bounds on each noahmpio object.
        int idb = 0;
        for (MFIter mfi(cons_in); mfi.isValid(); ++mfi, ++idb) {

            Box bx = mfi.tilebox();

            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(bx.smallEnd(2) == klo,
                "NoahMP Init: box does not start at klo; z-decomposed grids are unsupported.");

            bx.makeSlab(2,klo);

            // Pinned buffers per box; output carries the 2D outputs + 3 soil groups.
            noahmp_input_tmp[idb]  = std::make_unique<FArrayBox>(bx, NoahmpInputComp::NumComps , The_Pinned_Arena());
            noahmp_output_tmp[idb] = std::make_unique<FArrayBox>(bx, NoahmpOutputComp::NumComps + m_num_soil_groups*m_nsoil, The_Pinned_Arena());

            NoahmpIO_type* noahmpio = &noahmpio_vect[idb];

            noahmpio->blkid = idb;
            noahmpio->level = lev;
            noahmpio->ScalarInitDefault();
            noahmpio->rank = ParallelDescriptor::MyProc();
            noahmpio->comm = MPI_Comm_c2f(ParallelDescriptor::Communicator());

            // namelist.erf holds noahmpio-specific parameters, read Fortran-side.
            noahmpio->ReadNamelist();

            // A run started from wrfinput files gives Noah-MP each level's own file as its
            // land setup file wherever namelist.erf names none, so the file is named once
            // (erf.nc_init_file_<lev>).  The header reader opens the files of this level and
            // every coarser one, so name them all; the namelist's own names are kept.
            if (m_wrfinput_init) {
                for (int ilev = 0; ilev <= lev && ilev <= 2; ++ilev) {
                    if (!nc_init_file[ilev].empty() && !nc_init_file[ilev][0].empty()) {
                        noahmpio->SetSetupFileIfUnset(ilev, nc_init_file[ilev][0]);
                    }
                }
            }

            // Assert namelist NSOIL matches erf.lsm_nsoil (used to size the fabs) so a
            // mismatch fails loudly rather than truncating the soil diagnostics.
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(noahmpio->nsoil == m_nsoil,
                "namelist.erf NSOIL does not match erf.lsm_nsoil (default 4); "
                "set erf.lsm_nsoil to the Noah-MP soil-layer count");

            if (use_wrf_hierarchy && lev > 0) {
                const int nest_id = noahmp_match_box_to_nest(
                    nest_footprints,
                    bx.smallEnd(0), bx.smallEnd(1),
                    bx.bigEnd(0),   bx.bigEnd(1));
                if (nest_id < 0) {
                    amrex::Abort("Noah-MP at level " + std::to_string(lev) +
                                 ": box (" + std::to_string(bx.smallEnd(0)) + "," +
                                 std::to_string(bx.smallEnd(1)) + ")..(" +
                                 std::to_string(bx.bigEnd(0)) + "," +
                                 std::to_string(bx.bigEnd(1)) +
                                 ") does not fall uniquely inside any wrfinput file in erf.nc_init_file_" +
                                 std::to_string(lev) + ".");
                }
                m_block_nest_id[idb] = nest_id;
                const auto& node = m_wrf_hierarchy->levels[lev][nest_id];
                noahmpio->SetSetupFile(node.meta.path);
                noahmpio->SetGridOffset(node.lo_x, node.lo_y);
            }

            // NetCDF land-file headers (also Fortran-side)
            noahmpio->ReadLandHeader();

            // Set domain/memory/tile bounds from the tile. All three are set to the
            // same bounds for now; may change for special memory management later.
            noahmpio->xstart = bx.smallEnd(0);
            noahmpio->xend   = bx.bigEnd(0);
            noahmpio->ystart = bx.smallEnd(1);
            noahmpio->yend   = bx.bigEnd(1);

            // Domain, tile, and memory bounds are all equal for now (single-slab model).
            auto set_grid_bounds = [](NoahmpIO_type* io, int x0, int x1, int y0, int y1) {
                io->ids=io->its=io->ims=x0; io->ide=io->ite=io->ime=x1;
                io->jds=io->jts=io->jms=y0; io->jde=io->jte=io->jme=y1;
                io->kds=io->kts=io->kms=1;  io->kde=io->kte=io->kme=2;
            };
            set_grid_bounds(noahmpio, noahmpio->xstart, noahmpio->xend, noahmpio->ystart, noahmpio->yend);

            // Allocate Fortran IO memory from the bounds above + namelist/header info
            noahmpio->VarInitDefault();

            // NoahmpTable.TBL input
            noahmpio->ReadTable();

            // Read/initialize from the NetCDF land file
            noahmpio->ReadLandMain();

            // Compute initial values not supplied by the land file
            noahmpio->InitMain();
        }

        // Initial land plotfile (tag 0); must run on the land-owning subcomm(s), not the
        // full comm, or a land-free rank never joins the collective nf90_create.
        Print() << "Noah-MP writing lnd.nc file at lev: " << lev << std::endl;
        Plot_Landfile(0);

        // Broadcast DTBL, NSNOW, and the initial substep counter so every rank
        // (including land-free ranks) agrees on firing and checkpoint identity metadata.
        m_dtbl      = noahmpio_vect.empty() ? std::numeric_limits<Real>::lowest()
                                            : static_cast<Real>(noahmpio_vect[0].DTBL);
        m_itimestep = noahmpio_vect.empty() ? std::numeric_limits<int>::lowest()
                                            : noahmpio_vect[0].itimestep;
        m_nsnow     = noahmpio_vect.empty() ? std::numeric_limits<int>::lowest()
                                            : noahmpio_vect[0].nsnow;
        ParallelDescriptor::ReduceRealMax(m_dtbl);
        ParallelDescriptor::ReduceIntMax(m_itimestep);
        ParallelDescriptor::ReduceIntMax(m_nsnow);

        // Record canonical per-nest identities for checkpoint Manifest write/restore.
        // Active footprint (lo_x..hi_x, lo_y..hi_y) may be a strict subset of the
        // setup-file payload dimensions (nx x ny) when a refinement patch is cropped.
        if (use_wrf_hierarchy) {
            const auto& nodes = m_wrf_hierarchy->levels[lev];
            m_nest_identities.reserve(nodes.size());
            for (int n = 0; n < static_cast<int>(nodes.size()); ++n) {
                const auto& node = nodes[n];
                int act_lo_x = std::numeric_limits<int>::max();
                int act_lo_y = std::numeric_limits<int>::max();
                int act_hi_x = std::numeric_limits<int>::lowest();
                int act_hi_y = std::numeric_limits<int>::lowest();
                bool found_active = false;
                for (int bi = 0; bi < static_cast<int>(ba_lsm.size()); ++bi) {
                    const Box& b = ba_lsm[bi];
                    if (b.smallEnd(0) >= node.lo_x && b.bigEnd(0) <= node.hi_x &&
                        b.smallEnd(1) >= node.lo_y && b.bigEnd(1) <= node.hi_y) {
                        act_lo_x = std::min(act_lo_x, b.smallEnd(0));
                        act_lo_y = std::min(act_lo_y, b.smallEnd(1));
                        act_hi_x = std::max(act_hi_x, b.bigEnd(0));
                        act_hi_y = std::max(act_hi_y, b.bigEnd(1));
                        found_active = true;
                    }
                }
                erf_wrf_nest::NoahmpRestartEntry e;
                e.level    = lev;
                e.slot     = multi_nest ? n : -1;
                e.file     = multi_nest
                                 ? ("Level_" + std::to_string(lev) + "_" + std::to_string(n) + ".nc")
                                 : ("Level_" + std::to_string(lev) + ".nc");
                e.lo_x     = found_active ? act_lo_x : node.lo_x;
                e.lo_y     = found_active ? act_lo_y : node.lo_y;
                e.hi_x     = found_active ? act_hi_x : node.hi_x;
                e.hi_y     = found_active ? act_hi_y : node.hi_y;
                e.nx       = node.meta.nx;
                e.ny       = node.meta.ny;
                e.xoffset  = node.lo_x;
                e.yoffset  = node.lo_y;
                e.grid_id  = node.meta.has_grid_id ? node.meta.grid_id : -1;
                e.ancestry = node.ancestry;
                e.dx       = (node.meta.dx > 0.0) ? node.meta.dx : static_cast<double>(m_geom.CellSize(0));
                e.dy       = (node.meta.dy > 0.0) ? node.meta.dy : static_cast<double>(m_geom.CellSize(1));
                e.nsoil    = m_nsoil;
                e.nsnow    = m_nsnow;
                m_nest_identities.push_back(std::move(e));
            }
        } else {
            const Box min_bx = ba_lsm.minimalBox();
            int payload_meta[4] = {min_bx.length(0), min_bx.length(1),
                                   min_bx.smallEnd(0), min_bx.smallEnd(1)};
#ifdef ERF_USE_NETCDF
            if (ParallelDescriptor::IOProcessor()) {
                // Mirror Fortran NoahmpReadLandHeader: on-disk restart NX/NY come from
                // the setup file's WEST-EAST/SOUTH-NORTH_GRID_DIMENSION - 1, and
                // xoffset/yoffset compound I_PARENT_START/J_PARENT_START across levels
                // 0..lev even when the active ERF patch is a cropped subset of the file.
                int xoff = 0, yoff = 0;
                int nx_file = 0, ny_file = 0;
                bool ok = true;
                for (int ilev = 0; ilev <= lev; ++ilev) {
                    const std::string key = "ERF_SETUP_FILE_0" + std::to_string(ilev + 1);
                    std::string setup_path;
                    if (!namelist_string_value("namelist.erf", "NOAHLSM_OFFLINE", key, setup_path) ||
                        !amrex::FileExists(setup_path)) {
                        ok = false;
                        break;
                    }
                    try {
                        auto ncf = ncutils::NCFile::open(setup_path, NC_NOWRITE);
                        std::vector<int> v_is, v_js, v_rr;
                        if (ncf.has_attr("I_PARENT_START"))    { ncf.get_attr("I_PARENT_START", v_is); }
                        if (ncf.has_attr("J_PARENT_START"))    { ncf.get_attr("J_PARENT_START", v_js); }
                        if (ncf.has_attr("PARENT_GRID_RATIO")) { ncf.get_attr("PARENT_GRID_RATIO", v_rr); }
                        if (v_is.empty() || v_js.empty() || v_rr.empty()) {
                            ncf.close();
                            ok = false;
                            break;
                        }
                        xoff = v_rr[0] * (xoff + v_is[0] - 1);
                        yoff = v_rr[0] * (yoff + v_js[0] - 1);
                        if (ilev == lev) {
                            std::vector<int> v_we, v_sn;
                            if (ncf.has_attr("WEST-EAST_GRID_DIMENSION"))   { ncf.get_attr("WEST-EAST_GRID_DIMENSION", v_we); }
                            if (ncf.has_attr("SOUTH-NORTH_GRID_DIMENSION")) { ncf.get_attr("SOUTH-NORTH_GRID_DIMENSION", v_sn); }
                            if (v_we.empty() || v_sn.empty()) {
                                ncf.close();
                                ok = false;
                                break;
                            }
                            nx_file = v_we[0] - 1;
                            ny_file = v_sn[0] - 1;
                        }
                        ncf.close();
                    } catch (...) {
                        ok = false;
                        break;
                    }
                }
                if (ok && nx_file > 0 && ny_file > 0) {
                    payload_meta[0] = nx_file;
                    payload_meta[1] = ny_file;
                    payload_meta[2] = xoff;
                    payload_meta[3] = yoff;
                }
            }
            ParallelDescriptor::Bcast(payload_meta, 4, ParallelDescriptor::IOProcessorNumber());
#endif
            erf_wrf_nest::NoahmpRestartEntry e;
            e.level    = lev;
            e.slot     = -1;
            e.file     = "Level_" + std::to_string(lev) + ".nc";
            e.lo_x     = min_bx.smallEnd(0);
            e.lo_y     = min_bx.smallEnd(1);
            e.hi_x     = min_bx.bigEnd(0);
            e.hi_y     = min_bx.bigEnd(1);
            e.nx       = payload_meta[0];
            e.ny       = payload_meta[1];
            e.xoffset  = payload_meta[2];
            e.yoffset  = payload_meta[3];
            e.grid_id  = -1;
            e.ancestry = "";
            e.dx       = static_cast<double>(m_geom.CellSize(0));
            e.dy       = static_cast<double>(m_geom.CellSize(1));
            e.nsoil    = m_nsoil;
            e.nsnow    = m_nsnow;
            m_nest_identities.push_back(std::move(e));
        }

        // Guard against a decomposition in which no rank owns a land box.
        // DTBL is real(NOAH_TIMESTEP) from namelist.erf, and NOAH_TIMESTEP defaults to
        // -9999 in the driver, so this is what an absent NOAH_TIMESTEP looks like. (It is
        // not about land: noahmpio_vect is sized by boxes, land or not, so every rank that
        // owns a box contributes a DTBL to the max.)
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(m_dtbl > Real(0.0),
            "Noah-MP: the Noah-MP timestep is not positive. Set NOAH_TIMESTEP (in seconds, "
            "an integer) in namelist.erf.");
        // The ERF-step-versus-NOAH_TIMESTEP constraint is enforced in Advance_With_State:
        // the dt this function receives is a placeholder zero (see the top of Init), so a
        // check against it here -- there used to be one -- could never fire.

        Print() << "Noah-MP initialization completed" << std::endl;
    } // has nc_init_file

};

//
// Compare ERF's land mask with Noah-MP's (#5490).
//
// The surface layer picks land or water for a column from ERF's mask (lmask_lev: 0 is
// water, 1 or more land), which comes from erf.is_land or the init file's LANDMASK. Noah-MP
// integrates a column where its setup file's XLAND is below 1.5 and XICE below the sea-ice
// threshold, and skips the rest (NoahmpDriverMainMod.F90). Nothing reconciles the two: a
// column ERF treats as land that Noah-MP skips gets no land fluxes, and a column Noah-MP
// integrates that ERF treats as water has its fluxes ignored. Count each kind and name the
// first few cells.
//
// Sea ice is counted apart from open water. real.exe writes sea ice in a wrfinput for Noah
// or Noah-MP as ice-category land with XICE = 1 (adjust_for_seaice_post in WRF's
// share/module_soil_pre.F), so ERF's mask calls it land; WRF gives such columns to its
// sea-ice scheme (seaice_noah), which ERF does not have (#5528). No land mask fixes those.
//
void
NOAHMP::check_land_mask (const iMultiFab& lmask)
{
    if (m_mask_check == MaskCheck::Off) { return; }

    // NoahmpIO%XICE_THRESHOLD, which the driver sets in NoahmpIOVarInitMod and does not
    // expose to C++
    constexpr Real xice_threshold = Real(0.5);

    // The first few cells of each kind, by linear index in the level's domain
    constexpr int nlist = 5;
    const Box& domain = m_geom.Domain();
    const Long nx = domain.length(0);
    auto linear = [&] (int i, int j) {
        return Long(j - domain.smallEnd(1)) * nx + Long(i - domain.smallEnd(0));
    };

    // [0]: ERF land, Noah-MP open water; [1]: ERF water, a Noah-MP land column;
    // [2]: ERF land, Noah-MP sea ice
    constexpr int nkind = 3;
    Long count[nkind] = {0, 0, 0};
    std::vector<Long> first[nkind];

    // noahmpio_vect is indexed by the local boxes of cons, whose BoxArray and
    // DistributionMapping lmask shares (as a 2D slab)
    int idb = 0;
    for (MFIter mfi(lmask); mfi.isValid(); ++mfi, ++idb) {
        const Box bx = mfi.validbox();
        IArrayBox host(bx, 1, The_Pinned_Arena());
        host.copy<RunOn::Device>(lmask[mfi], bx);
        Gpu::streamSynchronize();
        const auto mask = host.const_array();
        const NoahmpIO_type& io = noahmpio_vect[idb];
        const int k = bx.smallEnd(2);
        for (int j = bx.smallEnd(1); j <= bx.bigEnd(1); ++j) {
            for (int i = bx.smallEnd(0); i <= bx.bigEnd(0); ++i) {
                const bool erf_land    = mask(i,j,k) >= 1;
                const bool noahmp_land = (io.XLAND(i,j) - 1.5) < 0. &&
                                         io.XICE(i,j) < xice_threshold;
                if (erf_land == noahmp_land) { continue; }
                const bool sea_ice = (io.XLAND(i,j) - 1.5) < 0. &&
                                     io.XICE(i,j) >= xice_threshold;
                const int kind = !erf_land ? 1 : (sea_ice ? 2 : 0);
                ++count[kind];
                first[kind].push_back(linear(i,j));
            }
        }
    }
    ParallelDescriptor::ReduceLongSum(count, nkind);
    if (count[0] == 0 && count[1] == 0 && count[2] == 0) { return; }

    // Gather each rank's first nlist cells of each kind (padded) to every rank, so that
    // every rank aborts with the same message
    constexpr Long none = std::numeric_limits<Long>::max();
    const std::string kind_text[nkind] = {
        "where ERF has land but Noah-MP has open water, so no land fluxes",
        "where ERF has water but Noah-MP has land, whose fluxes go unused",
        "where ERF has land but Noah-MP has sea ice (SEAICE >= 0.5), so no surface fluxes"};
    std::string cells[nkind];
    for (int kind = 0; kind < nkind; ++kind) {
        auto& v = first[kind];
        std::sort(v.begin(), v.end());
        v.resize(nlist, none);
        std::vector<Long> all(std::size_t(nlist) * ParallelDescriptor::NProcs());
        ParallelAllGather::AllGather(v.data(), nlist, all.data(),
                                     ParallelDescriptor::Communicator());
        std::sort(all.begin(), all.end());
        for (int n = 0; n < nlist && all[n] != none; ++n) {
            const int i = domain.smallEnd(0) + int(all[n] % nx);
            const int j = domain.smallEnd(1) + int(all[n] / nx);
            cells[kind] += " (" + std::to_string(i) + "," + std::to_string(j) + ")";
        }
    }

    std::string msg = "Noah-MP at level " + std::to_string(m_lev) + ": ERF's land mask and "
        "Noah-MP's (XLAND and SEAICE of its land setup file) disagree on " +
        std::to_string(count[0] + count[1] + count[2]) + " cells:\n";
    for (int kind = 0; kind < nkind; ++kind) {
        if (count[kind] == 0) { continue; }
        msg += "  " + std::to_string(count[kind]) + " " + kind_text[kind] + "; the first (i,j):" +
               cells[kind] + "\n";
    }
    if (count[0] + count[1] > 0) {
        msg += "ERF's mask is erf.is_land, or LANDMASK of the file that initializes the level; "
               "Noah-MP's setup file is ERF_SETUP_FILE_0" + std::to_string(m_lev + 1) +
               " in namelist.erf, or erf.nc_init_file_" + std::to_string(m_lev) + " if the "
               "namelist names none. Make the two describe the same coastline.\n";
    }
    if (count[2] > 0) {
        msg += "The sea-ice cells are how real.exe writes sea ice for Noah and Noah-MP "
               "(ice-category land with SEAICE = 1). WRF gives them to its sea-ice scheme; "
               "ERF has no sea-ice surface yet (#5528), so no surface fluxes are computed "
               "there, and no land mask changes that.\n";
    }
    msg += "Set erf.noahmp_mask_check = warn (or off) to run anyway.";

    if (m_mask_check == MaskCheck::Abort) {
        amrex::Abort(msg);
    }
    amrex::Print() << "WARNING: " << msg << std::endl;
}


