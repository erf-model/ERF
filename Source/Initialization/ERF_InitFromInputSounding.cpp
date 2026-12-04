/**
 * \file ERF_InitFromInputSounding.cpp
 */

#include <ERF.H>
#include <ERF_EOS.H>
#include <ERF_Constants.H>
#include <ERF_Utils.H>
#include <ERF_ProbCommon.H>

using namespace amrex;

/**
 * Box level wrapper for initializing scalar
 * data from input sounding data.
 *
 * @param[in] bx Box specifying the indices we are initializing
 * @param[out] state Array4 specifying the state data we are to initialize
 * @param[in] geomdata GeometryData object specifying the domain geometry
 * @param[in] z_cc_arr Array4 specifying cell-centered terrain heights, if present
 * @param[in] z_nd_arr Array4 specifying node-centered terrain heights, if present
 * @param[in] l_moist Whether moisture variables should be initialized
 * @param[in] inputSoundingData InputSoundingData object we are to initialize from
 */
void
init_state_from_input_sounding (const Box &bx,
                                     Array4<Real> const &state,
                                     GeometryData const &geomdata,
                                     Array4<const Real> const &z_cc_arr,
                                     Array4<const Real> const &z_nd_arr,
                                     const bool& l_moist,
                                     InputSoundingData const &inputSoundingData);
/**
 * Box level wrapper for initializing scalar and hydrostatic
 * base state data from input sounding data.
 *
 * @param[in] bx Box specifying the indices we are initializing
 * @param[out] state Array4 specifying the state data we are to initialize
 * @param[out] r_hse_arr Array4 specifying the density HSE base state data we are to initialize
 * @param[out] p_hse_arr Array4 specifying the pressure HSE base state data we are to initialize
 * @param[out] pi_hse_arr Array4 specifying the Exner pressure HSE base state data we are to initialize
 * @param[out] th_hse_arr Array4 specifying the base state potential temperature we are to initialize
 * @param[out] qv_hse_arr Array4 specifying the base state water vapor mixing ratio we are to initialize
 * @param[in] geomdata GeometryData object specifying the domain geometry
 * @param[in] z_cc_arr Array4 specifying cell-centered terrain heights, if present
 * @param[in] z_nd_arr Array4 specifying node-centered terrain heights, if present
 * @param[in] l_gravity Gravity constant (retained for interface compatibility).
 * @param[in] l_rdOcp Real number specifying the Rhydberg constant ($R_d$) divided by specific heat at constant pressure ($c_p$)
 * @param[in] l_moist Whether moisture variables should be initialized
 * @param[in] inputSoundingData InputSoundingData object we are to initialize from
 * @param[in] l_isentropic Whether to construct an isentropic HSE base state
 * @param[in] ngz Number of vertical ghost cells to fill in HSE arrays
 */
void
init_state_from_input_sounding_hse (const Box &bx,
                                    Array4<Real> const &state,
                                    Array4<Real> const &r_hse_arr,
                                    Array4<Real> const &p_hse_arr,
                                    Array4<Real> const &pi_hse_arr,
                                    Array4<Real> const &th_hse_arr,
                                    Array4<Real> const &qv_hse_arr,
                                    GeometryData const &geomdata,
                                    Array4<const Real> const &z_cc_arr,
                                    Array4<const Real> const &z_nd_arr,
                                    const Real& l_gravity,
                                    const Real& l_rdOcp,
                                    const bool& l_moist,
                                    InputSoundingData const &inputSoundingData,
                                    const bool& l_isentropic,
                                    const int& ngz);

/**
 * Box level wrapper for initializing velocities from input sounding data.
 *
 * @param[in] bx Box specifying the indices we are initializing
 * @param[out] x_vel Array4 specifying the x-velocity data we are to initialize
 * @param[out] y_vel Array4 specifying the y-velocity data we are to initialize
 * @param[out] z_vel Array4 specifying the z-velocity data we are to initialize
 * @param[in] geomdata GeometryData object specifying the domain geometry
 * @param[in] z_nd_arr Array4 specifying node-centered terrain heights, if present
 * @param[in] inputSoundingData InputSoundingData object we are to initialize from
 */
void
init_velocities_from_input_sounding (const Box &bx,
                                     Array4<Real> const &x_vel,
                                     Array4<Real> const &y_vel,
                                     Array4<Real> const &z_vel,
                                     GeometryData const &geomdata,
                                     Array4<const Real> const &z_nd_arr,
                                     InputSoundingData const &inputSoundingData);

const InputSoundingData&
ERF::sounding_at_level (int lev)
{
    // Level 0, or a run that never read a sounding (the callers pass it on whatever the
    // physics options): there is nothing to resample
    const bool sounding_read = !input_sounding_data.z_inp_sound.empty() &&
                               !input_sounding_data.z_inp_sound[0].empty();
    if (lev == 0 || !sounding_read) { return input_sounding_data; }

    if (input_sounding_data_fine.size() <= lev) { input_sounding_data_fine.resize(lev+1); }
    if (!input_sounding_data_fine[lev]) {
        // input_sounding_data holds the profiles sampled at the level-0 cell centers, with the
        // surface line of the sounding at z = 0. Interpolating those to a fine cell below the
        // first level-0 center blends in the surface values (with erf.most.surf_temp the surface
        // theta is the surface temperature, and U = V = 0) even where the sounding has air
        // values, and indexing them with a fine k reads the wrong height. So resample the file
        // at this level's own cell centers, exactly as a single-level run at this resolution does.
        auto snd = std::make_unique<InputSoundingData>(input_sounding_data);
        const bool is_moist = (solverChoice.moisture_type != MoistureType::None);
        for (int n = 0; n < snd->n_sounding_files; n++) {
            snd->read_from_file(geom[lev], zlevels_stag[lev], n, is_moist);
        }
        if (solverChoice.sounding_type == SoundingType::Ideal) {
            snd->calc_rho_p(0);
        } else if (solverChoice.sounding_type == SoundingType::Isentropic ||
                   solverChoice.sounding_type == SoundingType::DryIsentropic) {
            snd->assume_dry = (solverChoice.sounding_type == SoundingType::DryIsentropic);
            snd->calc_rho_p_isentropic(0);
        }
        input_sounding_data_fine[lev] = std::move(snd);
    }
    return *input_sounding_data_fine[lev];
}

const LargeScaleForcingData&
ERF::lsf_at_level (int lev)
{
    // Level 0, or a run without large-scale forcing (the callers pass it on whatever the
    // physics options): there is nothing to interpolate
    if (lev == 0 || lsf.num_times <= 0) { return lsf; }

    if (lsf_fine.size() <= lev) { lsf_fine.resize(lev+1); }
    if (!lsf_fine[lev]) {
        // lsf holds the forcing file as read and its profiles interpolated to the level-0 cell
        // centers; interpolate the same file to this level's cell centers instead
        auto l = std::make_unique<LargeScaleForcingData>(lsf);
        l->verbose_print = false;
        l->interp_forcing(geom[lev].data(), zlevels_stag[lev], sounding_at_level(lev));
        lsf_fine[lev] = std::move(l);
    }
    return *lsf_fine[lev];
}

/**
 * High level wrapper for initializing scalar and velocity
 * level data from input sounding data.
 *
 * @param lev Integer specifying the current level
 */
void
ERF::init_from_input_sounding (int lev)
{
    // We only want to read the file once -- here we fill one FArrayBox (per variable) that spans the domain
    if (lev == 0) {
        if (input_sounding_data.input_sounding_file.empty()) {
            Error("input_sounding file name must be provided via input");
        }

        input_sounding_data.resize_arrays();

        bool is_moist = (solverChoice.moisture_type != MoistureType::None);

        // this will interpolate the input profiles to the nominal height levels
        // (ranging from 0 to the domain top)
        for (int n = 0; n < input_sounding_data.n_sounding_files; n++) {
            input_sounding_data.read_from_file(geom[lev], zlevels_stag[lev], n, is_moist);
        }

        //input_sounding_data.set_start_time(start_time);

        // this will calculate the hydrostatically balanced density and pressure
        // profiles following WRF ideal.exe
        if (solverChoice.sounding_type == SoundingType::Ideal) {
            input_sounding_data.calc_rho_p(0);
        } else if (solverChoice.sounding_type == SoundingType::Isentropic ||
                   solverChoice.sounding_type == SoundingType::DryIsentropic) {
            input_sounding_data.assume_dry = (solverChoice.sounding_type == SoundingType::DryIsentropic);
            input_sounding_data.calc_rho_p_isentropic(0);
        }

    } else {
        //
        // We need to do this interp from coarse level in order to set the values of
        // the base state inside the domain but outside of the fine region
        //
        base_state[lev-1].FillBoundary(geom[lev-1].periodicity());
        //
        // NOTE: this interpolater assumes that ALL ghost cells of the coarse MultiFab
        //       have been pre-filled - this includes ghost cells both inside and outside
        //       the domain
        //
        InterpFromCoarseLevel(base_state[lev], base_state[lev].nGrowVect(),
                              IntVect(0,0,0), // do not fill ghost cells outside the domain
                              base_state[lev-1], 0, 0, base_state[lev].nComp(),
                              geom[lev-1], geom[lev],
                              refRatio(lev-1), &cell_cons_interp,
                              domain_bcs_type, BaseBCVars::rho0_bc_comp);

         // We need to do this here because the interpolation above may leave corners unfilled
         //    when the corners need to be filled by, for example, reflection of the fine ghost
         //    cell outside the fine region but inide the domain.
         (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());
    }

    // The sounding sampled at this level's own cell centers
    const InputSoundingData& sounding = sounding_at_level(lev);

    auto& lev_new = vars_new[lev];

    const bool constant_density_sounding = (solverChoice.sounding_type == SoundingType::ConstantDensity);

    MultiFab r_hse (base_state[lev], make_alias, BaseState::r0_comp, 1);
    MultiFab th_hse(base_state[lev], make_alias, BaseState::th0_comp, 1);
    MultiFab qv_hse(base_state[lev], make_alias, BaseState::qv0_comp, 1);

    const bool l_moist   = (solverChoice.moisture_type != MoistureType::None);

    if (constant_density_sounding) {
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(lev_new[Vars::cons], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Box &bx = mfi.tilebox();
            const auto &cons_arr = lev_new[Vars::cons].array(mfi);
            Array4<Real const> z_cc_arr = (z_phys_cc[lev]) ? z_phys_cc[lev]->const_array(mfi) : Array4<Real const>{};
            Array4<Real const> z_nd_arr = (z_phys_nd[lev]) ? z_phys_nd[lev]->const_array(mfi) : Array4<Real const>{};

            // This assumes rho_0 = one
            // HSE will be calculated later with call to initHSE
            init_state_from_input_sounding(bx, cons_arr, geom[lev].data(), z_cc_arr, z_nd_arr,
                                           l_moist, sounding);
        }
        recompute_p_pi_hse(base_state[lev], solverChoice.rdOcp);
    } else {
        // The base state, and rho and rho theta (and rho qv) in the state with it
        build_base_state_from_input_sounding(lev, base_state[lev]);

        // Update rho in the state from base state
        MultiFab::Copy(lev_new[Vars::cons], r_hse, 0, Rho_comp, 1, 1);

        // Update (rho theta) in the state from base state
        MultiFab::Copy(lev_new[Vars::cons], th_hse, 0, RhoTheta_comp, 1, 1);
        MultiFab::Multiply(lev_new[Vars::cons], lev_new[Vars::cons], Rho_comp, RhoTheta_comp, 1, 1);

        if (l_moist) {
            // Update (rho qv) in the state from base state
            MultiFab::Copy(lev_new[Vars::cons], qv_hse, 0, RhoQ1_comp, 1, 1);
            MultiFab::Multiply(lev_new[Vars::cons], lev_new[Vars::cons], Rho_comp, RhoQ1_comp, 1, 1);
        }
    }

    for (MFIter mfi(lev_new[Vars::cons], TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box &bx = mfi.tilebox();
        const auto& xvel_arr = lev_new[Vars::xvel].array(mfi);
        const auto& yvel_arr = lev_new[Vars::yvel].array(mfi);
        const auto& zvel_arr = lev_new[Vars::zvel].array(mfi);
        const auto& z_nd_arr = (z_phys_nd[lev]) ? z_phys_nd[lev]->const_array(mfi) : Array4<Real const>{};
        init_velocities_from_input_sounding(bx, xvel_arr, yvel_arr, zvel_arr,
                                            geom[lev].data(), z_nd_arr, sounding);
    }
}

void
ERF::build_base_state_from_input_sounding (int lev, MultiFab& base_state_mf)
{
    AMREX_ALWAYS_ASSERT(solverChoice.sounding_type != SoundingType::ConstantDensity);

    //
    // Work on this level's boxes grown by the base state's lateral ghost cells, so that the
    //    ghost cells are built, and rebalanced, as valid cells: a ghost column is then the
    //    column it would be were it valid, the same in every box it is a ghost of.  The grown
    //    boxes overlap; a column they share is integrated from the same heights in each.
    //
    const IntVect ngb = base_state_mf.nGrowVect();
    const int     ngz = ngb[2];
    MultiFab bs_g;
    std::unique_ptr<MultiFab> z_nd_g, z_cc_g;
    make_base_state_on_grown_boxes(lev, base_state_mf, ngb[0], IntVect(0,0,ngz), bs_g, z_nd_g, z_cc_g);
    AMREX_ALWAYS_ASSERT(ngb[1] == ngb[0]);

    build_base_state_from_input_sounding_on(lev, bs_g, *z_nd_g, (z_phys_cc[lev]) ? z_cc_g.get() : nullptr);

    // Into the valid and ghost cells; the grown boxes cover the lateral ghost cells
    copy_base_state_from_grown_boxes(lev, base_state_mf, bs_g);

    // The vertical ghost cells inside the domain, in balance with the grid next to them
    continue_base_state_hse_vertical(lev, base_state_mf);

    // Below the finest level the run allows, the base state is the average of that level's
    //    and the cell-center heights are placed to hold it in balance (ERF_NestedBaseState.cpp)
    if (nested_base_state(lev)) {
        build_nested_base_state(lev, base_state_mf);
    }
}

/**
 * The input-sounding base state on the cells of bs_g (valid cells, with the vertical ghost
 * cells extrapolated), at the resolution of level lev, from the heights z_nd_g and z_cc_g on
 * the same boxes: the sounding sampled at the cell centers and each column rebalanced from the
 * lowest cell of its box, with p_0 and pi_0 recomputed.  Which boxes they are is up to the
 * caller, so this also builds the base state of a mesh that is not (or not yet) a level.
 *
 * @param[in]     lev    level whose resolution (and resampled sounding) bs_g has
 * @param[in,out] bs_g   base state, all BaseState components
 * @param[in]     z_nd_g nodal heights on bs_g's boxes
 * @param[in]     z_cc_g cell-center heights on bs_g's boxes (null on a flat mesh without them)
 */
void
ERF::build_base_state_from_input_sounding_on (int lev, MultiFab& bs_g,
                                              const MultiFab& z_nd_g, const MultiFab* z_cc_g)
{
    // The sounding sampled at this level's own cell centers
    const InputSoundingData& sounding = sounding_at_level(lev);

    const bool l_isentropic = (solverChoice.sounding_type == SoundingType::Isentropic ||
                               solverChoice.sounding_type == SoundingType::DryIsentropic);

    const Real l_gravity = solverChoice.gravity;
    const Real l_rdOcp   = solverChoice.rdOcp;
    const bool l_moist   = (solverChoice.moisture_type != MoistureType::None);

    const int ngz = bs_g.nGrowVect()[2];

    // The kernel also writes rho, rho theta and rho qv; they are not used
    MultiFab cons_g(bs_g.boxArray(), bs_g.DistributionMap(), RhoQ1_comp+1, 0);

    MultiFab r_hse (bs_g, make_alias, BaseState::r0_comp, 1);
    MultiFab th_hse(bs_g, make_alias, BaseState::th0_comp, 1);
    MultiFab qv_hse(bs_g, make_alias, BaseState::qv0_comp, 1);

#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
    for (MFIter mfi(bs_g, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Box &bx = mfi.tilebox();
        const auto& cons_arr = cons_g.array(mfi);
        const auto& bs_arr   = bs_g.array(mfi);
        Array4<Real>  r_hse_arr(bs_arr, BaseState::r0_comp , 1);
        Array4<Real>  p_hse_arr(bs_arr, BaseState::p0_comp , 1);
        Array4<Real> pi_hse_arr(bs_arr, BaseState::pi0_comp, 1);
        Array4<Real> th_hse_arr(bs_arr, BaseState::th0_comp, 1);
        Array4<Real> qv_hse_arr(bs_arr, BaseState::qv0_comp, 1);

        Array4<Real const> z_cc_arr = (z_cc_g) ? z_cc_g->const_array(mfi) : Array4<Real const>{};
        Array4<Real const> z_nd_arr = z_nd_g.const_array(mfi);

        // HSE will be initialized here, interpolated from values previously
        // calculated by calc_rho_p or calc_rho_p_isentropic
        init_state_from_input_sounding_hse(bx, cons_arr,
            r_hse_arr, p_hse_arr, pi_hse_arr, th_hse_arr, qv_hse_arr,
            geom[lev].data(), z_cc_arr, z_nd_arr,
            l_gravity, l_rdOcp, l_moist, sounding,
            l_isentropic, ngz);
    }

    // Enforce HSE on the base state -- holding th_hse and qv_hse constant
    bool maintain_Th = true;
    rebalance_columns(r_hse, th_hse, qv_hse, qv_hse, &z_nd_g, geom[lev], maintain_Th);

    recompute_p_pi_hse(bs_g, l_rdOcp);
}

void
ERF::rebuild_base_state_from_input_sounding (int lev, MultiFab& base_state_mf)
{
    build_base_state_from_input_sounding(lev, base_state_mf);
}

/**
 * Box level wrapper for initializing scalar
 * data from input sounding data.
 *
 * @param bx Box specifying the indices we are initializing
 * @param state Array4 specifying the state data we are to initialize
 * @param geomdata GeometryData object specifying the domain geometry
 * @param z_cc_arr Array4 specifying cell-centered terrain heights, if present
 * @param z_nd_arr Array4 specifying node-centered terrain heights, if present
 * @param l_moist Whether moisture variables should be initialized
 * @param inputSoundingData InputSoundingData object we are to initialize from
 */
void
init_state_from_input_sounding (const Box &bx,
                                Array4<Real> const &state,
                                GeometryData const &geomdata,
                                Array4<const Real> const &z_cc_arr,
                                Array4<const Real> const &z_nd_arr,
                                const bool& l_moist,
                                InputSoundingData const &inputSoundingData)
{
    const Real* z_inp_sound     = inputSoundingData.z_inp_sound_d[0].dataPtr();
    const Real* theta_inp_sound = inputSoundingData.theta_inp_sound_d[0].dataPtr();
    const Real* qv_inp_sound    = inputSoundingData.qv_inp_sound_d[0].dataPtr();
    const int   inp_sound_size  = inputSoundingData.size(0);

    // Geometry
    const Real* prob_lo = geomdata.ProbLo();
    const Real* dx = geomdata.CellSize();
    const Real  z_lo = prob_lo[2];
    const Real  dz   = dx[2];

    // The caller passes the cells to fill, ghost cells included
    const Box& gbx = bx;

    // erf.input_sounding_theta_above_ground: theta measured from the column's own ground
    const bool theta_above_ground = inputSoundingData.theta_above_ground && static_cast<bool>(z_nd_arr);
    const int  klo = geomdata.Domain().smallEnd(2);

    ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        const Real z = (z_cc_arr) ? z_cc_arr(i,j,k) : z_lo + (k + myhalf) * dz;
        const Real z_th = (theta_above_ground)
                        ? z - fourth * (z_nd_arr(i,j,klo) + z_nd_arr(i+1,j,klo) + z_nd_arr(i,j+1,klo) + z_nd_arr(i+1,j+1,klo))
                        : z;

        Real rho_0 = one;

        // Set the density
        state(i, j, k, Rho_comp) = rho_0;

        // Initial Rho0*Theta0
        state(i, j, k, RhoTheta_comp) = rho_0 * interpolate_1d(z_inp_sound, theta_inp_sound, z_th, inp_sound_size);

        // total nonprecipitating water (Q1) == water vapor (Qv), i.e., there is no cloud water or cloud ice
        if (l_moist) {
            state(i, j, k, RhoQ1_comp) = rho_0 * interpolate_1d(z_inp_sound, qv_inp_sound, z, inp_sound_size);
        }
    });
}

/**
 * Box level wrapper for initializing scalar and hydrostatic
 * base state data from input sounding data.
 *
 * @param bx Box specifying the indices we are initializing
 * @param state Array4 specifying the state data we are to initialize
 * @param r_hse_arr Array4 specifying the density HSE base state data we are to initialize
 * @param p_hse_arr Array4 specifying the pressure HSE base state data we are to initialize
 * @param pi_hse_arr Array4 specifying the Exner pressure HSE base state data we are to initialize
 * @param th_hse_arr Array4 specifying the base state potential temperature we are to initialize
 * @param qv_hse_arr Array4 specifying the base state water vapor mixing ratio we are to initialize
 * @param geomdata GeometryData object specifying the domain geometry
 * The unused gravity argument is retained for interface compatibility.
 * @param z_cc_arr Array4 specifying cell-centered terrain heights, if present
 * @param z_nd_arr Array4 specifying node-centered terrain heights, if present
 * @param l_rdOcp Real number specifying the Rhydberg constant ($R_d$) divided by specific heat at constant pressure ($c_p$)
 * @param l_moist Whether moisture variables should be initialized
 * @param inputSoundingData InputSoundingData object we are to initialize from
 * @param l_isentropic Whether to construct an isentropic HSE base state
 * @param ngz Number of vertical ghost cells to fill in HSE arrays
 */
void
init_state_from_input_sounding_hse (const Box &bx,
                                    Array4<Real> const &state,
                                    Array4<Real> const &r_hse_arr,
                                    Array4<Real> const &p_hse_arr,
                                    Array4<Real> const &pi_hse_arr,
                                    Array4<Real> const &th_hse_arr,
                                    Array4<Real> const &qv_hse_arr,
                                    GeometryData const &geomdata,
                                    Array4<const Real> const &z_cc_arr,
                                    Array4<const Real> const &z_nd_arr,
                                    const Real& /*l_gravity*/,
                                    const Real& l_rdOcp,
                                    const bool& l_moist,
                                    InputSoundingData const &inputSoundingData,
                                    const bool& l_isentropic,
                                    const int& ngz)
{
    const Real* z_inp_sound     = inputSoundingData.z_inp_sound_d[0].dataPtr();
    const Real* rho_inp_sound   = inputSoundingData.rho_inp_sound_d.dataPtr();
    const Real* theta_inp_sound = inputSoundingData.theta_inp_sound_d[0].dataPtr();
    const Real* qv_inp_sound    = inputSoundingData.qv_inp_sound_d[0].dataPtr();
    const int   inp_sound_size  = inputSoundingData.size(0);
    const bool anel_assume_dry  = inputSoundingData.assume_dry;

    // Geometry
    const Real* prob_lo = geomdata.ProbLo();
    const Real* dx = geomdata.CellSize();
    const Real  z_lo = prob_lo[2];
    const Real  dz   = dx[2];

    int kbot = geomdata.Domain().smallEnd(2);
    int ktop = geomdata.Domain().bigEnd(2);

    // The caller passes the cells to fill, ghost cells included
    const Box& gbx = bx;

    // erf.input_sounding_theta_above_ground: theta measured from the column's own
    // ground. rho*theta, and so the pressure, keeps the sounding's value at the
    // physical height and rho follows from it; rebalance_columns then puts each
    // column in hydrostatic balance with that theta.
    const bool theta_above_ground = inputSoundingData.theta_above_ground && static_cast<bool>(z_nd_arr);

    ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        const Real z = (z_cc_arr) ? z_cc_arr(i,j,k)
                                  : z_lo + (k + myhalf) * dz;

        Real rho_k   = interpolate_1d(z_inp_sound, rho_inp_sound, z, inp_sound_size);
        Real rhoTh_k = rho_k * interpolate_1d(z_inp_sound, theta_inp_sound, z, inp_sound_size);
        if (theta_above_ground) {
            const Real z_ground = fourth * (z_nd_arr(i,j,kbot) + z_nd_arr(i+1,j,kbot) + z_nd_arr(i,j+1,kbot) + z_nd_arr(i+1,j+1,kbot));
            rho_k = rhoTh_k / interpolate_1d(z_inp_sound, theta_inp_sound, z - z_ground, inp_sound_size);
        }

        Real rho_k_base = rho_k;
        if (l_isentropic) {
            // `rho_inp_sound` previously calculated in calc_rho_p_isentropic()
            // is in HSE and, when multiplied by the specified
            // `theta_input_sound`, give p, T, and theta that are consistent
            // with each other.
            //
            // Here, we do not require thermodynamic consistency between the
            // initial base state rho and the prognostic variables. Instead,
            // we calculate a `rho_hse` that is consistent with the isentropic
            // (constant theta) assumption.
            rho_k_base = rhoTh_k / theta_inp_sound[0];
        }

        // Set the density
        state(i, j, k, Rho_comp) = rho_k;

        // Initial Rho0*Theta0
        state(i, j, k, RhoTheta_comp) = rhoTh_k;

        // Total nonprecipitating water (Q1) == water vapor (Qv), i.e., there
        // is no cloud water or cloud ice
        Real qv_k = zero;
        if (l_moist) {
            qv_k = interpolate_1d(z_inp_sound, qv_inp_sound, z, inp_sound_size);
            state(i, j, k, RhoQ1_comp) = rho_k * qv_k;
        }

        // Update hse quantities with values calculated from InputSoundingData.calc_rho_p()
        if (anel_assume_dry) qv_k = 0;
        r_hse_arr (i,j,k) = rho_k_base;
        p_hse_arr (i,j,k) = getPgivenRTh(rhoTh_k, qv_k);
        pi_hse_arr(i,j,k) = getExnergivenRTh(rhoTh_k, l_rdOcp, qv_k);
        th_hse_arr(i,j,k) = getRhoThetagivenP(p_hse_arr(i,j,k), qv_k) / rho_k_base;
        qv_hse_arr(i,j,k) = qv_k;

        if (l_isentropic) {
#if 0
            if (i==0 && j==0) {
                Print() << "HSE rho,p,T=pi*th,th at " << IntVect(i,j,k) << " : "
                    << r_hse_arr(i,j,k) << " "
                    << p_hse_arr(i,j,k) << " "
                    << pi_hse_arr(i,j,k)*th_hse_arr(i,j,k) << " "
                    << th_hse_arr(i,j,k)
                    << " with rho,rhotheta=" << rho_k << " " << rhoTh_k
                    << std::endl;
            }
#endif
            // If everything above is thermodynamically consistent, this should be constant
            AMREX_ALWAYS_ASSERT(std::abs(th_hse_arr(i,j,k) - theta_inp_sound[0]) < 1e-12);
        }

        // FOEXTRAP hse arrays
        if (k==kbot)
        {
            for (int kk = 1; kk <= ngz; kk++) {
                 r_hse_arr(i, j, k-kk) =  r_hse_arr(i,j,k);
                 p_hse_arr(i, j, k-kk) =  p_hse_arr(i,j,k);
                pi_hse_arr(i, j, k-kk) = pi_hse_arr(i,j,k);
                th_hse_arr(i, j, k-kk) = th_hse_arr(i,j,k);
                qv_hse_arr(i, j, k-kk) = qv_hse_arr(i,j,k);
            }
        }
        else if (k==ktop)
        {
            for (int kk = 1; kk <= ngz; kk++) {
                 r_hse_arr(i, j, k+kk) =  r_hse_arr(i,j,k);
                 p_hse_arr(i, j, k+kk) =  p_hse_arr(i,j,k);
                pi_hse_arr(i, j, k+kk) = pi_hse_arr(i,j,k);
                th_hse_arr(i, j, k+kk) = th_hse_arr(i,j,k);
                qv_hse_arr(i, j, k+kk) = qv_hse_arr(i,j,k);
            }
        }
    });
}

/**
 * Box level wrapper for initializing velocities from input sounding data.
 *
 * @param bx Box specifying the indices we are initializing
 * @param x_vel Array4 specifying the x-velocity data we are to initialize
 * @param y_vel Array4 specifying the y-velocity data we are to initialize
 * @param z_vel Array4 specifying the z-velocity data we are to initialize
 * @param geomdata GeometryData object specifying the domain geometry
 * @param z_nd_arr Array4 specifying node-centered terrain heights, if present
 * @param inputSoundingData InputSoundingData object we are to initialize from
 */
void
init_velocities_from_input_sounding (const Box &bx,
                                     Array4<Real> const &x_vel,
                                     Array4<Real> const &y_vel,
                                     Array4<Real> const &z_vel,
                                     GeometryData const &geomdata,
                                     Array4<const Real> const &z_nd_arr,
                                     InputSoundingData const &inputSoundingData)
{
    const Real* z_inp_sound     = inputSoundingData.z_inp_sound_d[0].dataPtr();
    const Real* U_inp_sound     = inputSoundingData.U_inp_sound_d[0].dataPtr();
    const Real* V_inp_sound     = inputSoundingData.V_inp_sound_d[0].dataPtr();
    const int   inp_sound_size  = inputSoundingData.size(0);

    // Geometry
    const Real* prob_lo = geomdata.ProbLo();
    const Real* dx = geomdata.CellSize();
    const Real  z_lo = prob_lo[2];
    const Real  dz   = dx[2];

    // The caller passes the cells to fill, ghost cells included
    const Box& gbx = bx;

    // Construct a box that is on x-faces
    const Box& xbx = surroundingNodes(gbx,0);
    // Construct a box that is on y-faces
    const Box& ybx = surroundingNodes(gbx,1);
    // Construct a box that is on z-faces
    const Box& zbx = surroundingNodes(gbx,2);

    // erf.input_sounding_wind_above_ground: a terrain-fitted column starts with
    // the sounding's wind profile measured from its own ground, as the Inflow
    // faces apply a dirichlet_file profile by level
    const bool above_ground = inputSoundingData.wind_above_ground && static_cast<bool>(z_nd_arr);
    const int  klo = geomdata.Domain().smallEnd(2);

    // Set the x,y,z-velocities
    ParallelFor(xbx, ybx, zbx,
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        // Note that this is called on a box of x-faces
        Real z = (z_nd_arr) ? fourth*( z_nd_arr(i,j  ,k  )
                                   + z_nd_arr(i,j+1,k  )
                                   + z_nd_arr(i,j  ,k+1)
                                   + z_nd_arr(i,j+1,k+1))
                            : z_lo + (k + myhalf) * dz;
        if (above_ground) { z -= myhalf * (z_nd_arr(i,j,klo) + z_nd_arr(i,j+1,klo)); }

        // Set the x-velocity
        x_vel(i, j, k) = interpolate_1d(z_inp_sound, U_inp_sound, z, inp_sound_size);
    },
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        // Note that this is called on a box of y-faces
        Real z = (z_nd_arr) ? fourth*( z_nd_arr(i  ,j,k  )
                                   + z_nd_arr(i+1,j,k  )
                                   + z_nd_arr(i  ,j,k+1)
                                   + z_nd_arr(i+1,j,k+1))
                            : z_lo + (k + myhalf) * dz;
        if (above_ground) { z -= myhalf * (z_nd_arr(i,j,klo) + z_nd_arr(i+1,j,klo)); }

        // Set the y-velocity
        y_vel(i, j, k) = interpolate_1d(z_inp_sound, V_inp_sound, z, inp_sound_size);
    },
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept {
        // Note that this is called on a box of z-faces
        // Set the z-velocity
        z_vel(i, j, k) = zero;
    });
}
