/**
 * \file ERF_ReadFromWRFBdy.cpp
 */
#include <sstream>
#include <string>
#include <ctime>
#include <atomic>
#include <limits>

#include "AMReX_FArrayBox.H"
#include "AMReX_Print.H"
#include "AMReX_ParmParse.H"

#include "ERF_NCWpsFile.H"
#include "ERF_IndexDefines.H"
#include "ERF_EOS.H"
#include "ERF_HSEUtils.H"
#include "ERF_Constants.H"
#include "ERF_DataStruct.H"
#include "ERF_Utils.H"
#include "ERF_NCInterface.H"

using namespace amrex;

#ifdef ERF_USE_NETCDF

namespace WRFBdyTypes {
    enum {
        x_lo,
        x_hi,
        y_lo,
        y_hi
    };
}

AMREX_FORCE_INLINE
bool
is_wrf_cell_centered_bdy_var (const int bdy_var)
{
    return bdy_var == WRFBdyVars::T || bdy_var == WRFBdyVars::QV ||
           bdy_var == WRFBdyVars::R;
}

double
read_times_from_wrfbdy (const std::string& nc_bdy_file,
                        Vector<Vector<FArrayBox>>& bdy_data_xlo,
                        Vector<Vector<FArrayBox>>& bdy_data_xhi,
                        Vector<Vector<FArrayBox>>& bdy_data_ylo,
                        Vector<Vector<FArrayBox>>& bdy_data_yhi,
                        double& start_bdy_time,
                        double& final_bdy_time,
                        bool& use_theta_m_bdy)
{
    Print() << "Loading boundary data from NetCDF file " << std::endl;

    int ioproc = ParallelDescriptor::IOProcessorNumber();  // I/O rank

    // *******************************************************************************

    int ntimes = 0;
    double timeInterval = 0.0;
    const std::string dateTimeFormat = "%Y-%m-%d_%H:%M:%S";

    if (ParallelDescriptor::IOProcessor())
    {
        // Read the time stamps
        using CharArray = NDArray<char>;
        Vector<CharArray> array_ts(1);
        Vector<int> success(1);
        ReadNetCDFFile(nc_bdy_file, {"Times"}, array_ts, success);

        ntimes = array_ts[0].get_vshape()[0];

        Vector<std::string> timeStamps;
        timeStamps.reserve(ntimes);

        const char* data = array_ts[0].get_data();
        auto dateStrLen  = array_ts[0].get_vshape()[1];

        for (int nt = 0; nt < ntimes; ++nt) {
            const char* begin = data + nt * dateStrLen;
            timeStamps.emplace_back(begin, begin + dateStrLen);
        }

        Vector<std::time_t> epochTimes;
        for (int nt(0); nt < ntimes; nt++) {
            std::string date = timeStamps[nt];
            auto epochTime = getEpochTime(date, dateTimeFormat);
            Print() << "  wrfbdy datetime " << nt << " : " << date << " " << epochTime << std::endl;
            epochTimes.push_back(epochTime);

            if (nt == 1) {
                timeInterval = static_cast<double>(epochTimes[1] - epochTimes[0]);
            } else if (nt >= 1) {
                AMREX_ALWAYS_ASSERT(static_cast<double>(epochTimes[nt] - epochTimes[nt-1]) == timeInterval);
            }
        }

        // With a single record the interval cannot come from Times; WRF also writes the time
        // of the next boundary update for each record, so take it from there
        if (ntimes == 1) {
            const std::string next_name = "md___nextbdytimee_x_t_d_o_m_a_i_n_m_e_t_a_data_";
            Vector<CharArray> array_next(1);
            Vector<int> success_next(1);
            ReadNetCDFFile(nc_bdy_file, {next_name}, array_next, success_next);
            if (success_next[0] != 1) {
                Abort("wrfbdy file " + nc_bdy_file + " has a single time and no " + next_name +
                      ", so the boundary update interval is unknown");
            }
            const char* next_data = array_next[0].get_data();
            std::string next_date(next_data, next_data + array_next[0].get_vshape()[1]);
            timeInterval = static_cast<double>(getEpochTime(next_date, dateTimeFormat) - epochTimes[0]);
            Print() << "  wrfbdy next update  : " << next_date << std::endl;
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(timeInterval > 0.0,
                "wrfbdy next boundary time must be after its only time stamp");
        }

        start_bdy_time = static_cast<double>(epochTimes[0]);
        final_bdy_time = static_cast<double>(epochTimes[ntimes-1]) + timeInterval;
        Print() << "  start_bdy_time " << start_bdy_time << std::endl;
        Print() << "  final_bdy_time " << final_bdy_time << std::endl;

        // WRF writes USE_THETA_M from v4.0 on; older files carry dry potential temperature
        auto ncf = ncutils::NCFile::open(nc_bdy_file, NC_CLOBBER | NC_NETCDF4);
        if (ncf.has_attr("USE_THETA_M")) {
            std::vector<int> attr;
            ncf.get_attr("USE_THETA_M", attr);
            use_theta_m_bdy = static_cast<bool>(attr[0]);
        } else {
            use_theta_m_bdy = false;
            Print() << "  wrfbdy has no USE_THETA_M attribute; assuming dry potential temperature" << std::endl;
        }
        ncf.close();
        Print() << "  wrfbdy contains moist potential temperature: " << use_theta_m_bdy << std::endl;
    }

    ParallelDescriptor::Bcast(&start_bdy_time,1,ioproc);
    ParallelDescriptor::Bcast(&final_bdy_time,1,ioproc);
    ParallelDescriptor::Bcast(&ntimes,1,ioproc);
    ParallelDescriptor::Bcast(&timeInterval,1,ioproc);
    // No MPI typemap for bool, so broadcast as int
    int use_theta_m_int = static_cast<int>(use_theta_m_bdy);
    ParallelDescriptor::Bcast(&use_theta_m_int,1,ioproc);
    use_theta_m_bdy = static_cast<bool>(use_theta_m_int);

    // Our outermost loop is time
    bdy_data_xlo.resize(ntimes+1);
    bdy_data_xhi.resize(ntimes+1);
    bdy_data_ylo.resize(ntimes+1);
    bdy_data_yhi.resize(ntimes+1);

    // Return the number of seconds between the boundary plane data
    return timeInterval;
}

/**
 * Largest |b - s| and |s| over the points of bx that the mask owns, for the wrfbdy
 * invariant check.  s is component comp of the state, divided by the density (component
 * Rho_comp of rho) when per_rho is set.
 */
static void
wrfbdy_invariant_max (const Box& bx, const Array4<const int>& msk,
                      const Array4<const Real>& b, const Array4<const Real>& s, int comp,
                      const Array4<const Real>& rho, bool per_rho,
                      Real& max_diff, Real& max_ref)
{
    ReduceOps<ReduceOpMax, ReduceOpMax> reduce_op;
    ReduceData<Real, Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;
    reduce_op.eval(bx, reduce_data,
    [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> ReduceTuple
    {
        if (!msk(i,j,k)) {
            return {zero, zero};
        }
        Real val = s(i,j,k,comp);
        if (per_rho) { val /= rho(i,j,k,Rho_comp); }
        return {std::abs(b(i,j,k) - val), std::abs(val)};
    });
    ReduceTuple hv = reduce_data.value(reduce_op);
    max_diff = amrex::max(max_diff, amrex::get<0>(hv));
    max_ref  = amrex::max(max_ref , amrex::get<1>(hv));
}

void
convert_wrfbdy_data (const int itime,
                     const Box& domain,
                     Vector<Vector<FArrayBox>>& bdy_data,
                     std::unique_ptr<MultiFab>& wrf_MUB,
                     std::unique_ptr<MultiFab>& wrf_C1H,
                     std::unique_ptr<MultiFab>& wrf_C2H,
                     std::unique_ptr<MultiFab>& wrf_C1F,
                     std::unique_ptr<MultiFab>& wrf_C2F,
                     std::unique_ptr<MultiFab>& wrf_RDNW,
                     std::unique_ptr<MultiFab>& wrf_PHB,
                     const Vector<std::unique_ptr<MultiFab>>& mapfac,
                     std::unique_ptr<MultiFab>& z_phys_cc,
                     std::unique_ptr<MultiFab>& z_phys_nd,
                     const iMultiFab* mask_u,
                     const iMultiFab* mask_v,
                     const iMultiFab* mask_c,
                     const bool& use_moist,
                     const bool& use_theta_m_bdy,
                     const bool rebalance_wrf_state,
                     const char* check_side = nullptr,
                     const MultiFab* xvel = nullptr,
                     const MultiFab* yvel = nullptr,
                     const MultiFab* cons = nullptr,
                     Real* n_outside = nullptr)
{
    // Invariant check (erf.check_wrfbdy_invariant): at the first boundary time the wrfbdy
    // data are the wrfinput state coupled with the WRF mass, so once decoupled and
    // interpolated onto ERF's heights they must give back the initial state, which
    // init_from_wrfinput remaps onto the same heights from the same WRF columns
    const char* check_names[5] = {"u", "v", "theta", "qv", "rho"};
    Real check_diff[5] = {zero, zero, zero, zero, zero};
    Real check_ref [5] = {zero, zero, zero, zero, zero};

    // PH, MU, and PC are inputs to conversion, not vertically interpolated
    // output fields.
    const Vector<int> converted_vars = {WRFBdyVars::U, WRFBdyVars::V, WRFBdyVars::T,
                                        WRFBdyVars::QV, WRFBdyVars::R};

    amrex::Vector<amrex::FArrayBox> bdy_data_tmp(bdy_data[itime].size());
    for (const int ivar : converted_vars) {
        bdy_data_tmp[ivar].resize(bdy_data[itime][ivar].box(),1,The_Managed_Arena());
        bdy_data_tmp[ivar].template setVal<RunOn::Device>(0);
    }

    // Temporary bdy data structures for interpolation
    amrex::Vector<amrex::FArrayBox> bdy_data_int(bdy_data[itime].size());
    for (const int ivar : converted_vars) {
        bdy_data_int[ivar].resize(bdy_data[itime][ivar].box(),1,The_Managed_Arena());
        bdy_data_int[ivar].template setVal<RunOn::Device>(0);
    }

    // Temporary "NEW" heights (this is the source array)
    amrex::FArrayBox bdy_c_z_new, bdy_u_z_new, bdy_v_z_new;
    bdy_c_z_new.resize(bdy_data[itime][WRFBdyVars::T].box(),1,The_Managed_Arena());
    bdy_u_z_new.resize(bdy_data[itime][WRFBdyVars::U].box(),1,The_Managed_Arena());
    bdy_v_z_new.resize(bdy_data[itime][WRFBdyVars::V].box(),1,The_Managed_Arena());
    Array4<Real> bdy_c_z_src = bdy_c_z_new.array();
    Array4<Real> bdy_u_z_src = bdy_u_z_new.array();
    Array4<Real> bdy_v_z_src = bdy_v_z_new.array();

    // Temporary "OLD" heights (these are the heights to interpolate to at itime=0)
    amrex::FArrayBox bdy_c_z_old, bdy_u_z_old, bdy_v_z_old;
    bdy_c_z_old.resize(bdy_data[0][WRFBdyVars::T].box(),1,The_Managed_Arena());
    bdy_u_z_old.resize(bdy_data[0][WRFBdyVars::U].box(),1,The_Managed_Arena());
    bdy_v_z_old.resize(bdy_data[0][WRFBdyVars::V].box(),1,The_Managed_Arena());
    Array4<Real> bdy_c_z_dst = bdy_c_z_old.array();
    Array4<Real> bdy_u_z_dst = bdy_u_z_old.array();
    Array4<Real> bdy_v_z_dst = bdy_v_z_old.array();

    // BDY data
    Array4<Real> bdy_u_arr  = bdy_data[itime][WRFBdyVars::U].array();  // This is x-face-centered
    Array4<Real> bdy_v_arr  = bdy_data[itime][WRFBdyVars::V].array();  // This is y-face-centered
    Array4<Real> bdy_th_arr = bdy_data[itime][WRFBdyVars::T].array();  // This is cell-centered
    Array4<Real> bdy_qv_arr = bdy_data[itime][WRFBdyVars::QV].array(); // This is cell-centered
    Array4<Real> mu_arr     = bdy_data[itime][WRFBdyVars::MU].array(); // This is cell-centered
    Array4<Real> bdy_ph_arr = bdy_data[itime][WRFBdyVars::PH].array(); // This is z-face-centered

    // Bounds limiting
    int ilo  = domain.smallEnd()[0];
    int ihi  = domain.bigEnd()[0];
    int jlo  = domain.smallEnd()[1];
    int jhi  = domain.bigEnd()[1];
    int klo  = domain.smallEnd()[2];
    int khi  = domain.bigEnd()[2];

    // PH bounds limiting
    Box ph_bx  = bdy_data[itime][WRFBdyVars::PH].box();
    int ilo_ph = ph_bx.smallEnd()[0];
    int ihi_ph = ph_bx.bigEnd()[0];
    int jlo_ph = ph_bx.smallEnd()[1];
    int jhi_ph = ph_bx.bigEnd()[1];

    for ( MFIter mfi(*mask_c); mfi.isValid(); ++mfi )
    {
        Box tbx = mfi.tilebox();
        Box xbx = mfi.nodaltilebox(0);
        Box ybx = mfi.nodaltilebox(1);

        const Box& bx_u  = (xbx & bdy_data[itime][WRFBdyVars::U].box());
        const Box& bx_v  = (ybx & bdy_data[itime][WRFBdyVars::V].box());
        const Box& bx_th = (tbx & bdy_data[itime][WRFBdyVars::T].box());
        const Box& bx_qv = (tbx & bdy_data[itime][WRFBdyVars::QV].box());
        const Box& bx_r  = (tbx & bdy_data[itime][WRFBdyVars::R].box());

        const Box& bx_th_slab = amrex::makeSlab(bx_th, 2, klo);

        // TMP BDY data
        Array4<Real> bdy_u_tmp  = bdy_data_tmp[WRFBdyVars::U].array();  // This is x-face-centered
        Array4<Real> bdy_v_tmp  = bdy_data_tmp[WRFBdyVars::V].array();  // This is y-face-centered
        Array4<Real> bdy_th_tmp = bdy_data_tmp[WRFBdyVars::T].array();  // This is cell-centered
        Array4<Real> bdy_qv_tmp = bdy_data_tmp[WRFBdyVars::QV].array(); // This is cell-centered
        Array4<Real> bdy_r_tmp  = bdy_data_tmp[WRFBdyVars::R].array();  // This is cell-centered

        // TMP INTERP BDY data
        Array4<Real> bdy_u_int  = bdy_data_int[WRFBdyVars::U].array();  // This is x-face-centered
        Array4<Real> bdy_v_int  = bdy_data_int[WRFBdyVars::V].array();  // This is y-face-centered
        Array4<Real> bdy_th_int = bdy_data_int[WRFBdyVars::T].array();  // This is cell-centered
        Array4<Real> bdy_qv_int = bdy_data_int[WRFBdyVars::QV].array(); // This is cell-centered
        Array4<Real> bdy_r_int  = bdy_data_int[WRFBdyVars::R].array();  // This is cell-centered

        // Mask data
        const Array4<const int>& mask_c_arr = mask_c->const_array(mfi);
        const Array4<const int>& mask_u_arr = mask_u->const_array(mfi);
        const Array4<const int>& mask_v_arr = mask_v->const_array(mfi);

        // Populated from read wrfinput
        Array4<Real const> c1h_arr  = wrf_C1H->const_array(mfi);
        Array4<Real const> c2h_arr  = wrf_C2H->const_array(mfi);
        Array4<Real const> c1f_arr  = wrf_C1F->const_array(mfi);
        Array4<Real const> c2f_arr  = wrf_C2F->const_array(mfi);
        Array4<Real const> rdnw_arr = wrf_RDNW->const_array(mfi);
        Array4<Real const> mub_arr  = wrf_MUB->const_array(mfi);
        Array4<Real const> phb_arr  = wrf_PHB->const_array(mfi);

        // Map factors that WRF divides the coupled U and V by
        Array4<Real const> msfuy_arr = mapfac[MapFacType::u_y]->const_array(mfi);
        Array4<Real const> msfvx_arr = mapfac[MapFacType::v_x]->const_array(mfi);

        // Physical heights for rebalancing
        const Array4<const Real>& z_cc_arr = z_phys_cc->const_array(mfi);
        const Array4<const Real>& z_nd_arr = z_phys_nd->const_array(mfi);

        // New z values
        ParallelFor(bx_th, bx_u, bx_v,
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Mass coupling on full levels: PH is coupled with c1f*mu + c2f
            Real mu      = mu_arr(i ,j ,0)  + mub_arr(i ,j ,0);
            Real mu_f    = c1f_arr(0,0,k  ) * mu + c2f_arr(0,0,k  );
            Real mu_f_kp = c1f_arr(0,0,k+1) * mu + c2f_arr(0,0,k+1);

            // Pert and base geopotential
            Real P     = phb_arr(i ,j ,k  ) + bdy_ph_arr(i ,j ,k  )/mu_f   ;
            Real P_kp  = phb_arr(i ,j ,k+1) + bdy_ph_arr(i ,j ,k+1)/mu_f_kp;

            // WRF heights
            bdy_c_z_src(i,j,k) = Real(0.5  ) * ( P + P_kp ) / CONST_GRAV;

            // ERF heights
            bdy_c_z_dst(i,j,k) = z_cc_arr(i,j,k);
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Prevent averaging outside domain and match init from WRF input
            int ii  = std::max(std::min(i  ,ihi_ph),ilo_ph);
            int iim = std::max(std::min(i-1,ihi_ph),ilo_ph);

            // Mass coupling on full levels: PH is coupled with c1f*mu + c2f
            Real mu      = mu_arr(ii ,j ,0)  + mub_arr(ii ,j ,0);
            Real mu_im   = mu_arr(iim,j ,0)  + mub_arr(iim,j ,0);
            Real c1f     = c1f_arr(0,0,k  ), c2f    = c2f_arr(0,0,k  );
            Real c1f_kp  = c1f_arr(0,0,k+1), c2f_kp = c2f_arr(0,0,k+1);

            // Pert and base geopotential
            Real P        = phb_arr(ii ,j ,k  ) + bdy_ph_arr(ii ,j ,k  )/(c1f   *mu    + c2f   );
            Real P_im     = phb_arr(iim,j ,k  ) + bdy_ph_arr(iim,j ,k  )/(c1f   *mu_im + c2f   );
            Real P_kp     = phb_arr(ii ,j ,k+1) + bdy_ph_arr(ii ,j ,k+1)/(c1f_kp*mu    + c2f_kp);
            Real P_im_kp  = phb_arr(iim,j ,k+1) + bdy_ph_arr(iim,j ,k+1)/(c1f_kp*mu_im + c2f_kp);

            // WRF heights
            bdy_u_z_src(i,j,k) = Real(0.25) * ( P + P_kp + P_im + P_im_kp ) / CONST_GRAV;

            // ERF heights
            bdy_u_z_dst(i,j,k) = Real(0.25) * ( z_nd_arr(i,j,k  ) + z_nd_arr(i,j+1,k  )
                                              + z_nd_arr(i,j,k+1) + z_nd_arr(i,j+1,k+1) );
        },
        [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Prevent averaging outside domain and match init from WRF input
            int jj  = std::max(std::min(j  ,jhi_ph),jlo_ph);
            int jjm = std::max(std::min(j-1,jhi_ph),jlo_ph);

            // Mass coupling on full levels: PH is coupled with c1f*mu + c2f
            Real mu      = mu_arr(i ,jj ,0)  + mub_arr(i ,jj ,0);
            Real mu_jm   = mu_arr(i ,jjm,0)  + mub_arr(i ,jjm,0);
            Real c1f     = c1f_arr(0,0,k  ), c2f    = c2f_arr(0,0,k  );
            Real c1f_kp  = c1f_arr(0,0,k+1), c2f_kp = c2f_arr(0,0,k+1);

            // Pert and base geopotential
            Real P        = phb_arr(i ,jj ,k  ) + bdy_ph_arr(i ,jj ,k  )/(c1f   *mu    + c2f   );
            Real P_jm     = phb_arr(i ,jjm,k  ) + bdy_ph_arr(i ,jjm,k  )/(c1f   *mu_jm + c2f   );
            Real P_kp     = phb_arr(i ,jj ,k+1) + bdy_ph_arr(i ,jj ,k+1)/(c1f_kp*mu    + c2f_kp);
            Real P_jm_kp  = phb_arr(i ,jjm,k+1) + bdy_ph_arr(i ,jjm,k+1)/(c1f_kp*mu_jm + c2f_kp);

            // New heights
            bdy_v_z_src(i,j,k) = Real(0.25) * ( P + P_kp + P_jm + P_jm_kp ) / CONST_GRAV;

            // Original heights
            bdy_v_z_dst(i,j,k) = Real(0.25) * ( z_nd_arr(i,j,k  ) + z_nd_arr(i+1,j,k  )
                                              + z_nd_arr(i,j,k+1) + z_nd_arr(i+1,j,k+1) );
        });

        // Define u velocity
        ParallelFor(bx_u, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (mask_u_arr(i,j,k)) {
                Real xmu;
                if (i == ilo) {
                    xmu  = mu_arr(i,j,0) + mub_arr(i,j,0);
                } else if (i > ihi) {
                    xmu  = mu_arr(i-1,j,0) + mub_arr(i-1,j,0);
                } else {
                    xmu = (  mu_arr(i,j,0) +  mu_arr(i-1,j,0)
                          + mub_arr(i,j,0) + mub_arr(i-1,j,0)) * myhalf;
                }
                Real xmu_mult    = c1h_arr(0,0,k) * xmu + c2h_arr(0,0,k);
                // WRF couples U as u * mu / msfuy; ERF's xvel is the physical u
                Real new_bdy     = bdy_u_arr(i,j,k) * msfuy_arr(i,j,0) / xmu_mult;
                bdy_u_tmp(i,j,k) = new_bdy;
            }
        });

        // Define v velocity
        ParallelFor(bx_v, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (mask_v_arr(i,j,k)) {
                Real xmu;
                if (j == jlo) {
                    xmu  = mu_arr(i,j,0) + mub_arr(i,j,0);
                } else if (j > jhi) {
                    xmu  = mu_arr(i,j-1,0) + mub_arr(i,j-1,0);
                } else {
                    xmu =  (  mu_arr(i,j,0) +  mu_arr(i,j-1,0)
                           + mub_arr(i,j,0) + mub_arr(i,j-1,0) ) * myhalf;
                }
                Real xmu_mult    = c1h_arr(0,0,k) * xmu + c2h_arr(0,0,k);
                // WRF couples V as v * mu / msfvx; ERF's yvel is the physical v
                Real new_bdy     = bdy_v_arr(i,j,k) * msfvx_arr(i,j,0) / xmu_mult;
                bdy_v_tmp(i,j,k) = new_bdy;
            }
        });

        // Convert perturbational pot. temp. to full dry pot. temp. (Th_d); when the file
        // carries moist pot. temp. (USE_THETA_M), also remove the (1 + Rv/Rd qv) factor
        const Real wrf_theta_ref = Real(300.);
        ParallelFor(bx_th, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (mask_c_arr(i,j,k)) {
                Real xmu          = (mu_arr(i,j,0) + mub_arr(i,j,0));
                Real xmu_mult     = c1h_arr(0,0,k) * xmu + c2h_arr(0,0,k);
                Real new_bdy_Th   = bdy_th_arr(i,j,k) / xmu_mult + wrf_theta_ref;
                Real qv_fac       = (use_theta_m_bdy) ? (one + RvoRd * bdy_qv_arr(i,j,k) / xmu_mult)
                                                      : one;
                new_bdy_Th       /= qv_fac;
                bdy_th_tmp(i,j,k) = new_bdy_Th;
            }
        });

        // Define Qv
        ParallelFor(bx_qv, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (mask_c_arr(i,j,k)) {
                Real xmu          = (mu_arr(i,j,0) + mub_arr(i,j,0));
                Real xmu_mult     = c1h_arr(0,0,k) * xmu + c2h_arr(0,0,k);
                Real new_bdy_QV   = bdy_qv_arr(i,j,k) / xmu_mult;
                bdy_qv_tmp(i,j,k) = (use_moist) ? new_bdy_QV : zero;
            }
        });

        // Define density
        ParallelFor(bx_r, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Mass coupling
            Real mu      = mu_arr(i ,j ,0)  + mub_arr(i ,j ,0);
            Real xmu     = c1h_arr(0,0,k  ) * mu + c2h_arr(0,0,k  );
            Real mu_f    = c1f_arr(0,0,k  ) * mu + c2f_arr(0,0,k  );
            Real mu_f_kp = c1f_arr(0,0,k+1) * mu + c2f_arr(0,0,k+1);
            Real dpht = (bdy_ph_arr(i,j,k+1)/mu_f_kp + phb_arr(i,j,k+1)) - (bdy_ph_arr(i,j,k)/mu_f + phb_arr(i,j,k));
            bdy_r_tmp(i,j,k) = -xmu / ( dpht * rdnw_arr(0,0,k) );
        });

        // Interpolate in height
        ParallelFor(bx_th, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (mask_c_arr(i,j,k)) {
                int kstart, kend;
                Real z_dst, z_hi_src, z_lo_src;

                kstart   = klo;
                z_dst    = bdy_c_z_dst(i,j,k);
                z_lo_src = bdy_c_z_src(i,j,kstart);

                bool found = false;
                for (int lk(kstart+1); lk<=khi; ++lk) {
                    z_hi_src = bdy_c_z_src(i,j,lk);
                    if (z_dst >= z_lo_src && z_dst < z_hi_src) {
                        found = true;
                        kend  = lk;
                        break;
                    }
                    z_lo_src = z_hi_src;
                    kstart   = lk;
                }

                if (found) {
                    Real dz_rat = (z_dst - z_lo_src) / (z_hi_src - z_lo_src);
                    bdy_th_int(i,j,k) = ( bdy_th_tmp(i,j,kend) - bdy_th_tmp(i,j,kstart) ) * dz_rat + bdy_th_tmp(i,j,kstart);
                    // Log-linear in qv when both values are positive and linear otherwise, as in
                    //    the initial state (the switch at zero is deliberate)
                    const Real qv_lo = bdy_qv_tmp(i,j,kstart);
                    const Real qv_hi = bdy_qv_tmp(i,j,kend  );
                    bdy_qv_int(i,j,k) = (qv_lo > zero && qv_hi > zero) ? qv_lo * std::pow(qv_hi/qv_lo, dz_rat)
                                                                       : ( qv_hi - qv_lo ) * dz_rat + qv_lo;
                    bdy_r_int(i,j,k)  = (  bdy_r_tmp(i,j,kend) -  bdy_r_tmp(i,j,kstart) ) * dz_rat +  bdy_r_tmp(i,j,kstart);
                } else if (khi > klo) {
                    //
                    // The destination height lies outside the WRF column.  Apply the same end
                    //    policy as the initial-state remap in ERF_InitFromWRFInput.cpp, so that
                    //    the boundary data agree with the initial state in these cells: rho and
                    //    theta are extrapolated linearly from the two nearest source levels
                    //    (rho floored so it stays positive), and qv is held at the nearest one.
                    //    The value at the same index k belongs to a different height entirely.
                    //
                    const bool below = (z_dst < bdy_c_z_src(i,j,klo));

                    // Two nearest source levels, and which of them is nearest to z_dst
                    const int ks = (below) ? klo     : khi - 1;
                    const int ke = (below) ? klo + 1 : khi;
                    const int kn = (below) ? ks      : ke;

                    const Real dz_rat = (z_dst - bdy_c_z_src(i,j,ks)) /
                                        (bdy_c_z_src(i,j,ke) - bdy_c_z_src(i,j,ks));

                    const Real rho_s = bdy_r_tmp(i,j,ks);
                    const Real rho_e = bdy_r_tmp(i,j,ke);
                    Real rho_x = (rho_e - rho_s) * dz_rat + rho_s;
                    rho_x = amrex::max(rho_x, Real(0.1) * amrex::min(rho_s, rho_e));

                    bdy_r_int(i,j,k)  = rho_x;
                    bdy_th_int(i,j,k) = ( bdy_th_tmp(i,j,ke) - bdy_th_tmp(i,j,ks) ) * dz_rat + bdy_th_tmp(i,j,ks);
                    bdy_qv_int(i,j,k) = bdy_qv_tmp(i,j,kn);
                } else {
                    bdy_th_int(i,j,k) = bdy_th_tmp(i,j,klo);
                    bdy_qv_int(i,j,k) = bdy_qv_tmp(i,j,klo);
                    bdy_r_int(i,j,k)  =  bdy_r_tmp(i,j,klo);
                }
            }
        });

        // The cells this rank owns on this side, and those of them whose height lies outside
        //    the WRF column (filled by the end policy above rather than interpolated)
        if (n_outside) {
            ReduceOps<ReduceOpSum, ReduceOpSum> count_op;
            ReduceData<Real, Real> count_data(count_op);
            using CountTuple = typename decltype(count_data)::Type;
            count_op.eval(bx_th, count_data,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept -> CountTuple
            {
                // Local copies: braced-initializing the tuple binds by reference,
                //    which would odr-use the namespace-scope zero/one in device code
                const Real r0 = zero;
                const Real r1 = one;
                if (!mask_c_arr(i,j,k)) { return {r0, r0}; }
                const Real z_dst = bdy_c_z_dst(i,j,k);
                const bool outside = (z_dst < bdy_c_z_src(i,j,klo) || z_dst >= bdy_c_z_src(i,j,khi));
                return {r1, (outside) ? r1 : r0};
            });
            CountTuple hv = count_data.value(count_op);
            n_outside[0] += amrex::get<0>(hv);
            n_outside[1] += amrex::get<1>(hv);
        }

        ParallelFor(bx_u, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (mask_u_arr(i,j,k)) {
                int kstart, kend;
                Real z_dst, z_hi_src, z_lo_src;

                kstart   = klo;
                z_dst    = bdy_u_z_dst(i,j,k);
                z_lo_src = bdy_u_z_src(i,j,kstart);

                bool found = false;
                for (int lk(kstart+1); lk<=khi; ++lk) {
                    z_hi_src = bdy_u_z_src(i,j,lk);
                    if (z_dst >= z_lo_src && z_dst < z_hi_src) {
                        found = true;
                        kend  = lk;
                        break;
                    }
                    z_lo_src = z_hi_src;
                    kstart   = lk;
                }

                if (found) {
                    Real dz_rat = (z_dst - z_lo_src) / (z_hi_src - z_lo_src);
                    bdy_u_int(i,j,k) = ( bdy_u_tmp(i,j,kend) -  bdy_u_tmp(i,j,kstart) ) * dz_rat +  bdy_u_tmp(i,j,kstart);
                } else {
                    // Outside the WRF column: hold the nearest source level, as the
                    //    initial-state remap does for the winds
                    bdy_u_int(i,j,k) = (z_dst < bdy_u_z_src(i,j,klo)) ? bdy_u_tmp(i,j,klo)
                                                                      : bdy_u_tmp(i,j,khi);
                }
            }
        });

        ParallelFor(bx_v, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            if (mask_v_arr(i,j,k)) {
                int kstart, kend;
                Real z_dst, z_hi_src, z_lo_src;

                kstart   = klo;
                z_dst    = bdy_v_z_dst(i,j,k);
                z_lo_src = bdy_v_z_src(i,j,kstart);

                bool found = false;
                for (int lk(kstart+1); lk<=khi; ++lk) {
                    z_hi_src = bdy_v_z_src(i,j,lk);
                    if (z_dst >= z_lo_src && z_dst < z_hi_src) {
                        found = true;
                        kend  = lk;
                        break;
                    }
                    z_lo_src = z_hi_src;
                    kstart   = lk;
                }

                if (found) {
                    Real dz_rat = (z_dst - z_lo_src) / (z_hi_src - z_lo_src);
                    bdy_v_int(i,j,k) = ( bdy_v_tmp(i,j,kend) -  bdy_v_tmp(i,j,kstart) ) * dz_rat +  bdy_v_tmp(i,j,kstart);
                } else {
                    // Outside the WRF column: hold the nearest source level, as u does above
                    bdy_v_int(i,j,k) = (z_dst < bdy_v_z_src(i,j,klo)) ? bdy_v_tmp(i,j,klo)
                                                                      : bdy_v_tmp(i,j,khi);
                }
            }
        });

        // Rebalance density
        if (rebalance_wrf_state) {
            Real grav = CONST_GRAV;
            ParallelFor(bx_th_slab,
            [=,RdoCp_d=RdoCp] AMREX_GPU_DEVICE (int i, int j, int /*k*/) noexcept
            {
                // integrate from surface to domain top
                Real dz, F, C;
                Real rho_tot_hi, rho_tot_lo;
                Real z_lo, z_hi;
                Real R_lo, R_hi;
                Real qv_lo, qv_hi;
                Real qt_lo, qt_hi;
                Real Th_lo, Th_hi;
                Real T_hi;
                Real P_lo, P_hi;

                // Use SFC state at first CC
                z_lo = z_cc_arr(i,j,klo);
                P_lo = getPgivenRTh(bdy_r_int(i,j,klo)*bdy_th_int(i,j,klo),bdy_qv_int(i,j,klo));
                P_hi = P_lo;

                for (int k(klo+1); k<=khi; ++k)
                {
                    z_hi = z_cc_arr(i,j,k);
                    dz   = z_hi - z_lo;

                    // Establish known constant
                    qt_lo = bdy_qv_int(i,j,k-1);
                    qv_lo = bdy_qv_int(i,j,k-1);
                    Th_lo = bdy_th_int(i,j,k-1);
                    R_lo  = getRhogivenThetaPress(Th_lo, P_lo, RdoCp_d, qv_lo);
                    rho_tot_lo = R_lo * (one + qt_lo);
                    C  = -P_lo + myhalf*rho_tot_lo*grav*dz;

                    // Initial guess and residual
                    qt_hi = bdy_qv_int(i,j,k);
                    qv_hi = bdy_qv_int(i,j,k);
                    Th_hi = bdy_th_int(i,j,k);
                    T_hi  = getTgivenPandTh(P_hi, Th_hi, RdoCp_d);
                    R_hi  = getRhogivenThetaPress(Th_hi, P_hi, RdoCp_d, qv_hi);
                    rho_tot_hi = R_hi * (one + qt_hi);
                    F = P_hi + myhalf*rho_tot_hi*grav*dz + C;

                    // Do iterations
                    bool maintain_Th = true;
                    HSEutils::Newton_Raphson_hse(RdoCp_d, dz,
                                                 grav, C, Th_hi, T_hi,
                                                 qt_hi, qv_hi,
                                                 P_hi, R_hi, F, maintain_Th);

                    // Assign data
                    bdy_r_int(i,j,k) = R_hi;
                    P_lo = P_hi;
                    z_lo = z_hi;
                }
            });
        } // rebalance wrf

        if (check_side) {
            const auto u_arr = xvel->const_array(mfi);
            const auto v_arr = yvel->const_array(mfi);
            const auto c_arr = cons->const_array(mfi);
            wrfbdy_invariant_max(bx_u, mask_u_arr, bdy_u_int, u_arr, 0, c_arr, false, check_diff[0], check_ref[0]);
            wrfbdy_invariant_max(bx_v, mask_v_arr, bdy_v_int, v_arr, 0, c_arr, false, check_diff[1], check_ref[1]);
            wrfbdy_invariant_max(bx_th, mask_c_arr, bdy_th_int, c_arr, RhoTheta_comp, c_arr, true, check_diff[2], check_ref[2]);
            if (use_moist) {
                wrfbdy_invariant_max(bx_qv, mask_c_arr, bdy_qv_int, c_arr, RhoQ1_comp, c_arr, true, check_diff[3], check_ref[3]);
            }
            wrfbdy_invariant_max(bx_r, mask_c_arr, bdy_r_int, c_arr, Rho_comp, c_arr, false, check_diff[4], check_ref[4]);
        }

    } // mfi

    if (check_side) {
        ParallelDescriptor::ReduceRealMax(check_diff, 5);
        ParallelDescriptor::ReduceRealMax(check_ref , 5);
        for (int n = 0; n < 5; ++n) {
            Print() << "  wrfbdy invariant " << check_side << " " << check_names[n]
                    << ": max |bdy - init| = " << check_diff[n]
                    << " (rel " << check_diff[n] / std::max(check_ref[n], std::numeric_limits<Real>::min()) << ")\n";
        }
    }
    for (const int ivar : converted_vars) {
        amrex::ParallelAllReduce::Sum(bdy_data_int[ivar].dataPtr(),
                                      bdy_data_int[ivar].size(),
                                      ParallelContext::CommunicatorAll());
        bdy_data[itime][ivar].template  copy<RunOn::Device>(bdy_data_int[ivar],0,0,1);
    }
}


void
read_and_convert_from_wrfbdy (const int itime, const std::string& nc_bdy_file,
                              Vector<Vector<FArrayBox>>& bdy_data_xlo,
                              Vector<Vector<FArrayBox>>& bdy_data_xhi,
                              Vector<Vector<FArrayBox>>& bdy_data_ylo,
                              Vector<Vector<FArrayBox>>& bdy_data_yhi,
                              std::unique_ptr<MultiFab>& wrf_MUB,
                              std::unique_ptr<MultiFab>& wrf_C1H,
                              std::unique_ptr<MultiFab>& wrf_C2H,
                              std::unique_ptr<MultiFab>& wrf_C1F,
                              std::unique_ptr<MultiFab>& wrf_C2F,
                              std::unique_ptr<MultiFab>& wrf_RDNW,
                              std::unique_ptr<MultiFab>& wrf_PHB,
                              const Vector<std::unique_ptr<MultiFab>>& mapfac,
                              std::unique_ptr<MultiFab>& z_phys_cc,
                              std::unique_ptr<MultiFab>& z_phys_nd,
                              const MultiFab& xvel,
                              const MultiFab& yvel,
                              const MultiFab& cons,
                              const MultiFab& rho0,
                              Array<MultiFab*, AMREX_SPACEDIM>& area_vec,
                              const Geometry& geom,
                              const bool& use_moist,
                              const bool& use_theta_m_bdy,
                              const bool rebalance_wrf_state,
                              const Vector<BCRec>& domain_bcs_type_h,
                              int real_width, double bdy_time_interval,
                              bool is_anelastic, bool do_conversion)
{
    int ioproc = ParallelDescriptor::IOProcessorNumber();  // I/O rank

    // The conversion (vertical interpolation, hydrostatic rebalance, and the sum over ranks
    // that assembles the boundary columns) assumes that every level-0 grid spans the whole
    // column; a level 0 split in z would give it partial, partly undefined columns
    if (do_conversion) {
        const Box& dom = geom.Domain();
        const BoxArray& ba = cons.boxArray();
        for (int ib = 0; ib < ba.size(); ++ib) {
            if (ba[ib].smallEnd(2) != dom.smallEnd(2) || ba[ib].bigEnd(2) != dom.bigEnd(2)) {
                Abort("erf.use_real_bcs requires every level-0 grid to span the full domain height; "
                      "keep amr.no_box_split_dir = 2 (the ERF default), or set "
                      "amr.max_grid_size_z >= the full vertical domain extent.  On restart the "
                      "checkpoint's grids are kept, so also set erf.regrid_level_0_on_restart = 1.");
            }
        }
    }

    static bool printed_rebalance_status = false;
    if (!printed_rebalance_status) {
        amrex::Print() << "WRF input and boundary hydrostatic rebalance: "
                       << (rebalance_wrf_state ? "enabled" : "disabled") << '\n';
        printed_rebalance_status = true;
    }

    // If we are trying to define the bdy data at the final time, we must do it by first reading the tendency from
    // the previous time, then adding the previous time value + dT * tendency.
    bool do_tendency = (itime == bdy_data_xlo.size()-1);

    // If we are going to extrapolate from the older time we need to re-grab it since it has been over-written already
    if (do_tendency)
    {
        // Re-read this preceding slice from scratch.
        bdy_data_xlo[itime-1].clear();
        bdy_data_xhi[itime-1].clear();
        bdy_data_ylo[itime-1].clear();
        bdy_data_yhi[itime-1].clear();
        read_and_convert_from_wrfbdy(itime-1,nc_bdy_file,
                                     bdy_data_xlo, bdy_data_xhi, bdy_data_ylo, bdy_data_yhi,
                                     wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                                     mapfac,
                                     z_phys_cc, z_phys_nd,
                                     xvel, yvel, cons, rho0, area_vec, geom,
                                     use_moist, use_theta_m_bdy, rebalance_wrf_state, domain_bcs_type_h,
                                     real_width, bdy_time_interval,
                                     is_anelastic, false);
    }

    const Box& domain = geom.Domain();
    const auto& lo = domain.loVect();
    const auto& hi = domain.hiVect();
    const int khi  = hi[2];

    IntVect plo(lo);
    IntVect phi(hi);

    // ******************************************************************
    // Read the netcdf file and fill these FABs
    // The descriptors match the WRFBdyVars layout.
    //
    // These fields are at myhalf levels (unstaggered)
    // ******************************************************************
    Vector<std::string> nc_var_names;
    Vector<std::string> nc_var_prefix = {"U","V","T","QVAPOR","R","PH","MU","PC"};
    Vector<int> nc_var_types = {WRFBdyVars::U, WRFBdyVars::V, WRFBdyVars::T,
                                WRFBdyVars::QV, WRFBdyVars::R, WRFBdyVars::PH,
                                WRFBdyVars::MU, WRFBdyVars::PC};
    bdy_data_xlo[itime].resize(WRFBdyVars::NumTypes);
    bdy_data_xhi[itime].resize(WRFBdyVars::NumTypes);
    bdy_data_ylo[itime].resize(WRFBdyVars::NumTypes);
    bdy_data_yhi[itime].resize(WRFBdyVars::NumTypes);

    Vector<FArrayBox>* bdy_sides[WRFBdyTypes::y_hi+1] = {
        &bdy_data_xlo[itime], &bdy_data_xhi[itime],
        &bdy_data_ylo[itime], &bdy_data_yhi[itime]};
    auto read_fab = [&] (const int bdy_type, const int bdy_var) -> FArrayBox& {
        return (*bdy_sides[bdy_type])[bdy_var];
    };

    for (int ip = 0; ip < nc_var_prefix.size(); ++ip)
    {
        if (do_tendency) {
            nc_var_names.push_back(nc_var_prefix[ip] + "_BTXS");
            nc_var_names.push_back(nc_var_prefix[ip] + "_BTXE");
            nc_var_names.push_back(nc_var_prefix[ip] + "_BTYS");
            nc_var_names.push_back(nc_var_prefix[ip] + "_BTYE");
        } else {
            nc_var_names.push_back(nc_var_prefix[ip] + "_BXS");
            nc_var_names.push_back(nc_var_prefix[ip] + "_BXE");
            nc_var_names.push_back(nc_var_prefix[ip] + "_BYS");
            nc_var_names.push_back(nc_var_prefix[ip] + "_BYE");
        }
    }

    const int nvars = static_cast<int>(nc_var_names.size());

    using RARRAY = NDArray<float>;
    Vector<RARRAY> tslice(nc_var_names.size());

    int width; // size of bdy_width from wrfbdy

    if (ParallelDescriptor::IOProcessor())
    {
        Vector<int> success(nc_var_names.size());

        int itime_to_read = (do_tendency) ? itime-1 : itime;
        ReadTimeSliceFromNetCDFFile(nc_bdy_file, itime_to_read, nc_var_names, tslice, success);

        for (int iv = 0; iv < static_cast<int>(success.size()); ++iv) {
            if (success[iv] != 1) {
                amrex::Error("Required WRF boundary variable " + nc_var_names[iv] + " is missing");
            }
        }

        // Width of the boundary region
        width = tslice[0].get_vshape()[1];

        if (width != real_width) {
            Print() << "Note: Requested boundary width is " << real_width
                << " < " << width << " (bdy_width size in file)" << std::endl;
            AMREX_ALWAYS_ASSERT(real_width < width);
        }
    }
    ParallelDescriptor::Bcast(&width,1,ioproc);

    // This loops over every variable on every face, so nvars should be 4 * number of "ivartype" below
    for (int iv = 0; iv < nvars; iv++)
    {
        // Print() << "Building FAB for the NetCDF variable : " << nc_var_names[iv] << std::endl;

        const int bdyVarType = nc_var_types[iv / 4];
        const int bdyType = iv % 4;

        Arena* Arena_Used = The_Arena();
#ifdef AMREX_USE_GPU
        Arena_Used = The_Pinned_Arena();
#endif

        if (bdyType == WRFBdyTypes::x_lo) {

            // *******************************************************************************
            // xlo bdy
            // *******************************************************************************
            plo[0] = lo[0]             ; plo[1] = lo[1]; plo[2] = lo[2];
            phi[0] = lo[0]+real_width-1; phi[1] = hi[1]; phi[2] = hi[2];
            const Box pbx_xlo(plo, phi);

            Box xlo_plane_no_stag(pbx_xlo);
            Box xlo_plane_x_stag = pbx_xlo; xlo_plane_x_stag.shiftHalf(0,-1);
            Box xlo_plane_y_stag = convert(pbx_xlo, {0, 1, 0});
            Box xlo_plane_z_stag = convert(pbx_xlo, {0, 0, 1});

            Box xlo_line(IntVect(lo[0], lo[1], 0), IntVect(lo[0]+real_width-1, hi[1], 0));

            if        (bdyVarType == WRFBdyVars::U) {
                read_fab(bdyType,bdyVarType).resize(xlo_plane_x_stag, 1, Arena_Used);  // U
            } else if (bdyVarType == WRFBdyVars::V) {
                read_fab(bdyType,bdyVarType).resize(xlo_plane_y_stag, 1, Arena_Used);  // V
            } else if (bdyVarType == WRFBdyVars::T) {
                read_fab(bdyType,bdyVarType).resize(xlo_plane_no_stag, 1, Arena_Used); // T
            } else if (is_wrf_cell_centered_bdy_var(bdyVarType)) {
                read_fab(bdyType,bdyVarType).resize(xlo_plane_no_stag, 1, Arena_Used);
            } else if (bdyVarType == WRFBdyVars::PH) {
                read_fab(bdyType,bdyVarType).resize(xlo_plane_z_stag, 1, Arena_Used);  // PH
            } else if (bdyVarType == WRFBdyVars::MU || bdyVarType == WRFBdyVars::PC) {
                read_fab(bdyType,bdyVarType).resize(xlo_line, 1, Arena_Used);          // MU/PC
            }

        } else if (bdyType == WRFBdyTypes::x_hi) {

            // *******************************************************************************
            // xhi bdy
            // *******************************************************************************
            plo[0] = hi[0]-real_width+1; plo[1] = lo[1]; plo[2] = lo[2];
            phi[0] = hi[0]             ; phi[1] = hi[1]; phi[2] = hi[2];
            const Box pbx_xhi(plo, phi);

            Box xhi_plane_no_stag(pbx_xhi);
            Box xhi_plane_x_stag = pbx_xhi; xhi_plane_x_stag.shiftHalf(0,1);
            Box xhi_plane_y_stag = convert(pbx_xhi, {0, 1, 0});
            Box xhi_plane_z_stag = convert(pbx_xhi, {0, 0, 1});

            Box xhi_line(IntVect(hi[0]-real_width+1, lo[1], 0), IntVect(hi[0], hi[1], 0));

            if        (bdyVarType == WRFBdyVars::U) {
                read_fab(bdyType,bdyVarType).resize(xhi_plane_x_stag, 1, Arena_Used);  // U
            } else if (bdyVarType == WRFBdyVars::V) {
                read_fab(bdyType,bdyVarType).resize(xhi_plane_y_stag, 1, Arena_Used);  // V
            } else if (bdyVarType == WRFBdyVars::T) {
                read_fab(bdyType,bdyVarType).resize(xhi_plane_no_stag, 1, Arena_Used); // T
            } else if (is_wrf_cell_centered_bdy_var(bdyVarType)) {
                read_fab(bdyType,bdyVarType).resize(xhi_plane_no_stag, 1, Arena_Used);
            } else if (bdyVarType == WRFBdyVars::PH) {
                read_fab(bdyType,bdyVarType).resize(xhi_plane_z_stag, 1, Arena_Used);  // PH
            } else if (bdyVarType == WRFBdyVars::MU || bdyVarType == WRFBdyVars::PC) {
                read_fab(bdyType,bdyVarType).resize(xhi_line, 1, Arena_Used);          // MU/PC
            }

        } else if (bdyType == WRFBdyTypes::y_lo) {

            // *******************************************************************************
            // ylo bdy
            // *******************************************************************************
            plo[1] = lo[1]             ; plo[0] = lo[0]; plo[2] = lo[2];
            phi[1] = lo[1]+real_width-1; phi[0] = hi[0]; phi[2] = hi[2];
            const Box pbx_ylo(plo, phi);

            Box ylo_plane_no_stag(pbx_ylo);
            Box ylo_plane_x_stag = convert(pbx_ylo, {1, 0, 0});
            Box ylo_plane_y_stag = pbx_ylo; ylo_plane_y_stag.shiftHalf(1,-1);
            Box ylo_plane_z_stag = convert(pbx_ylo, {0, 0, 1});

            Box ylo_line(IntVect(lo[0], lo[1], 0), IntVect(hi[0], lo[1]+real_width-1, 0));

            if        (bdyVarType == WRFBdyVars::U) {
                read_fab(bdyType,bdyVarType).resize(ylo_plane_x_stag, 1, Arena_Used);  // U
            } else if (bdyVarType == WRFBdyVars::V) {
                read_fab(bdyType,bdyVarType).resize(ylo_plane_y_stag, 1, Arena_Used);  // V
            } else if (bdyVarType == WRFBdyVars::T) {
                read_fab(bdyType,bdyVarType).resize(ylo_plane_no_stag, 1, Arena_Used); // T
            } else if (is_wrf_cell_centered_bdy_var(bdyVarType)) {
                read_fab(bdyType,bdyVarType).resize(ylo_plane_no_stag, 1, Arena_Used);
            } else if (bdyVarType == WRFBdyVars::PH) {
                read_fab(bdyType,bdyVarType).resize(ylo_plane_z_stag, 1, Arena_Used);  // PH
            } else if (bdyVarType == WRFBdyVars::MU || bdyVarType == WRFBdyVars::PC) {
                read_fab(bdyType,bdyVarType).resize(ylo_line, 1, Arena_Used);          // MU/PC
            }

        } else if (bdyType == WRFBdyTypes::y_hi) {

            // *******************************************************************************
            // yhi bdy
            // *******************************************************************************
            plo[1] = hi[1]-real_width+1; plo[0] = lo[0]; plo[2] = lo[2];
            phi[1] = hi[1]             ; phi[0] = hi[0]; phi[2] = hi[2];
            const Box pbx_yhi(plo, phi);

            Box yhi_plane_no_stag(pbx_yhi);
            Box yhi_plane_x_stag = convert(pbx_yhi, {1, 0, 0});
            Box yhi_plane_y_stag = pbx_yhi; yhi_plane_y_stag.shiftHalf(1,1);
            Box yhi_plane_z_stag = convert(pbx_yhi, {0, 0, 1});

            Box yhi_line(IntVect(lo[0], hi[1]-real_width+1, 0), IntVect(hi[0], hi[1], 0));

            if        (bdyVarType == WRFBdyVars::U) {
                read_fab(bdyType,bdyVarType).resize(yhi_plane_x_stag, 1, Arena_Used);  // U
            } else if (bdyVarType == WRFBdyVars::V) {
                read_fab(bdyType,bdyVarType).resize(yhi_plane_y_stag, 1, Arena_Used);  // V
            } else if (bdyVarType == WRFBdyVars::T) {
                read_fab(bdyType,bdyVarType).resize(yhi_plane_no_stag, 1, Arena_Used); // T
            } else if (is_wrf_cell_centered_bdy_var(bdyVarType)) {
                read_fab(bdyType,bdyVarType).resize(yhi_plane_no_stag, 1, Arena_Used);
            } else if (bdyVarType == WRFBdyVars::PH) {
                read_fab(bdyType,bdyVarType).resize(yhi_plane_z_stag, 1, Arena_Used);  // PH
            } else if (bdyVarType == WRFBdyVars::MU || bdyVarType == WRFBdyVars::PC) {
                read_fab(bdyType,bdyVarType).resize(yhi_line, 1, Arena_Used);          // MU/PC
            }
        }

        long num_pts;

        // Now fill the data
        if (ParallelDescriptor::IOProcessor())
        {
            // Print() << "SHAPE0 " << tslice[iv].get_vshape()[0] << std::endl;
            // Print() << "SHAPE1 " << tslice[iv].get_vshape()[1] << std::endl;
            // Print() << "SHAPE2 " << tslice[iv].get_vshape()[2] << std::endl;
            // Print() << "SHAPE3 " << tslice[iv].get_vshape()[3] << std::endl;

            Array4<Real> fab_arr;

            if (is_wrf_cell_centered_bdy_var(bdyVarType) ||
                bdyVarType == WRFBdyVars::U || bdyVarType == WRFBdyVars::V ||
                bdyVarType == WRFBdyVars::PH)
            {
                // xlo,xhi dims: (Time, bdy_width, bottom_top, south_north)
                // ylo,yhi dims: (Time, bdy_width, bottom_top, west_east)

                int ns2 = tslice[iv].get_vshape()[2]; // vertical size
                int ns3 = tslice[iv].get_vshape()[3]; // lateral size, may be staggered

                int lkhi = (bdyVarType == WRFBdyVars::PH) ? khi+1 : khi;

                if (bdyType == WRFBdyTypes::x_lo) {
                    num_pts  = tslice[iv].ndim();
                    int ioff = read_fab(bdyType,bdyVarType).smallEnd()[0];
                    fab_arr  = read_fab(bdyType,bdyVarType).array();
                    for (int n(0); n < num_pts; ++n) {
                        int i = n / (ns2 * ns3);
                        if (i >= real_width) continue;
                        int k = (n - i * (ns2 * ns3)) / ns3;
                        if (k > lkhi) continue;
                        int j =  n - i * (ns2 * ns3) - k * ns3;
                        fab_arr(ioff+i, j, k, 0) = static_cast<Real>(*(tslice[iv].get_data() + n));
                    }
                } else if (bdyType == WRFBdyTypes::x_hi) {
                    num_pts  = tslice[iv].ndim();
                    int ioff = read_fab(bdyType,bdyVarType).bigEnd()[0];
                    fab_arr  = read_fab(bdyType,bdyVarType).array();
                    for (int n(0); n < num_pts; ++n) {
                        int i = n / (ns2 * ns3);
                        if (i >= real_width) continue;
                        int k = (n - i * (ns2 * ns3)) / ns3;
                        if (k > lkhi) continue;
                        int j =  n - i * (ns2 * ns3) - k * ns3;
                        fab_arr(ioff-i, j, k, 0) = static_cast<Real>(*(tslice[iv].get_data() + n));
                    }
                } else if (bdyType == WRFBdyTypes::y_lo) {
                    num_pts  = tslice[iv].ndim();
                    int joff = read_fab(bdyType,bdyVarType).smallEnd()[1];
                    fab_arr  = read_fab(bdyType,bdyVarType).array();
                    for (int n(0); n < num_pts; ++n) {
                        int j = n / (ns2 * ns3);
                        if (j >= real_width) continue;
                        int k = (n - j * (ns2 * ns3)) / ns3;
                        if (k > lkhi) continue;
                        int i =  n - j * (ns2 * ns3) - k * ns3;
                        fab_arr(i, joff+j, k, 0) = static_cast<Real>(*(tslice[iv].get_data() + n));
                    }
                } else if (bdyType == WRFBdyTypes::y_hi) {
                    num_pts  = tslice[iv].ndim();
                    int joff = read_fab(bdyType,bdyVarType).bigEnd()[1];
                    fab_arr  = read_fab(bdyType,bdyVarType).array();
                    for (int n(0); n < num_pts; ++n) {
                        int j = n / (ns2 * ns3);
                        if (j >= real_width) continue;
                        int k = (n - j * (ns2 * ns3)) / ns3;
                        if (k > lkhi) continue;
                        int i =  n - j * (ns2 * ns3) - k * ns3;
                        fab_arr(i, joff-j, k, 0) = static_cast<Real>(*(tslice[iv].get_data() + n));
                    }
                } // bdyType

            } else if (bdyVarType == WRFBdyVars::MU ||
                       bdyVarType == WRFBdyVars::PC) {
                // xlo,xhi dims: (Time, bdy_width, south_north)
                // ylo,yhi dims: (Time, bdy_width, west_east)

                if (bdyType == WRFBdyTypes::x_lo) {
                    num_pts  = tslice[iv].ndim();
                    int ioff = bdy_data_xlo[itime][bdyVarType].smallEnd()[0];
                    int ns2 = tslice[iv].get_vshape()[2];
                    fab_arr  = bdy_data_xlo[itime][bdyVarType].array();
                    for (int n(0); n < num_pts; ++n) {
                        int i = n / ns2;
                        if (i >= real_width) continue;
                        int j = n - i * ns2;
                        fab_arr(ioff+i, j, 0, 0) = static_cast<Real>(*(tslice[iv].get_data() + n));
                    }
                } else if (bdyType == WRFBdyTypes::x_hi) {
                    num_pts  = tslice[iv].ndim();
                    int ioff = bdy_data_xhi[itime][bdyVarType].bigEnd()[0];
                    int ns2 = tslice[iv].get_vshape()[2];
                    fab_arr  = bdy_data_xhi[itime][bdyVarType].array();
                    for (int n(0); n < num_pts; ++n) {
                        int i = n / ns2;
                        if (i >= real_width) continue;
                        int j = n - i * ns2;
                        fab_arr(ioff-i, j, 0, 0) = static_cast<Real>(*(tslice[iv].get_data() + n));
                    }
                } else if (bdyType == WRFBdyTypes::y_lo) {
                    num_pts  = tslice[iv].ndim();
                    int joff = bdy_data_ylo[itime][bdyVarType].smallEnd()[1];
                    int ns2 = tslice[iv].get_vshape()[2];
                    fab_arr  = bdy_data_ylo[itime][bdyVarType].array();
                    for (int n(0); n < num_pts; ++n) {
                        int j = n / ns2;
                        if (j >= real_width) continue;
                        int i = n - j * ns2;
                        fab_arr(i, joff+j, 0, 0) = static_cast<Real>(*(tslice[iv].get_data() + n));
                    }
                } else if (bdyType == WRFBdyTypes::y_hi) {
                    num_pts  = tslice[iv].ndim();
                    int joff = bdy_data_yhi[itime][bdyVarType].bigEnd()[1];
                    int ns2 = tslice[iv].get_vshape()[2];
                    fab_arr  = bdy_data_yhi[itime][bdyVarType].array();
                    for (int n(0); n < num_pts; ++n) {
                        int j = n / ns2;
                        if (j >= real_width) continue;
                        int i = n - j * ns2;
                        fab_arr(i, joff-j, 0, 0) = static_cast<Real>(*(tslice[iv].get_data() + n));
                    }
                }

            } // bdyVarType
        } // if ParalleDescriptor::IOProcessor()
    } // nc_var_names

    // We put a barrier here so the rest of the processors wait to do anything until they have the data
    ParallelDescriptor::Barrier();

    // When an FArrayBox is built, space is allocated on every rank.  However, we only
    //    filled the data in these FABs on the IOProcessor.  So here we broadcast
    //    the data to every rank.
    for (const int bdy_var : nc_var_types)
    {
        for (int bdy_type = WRFBdyTypes::x_lo; bdy_type <= WRFBdyTypes::y_hi; ++bdy_type) {
            FArrayBox& fab = read_fab(bdy_type,bdy_var);
            ParallelDescriptor::Bcast(fab.dataPtr(),fab.box().numPts(),ioproc);
        }
    }

    if (do_tendency) {
        for (const int bdy_var : nc_var_types)
        {
            // Multiply the tendency bdy_tend_prev (stored in bdy_data at itime) by dt to get difference between old and new
            Real dT = static_cast<Real>(bdy_time_interval);
            read_fab(WRFBdyTypes::x_lo,bdy_var).template mult<RunOn::Device>(dT,0,1);
            read_fab(WRFBdyTypes::x_hi,bdy_var).template mult<RunOn::Device>(dT,0,1);
            read_fab(WRFBdyTypes::y_lo,bdy_var).template mult<RunOn::Device>(dT,0,1);
            read_fab(WRFBdyTypes::y_hi,bdy_var).template mult<RunOn::Device>(dT,0,1);

            // Add bdy_prev to dt*bdy_tend_prev to get bdy_current
            read_fab(WRFBdyTypes::x_lo,bdy_var).template plus<RunOn::Device>(
                bdy_data_xlo[itime-1][bdy_var], 0, 0, 1);
            read_fab(WRFBdyTypes::x_hi,bdy_var).template plus<RunOn::Device>(
                bdy_data_xhi[itime-1][bdy_var], 0, 0, 1);
            read_fab(WRFBdyTypes::y_lo,bdy_var).template plus<RunOn::Device>(
                bdy_data_ylo[itime-1][bdy_var], 0, 0, 1);
            read_fab(WRFBdyTypes::y_hi,bdy_var).template plus<RunOn::Device>(
                bdy_data_yhi[itime-1][bdy_var], 0, 0, 1);
        }
    }

    // Make sure that qv in the bdyfiles is >= 0.  This is checked here, once every side is
    // filled and, on the last slice, after the tendencies have been turned back into values
    // (the QVAPOR_BT* tendencies themselves may be negative).  Every rank holds the data.
    if (ParallelDescriptor::IOProcessor()) {
        const char* side_name[WRFBdyTypes::y_hi+1] = {"xlo", "xhi", "ylo", "yhi"};
        for (int bdy_type = WRFBdyTypes::x_lo; bdy_type <= WRFBdyTypes::y_hi; ++bdy_type) {
            const Real min_qv = read_fab(bdy_type,WRFBdyVars::QV).min<RunOn::Device>(0);
            if (min_qv < zero) {
                amrex::Warning("qv in the wrfbdy data on " + std::string(side_name[bdy_type]) +
                               " at time slice " + std::to_string(itime) + " is negative (" +
                               std::to_string(min_qv) + ")");
            }
        }
    }

    if (do_conversion)
    {
        // Owner masks for parallel reduce sum
        std::unique_ptr<iMultiFab> mask_c = OwnerMask(cons, geom.periodicity());
        std::unique_ptr<iMultiFab> mask_u = OwnerMask(xvel, geom.periodicity());
        std::unique_ptr<iMultiFab> mask_v = OwnerMask(yvel, geom.periodicity());

        bool check_invariant = false;
        if (itime == 0) {
            ParmParse pp("erf");
            pp.query("check_wrfbdy_invariant", check_invariant);
        }

        // At the first boundary time, how many boundary cells lie outside the WRF column, as
        //    the initial-state remap reports for the domain (cells in a corner where two sides
        //    meet are counted on each)
        Real n_outside[2] = {zero, zero};
        Real* count_outside = (itime == 0) ? n_outside : nullptr;

        if (do_tendency) {
            convert_wrfbdy_data(itime-1, domain, bdy_data_xlo,
                                wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                                mapfac,
                                z_phys_cc, z_phys_nd,
                                mask_u.get(), mask_v.get(), mask_c.get(),
                                use_moist, use_theta_m_bdy, rebalance_wrf_state);
            convert_wrfbdy_data(itime-1, domain, bdy_data_xhi,
                                wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                                mapfac,
                                z_phys_cc, z_phys_nd,
                                mask_u.get(), mask_v.get(), mask_c.get(),
                                use_moist, use_theta_m_bdy, rebalance_wrf_state);
            convert_wrfbdy_data(itime-1, domain, bdy_data_ylo,
                                wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                                mapfac,
                                z_phys_cc, z_phys_nd,
                                mask_u.get(), mask_v.get(), mask_c.get(),
                                use_moist, use_theta_m_bdy, rebalance_wrf_state);
            convert_wrfbdy_data(itime-1, domain, bdy_data_yhi,
                                wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                                mapfac,
                                z_phys_cc, z_phys_nd,
                                mask_u.get(), mask_v.get(), mask_c.get(),
                                use_moist, use_theta_m_bdy, rebalance_wrf_state);
        }

        convert_wrfbdy_data(itime, domain, bdy_data_xlo,
                            wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                            mapfac,
                            z_phys_cc, z_phys_nd,
                            mask_u.get(), mask_v.get(), mask_c.get(),
                            use_moist, use_theta_m_bdy, rebalance_wrf_state,
                            check_invariant ? "xlo" : nullptr, &xvel, &yvel, &cons, count_outside);
        convert_wrfbdy_data(itime, domain, bdy_data_xhi,
                            wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                            mapfac,
                            z_phys_cc, z_phys_nd,
                            mask_u.get(), mask_v.get(), mask_c.get(),
                            use_moist, use_theta_m_bdy, rebalance_wrf_state,
                            check_invariant ? "xhi" : nullptr, &xvel, &yvel, &cons, count_outside);
        convert_wrfbdy_data(itime, domain, bdy_data_ylo,
                            wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                            mapfac,
                            z_phys_cc, z_phys_nd,
                            mask_u.get(), mask_v.get(), mask_c.get(),
                            use_moist, use_theta_m_bdy, rebalance_wrf_state,
                            check_invariant ? "ylo" : nullptr, &xvel, &yvel, &cons, count_outside);
        convert_wrfbdy_data(itime, domain, bdy_data_yhi,
                            wrf_MUB, wrf_C1H, wrf_C2H, wrf_C1F, wrf_C2F, wrf_RDNW, wrf_PHB,
                            mapfac,
                            z_phys_cc, z_phys_nd,
                            mask_u.get(), mask_v.get(), mask_c.get(),
                            use_moist, use_theta_m_bdy, rebalance_wrf_state,
                            check_invariant ? "yhi" : nullptr, &xvel, &yvel, &cons, count_outside);

        if (count_outside) {
            ParallelDescriptor::ReduceRealSum(n_outside, 2);
            Print() << "wrfbdy: " << n_outside[1] << " of " << n_outside[0] << " boundary cells (mass"
                    << " points, summed over the sides) lie outside the WRF column and take the end"
                    << " policy of the initial state: theta and rho extrapolated linearly, qv, u"
                    << " and v held at the nearest level" << std::endl;
            if (n_outside[1] > zero && !rebalance_wrf_state) {
                Print() << "  (erf.rebalance_wrf_input = false, so their extrapolated density is"
                        << " used as it is, as in the initial state)" << std::endl;
            }
        }

        if (is_anelastic) {
            if (do_tendency) {
                enforceInOutSolvability_bdy(rho0,
                                            bdy_data_xlo[itime-1][WRFBdyVars::U], bdy_data_xhi[itime-1][WRFBdyVars::U],
                                            bdy_data_ylo[itime-1][WRFBdyVars::V], bdy_data_yhi[itime-1][WRFBdyVars::V],
                                            area_vec, geom, domain_bcs_type_h);
            }

            enforceInOutSolvability_bdy(rho0,
                                        bdy_data_xlo[itime][WRFBdyVars::U], bdy_data_xhi[itime][WRFBdyVars::U],
                                        bdy_data_ylo[itime][WRFBdyVars::V], bdy_data_yhi[itime][WRFBdyVars::V],
                                        area_vec, geom, domain_bcs_type_h);
        } // anelastic or pseudo-incompressible
    } // do_conversion
}
#endif // ERF_USE_NETCDF
