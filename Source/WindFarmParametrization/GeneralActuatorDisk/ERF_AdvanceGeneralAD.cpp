#include <ERF_GeneralAD.H>
#include <ERF_IndexDefines.H>
#include <ERF_LengthScaleCellSize.H>
#include <ERF_Interpolation_1D.H>
#include <algorithm>
#include <cmath>
#include <ERF_NumericalConstants.H>

using namespace amrex;

void
GeneralAD::advance (const Geometry& geom,
                    const double& dt_advance,
                    MultiFab& cons_in,
                    MultiFab& mf_vars_generalAD,
                    MultiFab& U_old,
                    MultiFab& V_old,
                    MultiFab& W_old,
                    const MultiFab& mf_Nturb,
                    const MultiFab& mf_SMark,
                    const MultiFab* z_phys_nd,
                    const MultiFab* z_phys_cc,
                    const double& time)
{
    AMREX_ALWAYS_ASSERT(W_old.nComp() > 0);
    AMREX_ALWAYS_ASSERT(mf_Nturb.nComp() > 0);
    AMREX_ALWAYS_ASSERT(mf_vars_generalAD.nComp() > 0);
    AMREX_ALWAYS_ASSERT(time > -one);
    amrex::ignore_unused(z_phys_nd);
    compute_freestream_velocity(cons_in, U_old, V_old, mf_SMark);
    source_terms_cellcentered(geom, cons_in, mf_SMark, mf_vars_generalAD, z_phys_cc);
    update(dt_advance, cons_in, U_old, V_old, W_old, mf_vars_generalAD);
    // With mesh refinement, advance is called for every level and substep. The power
    // output is written only from level 0, i.e. once per coarse time step
    if (m_write_power_output) {
        compute_power_output(time);
    }
}

void
GeneralAD::compute_power_output (const double& time)
{
     get_turb_loc(xloc, yloc);
     get_turb_spec(rotor_rad, hub_height, thrust_coeff_standing,
                  wind_speed, thrust_coeff, power);

     const int n_spec_table = static_cast<int>(wind_speed.size());
  // Compute power based on the look-up table

    if (ParallelDescriptor::IOProcessor()){
        static std::ofstream file("power_output_GeneralAD.txt", std::ios::app);
        // Check if the file opened successfully
        if (!file.is_open()) {
            std::cerr << "Error opening file!" << std::endl;
            Abort("Could not open file to write power output in ERF_AdvanceSimpleAD.cpp");
        }
        // Outside the range of the table, the extrapolated power is limited to
        // [0, max power in the table], so that a turbine below cut-in does not
        // produce negative power
        const Real max_power = (n_spec_table > 0) ? *std::max_element(power.begin(), power.end()) : zero;
        Real total_power = zero;
        for(int it=0; it<static_cast<int>(xloc.size()); it++){
            // A turbine whose sampling disk has no cells (for eg. the disk is outside
            // the domain) has no freestream velocity, and does not contribute
            if (n_spec_table == 0 || disk_cell_count[it] <= zero) {
                continue;
            }
            Real avg_vel = freestream_velocity[it]/disk_cell_count[it];
            Real turb_power = interpolate_1d(wind_speed.data(), power.data(), avg_vel, n_spec_table);
            if (avg_vel < wind_speed[0] || avg_vel > wind_speed[n_spec_table-1]) {
                turb_power = std::max(zero, std::min(turb_power, max_power));
            }
            total_power = total_power + turb_power;
        }
        file << time << " " << total_power << "\n";
        file.flush();
    }
}


void
GeneralAD::update (const double& dt_advance,
                   MultiFab& cons_in,
                   MultiFab& U_old,
                   MultiFab& V_old,
                   MultiFab& W_old,
                   const MultiFab& mf_vars_generalAD)
{

    for ( MFIter mfi(cons_in,TilingIfNotGPU()); mfi.isValid(); ++mfi) {

        Box tbx = mfi.nodaltilebox(0);
        Box tby = mfi.nodaltilebox(1);
        Box tbz = mfi.nodaltilebox(2);

        auto generalAD_array = mf_vars_generalAD.array(mfi);
        auto u_vel       = U_old.array(mfi);
        auto v_vel       = V_old.array(mfi);
        auto w_vel       = W_old.array(mfi);

        ParallelFor(tbx, tby, tbz,
        [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            u_vel(i,j,k) = u_vel(i,j,k) + (generalAD_array(i-1,j,k,0) + generalAD_array(i,j,k,0))/two*dt_advance;
        },
        [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            v_vel(i,j,k) = v_vel(i,j,k) + (generalAD_array(i,j-1,k,1) + generalAD_array(i,j,k,1))/two*dt_advance;
        },
        [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            w_vel(i,j,k) = w_vel(i,j,k) + (generalAD_array(i,j,k-1,2) + generalAD_array(i,j,k,2))/two*dt_advance;
        });

    }
}

void GeneralAD::compute_freestream_velocity (const MultiFab& cons_in,
                                             const MultiFab& U_old,
                                             const MultiFab& V_old,
                                             const MultiFab& mf_SMark)
{
     get_turb_loc(xloc, yloc);
     freestream_velocity.clear();
     freestream_phi.clear();
     disk_cell_count.clear();
     freestream_velocity.resize(xloc.size(),zero);
     freestream_phi.resize(xloc.size(),zero);
     disk_cell_count.resize(xloc.size(),zero);

     Gpu::DeviceVector<Real> d_freestream_velocity(xloc.size());
     Gpu::DeviceVector<Real> d_freestream_phi(yloc.size());
     Gpu::DeviceVector<Real> d_disk_cell_count(yloc.size());
     Gpu::copy(Gpu::hostToDevice, freestream_velocity.begin(), freestream_velocity.end(), d_freestream_velocity.begin());
     Gpu::copy(Gpu::hostToDevice, freestream_phi.begin(), freestream_phi.end(), d_freestream_phi.begin());
     Gpu::copy(Gpu::hostToDevice, disk_cell_count.begin(), disk_cell_count.end(), d_disk_cell_count.begin());

     Real* d_freestream_velocity_ptr = d_freestream_velocity.data();
     Real* d_freestream_phi_ptr = d_freestream_phi.data();
     Real* d_disk_cell_count_ptr     = d_disk_cell_count.data();


     for ( MFIter mfi(cons_in,TilingIfNotGPU()); mfi.isValid(); ++mfi) {

        auto SMark_array    = mf_SMark.array(mfi);
        auto u_vel          = U_old.array(mfi);
        auto v_vel          = V_old.array(mfi);
        // NOTE: this reduction is driven by the cell-centered SMark, so it must
        //       run over the cell-centered tilebox. Using nodaltilebox(0) here
        //       would include the plane at bigEnd(0)+1, which is a ghost cell of
        //       this box and a valid cell of its x-neighbor, and so would count
        //       that plane twice in the sums below.
        Box tbx = mfi.tilebox();

        ParallelFor(tbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {

            if(SMark_array(i,j,k,0) != -one) {
                int turb_index = static_cast<int>(SMark_array(i,j,k,0));
                Real phi = std::atan2(v_vel(i,j,k),u_vel(i,j,k)); // Wind direction w.r.t the x-direction
                Gpu::Atomic::Add(&d_freestream_velocity_ptr[turb_index],std::pow(u_vel(i,j,k)*u_vel(i,j,k) + v_vel(i,j,k)*v_vel(i,j,k),myhalf));
                Gpu::Atomic::Add(&d_disk_cell_count_ptr[turb_index],one);
                Gpu::Atomic::Add(&d_freestream_phi_ptr[turb_index],phi);
            }
        });
    }

    // Copy back to host
    Gpu::copy(Gpu::deviceToHost, d_freestream_velocity.begin(), d_freestream_velocity.end(), freestream_velocity.begin());
    Gpu::copy(Gpu::deviceToHost, d_freestream_phi.begin(), d_freestream_phi.end(), freestream_phi.begin());
    Gpu::copy(Gpu::deviceToHost, d_disk_cell_count.begin(), d_disk_cell_count.end(), disk_cell_count.begin());

    // Reduce the data on every processor
    amrex::ParallelAllReduce::Sum(freestream_velocity.data(),
                                  static_cast<int>(freestream_velocity.size()),
                                  amrex::ParallelContext::CommunicatorAll());

    amrex::ParallelAllReduce::Sum(freestream_phi.data(),
                                  static_cast<int>(freestream_phi.size()),
                                  amrex::ParallelContext::CommunicatorAll());


   amrex::ParallelAllReduce::Sum(disk_cell_count.data(),
                                 static_cast<int>(disk_cell_count.size()),
                                 amrex::ParallelContext::CommunicatorAll());

    get_turb_loc(xloc, yloc);


    /*if (ParallelDescriptor::IOProcessor()){
        for(int it=0; it<xloc.size(); it++){
            std::cout << "turbine index, freestream velocity is " << it << " " << freestream_velocity[it] << " " <<
                                                             disk_cell_count[it]  <<  " " <<
                                                            freestream_velocity[it]/(disk_cell_count[it] + 1e-10) << " " <<
                                                          freestream_phi[it]/(disk_cell_count[it] + 1e-10) << "\n";
        }
    }*/
}

AMREX_FORCE_INLINE
AMREX_GPU_DEVICE
int find_rad_loc_index (const Real rad,
                        const Real* bld_rad_loc,
                        const int n_bld_sections)
{
      // Find the index of the radial location
    int index=-1;
    Real rhub = two;
    Real rad_from_hub = rad - rhub;
    if(rad_from_hub < zero) {
        index = 0;
    }
    else {
        for(int i=0;i<n_bld_sections;i++){
            if(bld_rad_loc[i] > rad) {
                index = i;
                break;
            }
        }
    }
    if(index == -1 and rad > bld_rad_loc[n_bld_sections-1]) {
        index = n_bld_sections-1;
    }
    if(index == -1) {
        //printf("The radial section is at %0.15g m\n",rad);
        Abort("Could not find index of the radial section.");
    }

    return index;
}

AMREX_FORCE_INLINE
AMREX_GPU_DEVICE
std::array<Real,2>
compute_source_terms_Fn_Ft (const Real rad,
                            const Real avg_vel,
                            const Real* bld_rad_loc,
                            const Real* bld_twist,
                            const Real* bld_chord,
                            int n_bld_sections,
                            const Real* bld_airfoil_aoa,
                            const Real* bld_airfoil_Cl,
                            const Real* bld_airfoil_Cd,
                            const int n_pts_airfoil,
                            const Real* velocity,
                            const Real* rotor_RPM,
                            const Real* blade_pitch,
                            const int n_spec_extra)
{

    Real rpm = interpolate_1d(velocity, rotor_RPM, avg_vel, n_spec_extra);
    Real pitch = interpolate_1d(velocity, blade_pitch, avg_vel, n_spec_extra);

    Real Omega = rpm/Real(60.0)*two*PI;
    Real rho = Real(1.226);

    Real B = three;
    Real rhub = two;
    Real rtip = Real(63.5);

    Real twist = interpolate_1d(bld_rad_loc, bld_twist, rad, n_bld_sections);
    Real c = interpolate_1d(bld_rad_loc, bld_chord, rad, n_bld_sections);

    // Iteration procedure

    Real s = myhalf*c*B/(PI*rad);

    Real at, an, V1, Vt, Vr, psi, L, D, Cn, Ct;
    Real ftip, fhub, F, Cl, Cd, at_new, an_new;

    at = Real(0.1);
    an = Real(0.1);

    bool is_converged = false;

    for(int i=0;i<100;i++) {
        V1 = avg_vel*(1-an);
        Vt = Omega*(one+at)*rad;
        Vr = std::pow(V1*V1+Vt*Vt,myhalf);

        psi = std::atan2(V1,Vt);

        Real aoa = psi*Real(180.0)/PI - twist + pitch;

        Cl = interpolate_1d(bld_airfoil_aoa, bld_airfoil_Cl, aoa, n_pts_airfoil);
        Cd = interpolate_1d(bld_airfoil_aoa, bld_airfoil_Cd, aoa, n_pts_airfoil);

        //Cl = Real(1.37);
        //Cd = Real(0.014);

        //printf("rad, aoa, Cl, Cd    = %0.15g %0.15g %0.15g %0.15g\n", rad, aoa, Cl, Cd);

        Cn = Cl*std::cos(psi) + Cd*std::sin(psi);
        Ct = Cl*std::sin(psi) - Cd*std::cos(psi);

        ftip = B*(rtip-rad)/(two*rad*std::sin(psi)+Real(1e-10));
        fhub = B*(rad-rhub)/(two*rad*std::sin(psi)+Real(1e-10));

        AMREX_ALWAYS_ASSERT(std::fabs(std::exp(-fhub))<=one);
        AMREX_ALWAYS_ASSERT(std::fabs(std::exp(-ftip))<=one);

        F = two/PI*(std::acos(std::exp(-ftip)) + std::acos(std::exp(-fhub)) );

        at_new = one/ ( Real(4.0)*F*std::sin(psi)*std::cos(psi)/(s*Ct+Real(1e-10)) - one );
        an_new = one/ ( one + Real(4.0)*F*amrex::Math::powi<2>(std::sin(psi))/(s*Cn + Real(1e-10)) );
        at_new = std::max(Real(0.), at_new);

        if(std::fabs(at_new-at) < Real(1e-5) and std::fabs(an_new-an) < Real(1e-5)) {
            //printf("Converged at, an = %d %0.15g %0.15g %0.15g\n",i, at, an, psi);
            at = at_new;
            an = an_new;
            is_converged = true;
            break;
        }
        at = at_new;
        an = an_new;
        //printf("Iteration, at, an = %0.15g %0.15g %0.15g\n",at, an, psi);
    }

    if(!is_converged) {
        Abort("The iteration procedure for the generalized actuator disk did not converge. Exiting...");
    }

    // Iterations converged. Now compute Ft, Fn

    L = myhalf*rho*Vr*Vr*c*Cl;
    D = myhalf*rho*Vr*Vr*c*Cd;

    Real Fn = L*std::cos(psi) + D*std::sin(psi);
    Real Ft = L*std::sin(psi) - D*std::cos(psi);

     //printf("Fn and Ft %0.15g %0.15g %0.15g %0.15g\n", L, D, std::cos(psi), std::sin(psi));

    std::array<Real, 2> Fn_and_Ft;
    Fn_and_Ft[0] = Fn;
    Fn_and_Ft[1] = Ft;

    return Fn_and_Ft;

    //exit(0);
}


void
GeneralAD::source_terms_cellcentered (const Geometry& geom,
                                      const MultiFab& cons_in,
                                      const MultiFab& mf_SMark,
                                      MultiFab& mf_vars_generalAD,
                                      const MultiFab* z_phys_cc)
{

    get_turb_loc(xloc, yloc);

    get_turb_spec(rotor_rad, hub_height, thrust_coeff_standing,
                  wind_speed, thrust_coeff, power);

    get_blade_spec(bld_rad_loc,bld_twist,bld_chord);

    get_blade_airfoil_spec(bld_airfoil_aoa, bld_airfoil_Cl, bld_airfoil_Cd);

    get_turb_spec_extra(velocity, C_P, C_T, rotor_RPM, blade_pitch);

    Real d_hub_height = hub_height;
    Real d_rotor_rad = rotor_rad;

    Gpu::DeviceVector<Real> d_xloc(xloc.size());
    Gpu::DeviceVector<Real> d_yloc(yloc.size());
    Gpu::copy(Gpu::hostToDevice, xloc.begin(), xloc.end(), d_xloc.begin());
    Gpu::copy(Gpu::hostToDevice, yloc.begin(), yloc.end(), d_yloc.begin());

    // Ground elevation under each turbine, which SMark's disk is centered hub_height above
    // (#5181); zero when it was never set
    Vector<Real> zloc_h(xloc.size(), zero);
    if (m_zloc.size() == xloc.size()) { zloc_h = m_zloc; }
    Gpu::DeviceVector<Real> d_zloc(zloc_h.size());
    Gpu::copy(Gpu::hostToDevice, zloc_h.begin(), zloc_h.end(), d_zloc.begin());

      auto dx = geom.CellSizeArray();
      // The kernel thickness takes dy in place of a dx over one cell
      const Real dx_kernel = LengthScaleCellSize(geom)[0];

  // Domain valid box
      const amrex::Box& domain = geom.Domain();
      auto ProbLoArr = geom.ProbLoArray();
      int domlo_x = domain.smallEnd(0);
      int domhi_x = domain.bigEnd(0) + 1;
      int domlo_y = domain.smallEnd(1);
      int domhi_y = domain.bigEnd(1) + 1;
      int domlo_z = domain.smallEnd(2);
      int domhi_z = domain.bigEnd(2) + 1;

      // The order of variables are - Vabs dVabsdt, dudt, dvdt, dTKEdt
      mf_vars_generalAD.setVal(0.0);

     long unsigned int nturbs = static_cast<long unsigned int>(xloc.size());

    // This is the angle phi in Fig. 10 in Mirocha et. al. 2014
    // set_turb_disk angle in ERF_InitWindFarm.cpp sets this phi as
    // the turb_disk_angle
    get_turb_disk_angle(turb_disk_angle);
    Real d_turb_disk_angle = turb_disk_angle;

    Gpu::DeviceVector<Real> d_freestream_velocity(nturbs);
    Gpu::DeviceVector<Real> d_disk_cell_count(nturbs);
    Gpu::copy(Gpu::hostToDevice, freestream_velocity.begin(), freestream_velocity.end(), d_freestream_velocity.begin());
    Gpu::copy(Gpu::hostToDevice, disk_cell_count.begin(), disk_cell_count.end(), d_disk_cell_count.begin());

    Real* d_xloc_ptr = d_xloc.data();
    Real* d_yloc_ptr = d_yloc.data();
    Real* d_zloc_ptr = d_zloc.data();
    Real* d_freestream_velocity_ptr = d_freestream_velocity.data();
    Real* d_disk_cell_count_ptr     = d_disk_cell_count.data();

    int n_bld_sections = static_cast<int>(bld_rad_loc.size());

    Gpu::DeviceVector<Real>    d_bld_rad_loc(n_bld_sections);
    Gpu::DeviceVector<Real>    d_bld_twist(n_bld_sections);
    Gpu::DeviceVector<Real>    d_bld_chord(n_bld_sections);

    Gpu::copy(Gpu::hostToDevice, bld_rad_loc.begin(), bld_rad_loc.end(), d_bld_rad_loc.begin());
    Gpu::copy(Gpu::hostToDevice, bld_twist.begin(), bld_twist.end(), d_bld_twist.begin());
    Gpu::copy(Gpu::hostToDevice, bld_chord.begin(), bld_chord.end(), d_bld_chord.begin());

    Real* bld_rad_loc_ptr = d_bld_rad_loc.data();
    Real* bld_twist_ptr = d_bld_twist.data();
    Real* bld_chord_ptr = d_bld_chord.data();

    Vector<Gpu::DeviceVector<Real>> d_bld_airfoil_aoa(n_bld_sections);
    Vector<Gpu::DeviceVector<Real>> d_bld_airfoil_Cl(n_bld_sections);
    Vector<Gpu::DeviceVector<Real>> d_bld_airfoil_Cd(n_bld_sections);

    Vector<int> h_n_pts_airfoil(n_bld_sections);
    Gpu::DeviceVector<int> d_n_pts_airfoil(n_bld_sections);

    for (int i = 0; i < n_bld_sections; ++i) {
        h_n_pts_airfoil[i] = static_cast<int>(bld_airfoil_aoa[i].size());

        d_bld_airfoil_aoa[i].resize(bld_airfoil_aoa[i].size());
        d_bld_airfoil_Cl[i].resize(bld_airfoil_Cl[i].size());
        d_bld_airfoil_Cd[i].resize(bld_airfoil_Cd[i].size());

        Gpu::copy(Gpu::hostToDevice,
                  bld_airfoil_aoa[i].begin(), bld_airfoil_aoa[i].end(),
                  d_bld_airfoil_aoa[i].begin());

        Gpu::copy(Gpu::hostToDevice,
                  bld_airfoil_Cl[i].begin(), bld_airfoil_Cl[i].end(),
                  d_bld_airfoil_Cl[i].begin());

        Gpu::copy(Gpu::hostToDevice,
                  bld_airfoil_Cd[i].begin(), bld_airfoil_Cd[i].end(),
                  d_bld_airfoil_Cd[i].begin());
    }

    Gpu::copy(Gpu::hostToDevice,
              h_n_pts_airfoil.begin(), h_n_pts_airfoil.end(),
              d_n_pts_airfoil.begin());

    int* d_n_pts_airfoil_ptr = d_n_pts_airfoil.data();

    Vector<Real*> hp_bld_airfoil_aoa, hp_bld_airfoil_Cl, hp_bld_airfoil_Cd;
    for (auto & v :d_bld_airfoil_aoa) {
        hp_bld_airfoil_aoa.push_back(v.data());
    }
    for (auto & v :d_bld_airfoil_Cl) {
        hp_bld_airfoil_Cl.push_back(v.data());
    }
    for (auto & v :d_bld_airfoil_Cd) {
        hp_bld_airfoil_Cd.push_back(v.data());
    }

    Gpu::AsyncArray<Real*> aoa(hp_bld_airfoil_aoa.data(), n_bld_sections);
    Gpu::AsyncArray<Real*> Cl(hp_bld_airfoil_Cl.data(), n_bld_sections);
    Gpu::AsyncArray<Real*> Cd(hp_bld_airfoil_Cd.data(), n_bld_sections);

    auto d_bld_airfoil_aoa_ptr = aoa.data();
    auto d_bld_airfoil_Cl_ptr  = Cl.data();
    auto d_bld_airfoil_Cd_ptr  = Cd.data();

    int n_spec_extra = static_cast<int>(velocity.size());

    Gpu::DeviceVector<Real> d_velocity(n_spec_extra);
    Gpu::DeviceVector<Real> d_rotor_RPM(n_spec_extra);
    Gpu::DeviceVector<Real> d_blade_pitch(n_spec_extra);

    Gpu::copy(Gpu::hostToDevice, velocity.begin(), velocity.end(), d_velocity.begin());
    Gpu::copy(Gpu::hostToDevice, rotor_RPM.begin(), rotor_RPM.end(), d_rotor_RPM.begin());
    Gpu::copy(Gpu::hostToDevice, blade_pitch.begin(), blade_pitch.end(), d_blade_pitch.begin());

    auto d_velocity_ptr = d_velocity.data();
    auto d_rotor_RPM_ptr = d_rotor_RPM.data();
    auto d_blade_pitch_ptr = d_blade_pitch.data();

    for ( MFIter mfi(cons_in,TilingIfNotGPU()); mfi.isValid(); ++mfi) {

        const Box& gbx      = mfi.growntilebox(1);
        auto SMark_array    = mf_SMark.array(mfi);
        auto generalAD_array = mf_vars_generalAD.array(mfi);
        // Physical cell-center heights, as fill_SMark_multifab marks the disk with (#5181)
        const Array4<const Real> z_cc = (z_phys_cc) ? z_phys_cc->const_array(mfi) : Array4<const Real>{};

        ParallelFor(gbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            int ii = amrex::min(amrex::max(i, domlo_x), domhi_x);
            int jj = amrex::min(amrex::max(j, domlo_y), domhi_y);
            int kk = amrex::min(amrex::max(k, domlo_z), domhi_z);

            Real x   = ProbLoArr[0] + (ii+myhalf)*dx[0];
            Real y   = ProbLoArr[1] + (jj+myhalf)*dx[1];
            // ?? Density needed here

            int check_int = 0;

            Real source_x = zero, source_y = zero, source_z = zero;
            std::array<Real,2> Fn_and_Ft;

            for(long unsigned int it=0;it<nturbs;it++) {
                 Real avg_vel  = d_freestream_velocity_ptr[it]/(d_disk_cell_count_ptr[it] + Real(1e-10));
                 Real phi = d_turb_disk_angle;

                // This if check makes sure it is a point on the actuator disk
                if(SMark_array(ii,jj,kk,1) == static_cast<double>(it)) {
                    check_int++;

                    // Height of the point above the hub: the hub is d_hub_height above the
                    // ground under the turbine.  Without physical heights, uniform dz above
                    // the domain bottom.
                    Real dzh = (z_cc) ? z_cc(ii,jj,kk) - (d_hub_height + d_zloc_ptr[it])
                                      : (kk - domlo_z + myhalf)*dx[2] - d_hub_height;

                    // Find radial distance of the point and the zeta angle
                    Real rad = std::pow( (x-d_xloc_ptr[it])*(x-d_xloc_ptr[it]) +
                                         (y-d_yloc_ptr[it])*(y-d_yloc_ptr[it]) +
                                         dzh*dzh, myhalf );

                    int index = find_rad_loc_index(rad, bld_rad_loc_ptr, n_bld_sections);

                    // This if check makes sure it is a point with radial distance
                    // between the hub radius and the rotor radius.
                    // ?? hub radius needed here
                    if(rad >= two and rad <= d_rotor_rad) {
                        //AMREX_ASSERT( dzh <= rad );
                        // Consider the vector that joines the point and the turbine center.
                        // Dot it on to the vector that joins the turbine center and along
                        // the plane of the disk. See fig. 10 in Mirocha et. al. Real(2014.)

                        Real vec_proj = (x-d_xloc_ptr[it])*(std::sin(phi)) +
                                        (y-d_yloc_ptr[it])*(-std::cos(phi));


                        Real zeta = std::atan2(dzh, vec_proj);
                        //printf("zeta val is %0.15g\n", zeta*Real(180.0)/PI);
                        Fn_and_Ft = compute_source_terms_Fn_Ft(rad, avg_vel,
                                                               bld_rad_loc_ptr,
                                                               bld_twist_ptr,
                                                               bld_chord_ptr,
                                                               n_bld_sections,
                                                               d_bld_airfoil_aoa_ptr[index],
                                                               d_bld_airfoil_Cl_ptr[index],
                                                               d_bld_airfoil_Cd_ptr[index],
                                                               d_n_pts_airfoil_ptr[index],
                                                               d_velocity_ptr,
                                                               d_rotor_RPM_ptr,
                                                               d_blade_pitch_ptr,
                                                               n_spec_extra);

                        Real Fn = three*Fn_and_Ft[0];
                        Real Ft = three*Fn_and_Ft[1];
                        // Compute the source terms - pass in radial distance, free stream velocity

                        Real Fx = Fn*std::cos(phi) + Ft*std::sin(zeta)*std::sin(phi);
                        Real Fy = Fn*std::sin(phi) - Ft*std::sin(zeta)*std::cos(phi);
                        Real Fz = -Ft*std::cos(zeta);

                        //Real dn = (

                        source_x = -Fx/(two*PI*rad*dx_kernel)*one/std::pow(two*PI,myhalf);
                        source_y = -Fy/(two*PI*rad*dx_kernel)*one/std::pow(two*PI,myhalf);
                        source_z = -Fz/(two*PI*rad*dx_kernel)*one/std::pow(two*PI,myhalf);


                        //printf("Val source_x, is %0.15g, %0.15g, %0.15g %0.15g %0.15g %0.15g\n", rad, Fn, Ft, source_x, source_y, source_z);
                    }
                }
            }

            if(check_int > 1){
                amrex::Error("Actuator disks are overlapping. Visualize actuator_disks.vtk "
                             "and check the windturbine locations input file. Exiting..");
            }

            generalAD_array(i,j,k,0) = source_x;
            generalAD_array(i,j,k,1) = source_y;
            generalAD_array(i,j,k,2) = source_z;
         });
    }
}
