#include <ERF_SimpleAD.H>
#include <ERF_IndexDefines.H>
#include <ERF_LengthScaleCellSize.H>
#include <ERF_Interpolation_1D.H>
#include <algorithm>

using namespace amrex;

void
SimpleAD::advance (const Geometry& geom,
                   const double& dt_advance,
                   MultiFab& cons_in,
                   MultiFab& mf_vars_simpleAD,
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
    // The simple actuator disk source does not depend on height
    amrex::ignore_unused(z_phys_nd, z_phys_cc);
    compute_freestream_velocity(cons_in, U_old, V_old, mf_SMark);
    source_terms_cellcentered(geom, cons_in, mf_SMark, mf_vars_simpleAD);
    update(dt_advance, cons_in, U_old, V_old, mf_vars_simpleAD);
    // With mesh refinement, advance is called for every level and substep. The power
    // output is written only from level 0, i.e. once per coarse time step
    if (m_write_power_output) {
        compute_power_output(time);
    }
}

void
SimpleAD::compute_power_output (const double& time)
{
     get_turb_loc(xloc, yloc);
     get_turb_spec(rotor_rad, hub_height, thrust_coeff_standing,
                  wind_speed, thrust_coeff, power);

     const int n_spec_table = static_cast<int>(wind_speed.size());
  // Compute power based on the look-up table

    if (ParallelDescriptor::IOProcessor()){
        static std::ofstream file("power_output_SimpleAD.txt", std::ios::app);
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
            //printf("avg vel and power is %d %0.15g, %0.15g\n", it, avg_vel, turb_power);
        }
        file << time << " " << total_power << "\n";
        file.flush();
    }
}

void
SimpleAD::update (const double& dt_advance,
                  MultiFab& cons_in,
                  MultiFab& U_old, MultiFab& V_old,
                  const MultiFab& mf_vars_simpleAD)
{

    for ( MFIter mfi(cons_in,TilingIfNotGPU()); mfi.isValid(); ++mfi) {

        Box tbx = mfi.nodaltilebox(0);
        Box tby = mfi.nodaltilebox(1);

        auto simpleAD_array = mf_vars_simpleAD.array(mfi);
        auto u_vel       = U_old.array(mfi);
        auto v_vel       = V_old.array(mfi);

        ParallelFor(tbx, tby,
        [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            u_vel(i,j,k) = u_vel(i,j,k) + (simpleAD_array(i-1,j,k,0) + simpleAD_array(i,j,k,0))/two*dt_advance;
        },
        [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept
        {
            v_vel(i,j,k) = v_vel(i,j,k) + (simpleAD_array(i,j-1,k,1) + simpleAD_array(i,j,k,1))/two*dt_advance;
        });
    }
}

void SimpleAD::compute_freestream_velocity (const MultiFab& cons_in,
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

void
SimpleAD::source_terms_cellcentered (const Geometry& geom,
                                     const MultiFab& cons_in,
                                     const MultiFab& mf_SMark,
                                     MultiFab& mf_vars_simpleAD)
{

    get_turb_loc(xloc, yloc);
    get_turb_spec(rotor_rad, hub_height, thrust_coeff_standing,
                  wind_speed, thrust_coeff, power);

    Gpu::DeviceVector<Real> d_xloc(xloc.size());
    Gpu::DeviceVector<Real> d_yloc(yloc.size());
    Gpu::copy(Gpu::hostToDevice, xloc.begin(), xloc.end(), d_xloc.begin());
    Gpu::copy(Gpu::hostToDevice, yloc.begin(), yloc.end(), d_yloc.begin());

      // dx in place of a dy over one cell, and the reverse (only dz is used as a spacing)
      auto dx = LengthScaleCellSize(geom);

  // Domain valid box
      const amrex::Box& domain = geom.Domain();
      int domlo_x = domain.smallEnd(0);
      int domhi_x = domain.bigEnd(0) + 1;
      int domlo_y = domain.smallEnd(1);
      int domhi_y = domain.bigEnd(1) + 1;
      int domlo_z = domain.smallEnd(2);
      int domhi_z = domain.bigEnd(2) + 1;

      // The order of variables are - Vabs dVabsdt, dudt, dvdt, dTKEdt
      mf_vars_simpleAD.setVal(0.0);

      long unsigned int nturbs = static_cast<long unsigned int>(xloc.size());

     Gpu::DeviceVector<Real> d_freestream_velocity(nturbs);
     Gpu::DeviceVector<Real> d_freestream_phi(nturbs);
     Gpu::DeviceVector<Real> d_disk_cell_count(nturbs);
     Gpu::copy(Gpu::hostToDevice, freestream_velocity.begin(), freestream_velocity.end(), d_freestream_velocity.begin());
     Gpu::copy(Gpu::hostToDevice, freestream_phi.begin(), freestream_phi.end(), d_freestream_phi.begin());
     Gpu::copy(Gpu::hostToDevice, disk_cell_count.begin(), disk_cell_count.end(), d_disk_cell_count.begin());

     Real* d_freestream_velocity_ptr = d_freestream_velocity.data();
     Real* d_freestream_phi_ptr = d_freestream_phi.data();
     Real* d_disk_cell_count_ptr     = d_disk_cell_count.data();

    get_turb_disk_angle(turb_disk_angle);
    Real nx = -std::cos(turb_disk_angle);
    Real ny = -std::sin(turb_disk_angle);

    // How much rotor area to attribute to each cell that the disk passes through.
    // WindFarm::fill_SMark_multifab marks the staircase of cells that the disk plane
    // cuts -- one cell per crossing -- so the average area of disk inside a marked cell
    // is dz times the mean chord of a line with normal (nx,ny) across a dx by dy cell,
    //
    //     A_cell = dx*dy*dz / (|nx|*dx + |ny|*dy)
    //
    // This is dy*dz for a disk facing x and dx*dz for a disk facing y, and summing it
    // over the marked cells recovers the rotor area at any angle in between. It replaces
    // a signed dy*dz*cos(turb_disk_angle), which vanished for a disk facing y (i.e. for
    // erf.turb_disk_angle_from_x of 0 or 180) and changed sign past 180 degrees, turning
    // the momentum sink into a source (issue #3673)
    Real area_over_vol = one/(std::abs(nx)*dx[0] + std::abs(ny)*dx[1]);

    Gpu::DeviceVector<Real> d_wind_speed(wind_speed.size());
    Gpu::DeviceVector<Real> d_thrust_coeff(thrust_coeff.size());

    // Copy data from host vectors to device vectors
    Gpu::copy(Gpu::hostToDevice, wind_speed.begin(), wind_speed.end(), d_wind_speed.begin());
    Gpu::copy(Gpu::hostToDevice, thrust_coeff.begin(), thrust_coeff.end(), d_thrust_coeff.begin());

    const Real* wind_speed_d     = d_wind_speed.dataPtr();
    const Real* thrust_coeff_d   = d_thrust_coeff.dataPtr();
    const int n_spec_table = static_cast<int>(d_wind_speed.size());

    for ( MFIter mfi(cons_in,TilingIfNotGPU()); mfi.isValid(); ++mfi) {

        const Box& gbx      = mfi.growntilebox(1);
        auto SMark_array    = mf_SMark.array(mfi);
        auto simpleAD_array = mf_vars_simpleAD.array(mfi);

        ParallelFor(gbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            int ii = amrex::min(amrex::max(i, domlo_x), domhi_x);
            int jj = amrex::min(amrex::max(j, domlo_y), domhi_y);
            int kk = amrex::min(amrex::max(k, domlo_z), domhi_z);


            Real source_x = zero;
            Real source_y = zero;

            int it = static_cast<int>(SMark_array(ii,jj,kk,1));

              if(it != -1) {
                Real avg_vel  = d_freestream_velocity_ptr[it]/(d_disk_cell_count_ptr[it] + Real(1e-10));
                Real phi      = d_freestream_phi_ptr[it]/(d_disk_cell_count_ptr[it] + Real(1e-10));

                Real C_T = interpolate_1d(wind_speed_d, thrust_coeff_d, avg_vel, n_spec_table);
                Real a;
                if(C_T <= 1) {
                    a = myhalf - myhalf*std::pow(one-C_T,myhalf);
                }
                Real Uinfty_dot_nhat = avg_vel*(std::cos(phi)*nx + std::sin(phi)*ny);
                    if(C_T <= 1) {
                        source_x = -two*std::pow(Uinfty_dot_nhat, two)*a*(one-a)*area_over_vol*std::cos(phi);
                        source_y = -two*std::pow(Uinfty_dot_nhat, two)*a*(one-a)*area_over_vol*std::sin(phi);
                    }
                    else {
                        source_x = -myhalf*C_T*std::pow(Uinfty_dot_nhat, two)*area_over_vol*std::cos(phi);
                        source_y = -myhalf*C_T*std::pow(Uinfty_dot_nhat, two)*area_over_vol*std::sin(phi);
                    }
             }

            simpleAD_array(i,j,k,0) = source_x;
            simpleAD_array(i,j,k,1) = source_y;
         });
    }
}
