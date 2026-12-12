    // Prescribed heating for testing how a theta source excites acoustic waves
    // (Nicholls & Pielke 1994 style), a Gaussian in x-z:
    //    Q(x,z,t) = heat_amp * f(t) * exp(-((x-heat_xc)^2 + (z-heat_zc)^2) / heat_radius^2)   [K/s]
    // f(t) ramps 0 -> 1 as sin^2 over heat_ramp_time from heat_t_on, and back to 0 over
    // heat_ramp_time from heat_t_off (heat_ramp_time = 0 switches it on and off as a step).
    // Q is a theta tendency, so this needs erf.custom_forcing_uses_primitive_vars = true and
    // erf.spatial_rhotheta_forcing = true. With erf.custom_rhotheta_forcing_after_step = true
    // the same Q is applied once per step at fixed rho, as microphysics heats.
    ParmParse pp_prob("prob");
    Real heat_amp       = zero;          pp_prob.query("heat_amp"      , heat_amp);
    Real heat_xc        = myhalf * (geom.ProbLo(0) + geom.ProbHi(0));
                                         pp_prob.query("heat_xc"       , heat_xc);
    Real heat_zc        = Real(2000.);   pp_prob.query("heat_zc"       , heat_zc);
    Real heat_radius    = Real(500.);    pp_prob.query("heat_radius"   , heat_radius);
    Real heat_t_on      = zero;          pp_prob.query("heat_t_on"     , heat_t_on);
    Real heat_t_off     = Real(1.e30);   pp_prob.query("heat_t_off"    , heat_t_off);
    Real heat_ramp_time = zero;          pp_prob.query("heat_ramp_time", heat_ramp_time);
    Real heat_period    = zero;          pp_prob.query("heat_period"   , heat_period);

    bool spatial = false; pp_erf.query("spatial_rhotheta_forcing", spatial);
    bool prim    = false; pp_erf.query("custom_forcing_uses_primitive_vars", prim);
    if (!spatial || !prim) {
        Abort("The acoustic energy heating needs erf.spatial_rhotheta_forcing = true and "
              "erf.custom_forcing_uses_primitive_vars = true");
    }

    auto ramp = [heat_ramp_time] (Real s) {
        if (s <= zero) { return zero; }
        if (s >= heat_ramp_time) { return one; }
        const Real sn = std::sin(myhalf * Real(M_PI) * s / heat_ramp_time);
        return sn * sn;
    };
    const Real t = static_cast<Real>(time);
    Real amp = heat_amp * (ramp(t - heat_t_on) - ramp(t - heat_t_off));
    if (heat_period > zero) {
        amp *= std::sin(two * Real(M_PI) * (t - heat_t_on) / heat_period);
    }

    const auto geomdata = geom.data();

    for (MFIter mfi(*src, TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const auto &box = mfi.tilebox();
        const Array4<Real>& src_arr = src->array(mfi);
        const Array4<const Real> z_cc = (z_phys_cc) ? z_phys_cc->const_array(mfi) : Array4<const Real>{};

        ParallelFor(box, [=] AMREX_GPU_DEVICE (int i, int j, int k) {
            const auto prob_lo = geomdata.ProbLo();
            const auto dx      = geomdata.CellSize();

            const Real x = prob_lo[0] + (i + myhalf) * dx[0];
            const Real z = (z_cc) ? z_cc(i,j,k) : prob_lo[2] + (k + myhalf) * dx[2];

            const Real r2 = ( (x-heat_xc)*(x-heat_xc) + (z-heat_zc)*(z-heat_zc) ) / (heat_radius*heat_radius);
            src_arr(i, j, k) = amp * std::exp(-r2);
        });
    }
