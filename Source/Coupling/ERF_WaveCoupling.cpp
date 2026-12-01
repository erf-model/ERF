/**
 * \file ERF_WaveCoupling.cpp
 *
 * The ERF side of the coupling to a wave model: the wind ERF hands the wave model and
 * the wave height and wavelength it takes back for erf.most.roughness_type_sea =
 * wave_coupled. How they travel between the two models is up to the caller -- a driver
 * such as COASTER, or the MPMD exchange of ERF_ReadWaves.cpp.
 */
#include <ERF.H>
#include <ERF_NumericalConstants.H>

#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>

#include <cmath>
#include <string>

using namespace amrex;

void
ERF::EnableDriverWaveCoupling ()
{
    if (finest_level >= 0) {
        Abort("ERF::EnableDriverWaveCoupling must be called before InitData: the wave "
              "fields are allocated when level 0 is built");
    }
    m_driver_supplies_waves = true;
}

void
ERF::SetWaveFields (const MultiFab& hs, const MultiFab& lwave)
{
    copy_wave_fields(0, hs, lwave);
}

void
ERF::GetWaveFields (const MultiFab*& hs, const MultiFab*& lwave) const
{
    hs    = (!Hwave.empty()) ? Hwave[0].get() : nullptr;
    lwave = (!Lwave.empty()) ? Lwave[0].get() : nullptr;
}

void
ERF::GetWaveForcingWind (MultiFab& wind_speed, MultiFab& wind_dir) const
{
    wave_forcing_wind(0, wind_speed, wind_dir);
}

void
ERF::copy_wave_fields (int lev, const MultiFab& hs, const MultiFab& lwave)
{
    if (!Hwave[lev] || !Lwave[lev]) {
        Abort("ERF: no wave fields are allocated at level " + std::to_string(lev) +
              "; call EnableDriverWaveCoupling before InitData");
    }
    // ParallelCopy fills only the cells the source covers; any other would keep its
    //    value from the previous exchange without a word
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(hs.boxArray().contains(Hwave[lev]->boxArray()) &&
                                     lwave.boxArray().contains(Lwave[lev]->boxArray()),
        "ERF: the wave fields handed in do not cover the 2D domain of the level");

    Hwave[lev]->ParallelCopy(hs);
    Hwave[lev]->FillBoundary(geom[lev].periodicity());
    Lwave[lev]->ParallelCopy(lwave);
    Lwave[lev]->FillBoundary(geom[lev].periodicity());
}

void
ERF::wave_forcing_wind (int lev, MultiFab& wind_speed, MultiFab& wind_dir) const
{
    // The 10 m height is found from the uniform cell size, so it means nothing on a
    //    stretched or terrain-following grid
    if (solverChoice.mesh_type != MeshType::ConstantDz) {
        Abort("The wind for the wave model needs a uniform dz (no terrain, no stretching)");
    }

    // The highest cell whose center is at or below 10 m, or the lowest
    const Real dz = geom[lev].CellSize(2);
    int k_ref = 0;
    if (dz < Real(10.0)) {
        k_ref = static_cast<int>(std::floor(Real(10.0) / dz - myhalf));
    }
    if (k_ref > geom[lev].Domain().bigEnd(2)) {
        Abort("The 10 m reference height of the wave-model wind lies above the top of the "
              "domain at level " + std::to_string(lev));
    }

    wind_speed.define(ba2d[lev], dmap[lev], 1, 0);
    wind_dir.define  (ba2d[lev], dmap[lev], 1, 0);

    const MultiFab& xvel = vars_new[lev][Vars::xvel];
    const MultiFab& yvel = vars_new[lev][Vars::yvel];

    for (MFIter mfi(wind_speed, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        // The 2D boxes index the 3D ones, each 3D box the 2D one over the whole height
        const Box& b3 = xvel.box(mfi.index());
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(b3.smallEnd(2) <= k_ref && b3.bigEnd(2) >= k_ref,
            "The wind for the wave model needs each box to span the 10 m reference plane");

        const Box bx = mfi.tilebox();
        auto const& ux  = xvel.const_array(mfi);
        auto const& vy  = yvel.const_array(mfi);
        auto const& spd = wind_speed.array(mfi);
        auto const& dir = wind_dir.array(mfi);
        const int kr = k_ref;
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int n) noexcept
        {
            Real u = myhalf * (ux(i,j,kr) + ux(i+1,j,kr));
            Real v = myhalf * (vy(i,j,kr) + vy(i,j+1,kr));
            // Keep v/u finite
            if (u == Real(0.0)) { u = Real(1.e-15); }
            spd(i,j,n) = std::sqrt(u*u + v*v);
            // Westward winds (u < 0), due west included, lie in (pi/2, 3pi/2)
            dir(i,j,n) = (u < Real(0.0)) ? PI + std::atan(v/u) : std::atan(v/u);
        });
    }
}
