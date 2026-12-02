#ifndef ERF_TWO_STREAM_WITH_LAND_H_
#define ERF_TWO_STREAM_WITH_LAND_H_

#include <ERF_TwoStreamRadiation.H>
#include <ERF_ForceRestoreLand.H>

/**
 * The two-stream model and the force-restore ground, held and attached as ERF holds them
 * (ERF::two_stream_rad and ERF::force_restore_land, attached in the constructor and
 * defined together in ERF::init_stuff). The tests call the sweep through rad and the
 * balance through land. Not copyable, since the model keeps a pointer to the ground.
 */
struct TwoStreamWithLand
{
    TwoStreamRadiation rad;
    ForceRestoreLand land;

    TwoStreamWithLand () { rad.attach_land(&land); }
    TwoStreamWithLand (const TwoStreamWithLand&) = delete;
    TwoStreamWithLand& operator= (const TwoStreamWithLand&) = delete;

    /** @p rad_choice must outlive this object (ForceRestoreLand::resize keeps it). */
    void resize (int nlevs_max, const RadChoice& rad_choice)
    {
        rad.resize(nlevs_max);
        land.resize(nlevs_max, rad_choice);
    }

    void define_level (int lev, const RadChoice& rad_choice, amrex::Real rdOcp,
                       const amrex::BoxArray& ba2d, const amrex::DistributionMapping& dm,
                       const amrex::BoxArray& ba, const amrex::Box& domain,
                       bool supply_land_forcing = false)
    {
        rad.define_level(lev, rad_choice, rdOcp, ba2d, dm, ba, domain, supply_land_forcing);
        land.define_level(lev, rad_choice, ba2d, dm);
    }
};

#endif // ERF_TWO_STREAM_WITH_LAND_H_
