#ifndef ERF_TWO_STREAM_WITH_LAND_H_
#define ERF_TWO_STREAM_WITH_LAND_H_

#include <ERF_TwoStreamRadiation.H>
#include <ERF_ForceRestoreLand.H>

/**
 * The two-stream model with the force-restore ground attached, as ERF holds them
 * (ERF::two_stream_rad and ERF::force_restore_land, attached in the constructor and
 * defined together in ERF::init_stuff). The tests drive the two through one object: the
 * sweep's methods are TwoStreamRadiation's and the balance's are ForceRestoreLand's, so
 * every call goes to the class that does the work. Not copyable, since the model keeps a
 * pointer to the ground.
 */
class TwoStreamWithLand : public TwoStreamRadiation, public ForceRestoreLand
{
public:
    TwoStreamWithLand () { attach_land(static_cast<ForceRestoreLand*>(this)); }
    TwoStreamWithLand (const TwoStreamWithLand&) = delete;
    TwoStreamWithLand& operator= (const TwoStreamWithLand&) = delete;

    using TwoStreamRadiation::active;

    void resize (int nlevs_max)
    {
        TwoStreamRadiation::resize(nlevs_max);
        ForceRestoreLand::resize(nlevs_max);
    }

    void define_level (int lev, const RadChoice& rad_choice, amrex::Real rdOcp,
                       const amrex::BoxArray& ba2d, const amrex::DistributionMapping& dm,
                       const amrex::BoxArray& ba, const amrex::Box& domain,
                       bool supply_land_forcing = false)
    {
        TwoStreamRadiation::define_level(lev, rad_choice, rdOcp, ba2d, dm, ba, domain,
                                         supply_land_forcing);
        ForceRestoreLand::define_level(lev, rad_choice, ba2d, dm);
    }
};

#endif // ERF_TWO_STREAM_WITH_LAND_H_
