#include <gtest/gtest.h>

#include <AMReX_Geometry.H>
#include <AMReX_EB2.H>
#include <AMReX_EB2_IF_AllRegular.H>
#include <AMReX_EB2_IF_Box.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_Interpolater.H>

#include "ERF_DataStruct.H"

TEST(ImmersedBuildingCutoff, AllowsNominalFiftyMeterSpacingWithRoundoff)
{
    using namespace amrex;
    SolverChoice choice;
    choice.buildings_type = BuildingsType::ImmersedForcing;

    const Box domain(IntVect(0,0,0), IntVect(3,3,0));
    auto geometry_with_spacing = [&] (Real spacing) {
        const Real extent = Real(4) * spacing;
        const RealBox bounds({Real(0), Real(0), Real(0)},
                             {extent, extent, Real(1)});
        return Geometry(domain, bounds, CoordSys::cartesian, {0,0,0});
    };

    EXPECT_TRUE(choice.use_building_immersed_forcing(0,
        geometry_with_spacing(Real(50) * (one + Real(5.e-7)))));
    EXPECT_FALSE(choice.use_building_immersed_forcing(0,
        geometry_with_spacing(Real(50) * (one + Real(3.e-6)))));

    choice.building_if_lev_active = {0, 1};
    EXPECT_FALSE(choice.use_building_immersed_forcing(0,
        geometry_with_spacing(Real(5))));
    EXPECT_TRUE(choice.use_building_immersed_forcing(1,
        geometry_with_spacing(Real(5))));
    EXPECT_TRUE(choice.building_immersed_forcing_resolution(
        geometry_with_spacing(Real(5))));

    choice.buildings_type = BuildingsType::None;
    EXPECT_FALSE(choice.use_building_immersed_forcing(1,
        geometry_with_spacing(Real(50))));
}

TEST(ImmersedBuildingCutoff, MultilevelRegularTopKeepsPerLevelBuildingSpacesOutOfFillPatch)
{
    using namespace amrex;

    const Box cdom(IntVect(0), IntVect(7));
    const Box fdom(IntVect(0), IntVect(15));
    const RealBox bounds({Real(0), Real(0), Real(0)},
                         {Real(8), Real(8), Real(8)});
    const Geometry cgeom(cdom, bounds, CoordSys::cartesian, {0,0,0});
    const Geometry fgeom(fdom, bounds, CoordSys::cartesian, {0,0,0});

    const RealArray body_lo{Real(2), Real(2), Real(2)};
    const RealArray body_hi{Real(4), Real(4), Real(4)};
    auto body_shop = EB2::makeShop(EB2::BoxIF(body_lo, body_hi, false));
    EB2::Build(body_shop, cgeom, 0, 0, 1, false);
    const EB2::IndexSpace* coarse_space = &EB2::IndexSpace::top();
    EB2::Build(body_shop, fgeom, 0, 0, 1, false);
    const EB2::IndexSpace* fine_space = &EB2::IndexSpace::top();

    auto regular_shop = EB2::makeShop(EB2::AllRegularIF());
    EB2::Build(regular_shop, Vector<Geometry>{cgeom, fgeom}, 0);
    const EB2::IndexSpace* fill_space = &EB2::IndexSpace::top();

    const BoxArray cba(cdom);
    const BoxArray fba(Box(IntVect(4), IntVect(11)));
    const DistributionMapping cdm(cba);
    const DistributionMapping fdm(fba);
    MultiFab coarse(cba, cdm, 1, 1);
    MultiFab fine_source(fba, fdm, 1, 0);
    MultiFab fine(fba, fdm, 1, 1);
    coarse.setVal(Real(7));
    fine_source.setVal(Real(3));
    fine.setVal(Real(-1));
    Vector<MultiFab*> cmf{&coarse};
    Vector<MultiFab*> fmf{&fine_source};
    Vector<Real> times{Real(0)};
    Vector<BCRec> bcs(1, BCRec(AMREX_D_DECL(BCType::int_dir, BCType::int_dir, BCType::int_dir),
                               AMREX_D_DECL(BCType::int_dir, BCType::int_dir, BCType::int_dir)));

    FillPatchTwoLevels(fine, IntVect(1), IntVect(0), Real(0), cmf, times, fmf, times,
                       0, 0, 1, cgeom, fgeom, IntVect(2), &cell_cons_interp, bcs, 0);
    EXPECT_EQ(fine.min(0, 1), Real(3));
    EXPECT_EQ(fine.max(0, 1), Real(7));

    EB2::IndexSpace::erase(const_cast<EB2::IndexSpace*>(fill_space));
    EB2::IndexSpace::erase(const_cast<EB2::IndexSpace*>(fine_space));
    EB2::IndexSpace::erase(const_cast<EB2::IndexSpace*>(coarse_space));
}
