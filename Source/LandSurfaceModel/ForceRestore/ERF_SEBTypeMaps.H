#ifndef ERF_SEB_TYPE_MAPS_H_
#define ERF_SEB_TYPE_MAPS_H_

#include <AMReX_GpuContainers.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_INT.H>
#include <AMReX_REAL.H>
#include <AMReX_MultiFab.H>
#include <AMReX_iMultiFab.H>

#include <array>

#include "ERF_NoahMPSoilTable.H"
#include "ERF_NoahMPVegetationTable.H"

/**
 * @file ERF_SEBTypeMaps.H
 * @brief The soil and vegetation categories of the two-stream balance's moisture coupling,
 * column by column from the initial file, with erf.radiation.seb_soil_type_from_file and
 * erf.radiation.seb_vegetation_type_from_file.
 *
 * Without the inputs every column takes the parameters of the one category
 * erf.radiation.seb_soil_type and erf.radiation.seb_vegetation_type. With them the moisture
 * field of the balance (ForceRestoreLand::seb_surface_moisture) takes, column by column,
 * the parameters of the category the wrfinput file gives there (ISLTYP, IVGTYP). The
 * categories are held by ERF (soil_type_lev, land_type_lev), which carries them through a
 * regrid and a restart; they are not state of the balance.
 *
 * Only the surface's moisture uses the maps: the wilting point, field capacity, porosity,
 * Clapp-Hornberger b and saturated matric potential of the bare-soil resistance and of the
 * pore air's relative humidity, and the canopy's RS, RSMAX, RGL, TOPT and HS (with
 * erf.radiation.seb_stomatal_resistance = ball_berry its VCMX25, MP and TMIN; with
 * erf.radiation.seb_soil_under_canopy its HVT, CWPVT and Z0MVT). The
 * hydrology's porosity and field capacity, the vegetated fraction and the leaf and stem area
 * index keep the values of the one category. The soil's surface heat capacity takes the soil map
 * with erf.radiation.seb_heat_capacity_from_soil_water (porosity and quartz fraction of
 * each column's category), and otherwise is the one value of the run. C1 of the surface
 * water takes it with erf.radiation.seb_moisture_c1_from_soil (C1sat, porosity, wilting
 * point and b of each column's category). The surface layer's land
 * roughness takes the land-use map too with erf.most.roughness_type_land = vegetation_table
 * (seb_column_roughness, seb_roughness_map).
 */

/** One soil category's parameters used by the moisture of the balance, with
 * erf.radiation.seb_heat_capacity_from_soil_water by its heat capacity, and with
 * erf.radiation.seb_moisture_c1_from_soil by C1 of its surface water. */
struct SEBSoilColumnParams
{
    amrex::Real wilt = 0;     ///< WLTSMC wilting point [m^3/m^3]
    amrex::Real fc = 0;       ///< REFSMC field capacity [m^3/m^3]
    amrex::Real smc_max = 0;  ///< MAXSMC porosity [m^3/m^3]
    amrex::Real bb = 0;       ///< BB Clapp-Hornberger b [1]
    amrex::Real psi_sat = 0;  ///< SATPSI saturated matric potential [m]
    amrex::Real quartz = 0;   ///< QTZ quartz fraction [1] (the soil's conductivity)
    amrex::Real c1_sat = 0;   ///< C1sat of Noilhan and Planton (1989), Table 2 [1]; 0 without a texture there
    int usable = 0;           ///< 1 when the category exists and REFSMC > WLTSMC (not 14, water)
};

/** One land-use category's canopy parameters used by the moisture of the balance. */
struct SEBVegetationColumnParams
{
    amrex::Real rs_min = 0;  ///< RS minimum stomatal resistance [s/m]
    amrex::Real rs_max = 0;  ///< RSMAX maximum stomatal resistance [s/m]
    amrex::Real rgl = 0;     ///< RGL radiation stress parameter [W/m^2]
    amrex::Real t_opt = 0;   ///< TOPT optimum transpiration air temperature [K]
    amrex::Real hs = 0;      ///< HS vapor pressure deficit parameter [1/(kg/kg)]
    amrex::Real z0 = 0;      ///< Z0MVT momentum roughness length of the vegetation [m]
    amrex::Real vcmax25 = 0; ///< VCMX25 maximum rate of carboxylation at 25 C [umol CO2/m^2/s]
    amrex::Real slope = 0;   ///< MP slope of the conductance-photosynthesis relationship [1]
    amrex::Real t_min = 0;   ///< TMIN minimum temperature for photosynthesis [K]
    amrex::Real height = 0;  ///< HVT height of the canopy top [m]
    amrex::Real wind_absorption = 0; ///< CWPVT canopy wind absorption parameter [1/m]
    int valid = 0;           ///< 1 when the category exists (1-20)
    int vegetated = 0;       ///< 1 when it has vegetation (LAI > 0 in some month; not 13, 15, 16, 17, 20)
};

/**
 * The parameters of every soil and land-use category, indexed by the category number (entry
 * 0 is an invalid category). About 3 KB in double precision: a kernel reads it through
 * SEBTypeTablesOnDevice rather than capturing it, since SYCL devices may limit a kernel's
 * arguments to 2 KB.
 */
struct SEBTypeTables
{
    static constexpr int n_soil = noahmp_num_soil_categories + 1;
    static constexpr int n_veg = noahmp_num_vegetation_categories + 1;
    SEBSoilColumnParams soil[n_soil];
    SEBVegetationColumnParams veg[n_veg];

    /** @brief The soil entry of category @p c, or entry 0 (not usable) outside 1-19. */
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    const SEBSoilColumnParams& soil_of (int c) const noexcept
    {
        return (c >= 1 && c < n_soil) ? soil[c] : soil[0];
    }

    /** @brief The land-use entry of category @p c, or entry 0 (not valid) outside 1-20. */
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    const SEBVegetationColumnParams& veg_of (int c) const noexcept
    {
        return (c >= 1 && c < n_veg) ? veg[c] : veg[0];
    }
};

/**
 * @brief The land roughness length [m] of one land-use category, with the vegetated
 * fraction @p f_veg (erf.radiation.seb_vegetation_fraction):
 * - a vegetated category: f_veg * Z0MVT + (1 - f_veg) * Z0SOIL, the rule of the one domain
 *   roughness (RadChoice::seb_land_roughness);
 * - a category without vegetation whose Z0MVT > 0 (13 urban, 20 barren tundra): Z0MVT;
 * - a category without vegetation whose Z0MVT = 0 (15 snow and ice, 16 barren, 17 water):
 *   Z0SOIL (noahmp_soil_roughness, 0.002 m).
 * Returns 0 for an invalid category.
 */
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real seb_column_roughness (const SEBVegetationColumnParams& v, amrex::Real f_veg,
                                  amrex::Real z0_soil) noexcept
{
    if (!v.valid) { return amrex::Real(0.0); }
    if (v.vegetated) { return f_veg * v.z0 + (amrex::Real(1.0) - f_veg) * z0_soil; }
    return (v.z0 > amrex::Real(0.0)) ? v.z0 : z0_soil;
}

/** @brief The tables of ERF_NoahMPSoilTable.H and ERF_NoahMPVegetationTable.H, by category. */
[[nodiscard]] SEBTypeTables make_seb_type_tables ();

/**
 * @brief One copy of make_seb_type_tables() in device memory (host memory in a CPU build),
 * for kernels to read through data(). The owner must outlive the kernels that read it.
 */
class SEBTypeTablesOnDevice
{
public:
    SEBTypeTablesOnDevice ();
    [[nodiscard]] const SEBTypeTables* data () const noexcept { return m_tables.data(); }
private:
    amrex::Gpu::DeviceVector<SEBTypeTables> m_tables;
};

/**
 * @brief The categories of one level for the moisture of the balance. A null map keeps
 * the one category of the inputs in every column.
 *
 * Each field is on the level's 2D grids with one component (ERF's soil_type_lev and
 * land_type_lev).
 */
struct SEBTypeMaps
{
    const amrex::iMultiFab* soil = nullptr;        //!< STAS soil category (ISLTYP)
    const amrex::iMultiFab* vegetation = nullptr;  //!< MODIS land-use category (IVGTYP)
    //! ERF's land mask (lmask_lev): the maps apply where it is >= 1 (land and building
    //! columns), and a water column keeps the categories of the inputs. Null applies the
    //! maps in every column.
    const amrex::iMultiFab* land_mask = nullptr;
};

/**
 * @brief What ForceRestoreLand::seb_surface_moisture needs for the water on the leaves
 * (erf.radiation.seb_canopy_interception): the columns the canopy water step treats as
 * without leaves, and the step. The two fields are the ones handed to
 * ForceRestoreLand::step, so that the surface layer forms no wet-leaf flux where the
 * step holds no water. The snow's own flux (erf.radiation.seb_snow_direct_sublimation)
 * takes the same: the snow step holds no snow in those columns, and the snow gives at most
 * what there is of it over the step.
 */
struct SEBLeafColumns
{
    const amrex::MultiFab* footprint = nullptr;   //!< building footprints (> 0.5: no leaves), or nullptr
    const amrex::iMultiFab* land_mask = nullptr;  //!< the balance's land mask (0: water), or nullptr
    //! The step [s] over which the leaves can give their water, or the snow sublimate; <= 0
    //! or not finite: the evaporation of the water on the leaves and the sublimation of the
    //! snow are not limited.
    amrex::Real dt = amrex::Real(0.0);
};

/**
 * @brief How many land columns of this rank hold each category. Index c counts category c;
 * index 0 counts the categories outside the table (0, negative or too large).
 */
struct SEBTypeCounts
{
    std::array<amrex::Long, SEBTypeTables::n_soil> soil{};
    std::array<amrex::Long, SEBTypeTables::n_veg> veg{};
};

/**
 * @brief Count the land columns (@p land_mask >= 1) of each category of @p soil and
 * @p vegetation on this rank, on the valid columns. A null map leaves its counts at 0. The
 * caller reduces the counts over the ranks.
 */
[[nodiscard]] SEBTypeCounts seb_type_counts (const amrex::iMultiFab* soil,
                                             const amrex::iMultiFab* vegetation,
                                             const amrex::iMultiFab& land_mask);

/**
 * @brief Count the land columns (@p land_mask >= 1, or every column without a mask) of this
 * rank whose soil water @p q exceeds the porosity (MAXSMC) of their usable soil category in
 * @p soil, on the valid columns, and find the largest such excess. Columns of an unusable
 * category are not counted. The caller reduces over the ranks (sum, max).
 *
 * The moisture of such a column is that of saturated soil: the dry layer of the bare-soil
 * resistance has no thickness and its pore air is near saturation.
 */
struct SEBAbovePorosity
{
    amrex::Long n_columns = 0;     //!< columns above their porosity
    amrex::Real max_excess = 0;    //!< largest q - MAXSMC among them [m^3/m^3]
};
[[nodiscard]] SEBAbovePorosity seb_above_porosity (const amrex::MultiFab& q,
                                                   const amrex::iMultiFab& soil,
                                                   const amrex::iMultiFab* land_mask);

/**
 * @brief The land roughness map of one level for erf.most.roughness_type_land =
 * vegetation_table: a one-component MultiFab on the layout of @p vegetation (ERF's
 * land_type_lev) holding, in each land column (@p land_mask >= 1), seb_column_roughness of
 * its category with @p f_veg, and -1 in each water column (which keeps its sea roughness).
 * A land column of an invalid category holds 0; ERF::init_seb_type_maps refuses those first.
 */
[[nodiscard]] amrex::MultiFab seb_roughness_map (const amrex::iMultiFab& vegetation,
                                                 const amrex::iMultiFab& land_mask,
                                                 amrex::Real f_veg);

#endif
