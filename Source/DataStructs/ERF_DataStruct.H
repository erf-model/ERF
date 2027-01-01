#ifndef ERF_DATA_STRUCT_H_
#define ERF_DATA_STRUCT_H_

#include <string>
#include <iostream>
#include <cmath>

#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>
#include <AMReX_String.H>
#include <AMReX_Gpu.H>
#include <AMReX_Geometry.H>

#include "ERF_Constants.H"
#include "ERF_IndexDefines.H"
#include "ERF_LengthScaleCellSize.H"
#include "ERF_AdvStruct.H"
#include "ERF_DampingStruct.H"
#include "ERF_DiffStruct.H"
#include "ERF_EBStruct.H"
#include "ERF_SpongeStruct.H"
#include "ERF_TurbStruct.H"
#include "ERF_TurbPertStruct.H"
#include "ERF_RadStruct.H"
#include "ERF_ShocTransportStruct.H"
#include "ERF_CanopyTurbStruct.H"
#include "ERF_MOSTUtils.H"
#include "ERF_SaturationUtils.H"
#include "ERF_TerrainReconstruction.H"

/**
 * Enum of possible plotfile types.
 */
AMREX_ENUM(PlotFileType,
    None, Amrex, Netcdf
);

/**
 * @brief Indices for map scale factors on mass and face grids.
 */
enum MapFacType {
//  This version assumes isotropic
    m_x, u_x, v_x, num,
    m_y = 0, u_y = 1, v_y = 2
//  This version allows for non-isotropic
//  m_x, u_x, v_x,
//  m_y, u_y, v_y, num
};

/**
 * @brief Stress tensor component indices.
 */
enum TauType {
    tau11, tau22, tau33, tau12, tau13, tau23, tau21, tau31, tau32
};

/**
 * @brief Initial-condition source used to populate the ERF state.
 */
AMREX_ENUM(InitType,
    None, Input_Sounding, NCFile, WRFInput, Metgrid, Uniform, ConstantDensity, ConstantDensityLinearTheta,
    Isentropic, MoistBaseState, CustomBinary
);

/**
 * @brief Interpretation of input sounding profiles.
 */
AMREX_ENUM(SoundingType,
    ConstantDensity, Ideal, Isentropic, DryIsentropic
);

/**
 * @brief Large-scale atmospheric boundary-layer driver type.
 */
AMREX_ENUM(ABLDriverType,
    None, PressureGradient, GeostrophicWind
);

/**
 * @brief Multilevel coupling strategy.
 */
AMREX_ENUM(CouplingType,
    OneWay, TwoWay
);

/**
 * @brief Values of the deprecated erf.substepping_type; read only to map them onto
 *        TimesteppingType.
 */
AMREX_ENUM(SubsteppingType,
    None, Implicit
);

/**
 * @brief Compressibility of the equations solved at a level.
 *
 * FullyCompressible solves the compressible equations with acoustic substepping.
 * Anelastic holds the density at its base-state value and projects the velocity.
 * PseudoIncompressible evolves the density and (rho theta) as FullyCompressible does, with the
 * buoyancy -(rho - rho0) g, and projects the velocity to satisfy div(rho0 theta0 u) = 0 with a
 * variable-coefficient solve; like Anelastic it never substeps acoustically.
 */
AMREX_ENUM(CompressibilityType,
    FullyCompressible, Anelastic, PseudoIncompressible
);

/**
 * @brief Horizontal pressure-gradient formulation with terrain-fitted coordinates.
 *
 * ChainRule:         dp/dx along the coordinate surface minus the terrain slope times dp/dz
 * HydrostaticHybrid: as ChainRule, but the hydrostatic part of p' is carried to the height
 *                    of the face along dp'/dz = -g rho' and only the remainder
 *                    dp'/dz + g rho' is differenced
 */
AMREX_ENUM(GradpType,
    ChainRule, HydrostaticHybrid
);

/**
 * @brief Values of the deprecated erf.anelastic_type; read only to map them onto
 *        TimesteppingType.
 */
AMREX_ENUM(AnelasticType,
    RK2, MidPoint
);

/**
 * @brief Time integrator used at a level.
 *
 * At a FullyCompressible level:
 *   RK3_ImplicitSubstep is the three-stage RK3 with implicit acoustic substepping;
 *   RK3_NoSubstepping is the three-stage SSP-RK3 with no acoustic substepping.
 * At an Anelastic or PseudoIncompressible level (never any acoustic substepping):
 *   RK2 is the SSP (Heun) scheme: both stages advance a full timestep from the old
 *   state and the second averages the two slow sources;
 *   MidPoint advances only a half timestep in the first stage, which makes the
 *   vertical diffusion second order in time with an implicit solve in the first
 *   stage alone.
 */
AMREX_ENUM(TimesteppingType,
    RK3_ImplicitSubstep, RK3_NoSubstepping, RK2, MidPoint
);

/**
 * @brief Vertical mesh representation.
 */
AMREX_ENUM(MeshType,
    ConstantDz, StretchedDz, VariableDz
);

/**
 * @brief Linear solver for the anelastic or pseudo-incompressible projection on a terrain-fitted mesh.
 *
 * gmres_fft is GMRES with ERF's TerrainPoisson operator and an FFT preconditioner (needs the
 * FFT build).  mlmg and gmres_mlmg use amrex::MLTerrainPoisson (AMReX-Codes/amrex#6030), the
 * same stencil with zero flux through the Neumann faces, solved by geometric multigrid
 * alone or as the preconditioner of GMRES; they need no FFT.
 */
AMREX_ENUM(TerrainPoissonSolver,
    gmres_fft, mlmg, gmres_mlmg
);

/**
 * @brief Terrain and immersed-boundary representation.
 */
AMREX_ENUM(TerrainType,
    None, StaticFittedMesh, MovingFittedMesh, EB, ImmersedForcing
);

/**
 * @brief Building representation.
 */
AMREX_ENUM(BuildingsType,
    None, ImmersedForcing
);

/**
 * @brief Moisture transport representation.
 */
AMREX_ENUM(MoistureModelType,
    Eulerian, Lagrangian, Undefined
);

/**
 * @brief Moisture and microphysics model.
 */
AMREX_ENUM(MoistureType,
    SAM, SAM_NoIce, SAM_NoPrecip_NoIce, Kessler, Kessler_NoRain, SatAdj, Morrison, Morrison_NoIce, WSM6, WDM6, SuperDroplets, MoistNoCondensation, SBM, None
);

/**
 * @brief Wind-farm model.
 */
AMREX_ENUM(WindFarmType,
    Fitch, EWP, SimpleAD, GeneralAD, None
);

/**
 * @brief Coordinate system used for wind-farm locations.
 */
AMREX_ENUM(WindFarmLocType,
    lat_lon, x_y, None
);

/**
 * @brief Land-surface model.
 */
AMREX_ENUM(LandSurfaceType,
    SLM, NOAHMP, None
);

/**
 * @brief Urban model.
 */
AMREX_ENUM(UrbanType,
    None
);

/**
 * @brief Radiation model.
 */
AMREX_ENUM(RadiationType,
    None, RRTMGP, Simple, TwoStream
);

/**
 * @brief Coordinate-axis selector.
 */
enum struct Coord {
    x, y, z
};

// These are used as integers so must be enum not enum struct
/**
 * @brief Rayleigh damping profile component indices.
 */
enum Rayleigh {
    ubar, vbar, wbar, thetabar, nvars
};

// These are used as integers so must be enum not enum struct
/**
 * @brief Sponge reference-state component indices.
 */
enum Sponge {
    ubar_sponge, vbar_sponge, nvars_sponge
};

static const std::string BoundaryFaceName[] = {"xlo", "ylo", "zlo", "xhi", "yhi", "zhi"};

/**
 * @brief The moisture data carried by the active microphysics scheme.
 *
 * This struct is the single source of truth for the question "which moisture
 * quantities does this run actually have?".  Everything downstream of the
 * microphysics -- source terms, turbulence closures, and every output path
 * (3D plotfiles, 2D plotfiles, subvolumes) -- answers that question by querying
 * this struct instead of enumerating MoistureType values, so a newly added
 * scheme only has to declare its layout once, in from_moisture_model() below.
 *
 * Two kinds of index live here:
 *
 *   1. Conserved-state components (qv ... nn).  Absolute component indices into
 *      the conserved state array, i.e. one of RhoQ1_comp ... RhoQ11_comp.  They
 *      name the *rho-weighted* species: state(i,j,k,qv) is rho*qv, so an output
 *      path must divide by Rho_comp to recover the mixing ratio.
 *
 *   2. qmoist diagnostic slots (rain_accum ... cond_rate).  Indices into the
 *      per-level qmoist vector that is filled from
 *      Microphysics::Get_Qmoist_Ptr(lev,idx).  Each scheme chooses that
 *      layout independently, so the slot numbers differ between schemes and are
 *      recorded per scheme below.
 *
 * In both cases the value is `absent` when the active scheme does not carry the
 * quantity, so `index >= 0` is the criterion for "this exists and is meaningful
 * to write".  That is deliberately *not* the same test as "the storage is
 * allocated": several schemes allocate a wider state than they integrate (the
 * Morrison class always allocates eleven moist components, so Morrison_NoIce
 * owns ice slots it never fills), and writing those slots to a plotfile would
 * publish untouched memory as if it were data.
 */
struct MoistureComponentIndices {

    // Sentinel values shared by both kinds of index above.
    static constexpr int absent = -1;              //!< not carried by the active scheme
    static constexpr int computed_from_state = -2; //!< carried, but derived at output
                                                   //!< time from the conserved state
                                                   //!< rather than read from a qmoist slot

    // ---------------------------------------------------------------------
    // Conserved-state components: mass mixing ratios (rho-weighted)
    // ---------------------------------------------------------------------
    int qv = absent;  //!< water vapor
    int qc = absent;  //!< cloud liquid water
    int qi = absent;  //!< cloud ice
    int qr = absent;  //!< rain
    int qs = absent;  //!< snow
    int qg = absent;  //!< graupel

    // ---------------------------------------------------------------------
    // Conserved-state components: number concentrations (rho-weighted)
    // state(i,j,k,n*) is rho * (#/kg) = #/m^3; WDM6 uses this value directly
    // as its concentration, Morrison divides by rho to get #/kg.
    // ---------------------------------------------------------------------
    int nc = absent;  //!< cloud liquid water number
    int ni = absent;  //!< cloud ice number
    int nr = absent;  //!< rain number
    int ns = absent;  //!< snow number
    int ng = absent;  //!< graupel number
    // CCN / total aerosol number. Unlike every other number concentration above,
    // this has no companion mass species: it is an aerosol reservoir that
    // exchanges number with nc and nr through activation and evaporation rather
    // than a hydrometeor count. Kept distinct from ni, which is cloud ice number,
    // even though some schemes place the two in the same conserved-state slot.
    int nn = absent;  //!< CCN / total aerosol number

    // ---------------------------------------------------------------------
    // qmoist diagnostic slots
    //
    // These are *not* conserved-state components; they index the qmoist vector
    // handed out by the microphysics interface.  Slot numbers are scheme
    // specific, which is exactly why they belong in this per-scheme map.
    // ---------------------------------------------------------------------
    //
    // The accumulations are what reached the ground, in mm of liquid water:
    // rain, snow and graupel each hold that species alone, and precip_accum
    // holds everything that fell out -- those three plus whatever cloud water
    // and cloud ice the scheme sediments -- so it can exceed their sum.
    int rain_accum    = absent;  //!< accumulated surface rain
    int snow_accum    = absent;  //!< accumulated surface snow
    int graupel_accum = absent;  //!< accumulated surface graupel
    int precip_accum  = absent;  //!< accumulated surface precipitation, all species
    int rel_hum       = absent;  //!< relative humidity
    int cond_rate     = absent;  //!< condensation rate

    /**
     * @brief Construct the conserved-state component map.
     *
     * Prefer from_moisture_model() for production code: it fills in the qmoist
     * diagnostic slots as well.  This constructor exists for the callers -- unit
     * tests and kernels exercised in isolation -- that only need the state map.
     *
     * @param qv_comp Water vapor component index.
     * @param qc_comp Cloud liquid water component index.
     * @param qi_comp Cloud ice component index.
     * @param qr_comp Rain component index.
     * @param qs_comp Snow component index.
     * @param qg_comp Graupel component index.
     * @param nc_comp Cloud liquid water number concentration component index.
     * @param ni_comp Cloud ice number concentration component index.
     * @param nr_comp Rain number concentration component index.
     * @param ns_comp Snow number concentration component index.
     * @param ng_comp Graupel number concentration component index.
     * @param nn_comp CCN / total aerosol number concentration component index.
     */
    MoistureComponentIndices (int qv_comp, int qc_comp,
                              int qi_comp=absent,
                              int qr_comp=absent,
                              int qs_comp=absent,
                              int qg_comp=absent,
                              int nc_comp=absent,
                              int ni_comp=absent,
                              int nr_comp=absent,
                              int ns_comp=absent,
                              int ng_comp=absent,
                              int nn_comp=absent)
        : qv(qv_comp), qc(qc_comp), qi(qi_comp), qr(qr_comp), qs(qs_comp), qg(qg_comp),
                       nc(nc_comp), ni(ni_comp), nr(nr_comp), ns(ns_comp), ng(ng_comp),
                       nn(nn_comp) {}

    /**
     * @brief Construct an empty map, i.e. a dry run.
     */
    MoistureComponentIndices () = default;

    /**
     * @brief Build the complete index map -- conserved-state components and
     *        qmoist diagnostic slots -- for a moisture model.
     *
     * This is the one place a scheme declares what it carries.  The conserved
     * layout must match the component the scheme reads and writes in its
     * Copy_State_to_Micro / Copy_Micro_to_State pair, and the qmoist slots must
     * match the order the scheme installs in its MicVarMap.  A slot that a
     * scheme allocates but never fills is left `absent` on purpose: see the
     * class comment for why allocation is not the criterion here.
     *
     * @param moisture_type Active moisture/microphysics model.
     */
    static MoistureComponentIndices
    from_moisture_model (const MoistureType moisture_type)
    {
        MoistureComponentIndices mi;

        switch (moisture_type) {

        case MoistureType::None:
            // Dry: no moisture data of any kind.
            break;

        case MoistureType::MoistNoCondensation:
        case MoistureType::SAM_NoPrecip_NoIce:
        case MoistureType::Kessler_NoRain:
            // Vapor plus suspended cloud water, no precipitation and no
            // accumulation diagnostics.
            mi.qv = RhoQ1_comp;
            mi.qc = RhoQ2_comp;
            break;

        case MoistureType::SatAdj:
            // As above, but relative humidity is recovered from the state at
            // output time rather than stored: SatAdj publishes no qmoist arrays.
            mi.qv      = RhoQ1_comp;
            mi.qc      = RhoQ2_comp;
            mi.rel_hum = computed_from_state;
            break;

        case MoistureType::Kessler:
            // Warm rain in three moist components; qmoist is {rain_accum}.
            // Rain is the only species that falls, so the precipitation total
            // is the rain accumulation itself.
            mi.qv           = RhoQ1_comp;
            mi.qc           = RhoQ2_comp;
            mi.qr           = RhoQ3_comp;
            mi.rain_accum   = 0;
            mi.precip_accum = 0;
            break;

        case MoistureType::SBM:
            // SBM stores the distribution in an auxiliary state.  These two
            // compact liquid lanes are projections for host compatibility.
            mi.qv = RhoQ1_comp;
            mi.qc = RhoQ2_comp;
            mi.qr = RhoQ3_comp;
            break;

        case MoistureType::SAM_NoIce:
            // The SAM class always allocates six moist components, so rain sits
            // in the fourth slot even with the ice species switched off.
            mi.qv           = RhoQ1_comp;
            mi.qc           = RhoQ2_comp;
            mi.qr           = RhoQ4_comp;
            mi.rain_accum   = 0;
            mi.precip_accum = 3;
            break;

        case MoistureType::SAM:
        case MoistureType::WSM6:
            // Single-moment mixed phase; qmoist is
            // {rain_accum, snow_accum, graupel_accum, precip_accum}.
            mi.qv            = RhoQ1_comp;
            mi.qc            = RhoQ2_comp;
            mi.qi            = RhoQ3_comp;
            mi.qr            = RhoQ4_comp;
            mi.qs            = RhoQ5_comp;
            mi.qg            = RhoQ6_comp;
            mi.rain_accum    = 0;
            mi.snow_accum    = 1;
            mi.graupel_accum = 2;
            mi.precip_accum  = 3;
            break;

        case MoistureType::Morrison:
            // Two-moment mixed phase: six mass species followed by five number
            // concentrations.
            mi.qv          = RhoQ1_comp;
            mi.qc          = RhoQ2_comp;
            mi.qi          = RhoQ3_comp;
            mi.qr          = RhoQ4_comp;
            mi.qs          = RhoQ5_comp;
            mi.qg          = RhoQ6_comp;
            mi.nc          = RhoQ7_comp;
            mi.ni          = RhoQ8_comp;
            mi.nr          = RhoQ9_comp;
            mi.ns          = RhoQ10_comp;
            mi.ng          = RhoQ11_comp;
            mi.rain_accum    = 0;
            mi.snow_accum    = 1;
            mi.graupel_accum = 2;
            mi.precip_accum  = 3;
            break;

        case MoistureType::Morrison_NoIce:
            // Liquid-only Morrison: the class still allocates all eleven moist
            // components, but only vapor, cloud water and rain -- and the cloud
            // and rain numbers -- are integrated, so the frozen species and
            // their numbers stay absent here.
            mi.qv         = RhoQ1_comp;
            mi.qc         = RhoQ2_comp;
            mi.qr         = RhoQ4_comp;
            mi.nc           = RhoQ7_comp;
            mi.nr           = RhoQ9_comp;
            mi.rain_accum   = 0;
            mi.precip_accum = 3;
            break;

        case MoistureType::WDM6:
            // Double-moment warm phase on top of single-moment ice: nn is the
            // aerosol reservoir and takes the slot Morrison uses for ice number,
            // and there are no snow or graupel numbers.
            mi.qv          = RhoQ1_comp;
            mi.qc          = RhoQ2_comp;
            mi.qi          = RhoQ3_comp;
            mi.qr          = RhoQ4_comp;
            mi.qs          = RhoQ5_comp;
            mi.qg          = RhoQ6_comp;
            mi.nc          = RhoQ7_comp;
            mi.nn          = RhoQ8_comp;
            mi.nr          = RhoQ9_comp;
            mi.rain_accum    = 0;
            mi.snow_accum    = 1;
            mi.graupel_accum = 2;
            mi.precip_accum  = 3;
            break;

        case MoistureType::SuperDroplets:
            // Lagrangian microphysics that still carries the six Eulerian mass
            // species.  Its qmoist layout is its own (see the MicVarMap in
            // SuperDropletsMoist::Init): the graupel accumulation slot exists
            // but is never filled, so it stays absent.
            mi.qv         = RhoQ1_comp;
            mi.qc         = RhoQ2_comp;
            mi.qi         = RhoQ3_comp;
            mi.qr         = RhoQ4_comp;
            mi.qs         = RhoQ5_comp;
            mi.qg         = RhoQ6_comp;
            mi.cond_rate    = 3;
            mi.rel_hum      = 7;
            mi.rain_accum   = 8;
            mi.snow_accum   = 10;
            mi.precip_accum = 11;
            break;

        default:
            amrex::Abort("Unknown MoistureType in MoistureComponentIndices::from_moisture_model");
        }

        return mi;
    }

    /**
     * @brief An ordered list of conserved-state components forming an aggregate
     *        moisture output variable (qt, qn, qp, moist_density).
     *
     * Only the species the active scheme carries are appended, so a consumer can
     * sum the list without first asking which ones exist.
     */
    struct CompList {
        static constexpr int max_size = 6; //!< qv, qc, qi, qr, qs, qg
        int comp[max_size] = {absent, absent, absent, absent, absent, absent};
        int size = 0;

        //! Append a component, ignoring the ones the scheme does not carry.
        void append (int c) {
            if ( (c >= 0) && (size < max_size) ) { comp[size++] = c; }
        }
        [[nodiscard]] bool empty () const { return (size == 0); }
    };

    /**
     * @brief Components summed for total water, "qt": every mass mixing ratio.
     *
     * Number concentrations are excluded -- they are counts, not masses.
     */
    [[nodiscard]] CompList total_water_comps () const {
        CompList list;
        list.append(qv); list.append(qc); list.append(qi);
        list.append(qr); list.append(qs); list.append(qg);
        return list;
    }

    /**
     * @brief Components summed for non-precipitating water, "qn": vapor plus the
     *        suspended condensate.  Also the moist part of "moist_density".
     */
    [[nodiscard]] CompList nonprecipitating_comps () const {
        CompList list;
        list.append(qv); list.append(qc); list.append(qi);
        return list;
    }

    /**
     * @brief Components summed for precipitating water, "qp": the falling species.
     */
    [[nodiscard]] CompList precipitating_comps () const {
        CompList list;
        list.append(qr); list.append(qs); list.append(qg);
        return list;
    }

    /**
     * @brief Test whether a conserved-state component holds one of the moisture
     *        variables this scheme carries.
     *
     * Use this rather than enumerating moisture models when deciding whether a
     * "rhoQn" state component is meaningful for the active scheme.
     *
     * @param comp Absolute component index into the conserved state array.
     */
    [[nodiscard]] bool has_comp (int comp) const {
        return ( (comp >= 0) &&
                 ( (comp == qv) || (comp == qc) || (comp == qi) ||
                   (comp == qr) || (comp == qs) || (comp == qg) ||
                   (comp == nc) || (comp == ni) || (comp == nr) ||
                   (comp == ns) || (comp == ng) || (comp == nn) ) );
    }

    /**
     * @brief Test whether the active scheme carries rain, snow and graupel in the
     *        RhoQ4/RhoQ5/RhoQ6 slots assumed by erf_derreflectivity and
     *        erf_dermaxreflectivity.
     *
     * Those kernels read the precipitating species by hardcoded component, so this
     * checks the layout and not just the presence of the species.
     */
    [[nodiscard]] bool has_reflectivity_species () const {
        return ( (qr == RhoQ4_comp) && (qs == RhoQ5_comp) && (qg == RhoQ6_comp) );
    }

    /**
     * @brief Test whether the active scheme carries any moisture at all.
     *
     * Every moist scheme allocates water vapor, so this is equivalent to testing
     * moisture_type != MoistureType::None without needing the enum.
     */
    [[nodiscard]] bool has_moisture () const { return (qv >= 0); }

    /**
     * @brief The conserved-state component behind a single-species output name,
     *        or `absent` if the name is not a single species or the scheme does
     *        not carry it.
     *
     * An output path can use this to copy a species without repeating the
     * name-to-component mapping.
     *
     * @param name Derived or plot variable name.
     */
    [[nodiscard]] int comp_for_var (const std::string& name) const {
        if (name == "qv")     { return qv; }
        if (name == "qc")     { return qc; }
        if (name == "qi")     { return qi; }
        if (name == "qrain")  { return qr; }
        if (name == "qsnow")  { return qs; }
        if (name == "qgraup") { return qg; }
        if (name == "nc")     { return nc; }
        if (name == "ni")     { return ni; }
        if (name == "nr")     { return nr; }
        if (name == "ns")     { return ns; }
        if (name == "ng")     { return ng; }
        if (name == "nn")     { return nn; }
        return absent;
    }

    /**
     * @brief The qmoist slot behind a moist diagnostic output name.
     *
     * Returns `absent` when the scheme does not provide the diagnostic, and
     * `computed_from_state` when it does provide it but not through a qmoist
     * array -- in that case the caller must derive it from the conserved state.
     *
     * @param name Derived or plot variable name.
     */
    [[nodiscard]] int qmoist_index_for_var (const std::string& name) const {
        if (name == "rain_accum")        { return rain_accum; }
        if (name == "snow_accum")        { return snow_accum; }
        if (name == "graupel_accum")     { return graupel_accum; }
        if (name == "precip_accum")      { return precip_accum; }
        if (name == "rel_humidity")      { return rel_hum; }
        if (name == "condensation_rate") { return cond_rate; }
        return absent;
    }

    /**
     * @brief Whether this map decides a variable's availability, and if so
     *        whether the variable is available.
     */
    struct VarAvailability {
        bool governed  = false; //!< the name is a moisture output variable
        bool available = false; //!< the active scheme carries the data behind it
    };

    /**
     * @brief Classify an output variable name against this index map.
     *
     * This is the one table pairing output names with the data behind them.  It
     * is driven off the scheme's index map rather than an enumerated list of
     * moisture models, so it stays correct as schemes are added.  Names with no
     * moisture dependence come back not-governed, which lets a caller walk a
     * mixed list of variable names and only defer to this map where it applies.
     *
     * @param name Derived or plot variable name.
     */
    [[nodiscard]] VarAvailability query_var (const std::string& name) const {

        // Single species, taken straight from the conserved state
        if ( (name == "qv") || (name == "qc") || (name == "qi") ||
             (name == "qrain") || (name == "qsnow") || (name == "qgraup") ||
             (name == "nc") || (name == "ni") || (name == "nr") ||
             (name == "ns") || (name == "ng") || (name == "nn") ) {
            return {true, comp_for_var(name) >= 0};
        }

        // Moist diagnostics, either from a qmoist array or derived at output time
        if ( (name == "rain_accum") || (name == "snow_accum") ||
             (name == "graupel_accum") || (name == "precip_accum") ||
             (name == "rel_humidity") ||
             (name == "condensation_rate") ) {
            return {true, qmoist_index_for_var(name) != absent};
        }

        // Aggregates over several species
        if (name == "qt") { return {true, !total_water_comps().empty()}; }
        if (name == "qp") { return {true, !precipitating_comps().empty()}; }

        // Non-precipitating water is vapor plus the suspended condensate, and
        // moist density adds that same sum to the dry density
        if ( (name == "qn") || (name == "moist_density") ) {
            return {true, (qv >= 0) && (qc >= 0)};
        }

        // Column and thermodynamic diagnostics that read vapor only
        if ( (name == "qsat") || (name == "precipitable") ) {
            return {true, has_moisture()};
        }

        return {false, false};
    }

    /**
     * @brief Test whether the moist species behind a derived/plot variable name is
     *        carried by the active scheme.
     *
     * Names this map does not govern return true, so this can be used directly as
     * a filter over a mixed list of variable names.  Use query_var() instead when
     * the caller needs to distinguish "not a moisture variable" from "available".
     *
     * @param name Derived or plot variable name.
     */
    [[nodiscard]] bool has_derived_var (const std::string& name) const {
        const VarAvailability status = query_var(name);
        return (!status.governed) || status.available;
    }
};

/**
 * Container holding many of the algorithmic options and parameters
 */

struct SolverChoice {
  public:
    /**
     * @brief Read solver-wide algorithmic options from the input parameter database.
     * @param max_level Maximum AMR level configured for the run.
     * @param pp_prefix ParmParse prefix for the ERF input namespace.
     */
    void init_params (int max_level, std::string pp_prefix);

    /**
     * @brief Validate solver options after geometry and boundary conditions are known.
     * @param max_level Maximum AMR level configured for the run.
     * @param geom_vect Geometry for each AMR level.
     * @param phys_bc_type Physical boundary-condition types.
     */
    void check_params (int max_level, const amrex::Vector<amrex::Geometry>& geom_vect, amrex::GpuArray<ERF_BC, AMREX_SPACEDIM*2> phys_bc_type);

    /**
     * @brief Print the configured solver, physics, and transport options.
     * @param max_level Maximum AMR level configured for the run.
     * @param pp_prefix ParmParse prefix used to display nested choices.
     */
    void display (int max_level, std::string pp_prefix);

    /**
     * @brief Build constant-latitude Coriolis forcing parameters.
     * @param pp_prefix ParmParse prefix for the ERF input namespace.
     */
    void build_coriolis_forcings_const_lat (std::string pp_prefix);

    /**
     * @brief Read one integer value or one value per AMR level.
     * @param max_level Maximum AMR level configured for the run.
     * @param string_to_read ParmParse key to read.
     * @param vec_to_fill Destination vector with one entry per level.
     * @param default_int Default value used when the key is absent.
     * @return True if the key was present in the inputs.
     */
    bool read_int_string (int max_level, const char* string_to_read,
                          amrex::Vector<int>& vec_to_fill, int default_int)
    {
        amrex::ParmParse pp("erf");
        int nvals = pp.countval(string_to_read);
        AMREX_ALWAYS_ASSERT(nvals == 0 || nvals == 1 || nvals >= max_level+1);
        amrex::Vector<int> temp; temp.resize(nvals);
        pp.queryarr(string_to_read,temp);

        if (vec_to_fill.size() < max_level+1) {
            vec_to_fill.resize(max_level+1);
        }

        if (nvals == 0) {
            for (int i = 0; i <= max_level; ++i) vec_to_fill[i] = default_int;
        } else if (nvals == 1) {
            for (int i = 0; i <= max_level; ++i) vec_to_fill[i] = temp[0];
        } else {
            for (int i = 0; i <= max_level; ++i) vec_to_fill[i] = temp[i];
        }
        return (nvals > 0);
    }

    inline static
    InitType init_type = InitType::None;

    inline static
    SoundingType sounding_type = SoundingType::Ideal;

    inline static
    TerrainType terrain_type = TerrainType::None;

    inline static
    bool flat_terrain = false;

    inline static
    BuildingsType buildings_type = BuildingsType::None;

    inline static
    bool buildings_fc_factories = false;

    inline static
    bool buildings_fc_factories_set = false;

    amrex::Vector<int> building_if_lev_active;

    inline static
    bool use_real_bcs = false;

    inline static
    MeshType mesh_type = MeshType::ConstantDz;

    // Saturation vapor pressure correlation (erf.saturation_method). Static so
    // that code without a SolverChoice in scope can read it on the host; copy it
    // to a local before capturing it in a GPU kernel.
    inline static
    SatMethod saturation_method = SatMethod::Flatau;

    // Let saturation_method replace the native Morrison/WSM6/WDM6 correlations
    inline static
    bool override_native_saturation = false;

    /**
     * @brief Override the globally selected mesh type.
     * @param new_mesh_type Mesh type to store.
     */
    static
    void set_mesh_type (MeshType new_mesh_type)
    {
        mesh_type = new_mesh_type;
    }

    AdvChoice     advChoice;
    DiffChoice    diffChoice;
    DampingChoice dampingChoice;
    SpongeChoice  spongeChoice;
    amrex::Vector<TurbChoice>  turbChoice;
    EBChoice      ebChoice;
    RadChoice     radChoice;
    RRTMGPSolarChoice rrtmgpSolarChoice;
    TopographicShadingChoice topographicChoice;

    int         force_stage1_single_substep = 1;

    // half kicks of the x- and y-momenta at the start and end of each RK stage of the substeps
    bool        substep_verlet = false;

    amrex::Vector<CompressibilityType> compressibility_type;
    amrex::Vector<TimesteppingType> timestepping_type;
    amrex::Vector<int> fixed_density;
    amrex::Vector<int> project_initial_velocity;
    amrex::Vector<int> buoyancy_type;
    amrex::Vector<int> is_land;

    // do some extra CFL diagnostics for compressible with substepping
    bool substepping_diag = false;

    // erf.advance_atmosphere: false keeps the state of the atmosphere as it is at the start of
    // the run; each step advances the time and the fire coupling only (ERF::Advance)
    bool advance_atmosphere = true;

    // time off-centering coefficient, > 0 for forward weighting (i.e., bias
    // towards the future time step)
    amrex::Real beta_s = amrex::Real(0.1);
    // erf.beta_s as given, before any raise to the stability limit of the terrain
    amrex::Real beta_s_input = amrex::Real(0.1);
    int face_sync_int = 1;

    // if true, beta_s varies on the w-faces
    // and beta_s itself is not used (implicit substepping only)
    bool use_variable_beta_s = false;
    // true if erf.use_variable_beta_s is not given in the inputs, so that the constant beta_s
    // is raised where it is below the stability limit of the terrain
    bool auto_raise_beta_s = true;
    // target maximum acoustic amplification factor per substep of the variable beta_s and of
    // the raised constant beta_s, in [0.8, 1]
    amrex::Real beta_s_lambda = amrex::Real(0.98);

    // divergence damping coefficient: how far (rho theta) is projected forward
    // in the horizontal momentum equations of the acoustic substepping
    amrex::Real beta_d = amrex::Real(0.1);

    // This controls the time-centering of the *vertical* differences in the diffusive term for
    // theta, u and v
    // 0: fully explicit
    // 1: fully implicit
    amrex::Vector<amrex::Vector<amrex::Real>> vert_implicit_fac; // one value per RK stage

    // if any vert_implicit_fac > 0, then the following apply:
    bool implicit_thermal_diffusion  = true;
    bool implicit_moisture_diffusion = true;
    bool implicit_ke_diffusion       = true;
    bool implicit_momentum_diffusion = true;
    bool implicit_before_substep     = true;
    // On a terrain-fitted mesh, also treat the compact terrain-metric part of the vertical
    // diffusion (K_h M d2/dz2, ERF_TerrainImplicitMetric.H) implicitly, in every implicit solve
    bool implicit_terrain_metric     = false;

    int         ncorr               = 1;
    std::string wall_dist_type      = "poisson";
    TerrainPoissonSolver  terrain_poisson_solver  = TerrainPoissonSolver::gmres_fft;
#ifdef AMREX_USE_FLOAT
    amrex::Real poisson_abstol      = amrex::Real(1e-6);
    amrex::Real poisson_reltol      = amrex::Real(1e-6);
#else
    amrex::Real poisson_abstol      = amrex::Real(1e-8);
    amrex::Real poisson_reltol      = amrex::Real(1e-8);
#endif

    // Pseudo-incompressible: the constraint is div(rho0 theta0 u) = Q + c (rho theta - rho0 theta0) / dt,
    // with Q the non-advective tendency of (rho theta) and c this factor (0 for no drift correction)
    amrex::Real pi_drift_factor     = myhalf;

    bool        test_mapfactor         = false;
    amrex::Real test_mapfactor_amp     = amrex::Real(0);

    GradpType   gradp_type             = GradpType::ChainRule;

    bool        gradp_2nd_order_bndry  = false;

    bool        use_pert_pres_gradient = true;

    // Specify what additional physics/forcing modules we use
    bool        use_gravity            = false;
    bool        use_coriolis           = false;
    bool        coriolis_3d            = true;
    // Constant site latitude [degrees], used by Coriolis and as SLM's
    // hemisphere fallback when no per-column latitude field is available.
    amrex::Real latitude               = amrex::Real(90.0);

    bool        four_stream_radiation  = false;

    // Specify whether to apply other various source terms on substep only
    bool        immersed_forcing_substep  = false;
    bool        forest_substep            = false;

    // immersed forcing parameters
    amrex::Real if_Cd_momentum        = amrex::Real(50.0);
    amrex::Real if_momentum_ramp_delay = zero;
    amrex::Real if_momentum_ramp_duration = zero;
    amrex::Real if_Cd_scalar          = amrex::Real(10.0);
    // Use a point-implicit (linearly-implicit) formulation of the immersed-forcing
    // drag. Defaults to false (explicit forward-Euler source).
    bool        if_implicit_drag      = false;
    bool        if_implicit_projection = false;  // erf.if_implicit_projection: solid drag (terrain or buildings) inside the projection of an Anelastic or PseudoIncompressible level
    // immersed forcing MOST parameters.
    amrex::Real if_z0                    = amrex::Real(0.1);   // [m]
    amrex::Real if_surf_temp_flux        = amrex::Real(1e-8);  // [K m/s]
    amrex::Real if_init_surf_temp        = zero;               // [K]
    amrex::Real if_surf_heating_rate     = zero;               // [K/hr]
    amrex::Real if_Olen_in               = amrex::Real(1e-8);  // [m]
    // Surface moisture condition of the fraction-stress wall law: a given kinematic moisture flux
    // (erf.if_surf_moist_flux, 0 = none) or a given surface mixing ratio (erf.if_surf_moist, < 0 = none)
    amrex::Real if_surf_moist_flux       = zero;               // [kg/kg m/s]
    amrex::Real if_surf_moist            = amrex::Real(-1.0);  // [kg/kg]
    bool        if_use_most              = false;
    bool        if_snap_partial_cells    = false;
    bool        if_stability_correction  = false;
    similarity_funs most_sfuns;                    // erf.most.stable_functions: the similarity functions of the immersed wall laws
    bool        if_fraction_stress       = false;  // erf.if_wall_form = fraction_stress
    int         if_wall_face_spacing     = 2;      // erf.if_wall_face_spacing: 0 grid, 1 physical, 2 log (default)
    bool        if_wall_tke              = false;  // erf.if_wall_tke: wall value of the k-eqn TKE in the wall cell
    amrex::Real if_wall_tke_time_factor  = amrex::Real(1.0); // erf.if_wall_tke_time_factor: 1 pins, > 1 relaxes over that many steps
    bool        if_flat_wall_dissipation = false;  // erf.if_flat_wall_dissipation (default: = if_fraction_stress)
    amrex::Real if_ws_floor              = 0.001;  // [m/s]
    amrex::Real if_damp_alpha            = 0.5;    // [-]
    amrex::Real if_stability_wind_floor  = amrex::Real(0.0);  // [m/s]
    amrex::Real if_psi_cap_factor        = amrex::Real(1.0);  // [-]
    amrex::Real if_small_volfrac         = amrex::Real(0.005);  // [-] eb2.small_volfrac
    std::string if_average_down          = "plain";  // or fluid_mass
    amrex::Real if_cf_mismatch_warning   = amrex::Real(0.75); // erf.if_cf_mismatch_warning: c/f surface mismatch threshold
    int         if_building_edge_ncells = 0; // fine cells excluded at lateral immersed-building patch edges
    bool        cf_loglaw_fill           = false;    // erf.cf_loglaw_fill: log-law share of the wall coarse face's flux
    amrex::Real cf_loglaw_z0             = amrex::Real(-1.0); // erf.cf_loglaw_z0 [m]; < 0: resolved from if_z0 / most.z0

    // This defaults to true but can be set to false for moving terrain cases only
    bool        use_lagged_delta_rt   = true;

    // Constants
    amrex::Real gravity;
    amrex::Real c_p = Cp_d; // specific heat at constant pressure for dry air [J/(kg-K)]
    amrex::Real rdOcp;

    // Staggered z levels for vertical grid stretching
    amrex::Real grid_stretching_ratio   = 0;
    amrex::Real dz0                     = zero;

    // Coriolis forcing
    amrex::Real coriolis_factor = zero;
    amrex::Real cosphi          = zero;
    amrex::Real sinphi          = zero;

    // User-specified forcings in problem definition
    bool custom_rhotheta_forcing  = false;
    bool custom_rhotheta_forcing_after_step = false; // Apply it after the dycore at fixed rho, not each substep
    bool custom_moisture_forcing  = false;
    bool custom_scalar_forcing    = false;
    bool custom_momentum_forcing  = false;
    bool custom_w_subsidence      = false;
    bool do_theta_advection       = true;   // Apply custom vertical subsidence to (rho*theta) equation when using custom w subsidence
    bool do_mom_advection         = true;  // Apply custom vertical subsidence to momentum equations when using custom w subsidence
    bool custom_geostrophic_profile = false;
    bool custom_forcing_prim_vars = false;
    bool spatial_rhotheta_forcing = false;
    bool spatial_moisture_forcing = false;

    // Do we use source terms to nudge the solution towards
    //    the time-varying data provided in input sounding files?
    bool nudging_from_input_sounding = false;

    // Do we nudge the solution towards observations at stations (met masts,
    //    lidars)?  See ERF_ObsNudging.H.
    bool nudging_from_observations = false;

    amrex::Real nudging_u_z1 = amrex::Real(-1.0e36);
    amrex::Real nudging_u_z2 = amrex::Real(1.0e36);
    amrex::Real nudging_t_z1 = zero;
    amrex::Real nudging_t_z2 = amrex::Real(10000.0);
    amrex::Real nudging_q_z1 = zero;
    amrex::Real nudging_q_z2 = amrex::Real(10000.0); // TODO: reasonable defaults here?

    bool nudging_u = true;      // Nudge u,v when nudging_from_input_sounding is true
    bool nudging_t = true;      // Nudge potential temperature when nudging_from_input_sounding is true
    bool nudging_q = true;      // Nudge water vapor when nudging_from_input_sounding is true

    bool large_scale_forcing = false;
    std::string lsf_file = "";
    amrex::Real lsf_timescale = zero;

    // MOST stress rotations
    bool use_rotate_surface_flux = false;

    // Should we use SHOC?
    bool use_native_shoc = false;
    bool use_pbl_column_mixing = false; // some level's PBL scheme mixes vertically itself

    // Native shoc transport mode
    ShocTransportMode     shoc_transport_mode     = ShocTransportMode::StateUpdate;
    ShocMomentumTransport shoc_momentum_transport = ShocMomentumTransport::StateUpdate;

    // Transport the passive scalar?
    bool transport_scalar = true;

    // Advect and diffuse the slow scalars with one combined flux per face, where supported?
    bool combine_scalar_fluxes = true;

    // User wishes to output time averaged velocity fields
    bool time_avg_vel = false;

    // User wishes to output interval means and resolved turbulent moments
    bool compute_mean_vars = false;

    // Reset interval means after each plotfile or once at a requested time
    std::string mean_vars_reset_mode = "plotfile";
    amrex::Real mean_vars_reset_time = -one;

    /**
     * True when the drag of the immersed solid is applied inside the projection on this
     * level (erf.if_implicit_projection on a level that is not FullyCompressible). A
     * FullyCompressible level has no projection, so it keeps the drag in the momentum source.
     */
    [[nodiscard]] bool if_drag_in_projection (int lev) const noexcept
    {
        return if_implicit_projection &&
               (compressibility_type[lev] != CompressibilityType::FullyCompressible);
    }

    // Whether this resolution is eligible to supply and represent immersed buildings. Building
    // input is deliberately independent of the per-level forcing switch: an inactive WRFInput
    // level can still supply building_heights to an active finer level.
    [[nodiscard]] bool building_immersed_forcing_resolution (const amrex::Geometry& geom) const noexcept
    {
        const auto len = LengthScaleCellSize(geom);
        return buildings_type == BuildingsType::ImmersedForcing &&
               std::sqrt(len[0] * len[1]) <=
                   amrex::Real(50.0) * (one + amrex::Real(1.e-6));
    }

    // Building forcing, blanking, landmask changes and IBSEB use the same per-level decision.
    [[nodiscard]] bool use_building_immersed_forcing (int lev,
                                                       const amrex::Geometry& geom) const noexcept
    {
        const bool level_enabled = building_if_lev_active.empty() ||
            (lev < static_cast<int>(building_if_lev_active.size()) &&
             building_if_lev_active[lev] != 0);
        return level_enabled && building_immersed_forcing_resolution(geom);
    }

    // Whether a level takes acoustic substeps.  Anelastic, pseudo-incompressible and
    // RK3_NoSubstepping levels do not, so a source term that is asked to be applied in
    // the substeps only is applied on the slow step there instead.
    [[nodiscard]] bool level_substeps (int lev) const noexcept
    {
        return timestepping_type[lev] == TimesteppingType::RK3_ImplicitSubstep;
    }

    // Rayleigh damping of u, v and (rho theta) in the substeps (FastExplicit, FastImplicit)
    [[nodiscard]] bool rayleigh_fast_uvT (int lev) const noexcept
    {
        return level_substeps(lev) &&
               (dampingChoice.rayleigh_damping_type == RayleighDampingType::FastExplicit ||
                dampingChoice.rayleigh_damping_type == RayleighDampingType::FastImplicit);
    }

    // Explicit Rayleigh damping of w in the substeps (FastExplicit only)
    [[nodiscard]] bool rayleigh_fast_w (int lev) const noexcept
    {
        return level_substeps(lev) &&
               dampingChoice.rayleigh_damping_type == RayleighDampingType::FastExplicit;
    }

    // Whether the mesh is one on which a fine level advances the normal momentum on its x- and y-
    // coarse/fine faces itself (ERF_CFFineMomentum.cpp): flat, of constant or stretched dz, without EB
    [[nodiscard]] static bool cf_fine_momentum_mesh () noexcept
    {
        return mesh_type != MeshType::VariableDz &&
               terrain_type != TerrainType::EB &&
               terrain_type != TerrainType::MovingFittedMesh;
    }

    // Whether level lev (> 0) advances the normal momentum on its x- and y- coarse/fine faces
    // itself, with the composite pressure gradient (ERF_CFFineMomentum.cpp): under two-way
    // coupling, on such a mesh, with the level and the one under it fully compressible.  Under
    // one-way coupling there is no composite solution, and the fine level takes the coarse
    // fluxes on those faces (ERF_CFFluxHistory.cpp)
    [[nodiscard]] bool cf_fine_momentum (int lev) const noexcept
    {
        return lev > 0 && lev < static_cast<int>(compressibility_type.size()) &&
               coupling_type == CouplingType::TwoWay &&
               cf_fine_momentum_mesh() &&
               compressibility_type[lev  ] == CompressibilityType::FullyCompressible &&
               compressibility_type[lev-1] == CompressibilityType::FullyCompressible;
    }

    // Whether the vertical pressure gradient on level lev, in the slow and the fast terms, uses
    // the distance between the cell centers z_phys_cc rather than dz.  Always on a mesh other
    // than ConstantDz; on a ConstantDz mesh only where the base state is nested
    // (ERF::build_nested_base_state sets zcc_vertical_metric_lev), since its cell centers are
    // then placed to hold the base state in balance and are no longer dz apart.
    [[nodiscard]] bool zcc_vertical_metric (int lev) const noexcept
    {
        if (mesh_type != MeshType::ConstantDz) { return true; }
        return lev >= 0 && lev < static_cast<int>(zcc_vertical_metric_lev.size()) &&
               zcc_vertical_metric_lev[lev] != 0;
    }
    amrex::Vector<int> zcc_vertical_metric_lev;

    // Implicit Rayleigh damping of w in the substeps (FastImplicit with erf.rayleigh_damp_W).
    // It replaces the explicit w damping, which is then applied on neither step.
    [[nodiscard]] bool rayleigh_implicit_w (int lev) const noexcept
    {
        return level_substeps(lev) && dampingChoice.rayleigh_damp_W &&
               dampingChoice.rayleigh_damping_type == RayleighDampingType::FastImplicit;
    }

    // Implicit Rayleigh damping of w on the slow step (with erf.rayleigh_damp_W), on a level without
    // acoustic substeps: with SlowImplicit, and by default (erf.rayleigh_damping_type not given) on
    // an anelastic or pseudo-incompressible level, whose dt is not limited by the sound speed.  It
    // replaces the explicit w damping of SlowExplicit, which is unstable once
    // rayleigh_dampcoef * dt reaches 2 (RK2) or 2.5 (RK3).
    [[nodiscard]] bool rayleigh_slow_implicit_w (int lev) const noexcept
    {
        if (level_substeps(lev) || !dampingChoice.rayleigh_damp_W) { return false; }
        if (dampingChoice.rayleigh_damping_type == RayleighDampingType::SlowImplicit) { return true; }
        return !dampingChoice.rayleigh_damping_type_given &&
               compressibility_type[lev] != CompressibilityType::FullyCompressible;
    }

    // Canopy drag in the substeps (erf.forest_substep)
    [[nodiscard]] bool forest_fast (int lev) const noexcept
    {
        return level_substeps(lev) && forest_substep;
    }

    // Immersed forcing in the substeps (erf.immersed_forcing_substep)
    [[nodiscard]] bool immersed_forcing_fast (int lev) const noexcept
    {
        return level_substeps(lev) && immersed_forcing_substep;
    }

    /**
     * @brief Query whether any turbulent perturbation mode is enabled on a level.
     * @param lev AMR level index.
     * @return True if source, direct, CPM, or CPM_W perturbations are enabled.
     */
    bool use_perturbation (int lev) const
    {
        return pert_type[lev] == PerturbationType::Source ||
               pert_type[lev] == PerturbationType::Direct ||
               pert_type[lev] == PerturbationType::CPM ||
               pert_type[lev] == PerturbationType::CPM_W;
    }

    /**
     * @brief Query whether direct turbulent perturbations are enabled on a level.
     * @param lev AMR level index.
     * @return True if direct, CPM, or CPM_W perturbations are enabled.
     */
    bool use_direct_perturbation (int lev) const
    {
        return pert_type[lev] == PerturbationType::Direct ||
               pert_type[lev] == PerturbationType::CPM ||
               pert_type[lev] == PerturbationType::CPM_W;
    }

    /**
     * @brief Query whether source-term turbulent perturbations are enabled on a level.
     * @param lev AMR level index.
     * @return True if source perturbations are enabled.
     */
    bool use_source_perturbation (int lev) const
    {
        return pert_type[lev] == PerturbationType::Source;
    }

    /**
     * @brief Query whether vertical-velocity CPM perturbations are enabled on a level.
     * @param lev AMR level index.
     * @return True if CPM_W perturbations are enabled.
     */
    bool use_wvel_perturbation (int lev) const
    {
        return pert_type[lev] == PerturbationType::CPM_W;
    }

    /**
     * @brief Query whether any SHOC-family PBL scheme is active.
     * @return True if native SHOC is active.
     */
    bool uses_shoc_family () const noexcept
    {
        return use_native_shoc;
    }

    /**
     * @brief Query whether a SHOC-family PBL scheme is active on a specific level.
     * @param lev AMR level index. Falls back to the global query only when @c turbChoice is empty.
     * @return True if a SHOC-family PBL scheme is active on level @p lev.
     */
    bool uses_shoc_family (int lev) const
    {
        if (turbChoice.empty()) {
            return uses_shoc_family();
        }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            lev >= 0 && lev < static_cast<int>(turbChoice.size()),
            "SolverChoice::uses_shoc_family(lev): level index out of range");
        return turbChoice[lev].uses_shoc_family();
    }

    /**
     * @brief Whether the dycore treats z as periodic on a level, with no walls at the bottom
     *        and top faces.  Only a level on a flat mesh with uniform dz, without EB or immersed
     *        buildings, that is anelastic, or fully compressible without acoustic substeps, does;
     *        any other run that is periodic in z keeps its walls there.  (The acoustic substeps' implicit
     *        vertical solve cannot be periodic, and init_phys_bcs stops a fully compressible
     *        run that is periodic in z and uses them.)
     * @param z_is_periodic Whether the level's geometry is periodic in z.
     * @param lev The level.
     */
    bool dycore_periodic_z (bool z_is_periodic, int lev) const noexcept
    {
        // The geometric conditions come first: the per-level vectors are read only for a mesh
        //    that can be periodic in z (a SolverChoice built in a unit test may leave them empty)
        if (!z_is_periodic || !periodic_z_mesh()) { return false; }
        if (compressibility_type[lev] == CompressibilityType::Anelastic) { return true; }
        return compressibility_type[lev] == CompressibilityType::FullyCompressible &&
               timestepping_type[lev] == TimesteppingType::RK3_NoSubstepping;
    }

    /**
     * @brief Whether the mesh allows the dycore to treat z as periodic: flat, with uniform dz,
     *        and without immersed buildings (see dycore_periodic_z).
     */
    bool periodic_z_mesh () const noexcept
    {
        return terrain_type == TerrainType::None &&
               mesh_type == MeshType::ConstantDz &&
               buildings_type == BuildingsType::None;
    }

    /**
     * @brief Test whether the host owns momentum diffusion on every level.
     * @return True if ERF dycore does vertical diffusion of momentum on every level.
     */
    bool host_owns_vertical_momentum_diffusion () const noexcept
    {
        if (!turbChoice.empty()) {
            for (const auto& tc : turbChoice) {
                const bool host_owns = tc.uses_native_shoc()
                                     ? shoc_disables_momentum_transport(shoc_momentum_transport)
                                     : !tc.pbl_owns_vertical_mixing();
                if (!host_owns) { return false; }
            }
            return true;
        }
        // MYNN-EDMF's column solve (use_pbl_column_mixing without SHOC) always mixes momentum
        if (!use_native_shoc) { return !use_pbl_column_mixing; }
        return shoc_disables_momentum_transport(shoc_momentum_transport);
    }

    /**
     * @brief Test whether the host owns vertical momentum diffusion on a specific level.
     * @param lev AMR level index. Falls back to the global query only when @c turbChoice is empty.
     * @return True if ERF dycore does vertical diffusion of momentum on level @p lev.
     */
    bool host_owns_vertical_momentum_diffusion (int lev) const
    {
        if (turbChoice.empty()) {
            return host_owns_vertical_momentum_diffusion();
        }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            lev >= 0 && lev < static_cast<int>(turbChoice.size()),
            "SolverChoice::host_owns_vertical_momentum_diffusion(lev): level index out of range");
        if (turbChoice[lev].uses_native_shoc()) {
            return shoc_disables_momentum_transport(shoc_momentum_transport);
        }
        return !turbChoice[lev].pbl_owns_vertical_mixing();
    }

    /**
     * @brief Test whether the host owns scalar diffusion on every level.
     * @return True if ERF dycore does vertical diffusion of scalars on every level.
     */
    bool host_owns_vertical_scalar_diffusion () const noexcept
    {
        if (!turbChoice.empty()) {
            for (const auto& tc : turbChoice) {
                if (tc.pbl_owns_vertical_mixing()) { return false; }
            }
            return true;
        }
        if (!use_native_shoc && !use_pbl_column_mixing) { return true; }
        return false;
    }

    /**
     * @brief Test whether the host owns vertical scalar diffusion on a specific level.
     * @param lev AMR level index. Falls back to the global query only when @c turbChoice is empty.
     * @return True if ERF dycore does vertical diffusion of scalars on level @p lev.
     */
    bool host_owns_vertical_scalar_diffusion (int lev) const
    {
        if (turbChoice.empty()) {
            return host_owns_vertical_scalar_diffusion();
        }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            lev >= 0 && lev < static_cast<int>(turbChoice.size()),
            "SolverChoice::host_owns_vertical_scalar_diffusion(lev): level index out of range");
        return !turbChoice[lev].pbl_owns_vertical_mixing();
    }

    /**
     * @brief Query whether vertical thermal diffusion is solved implicitly on level @p lev.
     */
    bool do_implicit_thermal_diffusion (int lev) const
    {
        return implicit_thermal_diffusion && host_owns_vertical_scalar_diffusion(lev);
    }

    /**
     * @brief Query whether vertical moisture diffusion is solved implicitly on level @p lev.
     */
    bool do_implicit_moisture_diffusion (int lev) const
    {
        return implicit_moisture_diffusion && host_owns_vertical_scalar_diffusion(lev);
    }

    /**
     * @brief Whether two-way coupling exchanges (rho KE) between levels @p crse_lev and crse_lev+1.
     *
     * (rho KE) is a prognostic variable of a level only if that level's closure carries it (use_tke, per
     * level); otherwise it stays as it was initialized.  The finer level is averaged down onto the
     * coarser one only if both carry it.
     */
    bool couples_ke (int crse_lev) const
    {
        return turbChoice[crse_lev].use_tke && turbChoice[crse_lev+1].use_tke;
    }

    /**
     * @brief Whether the (rho KE) fluxes of levels @p crse_lev and crse_lev+1 go to the flux register between them.
     *
     * The reflux replaces the coarser level's flux by the finer one's, so both must be fluxes of the
     * same processes: both levels carry (rho KE), and both or neither advect it (advect_tke).
     */
    bool refluxes_ke (int crse_lev) const
    {
        return couples_ke(crse_lev) && (turbChoice[crse_lev].advect_tke == turbChoice[crse_lev+1].advect_tke);
    }

    /**
     * @brief Query whether vertical TKE/KE diffusion is solved implicitly on level @p lev.
     */
    bool do_implicit_ke_diffusion (int lev) const
    {
        return implicit_ke_diffusion && host_owns_vertical_scalar_diffusion(lev);
    }

    /**
     * @brief Query whether vertical momentum diffusion is solved implicitly on level @p lev.
     */
    bool do_implicit_momentum_diffusion (int lev) const
    {
        return implicit_momentum_diffusion && host_owns_vertical_momentum_diffusion(lev);
    }

    /**
     * @brief Query whether the active PBL scheme suppresses microphysics condensation.
     * @return True when the active PBL scheme owns condensation handling.
     */
    bool pbl_suppresses_microphysics_condensation () const noexcept
    {
        return uses_shoc_family();
    }

    /**
     * @brief Query whether the PBL scheme on a specific level suppresses microphysics condensation.
     * @param lev AMR level index. Falls back to the global query only when @c turbChoice is empty.
     * @return True when the PBL scheme on level @p lev owns condensation handling.
     */
    bool pbl_suppresses_microphysics_condensation (int lev) const
    {
        if (turbChoice.empty()) {
            return pbl_suppresses_microphysics_condensation();
        }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            lev >= 0 && lev < static_cast<int>(turbChoice.size()),
            "SolverChoice::pbl_suppresses_microphysics_condensation(lev): level index out of range");
        return turbChoice[lev].pbl_suppresses_microphysics_condensation();
    }

    /**
     * @brief Query whether any level uses a turbulent perturbation mode.
     * @return True if at least one configured level has source, direct, CPM, or CPM_W perturbations.
     */
    bool any_perturbation () const
    {
        for (const auto& type : pert_type) {
            if (type == PerturbationType::Source ||
                type == PerturbationType::Direct ||
                type == PerturbationType::CPM ||
                type == PerturbationType::CPM_W) {
                return true;
            }
        }
        return false;
    }

    // Prefer a PBL scheme's height even when the immediate parent is LES.
    // An all-LES hierarchy instead uses the nearest LES surface-layer diagnostic.
    int perturbation_pblh_level (int lev) const
    {
        for (int source = lev-1; source >= 0; --source) {
            if (turbChoice[source].pbl_type != PBLType::None) { return source; }
        }
        for (int source = lev-1; source >= 0; --source) {
            const auto& tc = turbChoice[source];
            if (tc.les_type != LESType::None && !tc.smag2d) { return source; }
        }
        return -1;
    }

    // Type of perturbation
    amrex::Vector<PerturbationType> pert_type;
    bool perturbation_auto{false};
    amrex::Real perturbation_auto_period{amrex::Real(600.0)}; // seconds between parent-based updates
    amrex::Real perturbation_auto_pbl_fraction{amrex::Real(0.9)};

    // Numerical diffusion
    bool use_num_diff{false};
    amrex::Real num_diff_coeff{zero};

    CouplingType coupling_type;
    MoistureType moisture_type;
    int sbm_nbins{4};
    int sbm_moment_mode{1};
    int sbm_cloud_rain_split{-1};
    bool sbm_amr_qualification_test{false};
    bool sbm_amr_qualification_expect_zero_flow{false};
    bool sbm_amr_qualification_expect_split{false};
    bool sbm_amr_qualification_expect_empty_fine_rank{false};
    bool sbm_amr_qualification_unique_profile{false};
    bool sbm_amr_qualification_parent_store_fault{false};
    bool sbm_amr_qualification_regrid{false};
    bool sbm_amr_qualification_regrid_reject_fault{false};
    bool sbm_amr_qualification_uniform_ratio{false};
    bool sbm_test_native_qc_write_fault{false};
    bool sbm_test_donor_cfl_fault{false};
    bool sbm_budget_check{false};
    amrex::Vector<amrex::Real> sbm_edges;
    amrex::Vector<amrex::Real> sbm_pivots;
    amrex::Vector<amrex::Real> sbm_fixture_initial_state;
    // The fixture state of cells whose center lies in the upper half of the x domain
    amrex::Vector<amrex::Real> sbm_fixture_initial_state_xhi;
    std::string sbm_particle_mixing{"None"};
    amrex::Real sbm_particle_mixing_kh{0};
    amrex::Real sbm_particle_mixing_kv{0};
    // Qualification only: particle mixing on a terrain-fitted mesh, which has
    // not passed its release gates.
    bool sbm_particle_mixing_terrain_qualification{false};
    WindFarmType windfarm_type;
    WindFarmLocType windfarm_loc_type;
    LandSurfaceType lsm_type;
    UrbanType urban_type;
    amrex::Vector<int> urban_enabled_lev;
    RadiationType rad_type;

    /** @brief True for the models that run through the IRadiation interface
     *  (RRTMGP, Simple); the two-stream model has its own class. */
    [[nodiscard]] bool rad_uses_interface () const {
        return (rad_type == RadiationType::RRTMGP) || (rad_type == RadiationType::Simple);
    }

    /**
     * The topographic correction (erf.topo_shading, erf.slope_rad) shades the force-restore
     * ground (erf.radiation.seb_*) rather than a land-surface model's forcing: the ground is
     * on and no land-surface model takes the radiation. With SLM or Noah-MP the land model gets
     * the corrected forcing (rad_feeds_lsm()); a force-restore ground beside it on the
     * two-stream sweep's shortwave (seb_use_radiation_fluxes) is not corrected.
     */
    [[nodiscard]] bool topo_shades_seb_ground () const {
        return topographicChoice.active() && lsm_type == LandSurfaceType::None &&
               radChoice.seb_radiation_selected() && radChoice.seb_enable;
    }

    /** @brief True when the radiation model's outputs feed the land model
     *  (downwelling shortwave, downwelling longwave, solar zenith angle). RRTMGP
     *  writes them for any land model through lsm_output_ptrs; the two-stream
     *  model writes broadband forcing for Noah-MP and partitions its direct and
     *  diffuse shortwave into visible / near-infrared forcing for SLM. Both register
     *  the outputs in ERF::init_stuff and write them in ERF::advance_radiation;
     *  every site that encodes that rule must use this predicate so wiring
     *  another model in (e.g. Simple, which already runs through the interface)
     *  is one edit. */
    [[nodiscard]] bool rad_feeds_lsm () const {
        return (rad_type == RadiationType::RRTMGP) ||
               (rad_type == RadiationType::TwoStream &&
                (lsm_type == LandSurfaceType::NOAHMP || lsm_type == LandSurfaceType::SLM));
    }

    // Does an external ocean coupler supply SST? See the query in init_params.
    bool use_coupled_sst = false;
    // Does an external ocean coupler supply the surface current? See the query in init_params.
    bool use_coupled_currents = false;

    ABLDriverType abl_driver_type;
    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> abl_pressure_grad;
    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> abl_geo_forcing;
    std::string abl_geo_wind_table;
    bool have_geo_wind_profile {false};

    bool variable_coriolis{false};

    int ave_plane {2};

    // Microphysics params
    MoistureComponentIndices moisture_indices;

    bool moisture_tight_coupling {false};
    bool lagged_mp_heating {false};

    std::string windfarm_loc_table, windfarm_spec_table, windfarm_spec_table_extra;
    std::string windfarm_blade_table, windfarm_airfoil_tables;
    amrex::Real sampling_distance_by_D = -one;
    amrex::Real turb_disk_angle  = -one;
    amrex::Real windfarm_x_shift = -one;
    amrex::Real windfarm_y_shift = -one;

    // Nudging factor for bdy sponging : F1 = 1/(nudge_factor * dt)
    amrex::Real bdy_nudge_factor = amrex::Real(10.0);

    // Use density reconstructed from standard WRF lateral boundary data.
    bool use_wrf_bdy_density = true;

    // Density-specific Davies factor; non-positive means use bdy_nudge_factor.
    amrex::Real bdy_rho_nudge_factor = amrex::Real(-1.0);

    // Which approach to nudging the moist variables in the boundary region?
    int bdy_moist_nudge_type = 1;

    // Average the input z-face heights onto the nodes, or reconstruct the surface (and how)?
    NodalTerrainReconstruction terrain_reconstruction {NodalTerrainReconstruction::Lim4};

    // When the ERF mesh is reconstructed rather than taken from the file
    // (terrain_reconstruction != Average), build zlevels_stag from the domain-mean
    // layer-thickness profile of the wrfinput file.  Set false to recover the older
    // construction: a single geometric stretch whose first layer is the thickest first
    // layer in the file and whose ratio is solved for so the column reaches z_top.
    bool wrfinput_zlevels_from_file {true};

    // Interpolate atmospheric state from coarse when creating finer level at later time?
    bool interp_atmos_from_coarse {false};

    // Use forest canopy model?
    bool do_forest_drag {false};

    // Fixed-leaf-temperature canopy heat exchange (disabled by default)
    bool        forest_biophysics       {false};
    bool        forest_biophysics_heat  {false};
    amrex::Real forest_leaf_theta_fixed {-one};
    // Canopy terms of the k-eqn RANS model (ERF_CanopyTurbStruct.H)
    CanopyTurbulence canopyTurb;

    // Enforce constant mass flux?
    amrex::Real const_massflux_u = zero;
    amrex::Real const_massflux_v = zero;
    amrex::Real const_massflux_tau = one;
    amrex::Real const_massflux_layer_lo = amrex::Real(-bogus_large_value);
    amrex::Real const_massflux_layer_hi = amrex::Real( bogus_large_value);
    int massflux_klo {0}; // these are updated in ERF.cpp
    int massflux_khi {0};

    std::string custom_binary_boundary_data_dir, custom_binary_surface_data_dir;
    amrex::Real custom_binary_data_interval_in_hrs = -one;
    bool custom_binary_lateral_forcing = false;
    bool custom_binary_surface_forcing = false;
    amrex::Real custom_binary_lateral_sponge_strength = -one, custom_binary_lateral_sponge_length = -one;
    amrex::Real custom_binary_zhi_sponge_strength = -one, custom_binary_zhi_sponge_length = -one;
    bool custom_binary_zhi_sponge_damping = false;
    std::string custom_binary_mask_check = "abort";

    bool io_hurricane_eye_tracker = false;
    amrex::Real hurricane_eye_latitude = -1e10, hurricane_eye_longitude = -1e10;

    bool is_init_for_ensemble = false;
    int n_ensemble = -1;
    amrex::Real ens_pert_cor_L = -1.0;
    amrex::Real ens_pert_cor_Lx = -1.0;
    amrex::Real ens_pert_cor_Ly = -1.0;
    amrex::Real ens_pert_cor_Lz = -1.0;
    amrex::Real ens_pert_std_rho   = 0.0;
    amrex::Real ens_pert_std_theta = 0.0;
    amrex::Real ens_pert_std_u     = 0.0;
    amrex::Real ens_pert_std_v     = 0.0;
    amrex::Real ens_pert_std_w     = 0.0;
    amrex::Real ens_pert_std_qv    = 0.0;
    amrex::Real ens_pert_std_qc    = 0.0;
    amrex::Real ens_pert_std_qrain = 0.0;
    std::string coarse_bckgnd_data_file;
};

/**
 * @var SolverChoice::init_type
 * @brief Initial-condition source selected for the run.
 * @var SolverChoice::sounding_type
 * @brief Interpretation used for input sounding profiles.
 * @var SolverChoice::terrain_type
 * @brief Terrain or immersed-boundary representation.
 * @var SolverChoice::flat_terrain
 * @brief Permit fixed-index planar averages after validating a flat fitted mesh.
 * @var SolverChoice::buildings_type
 * @brief Building representation.
 * @var SolverChoice::buildings_fc_factories
 * @brief Use native face-centered EB factories for immersed buildings with no terrain or a static fitted mesh.
 * @var SolverChoice::building_if_lev_active
 * @brief Per-level switches for immersed-building blanking, forcing and surface energy balance.
 * @var SolverChoice::use_real_bcs
 * @brief Whether real-data lateral boundary conditions are used.
 * @var SolverChoice::mesh_type
 * @brief Vertical mesh representation.
 * @var SolverChoice::advChoice
 * @brief Advection-related options.
 * @var SolverChoice::diffChoice
 * @brief Diffusion-related options.
 * @var SolverChoice::dampingChoice
 * @brief Damping-related options.
 * @var SolverChoice::spongeChoice
 * @brief Sponge-layer options.
 * @var SolverChoice::turbChoice
 * @brief Turbulence options for each AMR level.
 * @var SolverChoice::ebChoice
 * @brief Embedded-boundary options.
 * @var SolverChoice::force_stage1_single_substep
 * @brief Flag forcing a single substep in the first RK stage.
 * @var SolverChoice::substep_verlet
 * @brief Whether the substeps open and close each RK stage with a half kick of the x- and y-momenta (velocity Verlet).
 * @var SolverChoice::compressibility_type
 * @brief Per-level compressibility (FullyCompressible, Anelastic or PseudoIncompressible).
 * @var SolverChoice::timestepping_type
 * @brief Per-level time integrator (RK3_ImplicitSubstep, RK3_NoSubstepping, RK2 or MidPoint).
 * @var SolverChoice::fixed_density
 * @brief Per-level flag selecting fixed-density treatment; always 1 at an anelastic level and 0 at a pseudo-incompressible level.
 * @var SolverChoice::project_initial_velocity
 * @brief Per-level flag for projecting the initial velocity.
 * @var SolverChoice::buoyancy_type
 * @brief Per-level buoyancy formulation selector.
 * @var SolverChoice::is_land
 * @brief Per-level land/water selector.
 * @var SolverChoice::substepping_diag
 * @brief Whether to emit extra CFL diagnostics for compressible substepping.
 * @var SolverChoice::advance_atmosphere
 * @brief Whether a step advances the atmosphere (erf.advance_atmosphere); false holds its state.
 * @var SolverChoice::beta_s
 * @brief Time off-centering coefficient for forward weighting.
 * @var SolverChoice::beta_s_input
 * @brief erf.beta_s as given in the inputs, before any raise to the terrain's stability limit.
 * @var SolverChoice::use_variable_beta_s
 * @brief Whether beta_s varies on the w-faces with the terrain slope and acoustic Courant number.
 * @var SolverChoice::auto_raise_beta_s
 * @brief Whether beta_s may be raised to the terrain's stability limit (erf.use_variable_beta_s is not set in the inputs).
 * @var SolverChoice::beta_s_lambda
 * @brief Target maximum acoustic amplification factor per substep of the variable and raised beta_s.
 * @var SolverChoice::beta_d
 * @brief Divergence damping coefficient used in the acoustic substepping.
 * @var SolverChoice::vert_implicit_fac
 * @brief Per-level, per-stage implicit vertical diffusion factors.
 * @var SolverChoice::implicit_thermal_diffusion
 * @brief Whether implicit vertical thermal diffusion is included.
 * @var SolverChoice::implicit_moisture_diffusion
 * @brief Whether implicit vertical moisture diffusion is included.
 * @var SolverChoice::implicit_ke_diffusion
 * @brief Whether implicit vertical TKE diffusion is included.
 * @var SolverChoice::implicit_momentum_diffusion
 * @brief Whether implicit vertical momentum diffusion is included.
 * @var SolverChoice::implicit_before_substep
 * @brief Whether implicit diffusion is applied before acoustic substepping.
 * @var SolverChoice::implicit_terrain_metric
 * @brief Whether the compact terrain-metric part of the vertical diffusion is solved implicitly.
 * @var SolverChoice::ncorr
 * @brief Number of projection correction iterations.
 * @var SolverChoice::terrain_poisson_solver
 * @brief Projection solver on a terrain-fitted mesh: gmres_fft (default), mlmg or gmres_mlmg.
 * @var SolverChoice::poisson_abstol
 * @brief Absolute tolerance for the Poisson solve.
 * @var SolverChoice::poisson_reltol
 * @brief Relative tolerance for the Poisson solve.
 * @var SolverChoice::test_mapfactor
 * @brief Whether to use test map scale factors.
 * @var SolverChoice::test_mapfactor_amp
 * @brief Amplitude of the spatially varying test map scale factors on level 0 (0: not used).
 * @var SolverChoice::gradp_type
 * @brief Terrain-fitted horizontal pressure-gradient formulation.
 * @var SolverChoice::gradp_2nd_order_bndry
 * @brief Whether ChainRule takes dp/dz at the bottom and top from a second-order one-sided difference.
 * @var SolverChoice::use_pert_pres_gradient
 * @brief Whether momentum equations use perturbational pressure gradients.
 * @var SolverChoice::use_gravity
 * @brief Whether gravitational forcing is enabled.
 * @var SolverChoice::use_coriolis
 * @brief Whether Coriolis forcing is enabled.
 * @var SolverChoice::coriolis_3d
 * @brief Whether the three-dimensional Coriolis terms are included.
 * @var SolverChoice::four_stream_radiation
 * @brief Whether the four-stream radiation approximation is enabled.
 * @var SolverChoice::immersed_forcing_substep
 * @brief Whether immersed-forcing source terms are applied only during substeps.
 * @var SolverChoice::forest_substep
 * @brief Whether canopy source terms are applied only during substeps.
 * @var SolverChoice::if_Cd_momentum
 * @brief Immersed-forcing drag coefficient for momentum.
 * @var SolverChoice::if_Cd_scalar
 * @brief Immersed-forcing drag coefficient for scalars.
 * @var SolverChoice::if_z0
 * @brief Immersed-forcing roughness length [m].
 * @var SolverChoice::if_surf_temp_flux
 * @brief Immersed-forcing surface temperature flux [K m/s].
 * @var SolverChoice::if_init_surf_temp
 * @brief Initial immersed-forcing surface temperature [K].
 * @var SolverChoice::if_fraction_stress
 * @brief erf.if_wall_form = fraction_stress: the wall stress of ERF_ImmersedWallCell.H in the wall
 *        cell of each column, with the wall face closed to diffusion; false is the legacy MOST
 *        relaxation at fixed 0.5/1.5 dz (the default, unchanged).
 * @var SolverChoice::if_wall_face_spacing
 * @brief Spacing the face above the fraction-stress wall cell differences over: 0 the cell
 *        height, 1 the centroid spacing, 2 (default) the log spacing (ib_wall::face_above_factor).
 * @var SolverChoice::if_wall_tke
 * @brief Hold the k-eqn TKE of the fraction-stress wall cell at its flat-ground wall value
 *        (ib_wall::wall_tke), as erf.dirichlet_k does over flat ground.
 * @var SolverChoice::if_wall_tke_time_factor
 * @brief 1 (the default) pins the wall cell after every stage and in the implicit TKE solve;
 *        a larger value relaxes toward the wall value as a source over that many steps.
 * @var SolverChoice::if_flat_wall_dissipation
 * @brief Partial fraction-stress wall cells dissipate TKE with the length scale of flat ground's
 *        first cell; on by default with the fraction-stress law.
 * @var SolverChoice::if_surf_heating_rate
 * @brief Immersed-forcing surface heating rate [K/hr].
 * @var SolverChoice::if_Olen_in
 * @brief Input Obukhov length for immersed-forcing MOST [m].
 * @var SolverChoice::if_use_most
 * @brief Whether immersed-forcing MOST is enabled.
 * @var SolverChoice::if_average_down
 * @brief Cell average down over immersed-forcing levels: "plain" (the default, the plain cell
 *        average) or "fluid_mass" (the fine cells weighted by their fluid mass, coarse cells solid
 *        on their own level kept; see if_average_down in ERF_Utils.H).
 * @var SolverChoice::if_cf_mismatch_warning
 * @brief Spread of the fine solid fractions under a coarse cell along a lateral coarse/fine face
 *        at or above which the start-up warning counts the cell (the levels describe the surface
 *        differently there); 0 turns the check off.
 * @var SolverChoice::if_building_edge_ncells
 * @brief Number of fine cells at immersed-building patch lateral edges where blanking is zero;
 *        0 disables the buffer. Applies to coarse/fine and nonperiodic physical edges.
 * @var SolverChoice::cf_loglaw_fill
 * @brief Share the flux of the first coarse face above a wall among its fine sub-faces at the
 *        lateral coarse/fine faces by ln(1 + z/z0) at their heights above the wall, instead of the
 *        linear interpolation; the immersed surface or a surface-layer bottom, constant dz.
 * @var SolverChoice::cf_loglaw_z0
 * @brief Roughness length [m] of that share; by default erf.if_z0 with immersed forcing, else
 *        the inputs' erf.most.z0 or erf.zlo.most.z0 (0.1 m when neither is given).
 * @var SolverChoice::if_small_volfrac
 * @brief Immersed-forcing solid fraction below which a cell or face counts as fluid; read from
 *        eb2.small_volfrac (default 0.005), the same value the EB build uses.
 * @var SolverChoice::if_snap_partial_cells
 * When true, the immersed forcing reads the blanking snapped to solid (1) or
 * fluid (0) at half, so a building from a height map becomes the same
 * staircase of whole cells an exact box is: the wall law (and the thermal
 * conditions) sit on the boundary solid cells, roofs included, the drag on
 * the interior cells, and nothing on the sliver cells of the reader's
 * one-cell ramp (1-20 percent solid at the corners), on which the raw
 * fractions make the wall law and the drag disagree and grow a vertical
 * checkerboard over hours. The staircase puts full-strength forcing on every
 * wall face, so the switch also selects the point-implicit drag form
 * (if_implicit_drag), without which the explicit rate at rims and corners
 * drives the density negative within seconds. The momentum kernels take the
 * blanking of a face from the two cells it joins (solid if either is), so
 * the staircase is the same with and without the face-centered blanking of
 * the build; a face between a solid and a fluid cell is wall-normal and gets
 * the interior drag toward zero (no penetration) whichever row it lies in,
 * and a face between two solid cells the roof or wall law of its row (with
 * the full log-law target; the partial-cell weight of the target is not
 * applied) or the interior drag. Buildings only (erf.buildings_type = ImmersedForcing): the
 * terrain kernels keep the raw fractions, whose wall law is weighted by the
 * fluid fraction of the face. Default false, the raw fractions, for backward
 * compatibility (on an exact box a boundary cell then carries the wall law
 * and the interior drag together, and the roof only the drag); set it for
 * height-map buildings.
 * @var SolverChoice::if_stability_correction
 * @brief Whether the immersed-forcing wall law applies the MOST similarity functions, in the momentum and the
 * temperature kernels alike (off: the log law; a prescribed flux or Obukhov length still sets theta*).
 * @var SolverChoice::if_ws_floor
 * @brief Wind-speed floor [m/s] in the per-step change limit of the building wall-law forcing.
 * @var SolverChoice::if_damp_alpha
 * @brief Immersed-forcing damping coefficient.
 * @var SolverChoice::if_stability_wind_floor
 * @brief Wind-speed floor [m/s] behind the friction velocity of the wall law's stability estimate (0: none).
 * @var SolverChoice::if_psi_cap_factor
 * @brief Cap on psi_m in the immersed momentum wall law as a fraction of ln(z/z0) (1: none).
 * @var SolverChoice::use_lagged_delta_rt
 * @brief Whether to use lagged delta terms for moving terrain.
 * @var SolverChoice::gravity
 * @brief Effective gravitational acceleration.
 * @var SolverChoice::c_p
 * @brief Specific heat at constant pressure for dry air [J/(kg-K)].
 * @var SolverChoice::rdOcp
 * @brief Ratio of dry-air gas constant to c_p.
 * @var SolverChoice::grid_stretching_ratio
 * @brief Vertical grid stretching ratio.
 * @var SolverChoice::dz0
 * @brief Initial vertical grid spacing for stretched-grid setup.
 * @var SolverChoice::coriolis_factor
 * @brief Twice the planetary rotation rate used for Coriolis forcing.
 * @var SolverChoice::cosphi
 * @brief Cosine of the latitude used for Coriolis forcing.
 * @var SolverChoice::sinphi
 * @brief Sine of the latitude used for Coriolis forcing.
 * @var SolverChoice::custom_rhotheta_forcing
 * @brief Whether custom rho-theta forcing is enabled.
 * @var SolverChoice::custom_rhotheta_forcing_after_step
 * @brief Whether the custom rho-theta forcing is applied once after the dycore, at fixed rho.
 * @var SolverChoice::custom_moisture_forcing
 * @brief Whether custom moisture forcing is enabled.
 * @var SolverChoice::custom_w_subsidence
 * @brief Whether custom vertical subsidence is enabled.
 * @var SolverChoice::do_theta_advection
 * @brief Whether custom vertical subsidence is applied to rho-theta.
 * @var SolverChoice::do_mom_advection
 * @brief Whether custom vertical subsidence is applied to momentum.
 * @var SolverChoice::custom_geostrophic_profile
 * @brief Whether a custom geostrophic wind profile is used.
 * @var SolverChoice::custom_forcing_prim_vars
 * @brief Whether custom forcing operates on primitive variables.
 * @var SolverChoice::spatial_rhotheta_forcing
 * @brief Whether spatially varying rho-theta forcing is enabled.
 * @var SolverChoice::spatial_moisture_forcing
 * @brief Whether spatially varying moisture forcing is enabled.
 * @var SolverChoice::nudging_from_input_sounding
 * @brief Whether solution fields are nudged toward input sounding data.
 * @var SolverChoice::nudging_from_observations
 * @brief Whether solution fields are nudged toward observations at stations.
 * @var SolverChoice::use_rotate_surface_flux
 * @brief Whether MOST surface fluxes are rotated with terrain.
 * @var SolverChoice::use_native_shoc
 * @brief Whether any level uses the native SHOC PBL scheme.
 * @var SolverChoice::transport_scalar
 * @brief Whether the passive scalar component is transported.
 * @var SolverChoice::combine_scalar_fluxes
 * @brief Whether the slow scalars are advected and diffused with one combined flux per face.
 * @var SolverChoice::time_avg_vel
 * @brief Whether time-averaged velocity fields are output.
 * @var SolverChoice::pert_type
 * @brief Turbulent perturbation type for each AMR level.
 * @var SolverChoice::perturbation_auto
 * @brief Select LES nests, using parent winds and a PBL ancestor's height,
 * or the nearest LES ancestor's diagnostic when no PBL scheme is present.
 * Defaults to true for WRFInput and Metgrid initialization, false otherwise.
 * @var SolverChoice::perturbation_auto_period
 * @brief Seconds between automatic parent-wind and PBL-height updates.
 * @var SolverChoice::perturbation_auto_pbl_fraction
 * @brief Fraction of the selected ancestor's PBL height occupied by perturbations.
 * @var SolverChoice::use_num_diff
 * @brief Whether sixth-order numerical diffusion is enabled.
 * @var SolverChoice::num_diff_coeff
 * @brief Numerical diffusion coefficient after input scaling.
 * @var SolverChoice::coupling_type
 * @brief Multilevel coupling strategy.
 * @var SolverChoice::moisture_type
 * @brief Moisture or microphysics model.
 * @var SolverChoice::windfarm_type
 * @brief Wind-farm model.
 * @var SolverChoice::windfarm_loc_type
 * @brief Coordinate system for wind-farm turbine locations.
 * @var SolverChoice::lsm_type
 * @brief Land-surface model.
 * @var SolverChoice::rad_type
 * @brief Radiation model.
 * @var SolverChoice::abl_driver_type
 * @brief Atmospheric boundary-layer driver type.
 * @var SolverChoice::abl_pressure_grad
 * @brief Applied ABL pressure-gradient forcing vector.
 * @var SolverChoice::abl_geo_forcing
 * @brief Applied geostrophic-wind forcing vector.
 * @var SolverChoice::abl_geo_wind_table
 * @brief Path to a time-varying geostrophic wind table.
 * @var SolverChoice::have_geo_wind_profile
 * @brief Whether a geostrophic wind profile has been configured.
 * @var SolverChoice::variable_coriolis
 * @brief Whether spatially varying Coriolis forcing is enabled.
 * @var SolverChoice::ave_plane
 * @brief Averaging plane index used by diagnostics.
 * @var SolverChoice::moisture_indices
 * @brief Index map of the moisture data carried by the active scheme: conserved-state
 *        components for the species and qmoist slots for the moist diagnostics.
 * @var SolverChoice::moisture_tight_coupling
 * @brief Whether moisture updates use tight coupling.
 * @var SolverChoice::lagged_mp_heating
 * @brief Whether the last step's microphysical heating is applied through the RK stages and
 *        acoustic substeps and removed again before the microphysics (WRF's h_diabatic).
 * @var SolverChoice::windfarm_loc_table
 * @brief Wind-farm location table path.
 * @var SolverChoice::windfarm_spec_table
 * @brief Wind-farm turbine specification table path.
 * @var SolverChoice::windfarm_spec_table_extra
 * @brief Additional wind-farm turbine specification table path.
 * @var SolverChoice::windfarm_blade_table
 * @brief Wind-farm blade table path.
 * @var SolverChoice::windfarm_airfoil_tables
 * @brief Wind-farm airfoil table paths.
 * @var SolverChoice::sampling_distance_by_D
 * @brief Turbine inflow sampling distance normalized by rotor diameter.
 * @var SolverChoice::turb_disk_angle
 * @brief Turbine disk angle from the x axis [deg].
 * @var SolverChoice::windfarm_x_shift
 * @brief Wind-farm x-coordinate shift.
 * @var SolverChoice::windfarm_y_shift
 * @brief Wind-farm y-coordinate shift.
 * @var SolverChoice::bdy_nudge_factor
 * @brief Boundary sponge nudging factor.
 * @var SolverChoice::bdy_moist_nudge_type
 * @brief Moist-variable nudging strategy in boundary regions.
 * @var SolverChoice::do_forest_drag
 * @brief Whether forest canopy drag is enabled.
 * @var SolverChoice::const_massflux_u
 * @brief Target constant mass flux in the x direction.
 * @var SolverChoice::const_massflux_v
 * @brief Target constant mass flux in the y direction.
 * @var SolverChoice::const_massflux_tau
 * @brief Relaxation time scale for constant-mass-flux forcing.
 * @var SolverChoice::const_massflux_layer_lo
 * @brief Lower height of the constant-mass-flux forcing layer.
 * @var SolverChoice::const_massflux_layer_hi
 * @brief Upper height of the constant-mass-flux forcing layer.
 * @var SolverChoice::massflux_klo
 * @brief Lower vertical index for constant-mass-flux forcing.
 * @var SolverChoice::massflux_khi
 * @brief Upper vertical index for constant-mass-flux forcing.
 * @var SolverChoice::custom_binary_boundary_data_dir
 * @brief Directory containing lateral-forcing data (custom binary files).
 * @var SolverChoice::custom_binary_surface_data_dir
 * @brief Directory containing surface data (custom binary files).
 * @var SolverChoice::custom_binary_data_interval_in_hrs
 * @brief Time interval between custom binary data files [hr].
 * @var SolverChoice::custom_binary_lateral_forcing
 * @brief Whether lateral forcing from custom binary files is enabled.
 * @var SolverChoice::custom_binary_surface_forcing
 * @brief Whether the surface layer takes the SST and land mask of the custom binary surface files.
 * @var SolverChoice::custom_binary_lateral_sponge_strength
 * @brief Strength of the lateral sponge toward the custom binary data.
 * @var SolverChoice::custom_binary_lateral_sponge_length
 * @brief Length of the lateral sponge toward the custom binary data.
 * @var SolverChoice::custom_binary_zhi_sponge_strength
 * @brief Strength of the upper sponge of custom binary forcing.
 * @var SolverChoice::custom_binary_zhi_sponge_length
 * @brief Length of the upper sponge of custom binary forcing.
 * @var SolverChoice::custom_binary_zhi_sponge_damping
 * @brief Whether upper sponge damping of custom binary forcing is enabled.
 * @var SolverChoice::custom_binary_mask_check
 * @brief What a disagreement between the run's own land mask and the custom binary surface files' does: abort, warn or off.
 * @var SolverChoice::io_hurricane_eye_tracker
 * @brief Whether hurricane-eye tracking output is enabled.
 * @var SolverChoice::hurricane_eye_latitude
 * @brief Initial hurricane-eye latitude.
 * @var SolverChoice::hurricane_eye_longitude
 * @brief Initial hurricane-eye longitude.
 * @var SolverChoice::is_init_for_ensemble
 * @brief Whether initialization is for an ensemble simulation.
 * @var SolverChoice::n_ensemble
 * @brief Number of ensemble members.
 * @var SolverChoice::ens_pert_cor_L
 * @brief Correlation length [m] of the ensemble perturbations in every direction that has no value of its own.
 * @var SolverChoice::ens_pert_cor_Lx
 * @brief Correlation length [m] of the ensemble perturbations in the x-direction; covariance exp(-d^2/(2 L^2)).
 * @var SolverChoice::ens_pert_cor_Ly
 * @brief Correlation length [m] of the ensemble perturbations in the y-direction; covariance exp(-d^2/(2 L^2)).
 * @var SolverChoice::ens_pert_cor_Lz
 * @brief Correlation length [m] of the ensemble perturbations in the z-direction; covariance exp(-d^2/(2 L^2)).
 * @var SolverChoice::ens_pert_std_rho
 * @brief Standard deviation of the ensemble perturbation of density [kg/m3]; 0 means not perturbed.
 * @var SolverChoice::ens_pert_std_theta
 * @brief Standard deviation of the ensemble perturbation of potential temperature [K]; 0 means not perturbed.
 * @var SolverChoice::ens_pert_std_u
 * @brief Standard deviation of the ensemble perturbation of x-velocity [m/s]; 0 means not perturbed.
 * @var SolverChoice::ens_pert_std_v
 * @brief Standard deviation of the ensemble perturbation of y-velocity [m/s]; 0 means not perturbed.
 * @var SolverChoice::ens_pert_std_w
 * @brief Standard deviation of the ensemble perturbation of z-velocity [m/s]; 0 means not perturbed.
 * @var SolverChoice::ens_pert_std_qv
 * @brief Standard deviation of the ensemble perturbation of water vapor [kg/kg]; 0 means not perturbed.
 * @var SolverChoice::ens_pert_std_qc
 * @brief Standard deviation of the ensemble perturbation of cloud water [kg/kg]; 0 means not perturbed.
 * @var SolverChoice::ens_pert_std_qrain
 * @brief Standard deviation of the ensemble perturbation of rain water [kg/kg]; 0 means not perturbed.
 * @var SolverChoice::coarse_bckgnd_data_file
 * @brief Coarse background data file used for ensemble initialization.
 */
#endif
