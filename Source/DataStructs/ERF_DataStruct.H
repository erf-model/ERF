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
    void init_params (int max_level, std::string pp_prefix)
    {
        amrex::ParmParse pp(pp_prefix);

        bool bogus_bool;
        if (pp.query("use_terrain",bogus_bool) > 0)  {
            amrex::Error("The input use_terrain is deprecated.  Set terrain_type instead.");
        }

        if (pp.query("use_moist_background",bogus_bool) > 0)  {
            amrex::Error("The input use_moist_background is deprecated.  Set init_type = MoistBaseState instead.");
        }

        // Do we set map scale factors to myhalf instead of 1 for testing?
        pp.queryAdd("test_mapfactor", test_mapfactor);

        // For testing: if nonzero, the map scale factors on level 0 vary smoothly in space,
        // m = 1 + test_mapfactor_amp sin(2 pi x / Lx) cos(2 pi y / Ly), as if read from an init file
        // there; finer levels take theirs from the coarser level, as a level without a file does
        pp.queryAdd("test_mapfactor_amp", test_mapfactor_amp);
        if (test_mapfactor && test_mapfactor_amp != amrex::Real(0)) {
            amrex::Abort("erf.test_mapfactor and erf.test_mapfactor_amp cannot be used together");
        }

        // Which horizontal pressure gradient formulation to use with terrain fitted coords?
        //    (see GradpType).  HydrostaticHybrid always uses the perturbational pressure,
        //    regardless of the setting of use_pert_pres_gradient.
        //
        // The integer values this used to take are still accepted, with a warning:
        //    0 -> ChainRule, 2 -> HydrostaticHybrid; 1 (Klemp 2011) has been removed
        if (pp.contains("gradp_type")) {
            std::string gradp_str;
            pp.get("gradp_type", gradp_str);
            if (gradp_str == "0" || gradp_str == "1" || gradp_str == "2") {
                if (gradp_str == "1") {
                    amrex::Abort("erf.gradp_type = 1 has been removed; use erf.gradp_type = HydrostaticHybrid");
                }
                gradp_type = (gradp_str == "0") ? GradpType::ChainRule : GradpType::HydrostaticHybrid;
                amrex::Print() << "WARNING: integer values of erf.gradp_type are deprecated; use erf.gradp_type = "
                               << amrex::getEnumNameString(gradp_type) << std::endl;
            } else {
                // Case-insensitive and ignoring underscores, so that e.g. hydrostatic_hybrid
                //    selects HydrostaticHybrid
                try {
                    pp.query_enum_sloppy("gradp_type", gradp_type, "_");
                } catch (...) {
                    amrex::Abort("erf.gradp_type must be ChainRule or HydrostaticHybrid, not '"
                                 + gradp_str + "'");
                }
            }
        }

        // With ChainRule, whether dp/dz at the bottom and top of the domain is the second-order
        //    one-sided difference through three cells rather than the first-order two-point one
        pp.query("gradp_2nd_order_bndry", gradp_2nd_order_bndry);

        // For the lateral pressure gradient to be used in the momentum equation, should we
        // take the x- and y-derivatives of the perturbational pressure or the full pressure?
        pp.queryAdd("use_pert_pres_gradient", use_pert_pres_gradient);

        // What type of moisture model to use?
        moisture_type = MoistureType::None; // Default
        if (pp.query("moisture_type",moisture_type) > 0) {
            amrex::Error("The input moisture_type is deprecated.  Set moisture_model instead.");
        }

        pp.query_enum_case_insensitive("moisture_model",moisture_type);

        // Saturation vapor pressure correlation used throughout ERF. Morrison, WSM6
        // and WDM6 keep their own correlations (and their Fortran agreement) unless
        // override_native_saturation is set.
        pp.query_enum_case_insensitive("saturation_method",saturation_method);
        pp.queryAdd("override_native_saturation",override_native_saturation);

#ifdef ERF_SBM_AMR_QUALIFICATION
        pp.queryAdd("sbm_amr_qualification_test", sbm_amr_qualification_test);
        pp.queryAdd("sbm_amr_qualification_expect_zero_flow",
                    sbm_amr_qualification_expect_zero_flow);
        pp.queryAdd("sbm_amr_qualification_expect_split",
                    sbm_amr_qualification_expect_split);
        pp.queryAdd("sbm_amr_qualification_expect_empty_fine_rank",
                    sbm_amr_qualification_expect_empty_fine_rank);
        pp.queryAdd("sbm_amr_qualification_unique_profile",
                    sbm_amr_qualification_unique_profile);
        pp.queryAdd("sbm_amr_qualification_parent_store_fault",
                    sbm_amr_qualification_parent_store_fault);
        pp.queryAdd("sbm_amr_qualification_regrid",
                    sbm_amr_qualification_regrid);
        pp.queryAdd("sbm_amr_qualification_regrid_reject_fault",
                    sbm_amr_qualification_regrid_reject_fault);
        pp.queryAdd("sbm_amr_qualification_uniform_ratio",
                    sbm_amr_qualification_uniform_ratio);
#else
        for (const char* name : {"sbm_amr_qualification_test",
                                 "sbm_amr_qualification_expect_zero_flow",
                                 "sbm_amr_qualification_expect_split",
                                 "sbm_amr_qualification_expect_empty_fine_rank",
                                 "sbm_amr_qualification_unique_profile",
                                 "sbm_amr_qualification_parent_store_fault",
                                 "sbm_amr_qualification_regrid",
                                 "sbm_amr_qualification_regrid_reject_fault",
                                 "sbm_amr_qualification_uniform_ratio"}) {
            if (pp.contains(name)) {
                amrex::Error(std::string("erf.") + name + " is available only in "
                             "the isolated ERF_ENABLE_SBM_AMR_QUALIFICATION build");
            }
        }
#endif

        // Test-only SBM failure injections. They remain disabled unless an
        // integration test explicitly enables the corresponding option.
        pp.queryAdd("sbm_test_native_qc_write_fault", sbm_test_native_qc_write_fault);
        pp.queryAdd("sbm_test_donor_cfl_fault", sbm_test_donor_cfl_fault);
        if (moisture_type != MoistureType::SBM &&
            (sbm_test_native_qc_write_fault || sbm_test_donor_cfl_fault)) {
            amrex::Error("SBM test fault-injection options require moisture_model=SBM");
        }
        pp.queryAdd("sbm_budget_check", sbm_budget_check);
        if (moisture_type != MoistureType::SBM && sbm_budget_check) {
            amrex::Error("erf.sbm_budget_check requires erf.moisture_model = SBM");
        }

        // Register the moisture data this scheme carries: conserved-state
        // components and qmoist diagnostic slots alike.  MoistureComponentIndices
        // is the one place that mapping lives, and every consumer -- source terms,
        // turbulence closures, and the plotfile/subvolume writers -- queries it
        // instead of testing moisture_type.
        moisture_indices = MoistureComponentIndices::from_moisture_model(moisture_type);

        if (moisture_type == MoistureType::SBM) {
            if (pp.contains("sbm_zero_transport_fixture")) {
                bool legacy_zero_transport = false;
                pp.get("sbm_zero_transport_fixture", legacy_zero_transport);
                if (legacy_zero_transport) {
                    amrex::Error("erf.sbm_zero_transport_fixture=true is obsolete; M3 advances the mapped spectral state, so remove this option");
                }
            }
            pp.queryAdd("sbm_nbins", sbm_nbins);
            pp.queryAdd("sbm_moment_mode", sbm_moment_mode);
            pp.queryAdd("sbm_cloud_rain_split", sbm_cloud_rain_split);
            pp.queryarr("sbm_edges", sbm_edges);
            pp.queryarr("sbm_pivots", sbm_pivots);
            pp.queryarr("sbm_fixture_initial_state", sbm_fixture_initial_state);
            pp.queryarr("sbm_fixture_initial_state_xhi", sbm_fixture_initial_state_xhi);
            pp.queryAdd("sbm_particle_mixing", sbm_particle_mixing);
            pp.queryAdd("sbm_particle_mixing_kh", sbm_particle_mixing_kh);
            pp.queryAdd("sbm_particle_mixing_kv", sbm_particle_mixing_kv);
            pp.queryAdd("sbm_particle_mixing_terrain_qualification",
                        sbm_particle_mixing_terrain_qualification);

            if (sbm_nbins < 2 || (sbm_moment_mode != 1 && sbm_moment_mode != 2)) {
                amrex::Error("SBM requires sbm_nbins >= 2 and sbm_moment_mode equal to 1 or 2");
            }
            if (sbm_edges.empty()) {
                sbm_edges.resize(static_cast<std::size_t>(sbm_nbins + 1));
                sbm_pivots.resize(static_cast<std::size_t>(sbm_nbins));
                for (int b = 0; b <= sbm_nbins; ++b) {
                    const amrex::Real fraction = static_cast<amrex::Real>(b) /
                                                 static_cast<amrex::Real>(sbm_nbins);
                    sbm_edges[static_cast<std::size_t>(b)] =
                        std::pow(amrex::Real(10.0), amrex::Real(-18.0) + amrex::Real(6.0) * fraction);
                }
                for (int b = 0; b < sbm_nbins; ++b) {
                    sbm_pivots[static_cast<std::size_t>(b)] = std::sqrt(
                        sbm_edges[static_cast<std::size_t>(b)] * sbm_edges[static_cast<std::size_t>(b + 1)]);
                }
            } else {
                sbm_nbins = static_cast<int>(sbm_edges.size()) - 1;
                if (sbm_nbins < 2) amrex::Error("sbm_edges must define at least two bins");
                if (sbm_pivots.empty()) {
                    sbm_pivots.resize(static_cast<std::size_t>(sbm_nbins));
                    for (int b = 0; b < sbm_nbins; ++b) {
                        sbm_pivots[static_cast<std::size_t>(b)] = std::sqrt(
                            sbm_edges[static_cast<std::size_t>(b)] * sbm_edges[static_cast<std::size_t>(b + 1)]);
                    }
                }
            }
            if (sbm_pivots.size() != static_cast<amrex::Long>(sbm_nbins)) {
                amrex::Error("sbm_pivots must contain one value per SBM bin");
            }
            if (sbm_cloud_rain_split < 0) sbm_cloud_rain_split = sbm_nbins / 2;
            if (sbm_cloud_rain_split <= 0 || sbm_cloud_rain_split >= sbm_nbins) {
                amrex::Error("sbm_cloud_rain_split must be strictly inside the liquid bin range");
            }
            int expected_sbm_components = sbm_nbins * (sbm_moment_mode == 2 ? 2 : 1);
#ifdef ERF_SBM_AMR_QUALIFICATION
            if (sbm_amr_qualification_test && sbm_moment_mode == 2) {
                expected_sbm_components += sbm_nbins;
            }
#endif
            if (!sbm_fixture_initial_state.empty() &&
                sbm_fixture_initial_state.size() != static_cast<amrex::Long>(expected_sbm_components)) {
                amrex::Error("sbm_fixture_initial_state must match the full runtime SBM component count");
            }
            for (const amrex::Real value : sbm_fixture_initial_state) {
                if (!std::isfinite(value) || value < amrex::Real(0.0)) {
                    amrex::Error("sbm_fixture_initial_state values must be finite and nonnegative");
                }
            }
            if (!sbm_fixture_initial_state_xhi.empty() &&
                sbm_fixture_initial_state_xhi.size() != sbm_fixture_initial_state.size()) {
                amrex::Error("sbm_fixture_initial_state_xhi must have as many values as "
                             "sbm_fixture_initial_state");
            }
            for (const amrex::Real value : sbm_fixture_initial_state_xhi) {
                if (!std::isfinite(value) || value < amrex::Real(0.0)) {
                    amrex::Error("sbm_fixture_initial_state_xhi values must be finite and nonnegative");
                }
            }
        }

        // Set a default for both dry and moist
        buoyancy_type.resize(max_level+1);
        for (int i = 0; i <= max_level; ++i) {
            buoyancy_type[i] = 1; // uses Rhoprime
        }

        if (moisture_type != MoistureType::None) {
            pp.queryAdd("moisture_tight_coupling",moisture_tight_coupling);
        }

        // Spread the last step's heating at fixed rho after the dycore (the microphysics,
        // and erf.custom_rhotheta_forcing_after_step) over this step's RK stages and acoustic
        // substeps, then take it back out before those updates run again (WRF's h_diabatic)
        pp.queryAdd("lagged_mp_heating",lagged_mp_heating);
        if (lagged_mp_heating && moisture_tight_coupling) {
            amrex::Abort("erf.lagged_mp_heating needs the microphysics after the dycore: "
                         "it cannot be used with erf.moisture_tight_coupling = true");
        }

        // Which expression (1,2/3 or 4) to use for buoyancy
        int default_buoyancy_type = buoyancy_type[0];
        read_int_string(max_level, "buoyancy_type", buoyancy_type, default_buoyancy_type);

        // What type of land surface model to use
        lsm_type = LandSurfaceType::None; // Default
        pp.query_enum_case_insensitive("land_surface_model",lsm_type);

        // What type of urban model to use and whether it is active at the given level
        urban_type = UrbanType::None;
        pp.query_enum_case_insensitive("urban_model", urban_type);
        read_int_string(max_level, "urban_lev_active", urban_enabled_lev, 1);
        for (int lev = 0; lev <= max_level; ++lev) {
            if (urban_enabled_lev[lev] != 0 && urban_enabled_lev[lev] != 1) {
                amrex::Error("urban_lev_active should be 0 or 1");
            }
        }

        // Will an external ocean coupler supply SST for part or all of the water
        // cells this run? The surface layer needs to know this it in time to select
        // ThetaCalcType::SURFACE_TEMPERATURE, which is long before the first
        // ApplyOceanSurfaceState call.
        pp.queryAdd("use_coupled_sst", use_coupled_sst);

        // Will an external ocean coupler supply the surface current? The surface layer
        // allocates the current with each level, before the first ApplyOceanSurfaceState
        // call, and takes the wind relative to it.
        pp.queryAdd("use_coupled_currents", use_coupled_currents);

        read_int_string(max_level, "is_land", is_land, 1);
        for (int lev = 0; lev <= max_level; ++lev) {
            if (is_land[lev] == 1) {
                amrex::Print() << "Level " << lev << " is land" << std::endl;
            } else if (is_land[lev] == 0) {
                amrex::Print() << "Level " << lev << " is water" << std::endl;
            } else {
                amrex::Error("is_land should be 0 or 1");
            }
        }

        // What type of radiation model to use
        rad_type = RadiationType::None; // Default
        pp.query_enum_case_insensitive("radiation_model", rad_type);

        // RRTMGP radiation reads its lookup tables with netCDF. Its AMReX backend needs
        // nothing else; its Kokkos backend also needs USE_RRTMGP (see ERF_RRTMGP_Backend.H)
#ifndef ERF_USE_NETCDF
        if (rad_type == RadiationType::RRTMGP)
        {
            amrex::Error("RRTMGP radiation needs ERF compiled with netCDF (USE_NETCDF=TRUE)");
        }
#endif

        // Is the terrain none, static or moving?
        std::string terrain_type_temp = "";
        pp.queryAdd("terrain_type", terrain_type_temp);
        if (terrain_type_temp == "Moving") {
            amrex::Error("erf.terrain_type = Moving is no longer supported; please replace Moving by MovingFittedMesh");
        } else if (terrain_type_temp == "Static") {
            amrex::Error("erf.terrain_type = Static is no longer supported; please replace Static by StaticFittedMesh");
        } else {
            pp.query_enum_case_insensitive("terrain_type",terrain_type);
        }

        // Whether the terrain is flat - this allows planar averages (lsf, nudging) with StaticFittedMesh
        pp.queryAdd("flat_terrain", flat_terrain);

        // Get buildings type
        std::string buildings_type_temp = "";
        pp.queryAdd("buildings_type", buildings_type_temp);
        if (buildings_type_temp == "ImmersedForcing") {
            buildings_type = BuildingsType::ImmersedForcing;
        }
        read_int_string(max_level, "building_if_lev_active", building_if_lev_active, 1);
        for (int lev = 0; lev <= max_level; ++lev) {
            if (building_if_lev_active[lev] != 0 && building_if_lev_active[lev] != 1) {
                amrex::Error("building_if_lev_active should be 0 or 1");
            }
        }
        // Preserve the established defaults while allowing the same input to select either
        // factory path for building-only idealized cases. WRFInput uses StaticFittedMesh.
        buildings_fc_factories =
            buildings_type == BuildingsType::ImmersedForcing &&
            terrain_type == TerrainType::None;
        buildings_fc_factories_set =
            pp.queryAdd("buildings_fc_factories", buildings_fc_factories) != 0;

        //
        // Read the init_type here to make sure we correctly set the mesh and terrain types
        //
        std::string init_type_temp_string;

        int found = pp.queryAdd("init_type",init_type_temp_string);

        if ( (init_type_temp_string == "Real") || (init_type_temp_string == "real") ) {
            amrex::Error("erf.init_type = Real is deprecated; please replace Real by WRFInput");
        } else if ( (init_type_temp_string == "Ideal") || (init_type_temp_string == "ideal") ) {
            amrex::Error("erf.init_type = Ideal is deprecated; please replace Ideal by WRFInput");
        } else if (amrex::toLower(init_type_temp_string) == "hindcast") {
            // The former name of CustomBinary, accepted for now
            amrex::Print() << "WARNING: erf.init_type = HindCast is deprecated; please replace HindCast by CustomBinary" << std::endl;
            init_type = InitType::CustomBinary;
            use_real_bcs = false;
        } else {
            pp.query_enum_case_insensitive("init_type",init_type);
            use_real_bcs = ( (init_type == InitType::WRFInput) || (init_type == InitType::Metgrid) );
        }

        if ( (init_type == InitType::WRFInput) || (init_type == InitType::Metgrid) ) {
            if (terrain_type != TerrainType::StaticFittedMesh) {
                amrex::Error("Only terrain_type = StaticFittedMesh are allowed with init_type = WRFInput or Metgrid");
            }
        }

        if (init_type == InitType::MoistBaseState) {
            if (moisture_type == MoistureType::None) {
                amrex::Error("Makes no sense to have moist base state with no moisture model");
            }
        }

        if (init_type == InitType::WRFInput) {
            if (moisture_type == MoistureType::None) {
                amrex::Error("Can't have moisture_type = None with init_type = WRFInput");
            }

            // NetCDF wrfbdy lateral boundary file
            std::string nc_bdy_file_temp_string;
            bool has_bdy = pp.queryAdd("nc_bdy_file", nc_bdy_file_temp_string);
            if (!has_bdy) use_real_bcs = false;

            bool use_real_bcs_temp = use_real_bcs;
            pp.queryAdd("use_real_bcs", use_real_bcs_temp);
            if (use_real_bcs && !use_real_bcs_temp) {
                use_real_bcs = false;
            }
        }

        if (found == 0 || init_type == InitType::None) {
            amrex::Print() << "init_type must now be set.  The options are " << std::endl;
            amrex::Print() << " Input_Sounding, NCFile, WRFInput, Metgrid, Uniform, " << std::endl;
            amrex::Print() << " ConstantDensity, Isentropic, MoistBaseState, or CustomBinary " << std::endl;
            amrex::Error("Please add a string for init_type to your inputs file or command line");
        }

        // How to interpret input_sounding
        if (init_type == InitType::Input_Sounding) {
            pp.query_enum_case_insensitive("sounding_type",sounding_type);
        }

        if (terrain_type == TerrainType::StaticFittedMesh ||
            terrain_type == TerrainType::MovingFittedMesh) {
            mesh_type = MeshType::VariableDz;
        }

        if (flat_terrain && terrain_type != TerrainType::StaticFittedMesh) {
            amrex::Error("erf.flat_terrain requires terrain_type = StaticFittedMesh");
        }

        // Refined levels over moving terrain are not supported: erf_substep_MT does not take the
        // fluxes through coarse/fine faces from the coarse level (cf_flux_history_active)
        if (terrain_type == TerrainType::MovingFittedMesh && max_level > 0) {
            amrex::Error("erf.terrain_type = MovingFittedMesh requires amr.max_level = 0");
        }

        // On a moving mesh the dycore adds dt (detJ_stage/detJ_new) mp_heating to (rho theta),
        // not the dt mp_heating that remove_lagged_mp_heating takes back out
        if (lagged_mp_heating && terrain_type == TerrainType::MovingFittedMesh) {
            amrex::Abort("erf.lagged_mp_heating cannot be used with erf.terrain_type = MovingFittedMesh");
        }

        // Immersed-forcing buildings need the terrain blanking that init_zphys builds, and
        // init_zphys returns before building it when the terrain is EB
        if (terrain_type == TerrainType::EB && buildings_type == BuildingsType::ImmersedForcing) {
            amrex::Error("erf.buildings_type = ImmersedForcing is not supported with erf.terrain_type = EB");
        }

        // Each surface builds its own EB index space, and the factories use only the last one
        // (the buildings), so the terrain would be dropped without warning (#5188)
        if (terrain_type == TerrainType::ImmersedForcing && buildings_type == BuildingsType::ImmersedForcing) {
            amrex::Error("erf.terrain_type = ImmersedForcing and erf.buildings_type = ImmersedForcing "
                         "cannot be used together");
        }

        if ( (moisture_type == MoistureType::SAM                ||
              moisture_type == MoistureType::SAM_NoIce          ||
              moisture_type == MoistureType::SAM_NoPrecip_NoIce   ) &&
             (mesh_type == MeshType::VariableDz) )
        {
            amrex::Abort("SAM is not correct with variable dz -- choose another moisture model");
        }

        // queryAdd puts the default in the table, so ask whether the ratio was given first
        const bool have_stretching_ratio = pp.contains("grid_stretching_ratio");
        pp.queryAdd("grid_stretching_ratio", grid_stretching_ratio);
        if (grid_stretching_ratio != 0) {
            AMREX_ASSERT_WITH_MESSAGE((grid_stretching_ratio >= one),
                                      "The grid stretching ratio must be greater than 1");
        }
        // erf.initial_dz on its own asks for the stretching ratio to be solved for, so that
        //    a first layer that thick stretches geometrically to close on prob_hi[2].  An
        //    explicit erf.grid_stretching_ratio = 0 still means no stretching at all.
        const bool solve_stretching_ratio = !have_stretching_ratio && pp.contains("initial_dz");
        if (grid_stretching_ratio >= 1 || solve_stretching_ratio) {
            if (terrain_type == TerrainType::None) {
                terrain_type = TerrainType::StaticFittedMesh;
            }
            if (mesh_type == MeshType::ConstantDz) {
                mesh_type = MeshType::StretchedDz;
            }
            pp.get("initial_dz", dz0);
        }

        // The stretched levels start at geometry.prob_lo[2]; erf.zsurface used to set the
        //    bottom separately, and a flat surface did not follow it (#4442)
        if (pp.contains("zsurface")) {
            amrex::Abort("erf.zsurface is no longer supported: a stretched vertical grid now starts "
                         "at geometry.prob_lo[2], so set the bottom of the domain there instead");
        }

        int n_zlevels = pp.countval("terrain_z_levels");
        if (n_zlevels > 0)
        {
            if (terrain_type == TerrainType::None) {
                terrain_type = TerrainType::StaticFittedMesh;
            }
            if (mesh_type == MeshType::ConstantDz) {
                mesh_type = MeshType::StretchedDz;
            }
        }

        // Use lagged_delta_rt in the fast integrator?
        pp.queryAdd("use_lagged_delta_rt", use_lagged_delta_rt);

        // Average the input z-face heights onto the nodes, or reconstruct our own
        {
            std::string const error = read_terrain_reconstruction(pp, terrain_reconstruction);
            if (!error.empty()) { amrex::Abort(error); }
        }

        // Build the ERF vertical grid from the file's own mean layer-thickness profile,
        // or from a single geometric stretch anchored on the file's first layer?
        pp.queryAdd("wrfinput_zlevels_from_file",wrfinput_zlevels_from_file);

        // Catch the old name for the flag above so the error says what to do
        // rather than silently ignoring the setting.
        if (pp.contains("use_wrf_height_grid")) {
            amrex::Abort("erf.use_wrf_height_grid has been renamed. "
                         "Set erf.terrain_reconstruction = average instead; it "
                         "carries the same meaning (average the input z-face "
                         "heights onto the nodes rather than reconstructing them).");
        }

        // Interpolate atmospheric state from coarse level instead of reading from wrfinput
        // when creating a finer level from coarse at a later time?
        pp.queryAdd("interp_atmos_from_coarse", interp_atmos_from_coarse);

        // The state read from wrfinput and wrfbdy is always rebalanced; the flag that
        // turned this off has been removed
        if (pp.contains("rebalance_wrf_input")) {
            bool rebalance_wrf_input = true;
            pp.query("rebalance_wrf_input", rebalance_wrf_input);
            if (rebalance_wrf_input) {
                amrex::Print() << "WARNING: erf.rebalance_wrf_input is deprecated and will be ignored; "
                                  "the WRF state is always rebalanced.\n";
            } else {
                amrex::Abort("erf.rebalance_wrf_input = false is no longer supported; the WRF state "
                             "is always rebalanced.  Remove erf.rebalance_wrf_input from the inputs.");
            }
        }

        // These default to true but are used for unit testing
        pp.queryAdd("use_gravity", use_gravity);

        // Initializing from Metgrid or WRFInput without gravity makes no sense
        if ( !use_gravity && ( (init_type == InitType::WRFInput) || (init_type == InitType::Metgrid) ) ) {
            amrex::Print() << "Setting use_gravity to true due to init_type = WRFInput / Metgrid " << std::endl;
            use_gravity = true;
        }

        gravity = use_gravity? CONST_GRAV: zero;

        pp.queryAdd("c_p", c_p);
        rdOcp = R_d / c_p;

        // *******************************************************************************
        // Read compressibility_type etc and over-ride if necessary
        // *******************************************************************************

        compressibility_type.resize(max_level+1);
        for (int i = 0; i <= max_level; ++i) {
            compressibility_type[i] = CompressibilityType::FullyCompressible;
        }
        if (pp.contains("compressibility_type") && pp.contains("anelastic")) {
            amrex::Abort("Specify only one of erf.compressibility_type and erf.anelastic "
                         "(erf.anelastic is deprecated)");
        }
        if (pp.contains("anelastic")) {
            amrex::Print() << "WARNING: erf.anelastic is deprecated; use erf.compressibility_type"
                           << " = FullyCompressible, Anelastic or PseudoIncompressible" << std::endl;
            amrex::Vector<int> anelastic;
            read_int_string(max_level, "anelastic", anelastic, 0);
            for (int i = 0; i <= max_level; ++i) {
                if (anelastic[i] != 0 && anelastic[i] != 1) {
                    amrex::Abort("erf.anelastic must be 0 or 1");
                }
                compressibility_type[i] = (anelastic[i] != 0) ? CompressibilityType::Anelastic
                                                              : CompressibilityType::FullyCompressible;
            }
        } else {
            for (int i = 0; i <= max_level; ++i) {
                query_one_or_per_level_enum_case_insensitive(
                    pp, "compressibility_type", compressibility_type[i], i, max_level);
            }
        }
        const bool fixed_density_given =
            read_int_string(max_level, "fixed_density", fixed_density, 0);
        read_int_string(max_level, "project_initial_velocity", project_initial_velocity, 0);

        // The anelastic equations hold the density at its base-state value, so
        // fixed_density is forced to 1 at every anelastic level.  The pseudo-incompressible
        // equations evolve the density (continuity equation) with the density-departure
        // buoyancy -(rho - rho0) g, so fixed_density is forced to 0 and buoyancy_type to 1 there.
        // A user value that disagrees is ignored, and we say so rather than drop it silently.
        bool any_anelastic = false;
        bool any_compress  = false;
        for (int i = 0; i <= max_level; ++i) {
            if (compressibility_type[i] == CompressibilityType::Anelastic) {
                if (fixed_density_given && fixed_density[i] == 0) {
                    amrex::Print() << "WARNING: erf.fixed_density = 0 is ignored at level " << i
                                   << " because erf.compressibility_type is Anelastic there; the anelastic"
                                   << " equations always hold the density fixed in time." << std::endl;
                }
                project_initial_velocity[i] = 1;
                fixed_density[i]            = 1; // Always fixed when anelastic
                buoyancy_type[i]            = 3; // (This isn't actually used when anelastic is set)
                any_anelastic               = true;
            } else if (compressibility_type[i] == CompressibilityType::PseudoIncompressible) {
                if (fixed_density_given && fixed_density[i] == 1) {
                    amrex::Print() << "WARNING: erf.fixed_density = 1 is ignored at level " << i
                                   << " because erf.compressibility_type is PseudoIncompressible there; the"
                                   << " pseudo-incompressible equations evolve the density." << std::endl;
                }
                if (buoyancy_type[i] != 1) {
                    amrex::Print() << "WARNING: erf.buoyancy_type = " << buoyancy_type[i] << " is replaced by 1 at level "
                                   << i << " because erf.compressibility_type is PseudoIncompressible there; the"
                                   << " pseudo-incompressible buoyancy is -(rho - rho0) g." << std::endl;
                }
                project_initial_velocity[i] = 1;
                fixed_density[i]            = 0; // The density evolves
                buoyancy_type[i]            = 1; // -(rho - rho0) g
                any_anelastic               = true;
            } else {
                any_compress                = true;
            }
        }

        // Want to have different immersed forcing defaults depending on anelastic / pseudo-incompressible
        // (any_anelastic is true for either) or fully compressible.
        // We should have different starting values because the stability of the method is dependent on dt.
        // dt is coarser when the pressure comes from the projection (no acoustic substeps)
        // --> need to loosen stiffness of immersed forcing.
        if (any_anelastic) {
            immersed_forcing_substep  = false;
            if_Cd_momentum            = amrex::Real(50.0);
            if_Cd_scalar              = amrex::Real(5.0);
        } else {
            immersed_forcing_substep  = true;
            if_Cd_momentum            = amrex::Real(500.0);
            if_Cd_scalar              = amrex::Real(50.0);
        }

        // *******************************************************************************
        // Read timestepping_type and allow for different values at each level.  The default
        // depends on the level's compressibility: RK3_ImplicitSubstep at a FullyCompressible
        // level, MidPoint otherwise.
        // *******************************************************************************
        timestepping_type.resize(max_level+1);
        for (int i = 0; i <= max_level; i++) {
            timestepping_type[i] = (compressibility_type[i] == CompressibilityType::FullyCompressible)
                                 ? TimesteppingType::RK3_ImplicitSubstep : TimesteppingType::MidPoint;
        }

        const bool substepping_type_given = pp.contains("substepping_type");
        const bool anelastic_type_given   = pp.contains("anelastic_type");
        if (pp.contains("timestepping_type")) {
            if (substepping_type_given || anelastic_type_given) {
                amrex::Abort("Specify erf.timestepping_type or the deprecated erf.substepping_type / "
                             "erf.anelastic_type, not both");
            }
            for (int i = 0; i <= max_level; i++) {
                query_one_or_per_level_enum_case_insensitive(
                    pp, "timestepping_type", timestepping_type[i], i, max_level);
            }
        } else {
            // The deprecated inputs: erf.substepping_type applied only at FullyCompressible
            // levels and erf.anelastic_type only at the others
            if (substepping_type_given) {
                amrex::Print() << "WARNING: erf.substepping_type is deprecated; use erf.timestepping_type"
                               << " = RK3_ImplicitSubstep or RK3_NoSubstepping" << std::endl;
                for (int i = 0; i <= max_level; i++) {
                    SubsteppingType sub = SubsteppingType::Implicit;
                    query_one_or_per_level_enum_case_insensitive(pp, "substepping_type", sub, i, max_level);
                    if (compressibility_type[i] == CompressibilityType::FullyCompressible) {
                        timestepping_type[i] = (sub == SubsteppingType::None)
                                             ? TimesteppingType::RK3_NoSubstepping
                                             : TimesteppingType::RK3_ImplicitSubstep;
                    }
                }
            }
            if (anelastic_type_given) {
                amrex::Print() << "WARNING: erf.anelastic_type is deprecated; use erf.timestepping_type"
                               << " = RK2 or MidPoint" << std::endl;
                if (!any_anelastic) {
                    amrex::Print() << "Ignoring erf.anelastic_type because every level is FullyCompressible"
                                   << std::endl;
                }
                for (int i = 0; i <= max_level; i++) {
                    AnelasticType anelastic_scheme = AnelasticType::MidPoint;
                    query_one_or_per_level_enum_case_insensitive(pp, "anelastic_type", anelastic_scheme, i, max_level);
                    if (compressibility_type[i] != CompressibilityType::FullyCompressible) {
                        timestepping_type[i] = (anelastic_scheme == AnelasticType::MidPoint)
                                             ? TimesteppingType::MidPoint : TimesteppingType::RK2;
                    }
                }
            }
        }

        // RK3_* are the FullyCompressible integrators and RK2 / MidPoint the others
        for (int i = 0; i <= max_level; i++) {
            const bool fc = (compressibility_type[i] == CompressibilityType::FullyCompressible);
            const bool rk3 = (timestepping_type[i] == TimesteppingType::RK3_ImplicitSubstep ||
                              timestepping_type[i] == TimesteppingType::RK3_NoSubstepping);
            if (fc != rk3) {
                amrex::Abort("erf.timestepping_type at level " + std::to_string(i) + " must be " +
                             (fc ? "RK3_ImplicitSubstep or RK3_NoSubstepping because the level is "
                                   "FullyCompressible"
                                 : "RK2 or MidPoint because the level is not FullyCompressible"));
            }
        }

        // A moving mesh is advanced only by the RK3 integrators (erf_substep_MT with
        // RK3_ImplicitSubstep, the update without substeps with RK3_NoSubstepping), which by the
        // check above are those of a FullyCompressible level
        if (terrain_type == TerrainType::MovingFittedMesh) {
            for (int i = 0; i <= max_level; i++) {
                if (compressibility_type[i] != CompressibilityType::FullyCompressible) {
                    amrex::Abort("erf.terrain_type = MovingFittedMesh requires erf.timestepping_type = "
                                 "RK3_ImplicitSubstep or RK3_NoSubstepping (a FullyCompressible level) "
                                 "at level " + std::to_string(i));
                }
            }
        }

        pp.queryAdd("substepping_diag", substepping_diag);

        pp.queryAdd("beta_s", beta_s);
        beta_s_input = beta_s;

        // Divergence damping coefficient for the forward projection of (rho theta)
        pp.queryAdd("beta_d", beta_d);
        if (!(beta_d >= amrex::Real(0.0) && beta_d <= amrex::Real(1.0))) {
            amrex::Abort("erf.beta_d must lie in [0, 1]; got " + std::to_string(beta_d));
        }

        // Number of steps between the synchronization of the two copies of a periodic face
        // velocity (0 = never)
        pp.query("face_sync_int", face_sync_int);

        // Spatially varying beta_s on the w-faces (implicit substepping only), set from the
        //    terrain slope and the vertical acoustic Courant number (see make_fast_coeffs).
        //    If it is not given, the constant beta_s is raised during the run on a
        //    terrain-fitted mesh to the stability limit of the steepest w-face
        //    (ERF::CheckBetaSStability); an explicit false keeps the constant beta_s as given
        auto_raise_beta_s = !pp.contains("use_variable_beta_s");
        pp.queryAdd("use_variable_beta_s", use_variable_beta_s);

        // Target maximum acoustic amplification factor per substep, from which the variable
        //    beta_s and the raised constant beta_s are set (1 = neutral stability)
        pp.queryAdd("beta_s_lambda", beta_s_lambda);
        if (!(beta_s_lambda >= amrex::Real(0.8) && beta_s_lambda <= amrex::Real(1.0))) {
            amrex::Abort("erf.beta_s_lambda must lie in [0.8, 1]; got " + std::to_string(beta_s_lambda));
        }

        // *******************************************************************************
        // Error check on deprecated input
        // *******************************************************************************
        int nvals_old = pp.countval("no_substepping");
        if (nvals_old > 0) {
            amrex::Error("The no_substepping flag is deprecated -- set erf.timestepping_type instead");
        }

        nvals_old = pp.countval("beta_s_min");
        if (nvals_old > 0) {
            amrex::Error("The beta_s_min flag is deprecated -- remove it from the inputs file");
        }
        nvals_old = pp.countval("beta_s_max");
        if (nvals_old > 0) {
            amrex::Error("The beta_s_max flag is deprecated -- remove it from the inputs file");
        }

        pp.queryAdd("ncorr", ncorr);
        // Wall distance on a terrain-fitted mesh (RANS): "poisson" (Tucker 2003
        // differential-equation distance) or "terrain_height" (height above the
        // local surface projected on its normal, no linear solve)
        pp.queryAdd("wall_dist_type", wall_dist_type);
        if (wall_dist_type != "poisson" && wall_dist_type != "terrain_height") {
            amrex::Error("erf.wall_dist_type must be poisson or terrain_height");
        }
        pp.queryAdd("poisson_abstol", poisson_abstol);
        pp.queryAdd("pi_drift_factor", pi_drift_factor);
        if (pi_drift_factor < zero) {
            amrex::Abort("erf.pi_drift_factor must be non-negative");
        }
        pp.queryAdd("poisson_reltol", poisson_reltol);
        // Solver for the projection on a terrain-fitted mesh: FFT-preconditioned GMRES (default),
        // or amrex::MLTerrainPoisson with multigrid, alone or under GMRES
        pp.query_enum_case_insensitive("terrain_poisson_solver", terrain_poisson_solver);
        if (pp.contains("terrain_poisson_solver") &&
            (mesh_type != MeshType::VariableDz || terrain_type == TerrainType::EB)) {
            amrex::Print() << "WARNING: erf.terrain_poisson_solver is ignored: it applies only to the "
                           << "projection on a terrain-fitted mesh (erf.terrain_type = StaticFittedMesh "
                           << "or MovingFittedMesh)" << std::endl;
        }
#ifdef AMREX_USE_FLOAT
        poisson_abstol = amrex::max(poisson_abstol,amrex::Real(1e-6));
        poisson_reltol = amrex::max(poisson_reltol,amrex::Real(1e-6));
#endif
        pp.queryAdd("force_stage1_single_substep", force_stage1_single_substep);

        // Include Coriolis forcing?
        pp.queryAdd("use_coriolis", use_coriolis);
        // queryAdd puts the default into the table, so remember here whether the inputs set it
        const bool latitude_in_inputs = pp.queryAdd("latitude", latitude);
        // A CustomBinary file gives the latitude of every column, so Coriolis takes it unless
        //    the inputs say otherwise
        if (init_type == InitType::CustomBinary) { variable_coriolis = true; }
        pp.queryAdd("variable_coriolis", variable_coriolis);

        // Include four stream radiation approximation
        pp.queryAdd("four_stream_radiation", four_stream_radiation);

        // flags for whether to apply other source terms in substep only
        pp.queryAdd("immersed_forcing_substep", immersed_forcing_substep); // apply immersed forcing source terms in substep only
        pp.queryAdd("forest_substep", forest_substep);                     // apply canopy-related source terms in substep only

        // Fixed-leaf-temperature canopy heat exchange
        pp.query("forest_biophysics",       forest_biophysics);
        pp.query("forest_biophysics_heat",  forest_biophysics_heat);
        pp.query("forest_leaf_theta_fixed", forest_leaf_theta_fixed);

        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            !forest_biophysics_heat || forest_biophysics,
            "forest_biophysics_heat requires forest_biophysics = true");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            !(forest_biophysics && forest_biophysics_heat) ||
                forest_leaf_theta_fixed > zero,
            "forest_biophysics_heat requires a positive forest_leaf_theta_fixed");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            forest_leaf_theta_fixed <= zero || forest_biophysics_heat,
            "forest_leaf_theta_fixed requires forest_biophysics_heat = true");

        // Canopy terms of the k-eqn RANS model (erf.forest_canopy_*); the
        // checks that need the forest and the turbulence model are in
        // ERF::ReadParameters, once both are known
        canopyTurb.init_params(pp);

        // immersed forcing parameters
        pp.queryAdd("if_Cd_momentum", if_Cd_momentum);
        pp.queryAdd("if_momentum_ramp_delay", if_momentum_ramp_delay);
        pp.queryAdd("if_momentum_ramp_duration", if_momentum_ramp_duration);
        if (if_momentum_ramp_delay < zero || if_momentum_ramp_duration < zero) {
            amrex::Abort("erf.if_momentum_ramp_delay and erf.if_momentum_ramp_duration must be nonnegative");
        }
        pp.queryAdd("if_Cd_scalar", if_Cd_scalar);
        pp.queryAdd("if_implicit_drag", if_implicit_drag); // flag for implicit vs. explicit drag formulation
        pp.queryAdd("if_z0", if_z0);
        pp.queryAdd("if_surf_temp_flux", if_surf_temp_flux);
        pp.queryAdd("if_init_surf_temp", if_init_surf_temp);

        pp.queryAdd("if_surf_heating_rate", if_surf_heating_rate);

        // Modify rate to be in units of K / s rather than K / hr
        if_surf_heating_rate /= amrex::Real(3600.0);        // [K/s]

        pp.queryAdd("if_Olen", if_Olen_in);
        pp.queryAdd("if_surf_moist_flux", if_surf_moist_flux);
        pp.queryAdd("if_surf_moist", if_surf_moist);
        pp.queryAdd("if_use_most",if_use_most);
        pp.queryAdd("if_snap_partial_cells",if_snap_partial_cells);
        // The snapped staircase puts full-strength forcing on every wall face,
        // whose explicit relaxation rate (Cd / dx per substep) sits at the
        // stability limit and fails where faces stack at rims and corners; the
        // point-implicit form holds at any rate, so the snap uses it.
        if (if_snap_partial_cells && !if_implicit_drag) {
            amrex::Print() << "erf.if_snap_partial_cells: using the point-implicit drag (erf.if_implicit_drag = true)\n";
            if_implicit_drag = true;
        }
        pp.queryAdd("if_stability_correction",if_stability_correction);

        // Wall law of the terrain immersed forcing (erf-model/ERF#4134): "legacy" (the default)
        // relaxes the top partial cell toward the log law at fixed 0.5/1.5 dz;
        // "fraction_stress" applies the wall stress of ERF_ImmersedWallCell.H in the wall cell
        // and closes the wall face to diffusion (form 7 of the kynema-sgf immersed terrain)
        std::string if_wall_form_in = "legacy";
        pp.queryAdd("if_wall_form", if_wall_form_in);
        if (if_wall_form_in == "fraction_stress") {
            if_fraction_stress = true;
        } else if (if_wall_form_in != "legacy") {
            amrex::Abort("erf.if_wall_form must be legacy or fraction_stress, not " + if_wall_form_in);
        }
        // Spacing of the face above the wall cell (fraction_stress only): "log" (default) gives
        // that face the relative error of flat ground's first interior face for a log profile,
        // "physical" the centroid spacing, "grid" the cell height (ib_wall::face_above_factor)
        // (the keys below are accepted at their default values with the legacy law, so one deck
        // can run both laws; any other value belongs to fraction_stress)
        std::string if_wall_face_spacing_in = "log";
        pp.queryAdd("if_wall_face_spacing", if_wall_face_spacing_in);
        if (if_wall_face_spacing_in != "log" && !if_fraction_stress) {
            amrex::Abort("erf.if_wall_face_spacing belongs to erf.if_wall_form = fraction_stress");
        }
        if      (if_wall_face_spacing_in == "grid")     { if_wall_face_spacing = 0; }
        else if (if_wall_face_spacing_in == "physical") { if_wall_face_spacing = 1; }
        else if (if_wall_face_spacing_in == "log")      { if_wall_face_spacing = 2; }
        else { amrex::Abort("erf.if_wall_face_spacing must be log, physical or grid"); }
        // Wall value of the k-eqn TKE in the fraction-stress wall cell, (u*^3 + kappa B d1)^(2/3)
        // / Cmu0^2 (the value erf.dirichlet_k holds over flat ground): with a time factor of 1
        // (the default) the wall cell is held at it after every stage and in the implicit TKE
        // solve, as flat ground is; a larger factor relaxes toward it as a source over that many
        // steps (the kynema-sgf form)
        pp.queryAdd("if_wall_tke", if_wall_tke);
        pp.queryAdd("if_wall_tke_time_factor", if_wall_tke_time_factor);
        if ((if_wall_tke || if_wall_tke_time_factor != one) && !if_fraction_stress) {
            amrex::Abort("erf.if_wall_tke = true and erf.if_wall_tke_time_factor != 1 belong to erf.if_wall_form = fraction_stress");
        }
        if (!(if_wall_tke_time_factor >= one)) {
            amrex::Abort("erf.if_wall_tke_time_factor must be >= 1 (steps over which the wall TKE is relaxed)");
        }
        // Partial wall cells of the fraction-stress law dissipate TKE with the length scale of flat
        // ground's first cell (kynema-sgf KLAxell.flat_wall_dissipation); on by default with it.
        // query, not queryAdd: the default depends on erf.if_wall_form, so storing it would make a
        // later init_params in the same process (the unit tests) see it as given (cf. #4940)
        if_flat_wall_dissipation = if_fraction_stress;
        pp.query("if_flat_wall_dissipation", if_flat_wall_dissipation);
        if (if_flat_wall_dissipation && !if_fraction_stress) {
            amrex::Abort("erf.if_flat_wall_dissipation = true belongs to erf.if_wall_form = fraction_stress");
        }
        if (if_fraction_stress) {
            if (terrain_type != TerrainType::ImmersedForcing) {
                amrex::Abort("erf.if_wall_form = fraction_stress needs erf.terrain_type = ImmersedForcing");
            }
            if (buildings_type == BuildingsType::ImmersedForcing) {
                amrex::Abort("erf.if_wall_form = fraction_stress is not available with erf.buildings_type = ImmersedForcing");
            }
            if (!if_use_most) {
                amrex::Abort("erf.if_wall_form = fraction_stress is a wall law: it needs erf.if_use_most = true");
            }
            if (mesh_type != MeshType::ConstantDz) {
                amrex::Abort("erf.if_wall_form = fraction_stress needs a constant-dz mesh");
            }
            // The wall heat flux and the wall TKE are written by the slow scalar source; the
            // compressible fast substep (erf.immersed_forcing_substep) does not carry them
            if (immersed_forcing_substep) {
                amrex::Abort("erf.if_wall_form = fraction_stress runs only where erf.compressibility_type is not FullyCompressible on "
                             "every level; it does not support erf.immersed_forcing_substep = true");
            }
            // ... and the solid cells are held (rho, theta, the moisture species) by the update of an
            // anelastic or pseudo-incompressible level only
            for (int lev = 0; lev <= max_level; ++lev) {
                if (compressibility_type[lev] == CompressibilityType::FullyCompressible) {
                    amrex::Abort("erf.if_wall_form = fraction_stress needs erf.compressibility_type not FullyCompressible on every level (level " +
                                 std::to_string(lev) + " is compressible)");
                }
            }
            // One surface condition (heat flux, surface temperature - optionally changing at
            // erf.if_surf_heating_rate - or Obukhov length; none is neutral, checked below); the
            // MOST stability functions always apply, as on the flat surface layer, so
            // erf.if_stability_correction (a legacy switch) must not be set
            if (if_surf_heating_rate != zero && !(if_init_surf_temp > zero)) {
                amrex::Abort("erf.if_surf_heating_rate needs erf.if_init_surf_temp");
            }
            if (if_stability_correction) {
                amrex::Abort("erf.if_wall_form = fraction_stress always applies the stability functions; "
                             "erf.if_stability_correction is for the legacy wall law");
            }
        }
        // Surface moisture condition of the fraction-stress law: a given kinematic moisture flux or
        // a given surface mixing ratio (not both), as erf.most.surf_moist_flux / erf.most.surf_moist
        // on flat ground; it needs a moisture model that carries water vapor (the wall cell's qv
        // and the cell above's enter q* and the Obukhov length)
        {
            const bool moist_flux_set = (if_surf_moist_flux != zero);
            const bool moist_surf_set = (if_surf_moist >= zero);
            if (moist_flux_set || moist_surf_set) {
                if (!if_fraction_stress) {
                    amrex::Abort("erf.if_surf_moist_flux and erf.if_surf_moist belong to erf.if_wall_form = fraction_stress");
                }
                if (moist_flux_set && moist_surf_set) {
                    amrex::Abort("erf.if_surf_moist_flux and erf.if_surf_moist: give one surface moisture condition, not both");
                }
                if (moisture_indices.qv == MoistureComponentIndices::absent) {
                    amrex::Abort("erf.if_surf_moist_flux / erf.if_surf_moist need a moisture model that carries water vapor "
                                 "(erf.moisture_model)");
                }
                if (!(std::abs(if_surf_moist_flux) <= amrex::Real(0.01))) {
                    amrex::Abort("erf.if_surf_moist_flux must be in [-0.01, 0.01] kg/kg m/s (a kinematic surface moisture flux; "
                                 "0.0001 is a strong evaporation)");
                }
                if (moist_surf_set && !(if_surf_moist <= amrex::Real(0.1))) {
                    amrex::Abort("erf.if_surf_moist must be in [0, 0.1] kg/kg (a surface water vapor mixing ratio)");
                }
            }
        }
        // The wall laws that evaluate the stability functions (the legacy law with
        // erf.if_stability_correction, the fraction_stress law) take the surface layer's
        // similarity functions (the unqualified erf.most.stable_functions, erf.most.qnse_*);
        // read here because an immersed run need not have a surface-layer boundary
        if (if_use_most && (if_stability_correction || if_fraction_stress)) {
            most_sfuns = read_most_similarity_funs(pp, "Immersed wall law");
        }
        pp.queryAdd("if_ws_floor",if_ws_floor);
        pp.queryAdd("if_damp_alpha",if_damp_alpha);
        // Opt-in WRF-style bounds on the wall law (erf-model/ERF#4016): the wind floor behind the
        // friction velocity of its stability estimate, and the cap on psi_m in the momentum law as
        // a fraction of ln(z/z0); 0 and 1 (the defaults) turn them off
        pp.queryAdd("if_stability_wind_floor",if_stability_wind_floor);
        pp.queryAdd("if_psi_cap_factor",if_psi_cap_factor);
        if (!(if_stability_wind_floor >= zero)) {
            amrex::Abort("erf.if_stability_wind_floor must be >= 0 [m/s] (0 leaves the wind as it is)");
        }
        if (!(if_psi_cap_factor > zero && if_psi_cap_factor <= one)) {
            amrex::Abort("erf.if_psi_cap_factor must be in (0, 1] (1 caps psi at ln(z/z0))");
        }
        // The cell average down over immersed-forcing levels (erf-model/ERF#4918): the plain
        // average (the default), or one weighted by the fluid mass of the fine cells
        pp.queryAdd("if_average_down", if_average_down);
        if (if_average_down != "plain" && if_average_down != "fluid_mass") {
            amrex::Abort("erf.if_average_down must be plain or fluid_mass");
        }
        // (queryAdd puts the default into the table, so the test is on the value, not on contains)
        if (if_average_down == "fluid_mass" &&
            terrain_type != TerrainType::ImmersedForcing && buildings_type != BuildingsType::ImmersedForcing)
        {
            amrex::Abort("erf.if_average_down = fluid_mass needs erf.terrain_type = ImmersedForcing "
                         "or erf.buildings_type = ImmersedForcing");
        }
        // Warn at start-up where a lateral coarse/fine boundary crosses the immersed surface so
        // that the levels disagree: spread of the fine solid fractions under a coarse edge cell
        // at least this (0 turns the check off)
        pp.queryAdd("if_cf_mismatch_warning", if_cf_mismatch_warning);
        if (!(if_cf_mismatch_warning >= zero && if_cf_mismatch_warning <= one)) {
            amrex::Abort("erf.if_cf_mismatch_warning must be in [0, 1] (a spread of solid fractions; 0 turns it off)");
        }

        pp.queryAdd("if_building_edge_ncells", if_building_edge_ncells);
        if (if_building_edge_ncells < 0) {
            amrex::Abort("erf.if_building_edge_ncells must be nonnegative (0 disables the buffer)");
        }

        // The reflux of the pressure impulse on the x- and y- coarse/fine faces is gone: under
        // two-way coupling the fine level advances the normal momentum there itself where it can
        // (ERF_CFFineMomentum.cpp).  Asking for the reflux stops the run; turning it off is what
        // is done anyway
        if (pp.contains("momentum_reflux")) {
            bool momentum_reflux = false;
            pp.query("momentum_reflux", momentum_reflux);
            if (momentum_reflux) {
                amrex::Abort("erf.momentum_reflux has been removed: under two-way coupling, on fully "
                             "compressible levels of a flat mesh the fine level advances the momentum "
                             "on its x- and y- coarse/fine faces itself, and rho and (rho theta) are refluxed");
            }
            amrex::Warning("erf.momentum_reflux has been removed and is ignored");
        }

        // Log-law share of the wall coarse face's flux among its fine sub-faces at the lateral
        // coarse/fine faces (erf-model/ERF#4920): the immersed surface or a surface-layer bottom
        // (checked in check_params); constant dz, not EB terrain. The roughness length defaults
        // to erf.if_z0 with immersed forcing and to the inputs' erf.most.z0 or erf.zlo.most.z0
        // (0.1 m when neither is given) otherwise.
        pp.queryAdd("cf_loglaw_fill", cf_loglaw_fill);
        const bool z0_given = pp.query("cf_loglaw_z0", cf_loglaw_z0);
        if (z0_given && !cf_loglaw_fill) {
            amrex::Abort("erf.cf_loglaw_z0 belongs to erf.cf_loglaw_fill = true");
        }
        if (cf_loglaw_fill) {
            if (mesh_type != MeshType::ConstantDz) {
                amrex::Abort("erf.cf_loglaw_fill needs a constant-dz mesh");
            }
            if (terrain_type == TerrainType::EB) {
                amrex::Abort("erf.cf_loglaw_fill is not implemented for erf.terrain_type = EB "
                             "(its wall is not the bottom of the domain)");
            }
            if (!z0_given) {
                if (terrain_type == TerrainType::ImmersedForcing || buildings_type == BuildingsType::ImmersedForcing) {
                    cf_loglaw_z0 = if_z0;
                } else {
                    // the roughness given in the inputs for the bottom surface layer
                    // (erf.most.z0, or erf.zlo.most.z0 when the faces are set one by one); a
                    // roughness a land model supplies later is not seen here
                    cf_loglaw_z0 = amrex::Real(0.1);
                    pp.query("most.z0", cf_loglaw_z0);
                    pp.query("zlo.most.z0", cf_loglaw_z0);
                }
            }
            if (!(cf_loglaw_z0 > zero)) {
                amrex::Abort("erf.cf_loglaw_z0 must be > 0 [m] (the roughness length of the log-law coarse/fine fill)");
            }
        }
        // Say so when a bound is set and the wall law's stability estimate is in use
        if ((terrain_type == TerrainType::ImmersedForcing || buildings_type == BuildingsType::ImmersedForcing) &&
            (if_use_most || if_surf_temp_flux != amrex::Real(1e-8) || if_Olen_in != amrex::Real(1e-8)) &&
            (if_psi_cap_factor < one || if_stability_wind_floor > zero))
        {
            amrex::Print() << "Immersed wall law: erf.if_psi_cap_factor = " << if_psi_cap_factor
                           << ", erf.if_stability_wind_floor = " << if_stability_wind_floor
                           << " m/s (WRF-style bounds; the defaults 1 and 0 turn them off)\n";
        }

        if ((if_init_surf_temp > zero        && if_surf_temp_flux != amrex::Real(1e-8)) ||
            (if_init_surf_temp > zero        && if_Olen_in        != amrex::Real(1e-8)) ||
            (if_Olen_in != amrex::Real(1e-8) && if_surf_temp_flux != amrex::Real(1e-8)))
        {
            amrex::Error("Can only specify one of init_surf_temp, surf_temp_flux, or Olen");
        }
        if (if_Olen_in == zero &&
            (terrain_type == TerrainType::ImmersedForcing || buildings_type == BuildingsType::ImmersedForcing)) {
            amrex::Abort("erf.if_Olen = 0 is not an Obukhov length: give a nonzero length [m] (a large |L| is near neutral)");
        }

        // The immersed forcing's "almost fluid" threshold (erf-model/ERF#4226). It is recorded
        // under eb2.small_volfrac here, in ReadParameters, before ERF::initializeEB runs, so the
        // EB build (which covers cells below it), the blanking and the forcing kernels all use
        // the same value, and a deck without the key gets 0.005 rather than AMReX's 1e-14.
        if (terrain_type == TerrainType::ImmersedForcing || buildings_type == BuildingsType::ImmersedForcing) {
            amrex::ParmParse pp_eb2("eb2");
            pp_eb2.queryAdd("small_volfrac", if_small_volfrac);
            if (!(if_small_volfrac >= zero && if_small_volfrac < one)) {
                amrex::Abort("eb2.small_volfrac must be in [0, 1) with immersed forcing");
            }
        }

        // Implicit drag of the immersed forcing inside the projection (erf-model/ERF#4919
        // for terrain, #4887 for buildings): each face momentum becomes (m* - grad phi) / (1 + dt rate),
        // with rate the drag rate of the source term on that face, and the solid is not frozen
        // afterwards, so the projected field stays divergence free in the solid too
        pp.queryAdd("if_implicit_projection", if_implicit_projection);
        if (if_implicit_projection && buildings_type == BuildingsType::ImmersedForcing &&
            (if_momentum_ramp_delay > zero || if_momentum_ramp_duration > zero)) {
            amrex::Abort("Building momentum ramp is not supported with erf.if_implicit_projection");
        }
        if (if_implicit_projection) {
            const bool if_terrain   = (terrain_type   == TerrainType::ImmersedForcing);
            const bool if_buildings = (buildings_type == BuildingsType::ImmersedForcing);
            if (!if_terrain && !if_buildings) {
                amrex::Abort("erf.if_implicit_projection needs erf.terrain_type = ImmersedForcing or "
                             "erf.buildings_type = ImmersedForcing");
            }
            if (mesh_type == MeshType::VariableDz) {
                amrex::Abort("erf.if_implicit_projection needs a mesh without terrain-fitted coordinates "
                             "(constant or stretched dz)");
            }
            // The drag is inside the projection on the levels that project; a FullyCompressible
            // level has no projection and keeps the drag in the momentum source (if_drag_in_projection)
            bool any_projecting_level = false;
            for (int lev = 0; lev <= max_level; ++lev) {
                if (compressibility_type[lev] != CompressibilityType::FullyCompressible) {
                    any_projecting_level = true;
                }
            }
            if (!any_projecting_level) {
                amrex::Abort("erf.if_implicit_projection needs erf.compressibility_type not FullyCompressible on at least one level");
            }
        }

        // Flag to do MOST rotations with terrain
        pp.queryAdd("use_rotate_surface_flux",use_rotate_surface_flux);
        if (use_rotate_surface_flux) {
            AMREX_ASSERT_WITH_MESSAGE(terrain_type != TerrainType::None,"MOST stress rotations are only valid with terrain!");
        }

        // Which external forcings?
        abl_driver_type = ABLDriverType::None; // Default: no ABL driver for simulating classical fluid dynamics problems
        pp.query_enum_case_insensitive("abl_driver_type",abl_driver_type);
        pp.queryAdd("const_massflux_u", const_massflux_u);
        pp.queryAdd("const_massflux_v", const_massflux_v);
        pp.queryAdd("const_massflux_tau", const_massflux_tau);
        // The control divides by tau; tau <= 0 gives no source or one that drives the flow
        //    away from the target
        if (!(const_massflux_tau > amrex::Real(0))) {
            amrex::Abort("erf.const_massflux_tau must be > 0 (got " +
                         std::to_string(const_massflux_tau) + ")");
        }
        pp.queryAdd("const_massflux_layer_lo", const_massflux_layer_lo);
        pp.queryAdd("const_massflux_layer_hi", const_massflux_layer_hi);

        // Which type of inflow turbulent generation
        // Real-data initialization uses parent controls unless explicitly overridden.
        perturbation_auto = (init_type == InitType::WRFInput || init_type == InitType::Metgrid);
        pp.queryAdd("perturbation_auto", perturbation_auto);
        pp.queryAdd("perturbation_auto_period", perturbation_auto_period);
        pp.queryAdd("perturbation_auto_pbl_fraction", perturbation_auto_pbl_fraction);
        if (perturbation_auto &&
            (!(perturbation_auto_period > zero) || !std::isfinite(perturbation_auto_period) ||
             !(perturbation_auto_pbl_fraction > zero && perturbation_auto_pbl_fraction <= one))) {
            amrex::Abort("Automatic perturbations require perturbation_auto_period > 0 and "
                         "0 < perturbation_auto_pbl_fraction <= 1");
        }
        pert_type.resize(max_level+1);
        for (int lev = 0; lev <= max_level; ++lev) {
            pert_type[lev] = PerturbationType::None; // Default
            query_one_or_per_level_enum_case_insensitive(
                pp, "perturbation_type", pert_type[lev], lev, max_level);
        }

        amrex::Vector<amrex::Real> abl_pressure_grad_in = {zero, zero, zero};
        pp.queryarr("abl_pressure_grad",abl_pressure_grad_in);
        for(int i = 0; i < AMREX_SPACEDIM; ++i) abl_pressure_grad[i] = abl_pressure_grad_in[i];

        amrex::Vector<amrex::Real> abl_geo_forcing_in = {zero, zero, zero};
        if(pp.queryarr("abl_geo_forcing",abl_geo_forcing_in)) {
            amrex::Print() << "Specified abl_geo_forcing: (";
            for (int i = 0; i < AMREX_SPACEDIM; ++i) {
                abl_geo_forcing[i] = abl_geo_forcing_in[i];
                amrex::Print() << abl_geo_forcing[i] << " ";
            }
            amrex::Print() << ")" << std::endl;
        }

        if (use_coriolis)
        {
            build_coriolis_forcings_const_lat(pp_prefix);
        }

        pp.queryAdd("add_custom_rhotheta_forcing", custom_rhotheta_forcing);
        // If true, the custom (rho theta) forcing is applied once after the dycore, at fixed rho,
        // the way microphysics updates theta, instead of on every acoustic substep
        pp.queryAdd("custom_rhotheta_forcing_after_step", custom_rhotheta_forcing_after_step);
        pp.queryAdd("add_custom_moisture_forcing", custom_moisture_forcing);
        pp.queryAdd("add_custom_scalar_forcing", custom_scalar_forcing);
        pp.queryAdd("add_custom_momentum_forcing", custom_momentum_forcing);
        pp.queryAdd("add_custom_w_subsidence", custom_w_subsidence);
        pp.queryAdd("add_do_theta_advection", do_theta_advection);  // If true, apply custom subsidence to (rho*theta) when add_custom_w_subsidence is used
        pp.queryAdd("add_do_mom_advection", do_mom_advection);      // If true, apply custom subsidence to momentum when add_custom_w_subsidence is used
        pp.queryAdd("add_custom_geostrophic_profile", custom_geostrophic_profile);
        pp.queryAdd("custom_forcing_uses_primitive_vars", custom_forcing_prim_vars);
        pp.queryAdd("spatial_rhotheta_forcing", spatial_rhotheta_forcing);
        pp.queryAdd("spatial_moisture_forcing", spatial_moisture_forcing);

        pp.queryAdd("nudging_from_input_sounding", nudging_from_input_sounding);

        // Nudging towards observations at stations; the stations and the
        // parameters are read by the ObsNudging class, under erf.obs_nudging
        pp.queryAdd("nudging_from_observations", nudging_from_observations);
        if (nudging_from_observations && terrain_type == TerrainType::EB) {
            amrex::Abort("erf.nudging_from_observations does not support erf.terrain_type = EB; "
                         "use a terrain-fitted mesh or immersed forcing");
        }

        int nudging_u_z1_set = pp.queryAdd("nudging_u_z1", nudging_u_z1);
        int nudging_u_z2_set = pp.queryAdd("nudging_u_z2", nudging_u_z2);
        pp.queryAdd("nudging_t_z1", nudging_t_z1);
        pp.queryAdd("nudging_t_z2", nudging_t_z2);
        pp.queryAdd("nudging_q_z1", nudging_q_z1);
        pp.queryAdd("nudging_q_z2", nudging_q_z2);

        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nudging_u_z1 <= nudging_u_z2,
            "nudging_u_z1 must be less than or equal to nudging_u_z2");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nudging_t_z1 <= nudging_t_z2,
            "nudging_t_z1 must be less than or equal to nudging_t_z2");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(nudging_q_z1 <= nudging_q_z2,
            "nudging_q_z1 must be less than or equal to nudging_q_z2");

        pp.queryAdd("nudging_u", nudging_u);
        pp.queryAdd("nudging_t", nudging_t);
        pp.queryAdd("nudging_q", nudging_q);

        pp.queryAdd("large_scale_forcing", large_scale_forcing);

        if (nudging_from_input_sounding && large_scale_forcing) {
            if (!nudging_u) {
                amrex::Print() << "WARNING: erf.nudging_u = false has no effect when erf.large_scale_forcing "
                                  "= true; momentum nudging is then controlled solely by large_scale_forcing.\n";
            }
            if (nudging_u_z1_set || nudging_u_z2_set) {
                amrex::Print() << "WARNING: erf.nudging_u_z1/erf.nudging_u_z2 are ignored when "
                                  "erf.large_scale_forcing = true; momentum nudging is then applied "
                                  "at all heights.\n";
            }
        }

        have_geo_wind_profile = (!abl_geo_wind_table.empty() || custom_geostrophic_profile);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!(!abl_geo_wind_table.empty() && custom_geostrophic_profile),
            "Should not have both abl_geo_wind_table and custom_geostrophic_profile set.");

        pp.queryAdd("Ave_Plane", ave_plane);

        // Use numerical diffusion?
        // The 6th-order numerical diffusion is deactivated until its known issues are resolved;
        // a nonzero coefficient aborts rather than being silently ignored. To restore it, bring
        // back the [0, 1] range check, use_num_diff = (num_diff_coeff > 0) and the 2^-6 scaling
        // of num_diff_coeff that this block had before erf-model/ERF#5246.
        pp.queryAdd("num_diff_coeff",num_diff_coeff);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(num_diff_coeff == zero,
            "erf.num_diff_coeff must be 0: the 6th-order numerical diffusion is currently "
            "deactivated. Remove erf.num_diff_coeff or set it to 0.");
        use_num_diff = false;

            advChoice.init_params(pp_prefix);
           diffChoice.init_params(pp_prefix);
        dampingChoice.init_params(pp_prefix);
         spongeChoice.init_params(pp_prefix);

        // A level with thin immersed bodies is projected by project_velocity_tb, which has no
        // drag coefficient, while erf.if_implicit_projection takes the drag out of the momentum
        // source and leaves the solid faces unfrozen: the immersed solid would get no drag at all
        if (if_implicit_projection && advChoice.have_zero_flux_faces) {
            amrex::Abort("erf.if_implicit_projection is not supported with thin immersed bodies "
                         "(erf.zero_xflux_faces, erf.zero_yflux_faces, erf.zero_zflux_faces): "
                         "set erf.if_implicit_projection = false or remove the thin bodies");
        }

        // project_velocity_tb solves the constant-coefficient (anelastic) Poisson equation; it has
        // no beta = rho0 theta0 / rho, so it would not enforce the pseudo-incompressible constraint
        if (advChoice.have_zero_flux_faces) {
            for (int lev = 0; lev <= max_level; ++lev) {
                if (compressibility_type[lev] == CompressibilityType::PseudoIncompressible) {
                    amrex::Abort("Thin immersed bodies (erf.zero_xflux_faces, erf.zero_yflux_faces, "
                                 "erf.zero_zflux_faces) are not supported with "
                                 "erf.compressibility_type = PseudoIncompressible (level " +
                                 std::to_string(lev) + ")");
                }
            }
        }

        // EB advection (EBAdvectionSrcForScalars, EBAdvectionSrcForMom) has only the centered and
        // upwind schemes; with any other the fluxes are never set and, in a Release build, the
        // fields are not advected at all.  The moist scalars default to WENO3, so they are checked
        // only when they are advected.
        bool any_projection = false;
        if (terrain_type == TerrainType::EB) {
            auto eb_supports = [] (AdvType t) {
                return (t == AdvType::Centered_2nd || t == AdvType::Upwind_3rd ||
                        t == AdvType::Centered_4th || t == AdvType::Upwind_5th ||
                        t == AdvType::Centered_6th);
            };
            auto check_eb_adv = [&] (const std::string& name, AdvType t) {
                if (!eb_supports(t)) {
                    amrex::Abort("erf." + name + " = " + advChoice.adv_type_convert_int_to_string(t) +
                                 " is not supported with erf.terrain_type = EB; use Centered_2nd, "
                                 "Upwind_3rd, Centered_4th, Upwind_5th or Centered_6th");
                }
            };
            check_eb_adv("dycore_horiz_adv_type",  advChoice.dycore_horiz_adv_type);
            check_eb_adv("dycore_vert_adv_type",   advChoice.dycore_vert_adv_type);
            check_eb_adv("dryscal_horiz_adv_type", advChoice.dryscal_horiz_adv_type);
            check_eb_adv("dryscal_vert_adv_type",  advChoice.dryscal_vert_adv_type);
            if (moisture_type != MoistureType::None) {
                check_eb_adv("moistscal_horiz_adv_type", advChoice.moistscal_horiz_adv_type);
                check_eb_adv("moistscal_vert_adv_type",  advChoice.moistscal_vert_adv_type);
            }

            // Covering zero-area faces is required if any level projects every step
            for (int lev = 0; lev <= max_level; ++lev) {
                any_projection |= (compressibility_type[lev] != CompressibilityType::FullyCompressible);
            }
        }
        ebChoice.init_params(pp_prefix, any_projection);

        // SlowImplicit damps w implicitly in the update of a level without acoustic substeps; a
        // level with substeps has FastImplicit for that
        if (dampingChoice.rayleigh_damping_type == RayleighDampingType::SlowImplicit) {
            for (int lev = 0; lev <= max_level; ++lev) {
                if (level_substeps(lev)) {
                    amrex::Abort("erf.rayleigh_damping_type = SlowImplicit needs a level without acoustic"
                                 " substeps (anelastic, pseudo-incompressible or RK3_NoSubstepping); level " +
                                 std::to_string(lev) + " takes them: use FastImplicit");
                }
            }
        }

        // A level that takes no acoustic substeps applies these terms on the slow step instead
        // (level_substeps); say so when they were asked for
        for (int lev = 0; lev <= max_level; ++lev) {
            if (level_substeps(lev)) { continue; }
            if (dampingChoice.rayleigh_damping_type == RayleighDampingType::FastExplicit ||
                dampingChoice.rayleigh_damping_type == RayleighDampingType::FastImplicit) {
                amrex::Print() << "Level " << lev << " takes no acoustic substeps: Rayleigh damping is"
                               << " applied on the slow step there" << std::endl;
            }
            if (forest_substep) {
                amrex::Print() << "Level " << lev << " takes no acoustic substeps: erf.forest_substep is"
                               << " ignored there and canopy drag is applied on the slow step" << std::endl;
            }
            if (immersed_forcing_substep && pp.contains("immersed_forcing_substep")) {
                amrex::Print() << "Level " << lev << " takes no acoustic substeps: erf.immersed_forcing_substep"
                               << " is ignored there and immersed forcing is applied on the slow step" << std::endl;
            }
        }

        turbChoice.resize(max_level+1);
        for (int lev = 0; lev <= max_level; lev++) {
            turbChoice[lev].init_params(lev,max_level,pp_prefix);
            // the moist TKE buoyancy of the k-eqn RANS reads the water vapor and its flux
            if (turbChoice[lev].rans_moist_buoyancy &&
                moisture_indices.qv == MoistureComponentIndices::absent) {
                amrex::Abort("erf.rans_moist_buoyancy needs a moisture model that carries water vapor "
                             "(erf.moisture_model; level " + std::to_string(lev) + ")");
            }
            // the log-consistent shear of the k-eqn RANS assumes the log law of the ground below
            // the cell: not with a cut-cell or immersed surface, nor with thin immersed bodies
            if (turbChoice[lev].rans_shear_stencil == RANSShearStencil::log_law) {
                if (terrain_type == TerrainType::EB || terrain_type == TerrainType::ImmersedForcing ||
                    buildings_type == BuildingsType::ImmersedForcing) {
                    amrex::Abort("erf.rans_shear_stencil = log_law is not available with erf.terrain_type = EB or "
                                 "ImmersedForcing or erf.buildings_type = ImmersedForcing");
                }
                // the wall distance is that of the initial mesh, the height differences move
                if (terrain_type == TerrainType::MovingFittedMesh) {
                    amrex::Abort("erf.rans_shear_stencil = log_law is not available with erf.terrain_type = "
                                 "MovingFittedMesh");
                }
                if (advChoice.have_zero_flux_faces) {
                    amrex::Abort("erf.rans_shear_stencil = log_law is not available with thin immersed bodies "
                                 "(erf.zero_xflux_faces, erf.zero_yflux_faces, erf.zero_zflux_faces)");
                }
            }
        }

        if (perturbation_auto) {
            // Automatic forcing has a parent and a three-dimensional LES closure.
            // A horizontal Smagorinsky closure paired with a PBL scheme is mesoscale.
            for (int lev = 0; lev <= max_level; ++lev) {
                const auto& tc = turbChoice[lev];
                if (lev == 0 || tc.les_type == LESType::None || tc.smag2d ||
                    tc.pbl_type != PBLType::None) {
                    pert_type[lev] = PerturbationType::None;
                }
            }
        }

        // WRF's Smagorinsky-2D slope limiter divides K_h by the terrain slope factor of the
        // mesh, which is 1 everywhere without a terrain-fitted mesh; and the EB closure
        // (ComputeTurbulentViscosityLES_EB) applies neither limit.
        bool smag2d_requested = false;
        bool smag2d_somewhere = false;
        for (int lev = 0; lev <= max_level; lev++) {
            smag2d_requested = smag2d_requested || turbChoice[lev].smag2d_limits_requested;
            smag2d_somewhere = smag2d_somewhere || turbChoice[lev].smag2d;
        }
        if (smag2d_requested && !smag2d_somewhere) {
            amrex::Error("erf.smag2d_slope_limiter and erf.smag2d_kh_cap apply only to "
                         "erf.les_type = Smagorinsky2D, which no level uses");
        }
        for (int lev = 0; lev <= max_level; lev++) {
            const bool fitted = (terrain_type == TerrainType::StaticFittedMesh ||
                                 terrain_type == TerrainType::MovingFittedMesh);
            if (turbChoice[lev].smag2d_slope_limiter && !fitted) {
                amrex::Error("erf.smag2d_slope_limiter requires erf.terrain_type = StaticFittedMesh "
                             "or MovingFittedMesh");
            }
            if (turbChoice[lev].smag2d_kh_cap > zero && terrain_type == TerrainType::EB) {
                amrex::Error("erf.smag2d_kh_cap is not supported with erf.terrain_type = EB");
            }
        }

        // erf.radiation_model = TwoStream selects the two-stream model; its
        // erf.radiation.* sub-options are read only then. With RRTMGP only the
        // force-restore ground's erf.radiation.seb_* inputs are read (ForceRestoreRRTMGP).
        radChoice.init_params(rad_type == RadiationType::TwoStream,
                              rad_type == RadiationType::RRTMGP, pp_prefix);
        // The soil and land-use categories per column from the file feed the two-stream
        // balance's surface moisture. A land-surface or urban model owns the surface, and
        // the balance does not supply the surface's moisture then. Checked here, before any
        // level is made: the land model reads the initial file when the level is made, and
        // would stop first on the soil fields it needs.
        if ((radChoice.seb_soil_type_from_file || radChoice.seb_vegetation_type_from_file) &&
            (lsm_type != LandSurfaceType::None || urban_type != UrbanType::None)) {
            amrex::Abort(std::string("erf.radiation.seb_") +
                         (radChoice.seb_soil_type_from_file ? "soil" : "vegetation") +
                         "_type_from_file = true cannot be used with a land-surface, urban "
                         "or surface model: it owns the surface, and the two-stream balance "
                         "does not supply the surface's moisture");
        }
        if (rad_type == RadiationType::RRTMGP) {
            rrtmgpSolarChoice.read(pp_prefix);
        }
        if (rad_type == RadiationType::RRTMGP) {
            topographicChoice.read(pp_prefix, rrtmgpSolarChoice.fixed_mu,
                rrtmgpSolarChoice.latitude, rrtmgpSolarChoice.longitude,
                rrtmgpSolarChoice.radiation_interval);
        } else {
            topographicChoice.read(pp_prefix, radChoice.fixed_solar_zenith_angle,
                radChoice.rad_cons_lat, radChoice.rad_cons_lon, 1);
        }
        if (topographicChoice.active()) {
            // The force-restore ground (topo_shades_seb_ground()) takes its buildings' shadow
            // from erf.ibseb.two_stream_buildings under TwoStream; the height-map shadow would
            // take the same beam a second time. Under RRTMGP building shadows on that ground are
            // not supported.
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!topographicChoice.if_building_shading ||
                !topo_shades_seb_ground(),
                "erf.if_building_shading = true cannot be used with the force-restore ground "
                "(erf.radiation.seb_*): with TwoStream, buildings shade that ground through "
                "erf.ibseb.two_stream_buildings; with RRTMGP, building shadows on that ground "
                "are not supported");
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
                (!topographicChoice.topo_shading && !topographicChoice.slope_rad) ||
                terrain_type == TerrainType::StaticFittedMesh,
                "Terrain shading and slope radiation require erf.terrain_type = StaticFittedMesh");
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!topographicChoice.if_building_shading ||
                buildings_type == BuildingsType::ImmersedForcing,
                "erf.if_building_shading requires erf.buildings_type = ImmersedForcing");
            if (topographicChoice.if_building_shading) {
                amrex::ParmParse pp_eb2("eb2");
                std::string geometry = "terrain";
                pp_eb2.query("geometry", geometry);
                AMREX_ALWAYS_ASSERT_WITH_MESSAGE(geometry == "terrain",
                    "erf.if_building_shading requires height-map buildings (eb2.geometry = terrain)");
            }
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(rad_type == RadiationType::RRTMGP ||
                rad_type == RadiationType::TwoStream,
                "Terrain and immersed-building shading require erf.radiation_model = RRTMGP or TwoStream");
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(rad_type != RadiationType::TwoStream || rad_feeds_lsm() ||
                topo_shades_seb_ground(),
                "TwoStream terrain, building, and slope shading require "
                "erf.land_surface_model = SLM or NOAHMP, or the force-restore ground "
                "(erf.radiation.seb_enable)");
        }

        // Noah-MP integrates on the downwelling shortwave, downwelling longwave and solar
        // zenith angle a radiation model writes into it. Only RRTMGP and TwoStream register
        // those outputs with the land model (rad_feeds_lsm, ERF::init_stuff), so under any
        // other choice they are never written and Noah-MP runs with no radiative forcing at
        // all -- the inputs it reads fall back to zero. That is a legitimate thing to want
        // in a test, and rarely what anyone running a land model means, so say it at
        // start-up.
        if (lsm_type == LandSurfaceType::NOAHMP && !rad_feeds_lsm()) {
            amrex::Print() << "WARNING: erf.land_surface_model = NOAHMP with erf.radiation_model = "
                           << amrex::getEnumNameString(rad_type)
                           << ": only RRTMGP and TwoStream supply the downwelling shortwave, "
                              "downwelling longwave and solar zenith angle Noah-MP needs. Noah-MP "
                              "will run with no radiative forcing (zero SWDOWN, GLW and COSZEN).\n";
        }

        vert_implicit_fac.resize(max_level+1);
        for (int lev = 0; lev <= max_level; lev++) {
            vert_implicit_fac[lev].resize(3);
            vert_implicit_fac[lev][0] = one;
            vert_implicit_fac[lev][1] = one;
            vert_implicit_fac[lev][2] = zero;
        }

        // YSU PBL: use consistent coriolis frequency
        for (int lev = 0; lev <= max_level; lev++) {
            if (turbChoice[lev].pbl_ysu_use_consistent_coriolis) {
                if (use_coriolis) {
                    turbChoice[lev].pbl_ysu_coriolis_freq = coriolis_factor * sinphi;
                    if (lev == 0) {
                        amrex::Print() << "YSU PBL using ERF coriolis frequency: " << turbChoice[lev].pbl_ysu_coriolis_freq << std::endl;
                    }
                } else {
                    amrex::Error("YSU cannot use ERF coriolis frequency if not using coriolis");
                }
            }
        }
        // MRF
        for (int lev = 0; lev <= max_level; lev++) {
            if (turbChoice[lev].pbl_ysu_use_consistent_coriolis) {
                if (use_coriolis) {
                    turbChoice[lev].pbl_ysu_coriolis_freq = coriolis_factor * sinphi;
                    if (lev == 0) {
                        amrex::Print() << "MRF PBL using ERF coriolis frequency: " << turbChoice[lev].pbl_ysu_coriolis_freq << std::endl;
                    }
                } else {
                    amrex::Error("MRF cannot use ERF coriolis frequency if not using coriolis");
                }
            }
        }

        // What's the strength of the bdy nudging?
        pp.queryAdd("bdy_nudge_factor",bdy_nudge_factor);

        // Optionally use the dry-air density reconstructed from wrfbdy.  It defaults to true only
        // when level 0 is FullyCompressible: an anelastic level holds rho at rho0, and a
        // pseudo-incompressible level ties rho theta to rho0 theta0, so neither can take the WRF
        // density.  An explicit true there still aborts (ERF::ParameterSanityChecks).
        if (!compressibility_type.empty() &&
            compressibility_type[0] != CompressibilityType::FullyCompressible) {
            use_wrf_bdy_density = false;
        }
        pp.queryAdd("use_wrf_bdy_density", use_wrf_bdy_density);

        if (!use_real_bcs || init_type != InitType::WRFInput) {
            use_wrf_bdy_density = false;
        }

        pp.queryAdd("bdy_rho_nudge_factor", bdy_rho_nudge_factor);

        // Which approach to nudging the moist variables in the boundary region?
        pp.queryAdd("bdy_moist_nudge_type",bdy_moist_nudge_type);
        if (bdy_moist_nudge_type < 0 || bdy_moist_nudge_type > 2) {
            amrex::Error("erf.bdy_moist_nudge_type must be one of 0, 1, or 2");
        }

        // Are me transporting the scalar component?
        pp.queryAdd("transport_scalar",transport_scalar);

        for (int lev = 0; lev <= max_level; ++lev) {
            if (turbChoice[lev].uses_native_shoc()) {
                use_native_shoc = true;
                read_shoc_transport_modes(shoc_transport_mode, shoc_momentum_transport);
            }
            if (turbChoice[lev].pbl_owns_vertical_mixing()) {
                use_pbl_column_mixing = true;
            }
        }

        // Set up the vertical implicit diffusion solve
        int n_impfac = pp.countval("vert_implicit_fac");
        AMREX_ALWAYS_ASSERT(n_impfac == 0 || n_impfac == 1 || n_impfac==3);
        if (n_impfac == 1) {
            amrex::Real fac_in;
            pp.get("vert_implicit_fac", fac_in);
            for (int lev = 0; lev <= max_level; lev++) {
                for (int i=0; i<3; ++i) {
                    vert_implicit_fac[lev][i] = fac_in;
                }
            }
        } else if (n_impfac == 3) {
            for (int lev = 0; lev <= max_level; lev++) {
                pp.getarr("vert_implicit_fac", vert_implicit_fac[lev]);
            }
        }

        // Record whether the user explicitly requested these
        const bool user_set_imp_thermal  = pp.contains("implicit_thermal_diffusion");
        const bool user_set_imp_moisture = pp.contains("implicit_moisture_diffusion");
        const bool user_set_imp_ke       = pp.contains("implicit_ke_diffusion");
        const bool user_set_imp_momentum = pp.contains("implicit_momentum_diffusion");

        // If true (default), include implicit contributions to vertical thermal diffusion
        pp.queryAdd("implicit_thermal_diffusion", implicit_thermal_diffusion);

        // If true (default), include implicit contributions to vertical moisture diffusion
        pp.queryAdd("implicit_moisture_diffusion", implicit_moisture_diffusion);

        // If true (default), include implicit contributions to vertical KE diffusion
        pp.queryAdd("implicit_ke_diffusion", implicit_ke_diffusion);

        // If true (default), include implicit contributions in tau13, tau23,
        pp.queryAdd("implicit_momentum_diffusion", implicit_momentum_diffusion);

        // If true (default false), also solve the compact terrain-metric part of the vertical
        // diffusion, K_h M d2/dz2 (ERF_TerrainImplicitMetric.H), implicitly (terrain-fitted
        // meshes only)
        pp.queryAdd("implicit_terrain_metric", implicit_terrain_metric);

        // The default is true (i.e. that it happens before the acoustic substepping).
        pp.queryAdd("implicit_before_substep", implicit_before_substep);
        for (int lev = 0; lev <= max_level; lev++) {
            if ( (timestepping_type[lev] != TimesteppingType::RK3_ImplicitSubstep) && !implicit_before_substep) {
                amrex::Print() << "implicit_before_substep cannot be false without substepping; setting to true." << "\n";
                implicit_before_substep = true;
            }
        }

        // A PBL scheme with its own column solve (SHOC, MYNN-EDMF with tendency coupling)
        // owns whatever vertical diffusion the host does not on that level.  The messages
        // list the levels they apply to, so a deep hierarchy prints each one once.
        {
            std::string ignore_scalar_levels, ignore_mom_levels, all_off_levels, partial_levels;
            int partial_lev = -1;
            for (int lev = 0; lev <= max_level; ++lev) {
                if (!turbChoice[lev].pbl_owns_vertical_mixing()) {
                    continue;
                }
                const std::string slev = " " + std::to_string(lev);
                const bool host_owns_scalars  = host_owns_vertical_scalar_diffusion(lev);
                const bool host_owns_momentum = host_owns_vertical_momentum_diffusion(lev);
                if (!host_owns_scalars &&
                    ( (user_set_imp_thermal  && implicit_thermal_diffusion ) ||
                      (user_set_imp_moisture && implicit_moisture_diffusion) ||
                      (user_set_imp_ke       && implicit_ke_diffusion      ) ) ) {
                    ignore_scalar_levels += slev;
                }
                if (!host_owns_momentum && user_set_imp_momentum && implicit_momentum_diffusion) {
                    ignore_mom_levels += slev;
                }
                if (!host_owns_scalars && !host_owns_momentum) {
                    all_off_levels += slev;
                } else {
                    // Only SHOC with erf.shoc.momentum_transport = none gets here, and that
                    // setting is global, so every such level hands the host the same components
                    partial_levels += slev;
                    partial_lev = lev;
                }
            }

            if (!ignore_scalar_levels.empty()) {
                amrex::Print() << "Ignoring erf.implicit_{thermal,moisture,ke}_diffusion = true at level(s)"
                               << ignore_scalar_levels << "; the PBL scheme owns vertical scalar diffusion there." << "\n";
            }
            if (!ignore_mom_levels.empty()) {
                amrex::Print() << "Ignoring erf.implicit_momentum_diffusion = true at level(s)"
                               << ignore_mom_levels << "; the PBL scheme owns vertical momentum diffusion there." << "\n";
            }
            // Make the resulting per-level configuration visible in the run log
            if (!all_off_levels.empty()) {
                amrex::Print() << "Turning off vertical implicit solve for all components at level(s)"
                               << all_off_levels << " since the PBL scheme owns diffusion there." << "\n";
            }
            if (partial_lev >= 0) {
                amrex::Print() << "At level(s)" << partial_levels << ", the PBL scheme hands vertical diffusion of"
                               << (host_owns_vertical_scalar_diffusion(partial_lev)   ? " scalars"  : "")
                               << (host_owns_vertical_momentum_diffusion(partial_lev) ? " momentum" : "")
                               << " to the host; keeping the vertical implicit solve on (theta = "
                               << do_implicit_thermal_diffusion(partial_lev)
                               << ", moisture = " << do_implicit_moisture_diffusion(partial_lev)
                               << ", tke = "      << do_implicit_ke_diffusion(partial_lev)
                               << ", momenta = "  << do_implicit_momentum_diffusion(partial_lev) << ")." << "\n";
            }
        }

        // Do not allow implicit vertical diff if user turns it off
        bool do_vert_implicit = true;
        pp.queryAdd("vert_implicit", do_vert_implicit);
        if (!do_vert_implicit) {
            for (int lev = 0; lev <= max_level; lev++) {
                amrex::Print() << "Turning off native vertical implicit solve from vert_implicit flag at level " << lev << std::endl;
                vert_implicit_fac[lev][0] = zero;
                vert_implicit_fac[lev][1] = zero;
                vert_implicit_fac[lev][2] = zero;
            }
        }

        // The implicit vertical diffusion is only second order at an anelastic or
        // pseudo-incompressible level (the RK2 / MidPoint integrators) when
        // the two stages are the midpoint method and the solve is done in the first stage
        // alone: S^* = S^n + (dt/2) F(S^*) and S^{n+1} = S^n + dt F(S^*) give
        // S^* = (S^n + S^{n+1})/2, i.e. the implicit midpoint rule.  Solving again in the
        // second stage would reduce the pair to backward Euler, and with the RK2 (Heun)
        // stages there is no stage that plays the role of the midpoint at all.
        for (int lev = 0; lev <= max_level; lev++) {
            if (compressibility_type[lev] != CompressibilityType::FullyCompressible) {
                if (timestepping_type[lev] == TimesteppingType::RK2) {
                    amrex::Print() << "Turning off native vertical implicit solve flag because anelastic at level " << lev
                                   << " with RK2 scheme." << std::endl;
                    vert_implicit_fac[lev][0] = zero;
                    vert_implicit_fac[lev][1] = zero;
                    vert_implicit_fac[lev][2] = zero;
                } else if (timestepping_type[lev] == TimesteppingType::MidPoint) {
                    if (do_vert_implicit && vert_implicit_fac[lev][0] != one) {
                        amrex::Print() << "Forcing implicit factor 1 in first stage of MidPoint to ensure second-order accuracy." << std::endl;
                        vert_implicit_fac[lev][0] = one;
                    }
                    if (vert_implicit_fac[lev][1] > zero) {
                        amrex::Print() << "Turning off the second-stage vertical implicit solve at level " << lev
                                       << " because anelastic with MidPoint solves in the first stage only."
                                       << std::endl;
                    }
                    // The anelastic / pseudo-incompressible integrator only takes two stages, so [2] is never used
                    vert_implicit_fac[lev][1] = zero;
                    vert_implicit_fac[lev][2] = zero;
                }
            }
        }

        // Do not allow implicit vertical diff with EB
        if (terrain_type == TerrainType::EB) {
            for (int lev = 0; lev <= max_level; lev++) {
                if (do_vert_implicit) {
                    amrex::Print() << "Implicit diffusion is not supported with EB; turning off at level " << lev << "\n";
                    vert_implicit_fac[lev][0] = zero;
                    vert_implicit_fac[lev][1] = zero;
                    vert_implicit_fac[lev][2] = zero;
                }
            }
        }

        // The EB diffusion path adds no buoyancy, shear or dissipation source for
        // a prognostic TKE closure, and does not carry nonlocal PBL countergradient fluxes
        if (terrain_type == TerrainType::EB) {
            for (int lev = 0; lev <= max_level; lev++) {
                if (turbChoice[lev].use_keqn) {
                    amrex::Error("erf.terrain_type = EB cannot be used with erf.les_type = Deardorff "
                                 "or erf.rans_type = kEqn: the EB diffusion path has no TKE sources");
                }
                const bool theta_cg = turbChoice[lev].uses_theta_countergradient();
                const bool moist_cg = turbChoice[lev].uses_moisture_countergradient();
                const bool mom_cg   = turbChoice[lev].uses_momentum_countergradient();
                if (theta_cg || moist_cg || mom_cg) {
                    const std::string cg_opt = (turbChoice[lev].pbl_type == PBLType::YSU)
                                             ? "erf.enable_ysu_countergradient"
                                             : "erf.enable_mrf_countergradient";
                    amrex::Abort(cg_opt + " is not supported with erf.terrain_type = EB at level " +
                                 std::to_string(lev) +
                                 ": the EB diffusion path does not carry countergradient fluxes");
                }
            }
        }

        // Do not allow implicit vertical diff on levels where all components are false
        {
            std::string all_off_levels;
            for (int lev = 0; lev <= max_level; lev++) {
                if (!do_implicit_thermal_diffusion(lev)  &&
                    !do_implicit_moisture_diffusion(lev) &&
                    !do_implicit_ke_diffusion(lev)       &&
                    !do_implicit_momentum_diffusion(lev)) {
                    all_off_levels += " " + std::to_string(lev);
                    vert_implicit_fac[lev][0] = zero;
                    vert_implicit_fac[lev][1] = zero;
                    vert_implicit_fac[lev][2] = zero;
                }
            }
            if (!all_off_levels.empty()) {
                amrex::Print() << "Thermal, moisture, KE, and momentum diffusion are all turned off at level(s)"
                               << all_off_levels << "; turning off vertical implicit solve there." << std::endl;
            }
        }

        // Which type of multilevel coupling
        coupling_type = CouplingType::TwoWay; // Default
        pp.query_enum_case_insensitive("coupling_type",coupling_type);

        // Test for hybrid (compressible + anelastic or pseudo-incompressible) -- in this case we must
        // use one-way coupling
        if (any_anelastic && any_compress) {
            coupling_type = CouplingType::OneWay;
        }

        // Which type of windfarm model
        windfarm_type = WindFarmType::None; // Default
        pp.query_enum_case_insensitive("windfarm_type",windfarm_type);

#ifndef ERF_USE_WINDFARM
        // Without windfarm support, any windfarm input is an error. This is checked here,
        // before the other windfarm checks, so that the reason for the failure is clear.
        // (erf.windfarm_type = None is allowed, since it is the default.)
        {
            const char* windfarm_keys[] = {"windfarm_loc_type", "windfarm_loc_table",
                                           "windfarm_spec_table", "windfarm_blade_table",
                                           "windfarm_airfoil_tables", "windfarm_spec_table_extra",
                                           "sampling_distance_by_D", "turb_disk_angle_from_x",
                                           "windfarm_x_shift", "windfarm_y_shift"};
            std::string windfarm_key_found;
            if (windfarm_type != WindFarmType::None) {
                windfarm_key_found = "windfarm_type";
            } else {
                for (const char* key : windfarm_keys) {
                    if (pp.contains(key)) {
                        windfarm_key_found = key;
                        break;
                    }
                }
            }
            if (!windfarm_key_found.empty()) {
                amrex::Error("erf." + windfarm_key_found + " is set in the inputs, but ERF was not "
                             "built with windfarm support. Rebuild with USE_WINDFARM=TRUE (gmake) or "
                             "-DERF_ENABLE_WINDFARM=ON (cmake).");
            }
        }
#endif

        windfarm_loc_type = WindFarmLocType::None;
        pp.query_enum_case_insensitive("windfarm_loc_type",windfarm_loc_type);

#ifdef ERF_USE_WINDFARM
        // These are read only with windfarm support. queryAdd writes the default of a
        // key that is not set back into the ParmParse table, and without windfarm support
        // the check above would then find that key on the next call of this function.
        pp.queryAdd("windfarm_loc_table",  windfarm_loc_table);
        pp.queryAdd("windfarm_spec_table", windfarm_spec_table);
        pp.queryAdd("windfarm_blade_table", windfarm_blade_table);
        pp.queryAdd("windfarm_airfoil_tables", windfarm_airfoil_tables);
        pp.queryAdd("windfarm_spec_table_extra", windfarm_spec_table_extra);

        // Sampling distance upstream of the turbine to find the
        // incoming free stream velocity as a factor of the diameter of the
        // turbine. ie. the sampling distance will be this number multiplied
        // by the diameter of the turbine
        pp.queryAdd("sampling_distance_by_D", sampling_distance_by_D);
        pp.queryAdd("turb_disk_angle_from_x", turb_disk_angle);

        pp.queryAdd("windfarm_x_shift",windfarm_x_shift);
        pp.queryAdd("windfarm_y_shift",windfarm_y_shift);
#endif
        // Test if time averaged data is to be output
        pp.queryAdd("time_avg_vel",time_avg_vel);

        // Interval means and resolved turbulent moments for plotfile output
        pp.queryAdd("compute_mean_vars", compute_mean_vars);
        pp.queryAdd("mean_vars_reset_mode", mean_vars_reset_mode);
        pp.queryAdd("mean_vars_reset_time", mean_vars_reset_time);

        if (compute_mean_vars &&
            mean_vars_reset_mode != "plotfile" && mean_vars_reset_mode != "time") {
            amrex::Error("erf.mean_vars_reset_mode must be either 'plotfile' or 'time'");
        }
        if (compute_mean_vars && mean_vars_reset_mode == "time" &&
            mean_vars_reset_time < zero) {
            amrex::Error("erf.mean_vars_reset_time must be non-negative when "
                         "erf.mean_vars_reset_mode = 'time'");
        }

        // The inputs of the custom binary forcing, under erf.custom_binary.<name>, or (deprecated)
        //    under their former names erf.hindcast_<...>; giving both stops the run
        amrex::ParmParse pp_cb("erf.custom_binary");
        auto query_custom_binary = [&] (const char* name, const char* old_name, auto& val) {
            const bool has_new = pp_cb.contains(name);
            const bool has_old = pp.contains(old_name);
            if (has_new && has_old) {
                amrex::Error(std::string("ERROR: erf.custom_binary.") + name +
                             " is also given under its former name erf." + old_name);
            }
            if (has_old) {
                amrex::Print() << "WARNING: erf." << old_name << " is deprecated; please replace it by "
                               << "erf.custom_binary." << name << std::endl;
                pp.query(old_name, val);
            } else {
                pp_cb.queryAdd(name, val);
            }
        };

        query_custom_binary("lateral_forcing", "hindcast_lateral_forcing", custom_binary_lateral_forcing);

        // The file of a CustomBinary run gives the latitude of every column; say so if Coriolis
        //    has been told not to use it
        if (init_type == InitType::CustomBinary && use_coriolis && !variable_coriolis) {
            amrex::Print() << "WARNING: erf.init_type = CustomBinary with erf.variable_coriolis = false:"
                           << " Coriolis uses the constant erf.latitude, not the latitude of the file"
                           << (latitude_in_inputs ? "" : ", and erf.latitude is not set (default 90 degrees)")
                           << std::endl;
        }

        if (custom_binary_lateral_forcing) {
            query_custom_binary("boundary_data_dir", "hindcast_boundary_data_dir", custom_binary_boundary_data_dir);

            if(custom_binary_boundary_data_dir.empty()) {
                amrex::Error("ERROR: Missing input parameter 'erf.custom_binary.boundary_data_dir' for boundary data for lateral forcing");
            }
            query_custom_binary("data_interval_in_hrs", "hindcast_data_interval_in_hrs", custom_binary_data_interval_in_hrs);
            if(custom_binary_data_interval_in_hrs < zero) {
                amrex::Error("ERROR: Input parameter 'erf.custom_binary.data_interval_in_hrs' which is the time interval between the "
                             "data files is either missing or set to less than zero");
            }
            query_custom_binary("lateral_sponge_strength", "hindcast_lateral_sponge_strength", custom_binary_lateral_sponge_strength);
            query_custom_binary("lateral_sponge_length", "hindcast_lateral_sponge_length", custom_binary_lateral_sponge_length);

            query_custom_binary("zhi_sponge_length", "hindcast_zhi_sponge_length", custom_binary_zhi_sponge_length);
            query_custom_binary("zhi_sponge_strength", "hindcast_zhi_sponge_strength", custom_binary_zhi_sponge_strength);

            query_custom_binary("zhi_sponge_damping", "hindcast_zhi_sponge_damping", custom_binary_zhi_sponge_damping);

            if (custom_binary_lateral_forcing and custom_binary_lateral_sponge_strength < zero) {
                amrex::Error("ERROR: Missing input parameter 'erf.custom_binary.lateral_sponge_strength' or it is specified to be less than zero");
            }

            if (custom_binary_lateral_forcing and custom_binary_lateral_sponge_length < zero) {
                amrex::Error("ERROR: Missing input parameter 'erf.custom_binary.lateral_sponge_length' or it is specified to be less than zero");
            }

            if (custom_binary_zhi_sponge_damping and custom_binary_zhi_sponge_length < zero) {
                amrex::Error("ERROR: Missing input parameter 'erf.custom_binary.zhi_sponge_length' or it is specified to be less than zero");
            }

            if (custom_binary_zhi_sponge_damping and custom_binary_zhi_sponge_strength < zero) {
                amrex::Error("ERROR: Missing input parameter 'erf.custom_binary.zhi_sponge_strength' or it is specified to be less than zero");
            }
        }

        // The lateral forcing and the real-data boundary conditions of a wrfbdy or met_em file
        //    would both drive the lateral boundaries
        if (custom_binary_lateral_forcing && use_real_bcs) {
            amrex::Error("ERROR: 'erf.custom_binary.lateral_forcing' cannot be used with the real-data lateral "
                         "boundary conditions; set erf.use_real_bcs = false");
        }

        query_custom_binary("surface_forcing", "hindcast_surface_bcs", custom_binary_surface_forcing);
        if(custom_binary_surface_forcing) {
            // What a disagreement between the run's own land mask (WRFInput, Metgrid) and the
            //    surface files' does
            pp_cb.queryAdd("mask_check", custom_binary_mask_check);
            if (custom_binary_mask_check != "abort" && custom_binary_mask_check != "warn" &&
                custom_binary_mask_check != "off") {
                amrex::Error("ERROR: erf.custom_binary.mask_check must be abort, warn or off");
            }
            query_custom_binary("surface_data_dir", "hindcast_surface_data_dir", custom_binary_surface_data_dir);
            if (custom_binary_surface_data_dir.empty()) {
                amrex::Error("ERROR: Missing input parameter 'erf.custom_binary.surface_data_dir' for the surface data");
            }
            // The surface files are one every erf.custom_binary.data_interval_in_hrs, as the
            //    lateral-forcing files are, with or without lateral forcing (which has read it)
            if (!custom_binary_lateral_forcing) {
                query_custom_binary("data_interval_in_hrs", "hindcast_data_interval_in_hrs", custom_binary_data_interval_in_hrs);
            }
            if (custom_binary_data_interval_in_hrs <= zero) {
                amrex::Error("ERROR: Input parameter 'erf.custom_binary.data_interval_in_hrs' which is the time interval between the "
                             "data files is either missing or not positive");
            }
        }

        // The hurricane eye tracker, under erf.hurricane_tracker.<name> (beside the keys of the
        //    hurricane_tracker refinement indicator), or (deprecated) under its former names
        amrex::ParmParse pp_ht("erf.hurricane_tracker");
        auto query_tracker = [&] (const char* name, const char* old_name, auto& val) {
            const bool has_new = pp_ht.contains(name);
            const bool has_old = pp.contains(old_name);
            if (has_new && has_old) {
                amrex::Error(std::string("ERROR: erf.hurricane_tracker.") + name +
                             " is also given under its former name erf." + old_name);
            }
            if (has_old) {
                amrex::Print() << "WARNING: erf." << old_name << " is deprecated; please replace it by "
                               << "erf.hurricane_tracker." << name << std::endl;
                pp.query(old_name, val);
            } else {
                pp_ht.queryAdd(name, val);
            }
        };
        query_tracker("output", "io_hurricane_eye_tracker", io_hurricane_eye_tracker);
        if (io_hurricane_eye_tracker) {
            query_tracker("eye_latitude", "hurricane_eye_latitude", hurricane_eye_latitude);
            query_tracker("eye_longitude", "hurricane_eye_longitude", hurricane_eye_longitude);
            if(hurricane_eye_latitude == amrex::Real(-1e10) or hurricane_eye_longitude == amrex::Real(-1e10)) {
                amrex::Error("ERROR: 'erf.hurricane_tracker.output' writes out the files that track the eye of the hurricane,"
                             " and needs its approximate location in the initial condition:"
                             " erf.hurricane_tracker.eye_latitude and erf.hurricane_tracker.eye_longitude");
            }
            // The tracker reads the latitude and longitude of each column, which only these
            // initializations give
            if (init_type != InitType::WRFInput && init_type != InitType::Metgrid &&
                init_type != InitType::CustomBinary) {
                amrex::Error("ERROR: 'erf.hurricane_tracker.output' needs the latitude and longitude of each"
                             " column: erf.init_type must be WRFInput, Metgrid or CustomBinary");
            }
        }

        pp.queryAdd("is_init_for_ensemble", is_init_for_ensemble);
        if(is_init_for_ensemble) {
            amrex::ParmParse pp_ens("ensemble");
            pp_ens.queryAdd("n_members", n_ensemble);
            if(n_ensemble < 2) {
                amrex::Abort("You are using an ensemble run. There needs to be at least 2 ensemble members. "
                             "erf.n_ensemble must be >=2.");
            }
            pp_ens.queryAdd("coarse_bckgnd_data_file", coarse_bckgnd_data_file);
            if (coarse_bckgnd_data_file.empty()) {
                amrex::Abort("coarse_bckgnd_data_file is empty! For ensmeble simulations, there needs to be a coarse background file which "
                             "contains the data which will be interpolated onto the fine mesh. There has to a entry ensemble.coarse_bckgnd_data_file "
                             "which contains the filename in the inputs.");
            }
            // Standard deviation of the perturbation of each variable, in the units of the
            // variable.  A variable with the value 0 is not perturbed.
            pp_ens.queryAdd("ens_pert_std_rho",   ens_pert_std_rho);
            pp_ens.queryAdd("ens_pert_std_theta", ens_pert_std_theta);
            pp_ens.queryAdd("ens_pert_std_u",     ens_pert_std_u);
            pp_ens.queryAdd("ens_pert_std_v",     ens_pert_std_v);
            pp_ens.queryAdd("ens_pert_std_w",     ens_pert_std_w);
            pp_ens.queryAdd("ens_pert_std_qv",    ens_pert_std_qv);
            pp_ens.queryAdd("ens_pert_std_qc",    ens_pert_std_qc);
            pp_ens.queryAdd("ens_pert_std_qrain", ens_pert_std_qrain);
            if(ens_pert_std_rho < 0.0 || ens_pert_std_theta < 0.0 ||
               ens_pert_std_u   < 0.0 || ens_pert_std_v     < 0.0 ||
               ens_pert_std_w   < 0.0 || ens_pert_std_qv    < 0.0 ||
               ens_pert_std_qc  < 0.0 || ens_pert_std_qrain < 0.0) {
                amrex::Error("The standard deviations of the ensemble perturbations, ensemble.ens_pert_std_rho, "
                             "_theta, _u, _v, _w, _qv, _qc and _qrain, cannot be negative");
            }
            if(ens_pert_std_rho == 0.0 && ens_pert_std_theta == 0.0 &&
               ens_pert_std_u   == 0.0 && ens_pert_std_v     == 0.0 &&
               ens_pert_std_w   == 0.0 && ens_pert_std_qv    == 0.0 &&
               ens_pert_std_qc  == 0.0 && ens_pert_std_qrain == 0.0) {
                amrex::Error("You are using initialization for ensemble simulations using the inputs option "
                             "ensemble.is_init_for_ensemble=true. In this case, the standard deviation of the "
                             "perturbation added to the background state has to be greater than 0.0 for at "
                             "least one variable. Set one or more of ensemble.ens_pert_std_rho [kg/m3], "
                             "ensemble.ens_pert_std_theta [K], ensemble.ens_pert_std_u, ensemble.ens_pert_std_v, "
                             "ensemble.ens_pert_std_w [m/s], ensemble.ens_pert_std_qv, ensemble.ens_pert_std_qc "
                             "and ensemble.ens_pert_std_qrain [kg/kg]");
            }
            // ens_pert_amplitude is read but not used at present: the amplitude of the perturbation
            // of each variable is its standard deviation above.
            pp_ens.queryAdd("ens_pert_amplitude", ens_pert_amplitude);
            if(ens_pert_amplitude <= 0.0) {
                amrex::Error("ensemble.ens_pert_amplitude has to be greater than 0.0");
            }
            // ens_pert_correlated_radius is the radius in every direction; the per-direction
            // options replace it in their own direction.
            pp_ens.queryAdd("ens_pert_correlated_radius", ens_pert_correlated_radius);
            ens_pert_correlated_radius_x = ens_pert_correlated_radius;
            ens_pert_correlated_radius_y = ens_pert_correlated_radius;
            ens_pert_correlated_radius_z = ens_pert_correlated_radius;
            pp_ens.queryAdd("ens_pert_correlated_radius_x", ens_pert_correlated_radius_x);
            pp_ens.queryAdd("ens_pert_correlated_radius_y", ens_pert_correlated_radius_y);
            pp_ens.queryAdd("ens_pert_correlated_radius_z", ens_pert_correlated_radius_z);
            if(ens_pert_correlated_radius_x <= 0.0 ||
               ens_pert_correlated_radius_y <= 0.0 ||
               ens_pert_correlated_radius_z <= 0.0) {
                amrex::Error("You are using initialization with spatially correlated perturbations using the inputs option "
                             "erf.is_init_for_ensemble=true. In this case, the spatial correlation radius has to be given "
                             "in every direction and has to be greater than 0.0. Set ensemble.ens_pert_correlated_radius_x, "
                             "ensemble.ens_pert_correlated_radius_y and ensemble.ens_pert_correlated_radius_z, or set "
                             "ensemble.ens_pert_correlated_radius to use one value in every direction");
            }
        }
    }

    /**
     * @brief Validate solver options after geometry and boundary conditions are known.
     * @param max_level Maximum AMR level configured for the run.
     * @param geom_vect Geometry for each AMR level.
     * @param phys_bc_type Physical boundary-condition types.
     */
    void check_params (int max_level, const amrex::Vector<amrex::Geometry>& geom_vect, amrex::GpuArray<ERF_BC, AMREX_SPACEDIM*2> phys_bc_type)
    {
        // The weighted average down acts only where covered coarse cells are averaged down
        if (if_average_down == "fluid_mass") {
            if (max_level > 0 && coupling_type == CouplingType::TwoWay) {
                amrex::Print() << "Immersed forcing: erf.if_average_down = fluid_mass (the cell average down "
                               << "over refined levels is weighted by the fluid mass of the fine cells)\n";
            } else {
                amrex::Warning("erf.if_average_down = fluid_mass has no effect without refined levels "
                               "(amr.max_level > 0) and erf.coupling_type = TwoWay");
            }
        }
        if (if_fraction_stress) {
            // The face-above spacing factor is bounded only while z0 < dz/4 (then d2 > d1 for
            // every solid fraction and the fluid centroid of a full wall cell sits above 2 z0)
            for (int lev = 0; lev <= max_level; ++lev) {
                const amrex::Real dz = geom_vect[lev].CellSize(2);
                if (!(if_z0 < amrex::Real(0.25) * dz)) {
                    amrex::Abort("erf.if_wall_form = fraction_stress needs erf.if_z0 < dz/4 on every level (level " +
                                 std::to_string(lev) + ": z0 = " + std::to_string(if_z0) + " m, dz = " +
                                 std::to_string(dz) + " m)");
                }
            }
        }
        if (if_fraction_stress && (if_wall_tke || if_flat_wall_dissipation)) {
            bool any_keqn = false;
            for (int lev = 0; lev <= max_level; ++lev) {
                any_keqn = any_keqn || (turbChoice[lev].rans_type == RANSType::kEqn);
            }
            if (!any_keqn) {
                amrex::Abort("erf.if_wall_tke and erf.if_flat_wall_dissipation act on the k-eqn RANS closure: "
                             "set erf.rans_type = kEqn on a level, or turn them off (erf.if_flat_wall_dissipation = false)");
            }
        }
        if (if_fraction_stress) {
            amrex::Print() << "Immersed forcing: erf.if_wall_form = fraction_stress (wall stress in the wall cell, "
                           << "the wall face closed to diffusion; face spacing "
                           << ((if_wall_face_spacing == 2) ? "log" : (if_wall_face_spacing == 1) ? "physical" : "grid")
                           << ", wall TKE " << (if_wall_tke ? "on" : "off")
                           << ", flat-wall dissipation " << (if_flat_wall_dissipation ? "on" : "off") << ")\n";
            if (moisture_type != MoistureType::None) {
                amrex::Print() << "Immersed forcing: the moisture species see a closed wall "
                               << "(no diffusion through the wall face, held in the solid); surface moisture condition: ";
                if (if_surf_moist_flux != zero) {
                    amrex::Print() << "flux erf.if_surf_moist_flux = " << if_surf_moist_flux << " kg/kg m/s (q* = -F_q/u*)";
                } else if (if_surf_moist >= zero) {
                    amrex::Print() << "surface mixing ratio erf.if_surf_moist = " << if_surf_moist << " kg/kg";
                } else {
                    amrex::Print() << "none (q* = 0)";
                }
                if (moisture_indices.qv != MoistureComponentIndices::absent &&
                    (if_surf_temp_flux != amrex::Real(1e-8) || if_init_surf_temp > zero || if_Olen_in != amrex::Real(1e-8) ||
                     if_surf_moist_flux != zero || if_surf_moist >= zero)) {
                    amrex::Print() << "; the Obukhov length uses theta_v and theta_v* = theta* (1 + epsv qv) + epsv theta q*";
                }
                amrex::Print() << "\n";
            }
        }
        // The log-law coarse/fine fill acts only on refined levels
        if (cf_loglaw_fill) {
            const bool immersed = (terrain_type == TerrainType::ImmersedForcing ||
                                   buildings_type == BuildingsType::ImmersedForcing);
            if (!immersed && phys_bc_type[amrex::Orientation(amrex::Direction::z, amrex::Orientation::low)] != ERF_BC::surface_layer) {
                amrex::Abort("erf.cf_loglaw_fill needs an immersed surface (erf.terrain_type or "
                             "erf.buildings_type = ImmersedForcing) or zlo.type = surface_layer");
            }
            if (max_level > 0) {
                amrex::Print() << "Coarse/fine faces: erf.cf_loglaw_fill = true (the wall coarse face's flux is shared "
                               << "among its fine sub-faces by the integral of ln(1 + z/z0), z0 = " << cf_loglaw_z0 << " m)\n";
            } else {
                amrex::Warning("erf.cf_loglaw_fill has no effect without refined levels (amr.max_level > 0)");
            }
        }
        if (perturbation_auto && any_perturbation() &&
            (terrain_type == TerrainType::EB || terrain_type == TerrainType::ImmersedForcing)) {
            amrex::Abort("Automatic perturbations currently support flat, stretched, and fitted-terrain meshes; "
                         "immersed/embedded terrain requires a ground-relative parent PBL-height conversion");
        }
#if 0
        // Warn for PBL models and moisture - these may not yet be compatible
        for (int lev = 0; lev <= max_level; lev++) {
            if ((moisture_type != MoistureType::None) && (turbChoice[lev].pbl_type != PBLType::None)) {
                amrex::Warning("\n*** WARNING: Moisture may not yet be compatible with PBL models, \n    proceed with caution ***");
            }
        }
#endif
        //
        // Buoyancy type check
        //
        for (int lev = 0; lev <= max_level; lev++) {
            if (buoyancy_type[lev] != 1 && buoyancy_type[lev] != 2 && buoyancy_type[lev] != 3 && buoyancy_type[lev] != 4) {
                amrex::Error("buoyancy_type must be 1, 2, 3 or 4");
            }
        }

        if (!use_lagged_delta_rt && !(terrain_type == TerrainType::MovingFittedMesh)) {
            amrex::Error("Can't turn off lagged_delta_rt when terrain not moving");
        }

        //
        // Wind farm checks
        //
        if (windfarm_type==WindFarmType::SimpleAD and sampling_distance_by_D < zero) {
             amrex::Error("To use simplified actuator disks, you need to provide a variable"
                           " erf.sampling_distance_by_D in the inputs which specifies the upstream"
                           " distance as a factor of the turbine diameter at which the incoming free stream"
                           " velocity will be computed at.");
        }
        if ( (windfarm_type==WindFarmType::SimpleAD ||
              windfarm_type==WindFarmType::GeneralAD ) && turb_disk_angle < zero) {
            amrex::Error("To use simplified actuator disks, you need to provide a variable"
                          " erf.turb_disk_angle_from_x in the inputs which is the angle of the face of the"
                          " turbine disk from the x-axis. A turbine facing an oncoming flow in the x-direction"
                          " will have turb_disk_angle value of 90 deg.");
        }
#ifdef ERF_USE_WINDFARM
        // Without a location type no turbine table is read, and the model would run on empty tables
        if (windfarm_type != WindFarmType::None && windfarm_loc_type == WindFarmLocType::None) {
            amrex::Error(std::string("erf.windfarm_type = ") + amrex::getEnumNameString(windfarm_type)
                         + " needs erf.windfarm_loc_type, either lat_lon or x_y, with the turbine locations"
                         " in erf.windfarm_loc_table and their specifications in erf.windfarm_spec_table.");
        }
        if (windfarm_loc_type == WindFarmLocType::lat_lon and (windfarm_x_shift < zero or windfarm_y_shift < zero)) {
            amrex::Error("You are using windfarms with latitude-logitude option to position the turbines."
                         " For this you should provide the inputs erf.windfarm_x_shift and"
                         " erf.windfarm_y_shift which are the values by which the bounding box of the"
                         " windfarm is shifted from the x and the y axes.");
        }
#endif


        if ( (const_massflux_u != 0) && !(geom_vect[0].isPeriodic(0)) ) {
            amrex::Error("Constant mass flux (in x) should be used with periodic boundaries");
        }

        if ( (const_massflux_v != 0) && !(geom_vect[0].isPeriodic(1)) ) {
            amrex::Error("Constant mass flux (in y) should be used with periodic boundaries");
        }

        // Mesoscale diffusion -- test if LES appropriate with this dx,dy
        for (int lev = 0; lev <= max_level; lev++) {
            if ((geom_vect[lev].CellSize(0) > amrex::Real(2000.)) || (geom_vect[lev].CellSize(1) > amrex::Real(2000.)))
            {
                if ( (turbChoice[lev].les_type == LESType::Smagorinsky) && !turbChoice[lev].smag2d ) {
                    amrex::Warning("Should use 2-D Smagorinsky for mesoscale resolution");
                } else if (turbChoice[lev].les_type == LESType::Deardorff) {
                    amrex::Warning("Should not use Deardorff LES for mesoscale resolution");
                }
            }
        }

        // Turn off implicit solve if we have no diffusion
        bool l_use_kturb = turbChoice[0].use_kturb;
        for (int lev = 1; lev <= max_level; lev++) {
            l_use_kturb = (l_use_kturb || turbChoice[lev].use_kturb);
        }
        bool l_use_diff    = ( (diffChoice.molec_diff_type != MolecDiffType::None) || l_use_kturb );

        for (int lev = 0; lev <= max_level; lev++) {
            bool l_implicit_diff = (vert_implicit_fac[lev][0] > zero ||
                                    vert_implicit_fac[lev][1] > zero ||
                                    vert_implicit_fac[lev][2] > zero);
            if (l_implicit_diff && !l_use_diff) {
                amrex:: Print() << "No molecular or turbulent diffusion, turning off implicit solve at level " << lev << std::endl;
                vert_implicit_fac[lev][0] = zero;
                vert_implicit_fac[lev][1] = zero;
                vert_implicit_fac[lev][2] = zero;
            }
        }

        // Two-way coupling refluxes the diffusive fluxes of the slow scalars, but not on an EB mesh
        if (coupling_type == CouplingType::TwoWay && terrain_type == TerrainType::EB &&
            max_level > 0 && l_use_diff) {
            amrex::Warning("erf.coupling_type = TwoWay with erf.terrain_type = EB does not reflux the "
                           "diffusive fluxes: diffusion does not conserve the scalars across "
                           "coarse/fine boundaries");
        }

        // The implicit terrain metric is a change to the vertical implicit solves on a
        // terrain-fitted mesh; refuse it where it could not do anything.  This comes after
        // every block that can turn the implicit solve off.
        if (implicit_terrain_metric) {
            if (mesh_type != MeshType::VariableDz) {
                amrex::Abort("erf.implicit_terrain_metric = true requires a terrain-fitted mesh with "
                             "non-flat terrain (erf.terrain_type = StaticFittedMesh or MovingFittedMesh); "
                             "on a flat or a purely stretched mesh there are no terrain-metric terms");
            }
            // In a stage without the implicit solve the whole averaged metric term is explicit
            // for that stage.  On the steep ridge test the option gained little with 1 1 0
            // and ran worse than without it with anelastic MidPoint (measured before the exact
            // split: 15 s instead of 30 s), while 1 1 1 recovered the full time step.  The rule
            // is measured, not derived: every stage must solve implicitly.
            for (int lev = 0; lev <= max_level; lev++) {
                for (int i = 0; i < 3; ++i) {
                    if (vert_implicit_fac[lev][i] <= zero) {
                        amrex::Abort("erf.implicit_terrain_metric = true needs the vertical implicit solve "
                                     "in every Runge-Kutta stage at every level, but erf.vert_implicit_fac "
                                     "is not positive in stage " + std::to_string(i+1) + " at level " +
                                     std::to_string(lev) + ".  Set erf.vert_implicit_fac = 1 1 1; the "
                                     "option cannot be used where the implicit solve is turned off "
                                     "(erf.vert_implicit = false, every erf.implicit_*_diffusion = false, "
                                     "no molecular or turbulent diffusion, or anelastic, which solves in "
                                     "its first stage only or not at all)");
                    }
                }
            }
            // The momentum solves carry most of the stiffness; with them explicit the option
            // treats only the scalar metric terms implicitly
            std::string explicit_mom_levels;
            for (int lev = 0; lev <= max_level; lev++) {
                if (!do_implicit_momentum_diffusion(lev)) {
                    explicit_mom_levels += " " + std::to_string(lev);
                }
            }
            if (!explicit_mom_levels.empty()) {
                amrex::Print() << "WARNING: erf.implicit_terrain_metric = true with "
                               << "implicit momentum diffusion off at level(s)" << explicit_mom_levels
                               << ": there the momentum terrain-metric terms stay explicit; only the "
                               << "scalars are treated implicitly" << std::endl;
            }
        } else if (mesh_type == MeshType::VariableDz) {
            // On a terrain-fitted mesh the projected horizontal stresses carry K_h, and their
            // terrain-metric part K_h h^2 d2/dz2 is explicit in any stage without the implicit
            // solve.  On steep slopes that limits the time step (steep test ridge: 45 s before
            // #4214 was fixed, 15 s after, at the default 1 1 0).  Say so once at start-up.
            bool explicit_stage_with_kh = false;
            for (int lev = 0; lev <= max_level; lev++) {
                if (turbChoice[lev].les_type == LESType::None) { continue; }
                for (int i = 0; i < 3; ++i) {
                    if (vert_implicit_fac[lev][i] <= zero) { explicit_stage_with_kh = true; }
                }
            }
            if (explicit_stage_with_kh) {
                amrex::Print() << "NOTE: terrain-fitted mesh with an LES closure (horizontal eddy "
                               << "viscosity K_h) and an explicit vertical-diffusion stage "
                               << "(erf.vert_implicit_fac has a zero): the terrain-metric term "
                               << "K_h h^2 d2/dz2 stays explicit there and limits the time step on "
                               << "steep slopes.  To relax it, use erf.vert_implicit_fac = 1 1 1 with "
                               << "erf.implicit_terrain_metric = true, or erf.smag2d_slope_limiter = true "
                               << "for Smagorinsky2D; erf.diffusive_dt_check reports the limit."
                               << std::endl;
            }
        }

        for (int lev = 0; lev <= max_level; lev++) {
            turbChoice[lev].check_params(phys_bc_type);
        }
    }

    /**
     * @brief Print the configured solver, physics, and transport options.
     * @param max_level Maximum AMR level configured for the run.
     * @param pp_prefix ParmParse prefix used to display nested choices.
     */
    void display (int max_level, std::string pp_prefix)
    {
        amrex::Print() << "SOLVER CHOICE: " << std::endl;
        if (perturbation_auto) {
            amrex::Print() << "Automatic LES-nest perturbations: parent update period = "
                           << perturbation_auto_period << " s, PBL height fraction = "
                           << perturbation_auto_pbl_fraction << std::endl;
        }
        for (int lev = 0; lev <= max_level; lev++) {
            amrex::Print() << "At level " << lev << " : " << std::endl;
            if (compressibility_type[lev] != CompressibilityType::FullyCompressible) {
                amrex::Print() << ((compressibility_type[lev] == CompressibilityType::PseudoIncompressible)
                                   ? "   pseudo-incompressible" : "   anelastic")
                               << " with no substepping, using the "
                               << ((timestepping_type[lev] == TimesteppingType::MidPoint) ? "MidPoint" : "RK2")
                               << " integrator" << std::endl;
            } else {
               if (timestepping_type[lev] == TimesteppingType::RK3_NoSubstepping) {
                   amrex::Print() << "   compressible with no substepping" << std::endl;
               } else if (timestepping_type[lev] == TimesteppingType::RK3_ImplicitSubstep) {
                   amrex::Print() << "   compressible with implicit substepping" << std::endl;
               }
           }
           if (fixed_density[lev]) {
               amrex::Print() << "   and fixed density" << std::endl;
           }
        }

        for (int lev = 0; lev <= max_level; lev++) {
            amrex::Print() << "vert_implicit_fac at level " << lev << " : "
                           << vert_implicit_fac[lev][0] << " "
                           << vert_implicit_fac[lev][1] << " "
                           << vert_implicit_fac[lev][2];
            if (vert_implicit_fac[lev][0] > zero ||
                vert_implicit_fac[lev][1] > zero ||
                vert_implicit_fac[lev][2] > zero)
            {
                amrex::Print() << " (theta = " << do_implicit_thermal_diffusion(lev)
                               << ", moisture = " << do_implicit_moisture_diffusion(lev)
                               << ", tke = " << do_implicit_ke_diffusion(lev)
                               << ", momenta = " << do_implicit_momentum_diffusion(lev);
                if (implicit_terrain_metric) {
                    amrex::Print() << "; terrain metric implicit";
                }
                amrex::Print() << ")";
            }
            amrex::Print() << std::endl;
        }
        amrex::Print() << "use_coriolis                : " << use_coriolis << std::endl;
        amrex::Print() << "use_gravity                 : " << use_gravity << std::endl;

        if (moisture_type == MoistureType::SAM) {
            amrex::Print() << "Moisture Model: SAM" << std::endl;
        } else if (moisture_type == MoistureType::SAM_NoIce) {
            amrex::Print() << "Moisture Model: SAM No Ice" << std::endl;
        } else if (moisture_type == MoistureType::SAM_NoPrecip_NoIce) {
            amrex::Print() << "Moisture Model: SAM No Precip No Ice" << std::endl;
        } else if (moisture_type == MoistureType::Morrison) {
            amrex::Print() << "Moisture Model: Morrison" << std::endl;
        } else if (moisture_type == MoistureType::Morrison_NoIce) {
            amrex::Print() << "Moisture Model: Morrison_NoIce" << std::endl;
        } else if (moisture_type == MoistureType::WSM6) {
            amrex::Print() << "Moisture Model: WSM6" << std::endl;
        } else if (moisture_type == MoistureType::WDM6) {
            amrex::Print() << "Moisture Model: WDM6" << std::endl;
        } else if (moisture_type == MoistureType::Kessler) {
            amrex::Print() << "Moisture Model: Kessler" << std::endl;
        } else if (moisture_type == MoistureType::Kessler_NoRain) {
            amrex::Print() << "Moisture Model: Kessler No Rain" << std::endl;
        } else if (moisture_type == MoistureType::SatAdj) {
            amrex::Print() << "Moisture Model: Saturation Adjustment" << std::endl;
        } else if (moisture_type == MoistureType::SuperDroplets) {
            amrex::Print() << "Moisture Model: SuperDroplets" << std::endl;
        } else if (moisture_type == MoistureType::MoistNoCondensation) {
            amrex::Print() << "Moisture Model: MoistNoCondensation" << std::endl;
        } else if (moisture_type == MoistureType::SBM) {
            amrex::Print() << "Moisture Model: SBM mapped spectral advection (M3)" << std::endl;
        } else {
            amrex::Print() << "Moisture Model: None" << std::endl;
        }
        amrex::Print() << "Saturation Method: " << amrex::getEnumNameString(saturation_method);
        if (override_native_saturation) {
            amrex::Print() << " (overrides the Morrison/WSM6/WDM6 correlations)";
        }
        amrex::Print() << std::endl;

        if (terrain_type == TerrainType::StaticFittedMesh) {
            amrex::Print() << "Terrain Type: StaticFittedMesh" << std::endl;
        } else if (terrain_type == TerrainType::MovingFittedMesh) {
            amrex::Print() << "Terrain Type: MovingFittedMesh" << std::endl;
        } else if (terrain_type == TerrainType::EB) {
            amrex::Print() << "Terrain Type: EB" << std::endl;
            ebChoice.display();
        } else if (terrain_type == TerrainType::ImmersedForcing) {
            amrex::Print() << "Terrain Type: ImmersedForcing" << std::endl;
        } else {
            amrex::Print() << "Terrain Type: None" << std::endl;
        }

        amrex::Print() << "Flat fitted terrain: "
                       << (flat_terrain ? "true" : "false") << std::endl;

        if (buildings_type == BuildingsType::ImmersedForcing) {
            amrex::Print() << "Buildings Type: ImmersedForcing" << std::endl;
            amrex::Print() << "   Active levels:";
            for (int lev = 0; lev <= max_level; ++lev) {
                amrex::Print() << " " << building_if_lev_active[lev];
            }
            amrex::Print() << std::endl;
        } else {
            amrex::Print() << "Buildings Type: None" << std::endl;
        }

        if (mesh_type == MeshType::ConstantDz) {
            amrex::Print() << "   Mesh Type: ConstantDz" << std::endl;
        } else if (mesh_type == MeshType::StretchedDz) {
            amrex::Print() << "   Mesh Type: StretchedDz" << std::endl;
        } else if (mesh_type == MeshType::VariableDz) {
            amrex::Print() << "   Mesh Type: VariableDz" << std::endl;
        } else {
            amrex::Error("No mesh_type set!");
        }

        amrex::Print() << "ABL Driver Type: " << std::endl;
        if (abl_driver_type == ABLDriverType::None) {
            amrex::Print() << "    None" << std::endl;
        } else if (abl_driver_type == ABLDriverType::PressureGradient) {
            amrex::Print() << "    Pressure Gradient "
                           << amrex::RealVect(abl_pressure_grad[0],abl_pressure_grad[1],abl_pressure_grad[2])
                           << std::endl;
        } else if (abl_driver_type == ABLDriverType::GeostrophicWind) {
            amrex::Print() << "    Geostrophic Wind "
                           << amrex::RealVect(abl_geo_forcing[0],abl_geo_forcing[1],abl_geo_forcing[2])
                           << std::endl;
        }

        if (max_level > 0) {
            amrex::Print() << "Coupling Type: " << std::endl;
            if (coupling_type == CouplingType::TwoWay) {
                amrex::Print() << "    Two-way" << std::endl;
            } else if (coupling_type == CouplingType::OneWay) {
                amrex::Print() << "    One-way" << std::endl;
            }
        }

        if (rad_type == RadiationType::RRTMGP) {
            amrex::Print() << "Radiation Model: RRTMGP" << std::endl;
        } else if (rad_type == RadiationType::Simple) {
            amrex::Print() << "Radiation Model: Simple" << std::endl;
        } else if (rad_type == RadiationType::TwoStream) {
            amrex::Print() << "Radiation Model: TwoStream" << std::endl;
        } else {
            amrex::Print() << "Radiation Model: None" << std::endl;
        }

        amrex::Print() << "Gradp_type                  : " << amrex::getEnumNameString(gradp_type) << std::endl;
        amrex::Print() << "Gradp_2nd_order_bndry       : " << gradp_2nd_order_bndry << std::endl;

        for (int lev = 0; lev <= max_level; lev++) {
            amrex::Print() << "Buoyancy_type at level " << lev << " : " << buoyancy_type[lev] << std::endl;
        }

            advChoice.display(pp_prefix);
           diffChoice.display();
         spongeChoice.display();
        dampingChoice.display();

        for (int lev = 0; lev <= max_level; lev++) {
            turbChoice[lev].display(lev);
        }
    }

    /**
     * @brief Build constant-latitude Coriolis forcing parameters.
     * @param pp_prefix ParmParse prefix for the ERF input namespace.
     */
    void build_coriolis_forcings_const_lat (std::string pp_prefix)
    {
        amrex::ParmParse pp(pp_prefix);

        // Read the rotational time period (in seconds)
        double rot_time_period = 86400.0;
        pp.queryAdd("rotational_time_period", rot_time_period);

        coriolis_factor = static_cast<amrex::Real>(4.0 * PI / rot_time_period);

        pp.queryAdd("coriolis_3d", coriolis_3d);

        // Convert the input latitude in degrees to radians.
        const amrex::Real latitude_for_coriolis = latitude * (PI/amrex::Real(180.));
        sinphi = std::sin(latitude_for_coriolis);

        // Note: cosphi defaults to 0
        if (coriolis_3d) {
            cosphi = std::cos(latitude_for_coriolis);
        }

        amrex::Print() << "Coriolis frequency, f = " << coriolis_factor * sinphi << " 1/s" << std::endl;

        if (abl_driver_type == ABLDriverType::GeostrophicWind) {
            // Read in the geostrophic wind -- we only use this to construct
            //     the forcing term so no need to keep it
            amrex::Vector<amrex::Real> abl_geo_wind(3);
            pp.queryarr("abl_geo_wind",abl_geo_wind);

            if(!pp.queryAdd("abl_geo_wind_table",abl_geo_wind_table)) {
                abl_geo_forcing = {
                    -coriolis_factor * (abl_geo_wind[1]*sinphi - abl_geo_wind[2]*cosphi),
                     coriolis_factor *  abl_geo_wind[0]*sinphi,
                    -coriolis_factor *  abl_geo_wind[0]*cosphi
                };
            } else {
                amrex::Print() << "NOTE: abl_geo_wind_table provided, ignoring input abl_geo_wind" << std::endl;
            }
        }
    }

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

    amrex::Vector<CompressibilityType> compressibility_type;
    amrex::Vector<TimesteppingType> timestepping_type;
    amrex::Vector<int> fixed_density;
    amrex::Vector<int> project_initial_velocity;
    amrex::Vector<int> buoyancy_type;
    amrex::Vector<int> is_land;

    // do some extra CFL diagnostics for compressible with substepping
    bool substepping_diag = false;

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
    amrex::Real ens_pert_correlated_radius = -1.0;
    amrex::Real ens_pert_correlated_radius_x = -1.0;
    amrex::Real ens_pert_correlated_radius_y = -1.0;
    amrex::Real ens_pert_correlated_radius_z = -1.0;
    amrex::Real ens_pert_amplitude = 1.0;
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
 * @var SolverChoice::ens_pert_correlated_radius
 * @brief Spatial correlation radius for ensemble perturbations in every direction that has no value of its own.
 * @var SolverChoice::ens_pert_correlated_radius_x
 * @brief Spatial correlation radius for ensemble perturbations in the x-direction.
 * @var SolverChoice::ens_pert_correlated_radius_y
 * @brief Spatial correlation radius for ensemble perturbations in the y-direction.
 * @var SolverChoice::ens_pert_correlated_radius_z
 * @brief Spatial correlation radius for ensemble perturbations in the z-direction.
 * @var SolverChoice::ens_pert_amplitude
 * @brief Multiplier of the ensemble initialization perturbations; read but not used at present.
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
