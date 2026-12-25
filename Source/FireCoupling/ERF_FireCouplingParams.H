#ifndef ERF_FIRE_COUPLING_PARAMS_H
#define ERF_FIRE_COUPLING_PARAMS_H

#include <AMReX_REAL.H>
#include <string>
#include <vector>

/**
 * @file ERF_FireCouplingParams.H
 * @brief The inputs of the atmosphere side of the fire coupling
 *
 * The erf.fire.* keys that the shared coupling layer (FireCoupler) reads:
 * whether the fire runs and which engine, where its grid sits, when and how
 * its fluxes enter the atmosphere, and the smoke tracer. Every fire engine
 * shares them; each engine reads its own keys besides. read() parses them
 * with their range checks, aborting with a message that names the key.
 */
struct FireCouplingParams
{
    /// erf.fire.enable: run a fire
    bool        enable                = false;
    /// erf.fire.engine: the fire engine behind the coupling (default: the only
    /// engine compiled in; required when there are several)
    std::string engine;
    /// erf.fire.grid_ratio: fire cells per atmospheric cell in x and y
    int         grid_ratio            = 5;
    /// erf.fire.anchor_level: the level the fire grid refines, -1 = the finest
    int         anchor_level          = -1;
    /// erf.fire.finest_level_coupling: where levels finer than the fire grid's cover it, take the
    /// wind from the finest of them and put the heat, vapor and smoke into each of them too
    bool        finest_level_coupling = false;
    /// erf.fire.region: x low, y low, x high, y high [m] of the part of its level the fire grid covers,
    /// on that level's cell faces. Empty (the default): the whole level. Lets a fire grid on level 0 be
    /// fine without covering the domain; the fire cannot leave the region.
    std::vector<amrex::Real> region;
    /// erf.fire.advance_with_finer_level: with finest_level_coupling and one level above the fire
    /// grid's, advance the fire once per step of that level, not once per step of its own. The finer
    /// level gives it the wind and takes its fluxes at every one of those steps; the fire grid's
    /// level takes their mean over its step
    bool        advance_with_finer_level = false;
    /// erf.fire.refine_margin: four distances [m] (x low, x high, y low, y high side). When given, and
    /// with erf.regrid_int > 0, level 1 (the fire grid on level 0) is one rectangle that covers
    /// every burned cell (level set below zero) and keeps at least these distances from them (FireCoupler::refined_box).
    /// Empty (the default): the fire tags nothing.
    std::vector<amrex::Real> refine_margin;
    /// erf.fire.refine_snap: the sides of the rectangle sit on multiples of this many cells of the fire
    /// grid's level, so that it moves in steps rather than at every regrid
    int         refine_snap           = 4;
    /// erf.fire.refine_top_cells: height of the rectangle's columns, in cells from the ground; 0 (the
    /// default) is the full height of the domain. The level above that height is the coarser one.
    int         refine_top_cells      = 0;
    /// erf.fire.refine_log_file: CSV of the rectangle and of the burned area's extent at every regrid check
    std::string refine_log_file       = "fire_refinement.csv";
    /// erf.fire.coupling_type: passive, lagged or synchronous
    std::string coupling_type         = "lagged";
    /// erf.fire.heat_flux_alfg: e-folding height of the injected heat [m]
    amrex::Real heat_flux_alfg        = 45.0;
    /// erf.fire.fire_atm_feedback: multiplier on the injected fluxes
    amrex::Real fire_atm_feedback     = 1.0;
    /// erf.fire.inject_latent: inject the engine's latent flux as vapor
    bool        inject_latent         = true;
    /// erf.fire.source_mode: overwrite or add to the theta and vapor sources
    std::string source_mode           = "overwrite";
    /// erf.fire.source_mode was given in the deck (the default overwrite must be chosen explicitly
    /// when another theta source would be discarded)
    bool        source_mode_given     = false;
    /// erf.fire.heat_open_fraction: place the heat by the engine's open fraction
    bool        heat_open_fraction    = false;
    /// erf.fire.heat_tendency_density: density factor of the theta tendency
    bool        heat_tendency_density = false;
    /// erf.fire.heat_tendency_exner: Exner factor of the theta tendency
    bool        heat_tendency_exner   = true;
    /// erf.fire.heat_profile: exponential (WRF-SFIRE, e-folding heat_flux_alfg)
    /// or bottom_cell (all of the flux into the lowest cell)
    std::string heat_profile          = "exponential";
    /// erf.fire.smoke_enable: inject the smoke tracer
    bool        smoke_enable          = false;
    /// erf.fire.smoke_emission_factor: kg smoke per kg fuel burned [-]
    amrex::Real smoke_emission_factor = 0.02;
    /// erf.fire.fire_debug: debug output of the coupling
    bool        fire_debug            = false;

    bool is_passive()     const { return coupling_type == "passive"; }
    bool is_lagged()      const { return coupling_type == "lagged"; }
    bool is_synchronous() const { return coupling_type == "synchronous"; }
    /// Heat (and vapor) reach the atmosphere: lagged and synchronous coupling.
    bool injects_flux()   const { return is_lagged() || is_synchronous(); }
    bool heat_in_bottom_cell() const { return heat_profile == "bottom_cell"; }

    /// Parse and check the keys above from erf.fire.*. With erf.fire.enable,
    /// erf.fire.engine must name an engine compiled into this executable
    /// (fire_engine_names(), ERF_FireEngineRegistry.H).
    static FireCouplingParams read ();
};

#endif
