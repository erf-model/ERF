#include <ERF_FireCouplingParams.H>
#include <ERF_FireEngineRegistry.H>
#include <ERF_FireGrid.H>
#include <ERF_SurfaceCouplingParams.H>
#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

#include <string>
#include <vector>

FireCouplingParams
FireCouplingParams::read ()
{
    FireCouplingParams c;
    amrex::ParmParse pp("erf.fire");
    // Every message names the key and the value
    auto fail = [](const std::string& msg) { amrex::Abort("[FIRE] " + msg); };
    auto one_of = [&](const char* key, const std::string& v, const std::vector<std::string>& allowed) {
        for (const auto& a : allowed) { if (v == a) { return; } }
        std::string list;
        for (const auto& a : allowed) { list += (list.empty() ? "" : ", ") + std::string("\"") + a + "\""; }
        fail(std::string("erf.fire.") + key + " = \"" + v + "\" is not one of " + list);
    };
    auto positive = [&](const char* key, amrex::Real v) {
        if (!(v > 0.0)) { fail(std::string("erf.fire.") + key + " must be > 0, got " + std::to_string(v)); }
    };
    auto nonneg = [&](const char* key, amrex::Real v) {
        if (!(v >= 0.0)) { fail(std::string("erf.fire.") + key + " must be >= 0, got " + std::to_string(v)); }
    };

    pp.query("fire_debug", c.fire_debug);
    // enable, grid_ratio, anchor_level and engine: the inputs every surface
    // coupling reads (ERF_SurfaceCouplingParams.H)
    read_surface_coupling_common(pp, fire_coupling_names(), fire_engine_names(),
                                 c.enable, c.grid_ratio, c.anchor_level, c.engine);

    pp.query("finest_level_coupling", c.finest_level_coupling);
    pp.query("advance_with_finer_level", c.advance_with_finer_level);
    if (c.advance_with_finer_level) {
        int max_level = 0;
        amrex::ParmParse("amr").query("max_level", max_level);
        if (!c.finest_level_coupling || c.anchor_level < 0 || max_level != c.anchor_level + 1) {
            fail("erf.fire.advance_with_finer_level needs erf.fire.finest_level_coupling = true and"
                 " erf.fire.anchor_level = amr.max_level - 1");
        }
    }
    pp.queryarr("region", c.region);
    if (!c.region.empty()) {
        if (c.region.size() != 4 || !(c.region[0] < c.region[2]) || !(c.region[1] < c.region[3])) {
            fail("erf.fire.region needs four values [m]: x low, y low, x high, y high, with low < high");
        }
        if (pp.contains("heat_open_fraction")) {
            fail("erf.fire.region cannot be combined with erf.fire.heat_open_fraction");
        }
    }
    pp.queryarr("refine_margin", c.refine_margin);
    pp.query("refine_snap", c.refine_snap);
    pp.query("refine_top_cells", c.refine_top_cells);
    pp.query("refine_log_file", c.refine_log_file);
    pp.query("heat_flux_alfg", c.heat_flux_alfg);
    pp.query("fire_atm_feedback", c.fire_atm_feedback);
    pp.query("coupling_type", c.coupling_type);
    one_of("coupling_type", c.coupling_type, {"passive", "lagged", "synchronous"});
    positive("heat_flux_alfg", c.heat_flux_alfg);
    nonneg("fire_atm_feedback", c.fire_atm_feedback);   // 0 = one-way, the documented switch
    pp.query("inject_latent", c.inject_latent);
    c.source_mode_given = pp.query("source_mode", c.source_mode);
    one_of("source_mode", c.source_mode, {"overwrite", "add"});
    pp.query("heat_open_fraction", c.heat_open_fraction);
    pp.query("heat_tendency_density", c.heat_tendency_density);
    pp.query("heat_tendency_exner", c.heat_tendency_exner);
    pp.query("heat_profile", c.heat_profile);
    one_of("heat_profile", c.heat_profile, {"exponential", "bottom_cell"});
    if (c.heat_in_bottom_cell() && c.heat_open_fraction) {
        fail("erf.fire.heat_open_fraction places the heat along the exponential profile;"
             " it cannot be combined with erf.fire.heat_profile = bottom_cell");
    }
    if (c.heat_in_bottom_cell() && pp.contains("heat_flux_alfg")) {
        amrex::Print() << "[FIRE] WARNING: erf.fire.heat_flux_alfg is ignored with"
                       << " erf.fire.heat_profile = bottom_cell\n";
    }
    if (c.finest_level_coupling && c.is_synchronous()) {
        fail("erf.fire.finest_level_coupling needs erf.fire.coupling_type = lagged or passive: the finer"
             " levels have not taken the step yet when the fire advances, so there is no wind after it");
    }
    if (c.finest_level_coupling && c.heat_open_fraction) {
        fail("erf.fire.finest_level_coupling cannot be combined with erf.fire.heat_open_fraction"
             " (the engine reports the open fraction on the fire grid's level only)");
    }
    if (!c.refine_margin.empty()) {
        if (c.refine_margin.size() != 4) {
            fail("erf.fire.refine_margin needs four values [m]: x low, x high, y low, y high; got "
                 + std::to_string(c.refine_margin.size()));
        }
        for (auto m : c.refine_margin) { nonneg("refine_margin", m); }
        if (c.refine_top_cells < 0) {
            fail("erf.fire.refine_top_cells must be >= 0, got " + std::to_string(c.refine_top_cells));
        }
        if (c.refine_snap < 1) { fail("erf.fire.refine_snap must be >= 1, got " + std::to_string(c.refine_snap)); }
        // The fire grid is built once from its level's boxes: only level 0 keeps them in a run that regrids
        if (!c.finest_level_coupling || c.anchor_level != 0 || !c.is_lagged()) {
            fail("erf.fire.refine_margin needs erf.fire.finest_level_coupling = true, erf.fire.anchor_level = 0"
                 " (level 1 follows the fire) and erf.fire.coupling_type = lagged");
        }
        int max_level = 0;
        amrex::ParmParse("amr").query("max_level", max_level);
        if (max_level != 1) {
            fail("erf.fire.refine_margin moves one level, level 1: amr.max_level must be 1, got "
                 + std::to_string(max_level));
        }
    }
    // The keys of the heat injection, given with passive coupling, which
    // injects no heat: warn once per key
    if (c.is_passive()) {
        for (const char* k : {"heat_flux_alfg", "fire_atm_feedback", "inject_latent", "source_mode",
                              "heat_open_fraction", "heat_tendency_density", "heat_tendency_exner",
                              "heat_profile"}) {
            if (pp.contains(k)) {
                amrex::Print() << "[FIRE] WARNING: erf.fire." << k << " is ignored with erf.fire.coupling_type"
                               << " = passive (no heat is injected)\n";
            }
        }
    }
    pp.query("smoke_enable", c.smoke_enable);
    pp.query("smoke_emission_factor", c.smoke_emission_factor);
    nonneg("smoke_emission_factor", c.smoke_emission_factor);
    // A smoke key without the smoke switch: a deck that sets the smoke switch,
    // or the fire switch, to false explicitly is a variant switching smoke off,
    // so warn; a deck that set neither forgot the smoke switch, so stop
    if (!c.smoke_enable && pp.contains("smoke_emission_factor")) {
        if (pp.contains("smoke_enable")) {
            amrex::Print() << "[FIRE] WARNING: erf.fire.smoke_emission_factor is ignored with"
                           << " erf.fire.smoke_enable = false\n";
        } else if (pp.contains("enable") && !c.enable) {
            amrex::Print() << "[FIRE] WARNING: erf.fire.smoke_emission_factor is ignored with"
                           << " erf.fire.enable = false\n";
        } else {
            fail("erf.fire.smoke_emission_factor needs erf.fire.smoke_enable = true");
        }
    }
    return c;
}
