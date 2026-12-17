"""Initialization checks: one class for idealized set-ups, one for real data."""

import re

from ..checker import Checker, register

INIT_TYPES = {"none", "input_sounding", "ncfile", "wrfinput", "metgrid", "uniform",
              "constantdensity", "constantdensitylineartheta", "isentropic",
              "moistbasestate", "custombinary", "hindcast"}


class InitChecker(Checker):
    name = "init"

    def common(self) -> None:
        t = self.ctx.init_type
        if t.lower() not in INIT_TYPES:
            self.error("erf.init_type", "%r is not an initialization type" % t,
                       "Choose from: " + ", ".join(sorted(INIT_TYPES)) + ".")
        if not self.deck.has("erf.init_type"):
            self.warn("erf.init_type", "not set: the problem's own init_custom_pert fills the state and nothing enforces hydrostatic balance",
                      "Set erf.init_type explicitly (Uniform, Isentropic, Input_Sounding, ...).")


@register
class IdealInitChecker(InitChecker):
    name = "init.ideal"

    @classmethod
    def applies(cls, ctx):
        return ctx.init_mode == "ideal"

    def run(self) -> None:
        self.common()
        c, d = self.ctx, self.deck
        t = c.init_type.lower()
        grav = self.bool_("erf.use_gravity", False)
        if t in ("input_sounding", "isentropic", "moistbasestate", "constantdensitylineartheta") and not grav:
            self.warn("erf.use_gravity", "init_type = %s builds a hydrostatic column but erf.use_gravity is false, so the column is not in balance" % c.init_type,
                      "Set erf.use_gravity = true for any stratified atmosphere.")
        if t == "input_sounding":
            files = d.get_strs("erf.input_sounding_file") or ["input_sounding"]
            # As in ERF: no erf.input_sounding_time means one sounding at time 0
            times = self.reals("erf.input_sounding_time") or [0.0]
            if len(times) != len(files):
                self.error("erf.input_sounding_time", "%d times for %d sounding files" % (len(times), len(files)),
                           "Give one time for each file in erf.input_sounding_file.")
            elif any(b <= a for a, b in zip(times, times[1:])):
                self.error("erf.input_sounding_time", "the sounding times must be strictly increasing")
            if len(files) > 1 and not self.bool_("erf.nudging_from_input_sounding", False):
                self.advise("erf.input_sounding_file", "several soundings are only used over time with erf.nudging_from_input_sounding = true")
        for key in ("erf.nc_init_file_0", "erf.nc_bdy_file", "erf.nc_low_file", "erf.real_width", "erf.use_real_bcs",
                    "erf.use_wrf_bdy_density", "erf.wrfinput_zlevels_from_file",
                    "erf.terrain_reconstruction"):
            if d.has(key):
                self.warn(key, "only read for init_type = WRFInput / Metgrid / NCFile",
                          "Remove the key, or set erf.init_type to a real-data type.")
        if t in ("uniform", "constantdensity") and grav and not d.has("prob.T_0"):
            self.info("erf.init_type", "a uniform state with gravity relies on the problem's prob.* keys for the base state")


@register
class RealInitChecker(InitChecker):
    name = "init.real"

    @classmethod
    def applies(cls, ctx):
        return ctx.init_mode == "real"

    def run(self) -> None:
        self.common()
        c, d = self.ctx, self.deck
        t = c.init_type.lower()
        if t == "hindcast":
            self.warn("erf.init_type", "HindCast is deprecated; ERF reads it as CustomBinary",
                      "Replace erf.init_type = HindCast by CustomBinary.")
        if t in ("custombinary", "hindcast"):
            olds = [k for k in ("erf.custom_binary_file", "erf.hindcast_IC_filename") if d.has(k)]
            for k in olds:
                self.warn(k, "deprecated; ERF reads it as erf.custom_binary.init_file",
                          "Replace %s by erf.custom_binary.init_file." % k)
            if not d.has("erf.custom_binary.init_file") and not olds:
                self.error("erf.custom_binary.init_file", "init_type = %s needs the file to read the initial state from; ERF stops" % c.init_type)
            renamed = {"erf.hindcast_surface_bcs": "erf.custom_binary.surface_forcing"}
            for k in d.keys():
                if k.startswith("erf.hindcast_") and k != "erf.hindcast_IC_filename":
                    new = renamed.get(k, "erf.custom_binary." + k[len("erf.hindcast_"):])
                    self.warn(k, "deprecated; ERF reads it as %s" % new, "Replace %s by %s." % (k, new))
        elif not d.get_strs("erf.nc_init_file_0"):
            self.error("erf.nc_init_file_0", "init_type = %s needs a level-0 input file; ERF stops" % c.init_type)
        if t in ("wrfinput", "metgrid"):
            if not c.use_real_bcs and not self.bool_("erf.input_bndry_planes", False):
                self.warn("erf.use_real_bcs", "real-data initial state with idealized lateral boundaries",
                          "Set erf.use_real_bcs = true with erf.nc_bdy_file = wrfbdy_d01 (or metgrid boundary files) to force the edges with the outer model.")
            if t == "wrfinput" and not d.has("erf.nc_bdy_file") and self.bool_("erf.use_real_bcs", False):
                self.error("erf.nc_bdy_file", "use_real_bcs with WRFInput needs the wrfbdy file")
            if c.use_real_bcs:
                rw = self.int_("erf.real_width", 0)
                if rw is not None and rw < 1:
                    self.warn("erf.real_width", "= %d: no relaxation zone, only the outer row is set from the boundary file" % rw,
                              "WRF uses spec_bdy_width = 5; erf.real_width must stay below the width stored in wrfbdy.")
                for i, dim in enumerate("xy"):
                    if c.periodic[i]:
                        self.error("geometry.is_periodic", "%s is periodic while lateral boundaries come from the boundary file" % dim)
            if c.terrain.lower() not in ("staticfittedmesh", "static"):
                self.error("erf.terrain_type", "= %s; ERF stops ('Only terrain_type = StaticFittedMesh are allowed with init_type = WRFInput or Metgrid')" % c.terrain,
                           "Set erf.terrain_type = StaticFittedMesh.")
            if (self.str_("erf.moisture_model", "None") or "None").lower() == "none":
                if t == "wrfinput":
                    self.error("erf.moisture_model", "None with WRFInput; ERF stops ('Can't have moisture_type = None with init_type = WRFInput')",
                               "Set erf.moisture_model (e.g. Kessler, SAM, SatAdj).")
                else:
                    self.advise("erf.moisture_model", "met_em fields carry humidity; without a moisture model it is dropped",
                                "Set erf.moisture_model unless a dry run is intended.")
            if not self.bool_("erf.use_gravity", False):
                self.warn("erf.use_gravity", "real-data runs need gravity for the hydrostatic base state")
        if d.has("start_time") and t in ("wrfinput", "metgrid"):
            self.error("start_time", "the start time is read from the input file; ERF stops if start_time is also set")
        sd = self.str_("start_datetime")
        if sd is not None:
            s = " ".join(d.get_strs("start_datetime"))
            if len(s) not in (16, 19) or s[4] != "-" or s[7] != "-":
                self.error("start_datetime", "%r is not YYYY-MM-DD HH:MM[:SS] (quote it, the value has a space)" % s)
        if d.has("amr.restart") and self.bool_("erf.write_erfbdy", False):
            self.error("erf.write_erfbdy", "cannot be true on a restart; ERF stops")
        top = c.max_level if c.max_level is not None else 0
        for key in d.keys():
            m = re.fullmatch(r"erf\.nc_init_file_(0|[1-9]\d*)", key)
            if m and int(m.group(1)) > top:
                self.warn(key, "level %s is above amr.max_level = %d; ERF does not read this file" % (m.group(1), top),
                          "Raise amr.max_level or remove the key.")
        if t == "metgrid" and top > 0:
            ts = self.int_("erf.terrain_smoothing", 0)
            if ts is not None and ts != 0:
                self.error("erf.terrain_smoothing", "= %d with Metgrid and refined levels; ERF stops on level 1 ('terrain_smoothing = %d "
                           "on level > 0 requires ...'): the Metgrid path builds each level's mesh from its "
                           "own met_em file and does not use erf.amr_terrain_refinement" % (ts, ts),
                           "Set erf.terrain_smoothing = 0.")
        if c.max_level and c.max_level > 0:
            has_fine_file = any(d.has("erf.nc_init_file_%d" % lev) for lev in range(1, c.nlev))
            if not has_fine_file:
                self.info("erf.nc_init_file_1", "fine levels are interpolated from level 0 (no fine-level input file)")
