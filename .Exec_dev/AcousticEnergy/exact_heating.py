#!/usr/bin/env python3
"""
Exact linear acoustic response to the prescribed heating of inputs_heating.

Without gravity, about a uniform state at rest, a theta tendency Q(x,z,t) drives

    p'_tt - c^2 lap p' = (gamma p_0 / theta_0) Q_t,    rho_0 u_t = -grad p'

on the domain of the run: periodic in x, slip walls in z (dp'/dz = 0), uniform in y.
Q = heat_amp f(t) G(x,z), with G the Gaussian sampled at the cell centers. Each
Fourier (x) x cosine (z) mode of G is a forced oscillator

    a'' + w^2 a = S f'(t),   a(0) = a'(0) = 0,   S = gamma p_0 heat_amp G_hat / theta_0,

solved here by quadrature of a = (S/w) int_0^t f'(s) sin(w (t - s)) ds (-> S int_0^t f for w = 0). The Gaussian
is resolved, so the grid's modes hold all of it and w = c |k| makes this exact for the
linear problem. The (0,0) mode is the domain-mean pressure, a pure response to net heating
with no velocity; ERF's p_mean log column is the same quantity.

Continuity, a' = -w^2 b + S f with u = -grad(b) / rho_0, gives the energy per mode
[a^2 + (S f - a')^2 / w^2] / (2 rho_0 c^2) times the cell volume, with orthonormal
transforms (Parseval). The second term is the kinetic part; under steady heating it keeps
the steady outflow (S f / w^2), which is not acoustic but which ERF's Ea_kin also counts.

Usage as a module:
    sol = ExactHeating.from_inputs("inputs_heating", heat_period=0, heat_ramp_time=10)
    t, Ea_pot, Ea_kin, p_mean = sol.energy(times)
    pp = sol.pressure(t)        # p'(x,z) on the cell centers, shape (nx, nz)
"""

import numpy as np
from scipy.fft import rfft, irfft, dct, idct

R_D   = 287.0
GAMMA = 1.4


def read_inputs(path):
    """Key -> list of strings from an AMReX inputs file (comments stripped)."""
    vals = {}
    for line in open(path):
        key, _, val = line.split("#")[0].partition("=")
        if val:
            vals[key.strip()] = val.split()
    return vals


class ExactHeating:
    def __init__(self, prob_lo, prob_hi, n_cell, T_0, p_inf,
                 heat_amp, heat_xc, heat_zc, heat_radius,
                 heat_t_on=0., heat_t_off=1e30, heat_ramp_time=0., heat_period=0.):
        self.lo, self.hi = np.asarray(prob_lo, float), np.asarray(prob_hi, float)
        self.nx, self.nz = int(n_cell[0]), int(n_cell[2])
        self.Lx, self.Ly, self.H = self.hi - self.lo
        self.dx, self.dz = self.Lx / self.nx, self.H / self.nz
        self.theta0, self.p0 = T_0, p_inf
        self.rho0 = p_inf / (R_D * T_0)
        self.c2   = GAMMA * p_inf / self.rho0
        self.amp, self.t_on, self.t_off = heat_amp, heat_t_on, heat_t_off
        self.ramp_time, self.period = heat_ramp_time, heat_period

        self.x = self.lo[0] + (np.arange(self.nx) + 0.5) * self.dx
        self.z = self.lo[2] + (np.arange(self.nz) + 0.5) * self.dz
        X, Z = np.meshgrid(self.x, self.z, indexing="ij")
        G = np.exp(-((X - heat_xc)**2 + (Z - heat_zc)**2) / heat_radius**2)

        # Orthonormal real-FFT in x, DCT-II in z (cell-centered, Neumann walls)
        self.G_hat = dct(rfft(G, axis=0, norm="ortho"), type=2, axis=1, norm="ortho")
        kx = 2 * np.pi * np.arange(self.G_hat.shape[0]) / self.Lx
        kz = np.pi * np.arange(self.nz) / self.H
        self.w = np.sqrt(self.c2 * (kx[:, None]**2 + kz[None, :]**2))
        # rfft keeps half the x spectrum: every mode but m = 0 (and Nyquist) counts twice
        self.mult = np.full(self.G_hat.shape[0], 2.0)
        self.mult[0] = 1.0
        if self.nx % 2 == 0:
            self.mult[-1] = 1.0
        self.S = GAMMA * self.p0 * self.amp * self.G_hat / self.theta0

    @classmethod
    def from_inputs(cls, path, **overrides):
        v = read_inputs(path)
        f = lambda k, d=None: float(v[k][0]) if k in v else d
        kw = dict(prob_lo=[float(s) for s in v["geometry.prob_lo"]],
                  prob_hi=[float(s) for s in v["geometry.prob_hi"]],
                  n_cell=[int(s) for s in v["amr.n_cell"]],
                  T_0=f("prob.T_0", 300.), p_inf=f("prob.p_inf"),
                  heat_amp=f("prob.heat_amp", 0.), heat_xc=f("prob.heat_xc", 0.),
                  heat_zc=f("prob.heat_zc", 2000.), heat_radius=f("prob.heat_radius", 500.),
                  heat_t_on=f("prob.heat_t_on", 0.), heat_t_off=f("prob.heat_t_off", 1e30),
                  heat_ramp_time=f("prob.heat_ramp_time", 0.),
                  heat_period=f("prob.heat_period", 0.))
        kw.update(overrides)
        return cls(**kw)

    # Time envelope f(t), as in ERF_UpdateRhoThetaSources_AcousticEnergy.H
    def _ramp(self, s):
        s = np.asarray(s, float)
        if self.ramp_time <= 0.:
            return (s > 0.).astype(float)
        return np.where(s <= 0., 0., np.where(s >= self.ramp_time, 1.,
                        np.sin(0.5 * np.pi * np.clip(s, 0, None) / self.ramp_time)**2))

    def envelope(self, t):
        t = np.asarray(t, float)
        f = self._ramp(t - self.t_on) - self._ramp(t - self.t_off)
        if self.period > 0.:
            f = f * np.sin(2 * np.pi * (t - self.t_on) / self.period)
        return f

    def _modes(self, t, nsub=4000):
        """a, a' and S f(t) for every mode at time t."""
        if self.ramp_time <= 0. and self.period <= 0.:
            # Step switch-on (and off): closed form
            a = np.zeros_like(self.S); ad = np.zeros_like(self.S)
            for t0, sgn in ((self.t_on, 1.), (self.t_off, -1.)):
                if t > t0:
                    wt = self.w * (t - t0)
                    with np.errstate(invalid="ignore", divide="ignore"):
                        a  += sgn * self.S * np.where(self.w > 0, np.sin(wt) / self.w, t - t0)
                    ad += sgn * self.S * np.cos(wt)
            return a, ad, self.S * self.envelope(t)
        s  = np.linspace(0., t, nsub + 1)
        fs = self.envelope(s)
        df = np.diff(fs)                   # f' ds on each sub-interval
        sm = 0.5 * (s[1:] + s[:-1])
        # sin(w (t - s)) = sin(wt) cos(ws) - cos(wt) sin(ws), so the sums over s need not be
        # redone for each t: C = sum df cos(ws), Sn = sum df sin(ws); for w = 0 the mode is
        # a = t sum df - sum df s
        C = np.zeros_like(self.w); Sn = np.zeros_like(self.w); D0 = 0.; D1 = 0.
        for dfi, si in zip(df, sm):
            if dfi == 0.:
                continue
            C  += dfi * np.cos(self.w * si)
            Sn += dfi * np.sin(self.w * si)
            D0 += dfi; D1 += dfi * si
        return self._from_sums(t, C, Sn, D0, D1)

    def _from_sums(self, t, C, Sn, D0, D1):
        sw, cw = np.sin(self.w * t), np.cos(self.w * t)
        with np.errstate(invalid="ignore", divide="ignore"):
            a = np.where(self.w > 0, (sw * C - cw * Sn) / self.w, t * D0 - D1)
        ad = cw * C + sw * Sn
        return self.S * a, self.S * ad, self.S * self.envelope(t)

    def _modes_march(self, times, ds=0.005):
        """_modes at each of the ascending times, accumulating the sums over s once."""
        C = np.zeros_like(self.w); Sn = np.zeros_like(self.w); D0 = 0.; D1 = 0.
        s0 = 0.
        for t in times:
            n  = max(int(np.ceil((t - s0) / ds)), 1)
            s  = np.linspace(s0, t, n + 1)
            df = np.diff(self.envelope(s))
            sm = 0.5 * (s[1:] + s[:-1])
            for dfi, si in zip(df, sm):
                if dfi == 0.:
                    continue
                C  += dfi * np.cos(self.w * si)
                Sn += dfi * np.sin(self.w * si)
                D0 += dfi; D1 += dfi * si
            s0 = t
            yield self._from_sums(t, C, Sn, D0, D1)

    def energy(self, times):
        """Volume-integrated Ea_pot, Ea_kin without the mean (0,0) mode, and p_mean."""
        dV = self.dx * self.dz * self.Ly
        out = []
        times = np.asarray(times, float)
        step_on = (self.ramp_time <= 0. and self.period <= 0.)
        if step_on or np.any(np.diff(times) < 0):
            modes = (self._modes(t) for t in times)
        else:
            modes = self._modes_march(times)
        for a, ad, Sf in modes:
            m = self.mult[:, None]
            with np.errstate(invalid="ignore", divide="ignore"):
                kin = np.where(self.w > 0, np.abs(Sf - ad)**2 / self.w**2, 0.)
            pot = np.abs(a)**2
            pot[0, 0] = 0.
            fac = dV / (2 * self.rho0 * self.c2)
            # (0,0) mode with orthonormal transforms: p_mean = a00 / sqrt(nx nz)
            out.append((fac * np.sum(m * pot), fac * np.sum(m * kin),
                        a[0, 0].real / np.sqrt(self.nx * self.nz)))
        e = np.array(out)
        return np.asarray(times), e[:, 0], e[:, 1], e[:, 2]

    def pressure(self, t):
        """p'(x, z) on the cell centers at time t."""
        a, _, _ = self._modes(t)
        return irfft(idct(a, type=2, axis=1, norm="ortho"), n=self.nx, axis=0, norm="ortho")

    def velocity(self, t):
        """u(x, z) and w(x, z) on the cell centers at time t, from u = -grad(b) / rho_0."""
        _, ad, Sf = self._modes(t)
        with np.errstate(invalid="ignore", divide="ignore"):
            b = np.where(self.w > 0, (Sf - ad) / self.w**2, 0.)
        kx = 2 * np.pi * np.arange(b.shape[0]) / self.Lx
        n  = np.arange(self.nz)
        kz = np.pi * n / self.H
        zc = (self.z - self.lo[2])[:, None]
        # Orthonormal DCT-II basis in z and its z-derivative
        cn = np.where(n == 0, np.sqrt(1. / self.nz), np.sqrt(2. / self.nz))
        cos_b =  cn * np.cos(kz * zc)
        dsin  = -cn * kz * np.sin(kz * zc)
        u = -irfft((1j * kx[:, None] * b) @ cos_b.T, n=self.nx, axis=0, norm="ortho") / self.rho0
        w = -irfft(b @ dsin.T, n=self.nx, axis=0, norm="ortho") / self.rho0
        return u, w


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("inputs", nargs="?", default="inputs_heating")
    ap.add_argument("--stop-time", type=float, default=60.)
    ap.add_argument("--dt", type=float, default=0.63)
    ap.add_argument("--set", nargs="*", default=[], metavar="KEY=VAL",
                    help="override heating parameters, e.g. heat_period=0 heat_ramp_time=10")
    args = ap.parse_args()
    over = {k: float(v) for k, v in (s.split("=") for s in args.set)}
    sol = ExactHeating.from_inputs(args.inputs, **over)
    t = np.arange(0., args.stop_time + 1e-9, args.dt)
    t, Ep, Ek, pm = sol.energy(t)
    print("#   time        Ea_pot'       Ea_kin        Ea_tot'       p_mean")
    for row in zip(t, Ep, Ek, Ep + Ek, pm):
        print(" ".join(f"{v:13.6e}" for v in row))
