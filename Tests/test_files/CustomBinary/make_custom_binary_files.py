#!/usr/bin/env python3
"""
Write the small synthetic custom binary files of the CustomBinary regression test.

    python3 make_custom_binary_files.py

The files have the layout ERF's ReadCustomBinaryIC reads, the one erftools writes from ERA5
and GFS data: four int32 (nx, ny, nz, ndata = 8), then float32 latitude and longitude (nx*ny),
x (nx), y (ny), one height per level (nz), and density, u, v, w, theta, qv, qc and qr, each
nx*ny*nz with k slowest and i fastest.

The atmosphere is a stably stratified, moist column, hydrostatic in each column, with a surface
low in the middle of the domain, a cyclonic wind around it, a westerly shear, and a thin cloud
layer near the low.  Two files an hour apart (the second with a stronger westerly) are the
lateral-forcing data; the first is also the initial state.

The surface files (surface/) have the layout erftools writes for ERA5 surface data: four int32
(nx, ny, nz = 1, ndata = 5), then float32 x (nx), y (ny), z (nz), and SST, sensible and latent
heat flux, friction velocity and land-sea mask, each nx*ny.  Land (mask 1) lies west of x = 0,
water east of it; the SST warms eastward, and by 0.5 K from the first file to the second.

input_sounding is a WRF-style sounding of the same atmosphere, away from the low (first line:
surface pressure [hPa], potential temperature [K] and water vapor [g/kg]; then height [m],
potential temperature, water vapor, u and v), for a run started from it and forced by the files.

Only the Python standard library is used, so the files can be remade anywhere.
"""
import math
import os
import struct

R_D, R_V, CP_D, G, P_0 = 287.0, 461.505, 1004.5, 9.81, 1.0e5

X = [-20000.0 + 5000.0 * i for i in range(17)]   # the test domain is [0, 40000] in x and y
Y = list(X)
Z = [500.0 * k for k in range(29)]               # to 14 km; the domain top is 10 km
XC, YC, R0 = 20000.0, 20000.0, 15000.0


def column(x, y, du):
    """Profiles of one column: rho, u, v, w, theta, qv, qc, qr at the heights Z."""
    r2 = ((x - XC)**2 + (y - YC)**2) / R0**2
    bump = math.exp(-0.5 * r2)
    p = 101000.0 - 1500.0 * bump
    prof = []
    for k, z in enumerate(Z):
        theta = 300.0 + 0.004 * z + 0.5 * (x - XC) / R0
        qv = 0.012 * math.exp(-z / 2500.0)
        qc = 1.0e-4 * bump if 1000.0 <= z <= 2000.0 else 0.0
        if k > 0:
            # Integrate the pressure up from the level below with the density there
            dz = z - Z[k - 1]
            p -= rho_tot * G * dz
        temp = theta * (p / P_0)**(R_D / CP_D)
        rho = p / (R_D * temp * (1.0 + (R_V / R_D) * qv))
        rho_tot = rho * (1.0 + qv + qc)
        u = 10.0 + du + 5.0 * z / 10000.0 - 8.0 * (y - YC) / R0 * bump
        v = 8.0 * (x - XC) / R0 * bump
        prof.append((rho, u, v, 0.0, theta, qv, qc, 0.0))
    return prof


def write_sounding(path):
    x, y = X[0], Y[0]          # a column far from the low
    prof = column(x, y, 0.0)
    p_sfc = 101000.0
    with open(path, "w") as f:
        f.write("%.2f %.4f %.4f\n" % (p_sfc / 100.0, prof[0][4], prof[0][5] * 1000.0))
        for k, z in enumerate(Z):
            rho, u, v, w, theta, qv, qc, qr = prof[k]
            f.write("%.1f %.4f %.4f %.4f %.4f\n" % (z, theta, qv * 1000.0, u, v))


def write_surface(path, dsst):
    nx, ny = len(X), len(Y)
    with open(path, "wb") as f:
        f.write(struct.pack("iiii", nx, ny, 1, 5))
        f.write(struct.pack("%df" % nx, *X))
        f.write(struct.pack("%df" % ny, *Y))
        f.write(struct.pack("f", 0.0))
        land = [[1.0 if X[i] <= 0.0 else 0.0 for i in range(nx)] for j in range(ny)]
        fields = [
            [[(295.0 if land[j][i] else 300.0 + 1.0e-4 * X[i]) + dsst for i in range(nx)] for j in range(ny)],
            [[0.0] * nx for j in range(ny)],    # sensible heat flux (not used by ERF)
            [[0.0] * nx for j in range(ny)],    # latent heat flux (not used by ERF)
            [[0.0] * nx for j in range(ny)],    # friction velocity (not used by ERF)
            land,
        ]
        for fld in fields:
            for j in range(ny):
                f.write(struct.pack("%df" % nx, *fld[j]))


def write(path, du):
    nx, ny, nz = len(X), len(Y), len(Z)
    cols = {(i, j): column(X[i], Y[j], du) for j in range(ny) for i in range(nx)}
    with open(path, "wb") as f:
        f.write(struct.pack("iiii", nx, ny, nz, 8))
        for j in range(ny):
            for i in range(nx):
                f.write(struct.pack("f", 25.0 + Y[j] / 111000.0))
        for j in range(ny):
            for i in range(nx):
                f.write(struct.pack("f", -80.0 + X[i] / (111000.0 * math.cos(math.radians(25.0)))))
        f.write(struct.pack("%df" % nx, *X))
        f.write(struct.pack("%df" % ny, *Y))
        f.write(struct.pack("%df" % nz, *Z))
        for n in range(8):
            for k in range(nz):
                for j in range(ny):
                    for i in range(nx):
                        f.write(struct.pack("f", cols[(i, j)][k][n]))


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, "boundary"), exist_ok=True)
    write(os.path.join(here, "boundary", "ERF_IC_2025_01_01_00_00.bin"), 0.0)
    write(os.path.join(here, "boundary", "ERF_IC_2025_01_01_01_00.bin"), 1.0)
    write_sounding(os.path.join(here, "input_sounding"))
    os.makedirs(os.path.join(here, "surface"), exist_ok=True)
    write_surface(os.path.join(here, "surface", "ERF_Surface_2025_01_01_00_00.bin"), 0.0)
    write_surface(os.path.join(here, "surface", "ERF_Surface_2025_01_01_01_00.bin"), 0.5)
