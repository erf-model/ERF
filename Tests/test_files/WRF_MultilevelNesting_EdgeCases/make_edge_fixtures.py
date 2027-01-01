#!/usr/bin/env python3
"""Generate compact synthetic wrfinput/wrflowinp fixtures exercising multilevel
WRF nesting + Noah-MP edge cases:
  - Issue 2: face-touching, corner-touching, and overlapping siblings
  - Issue 3: 3-level vertical refinement (2->2, 2->1, 1->2, 1->1, cropped, bad nz)
  - Issue 4: GRID_ID/PARENT_ID resolution across multiple level-1 sibling parents,
             single child under 2nd sibling, 2 children under 1 parent, bad PARENT_ID
  - Issue 5: narrow 1-parent-cell horizontal gap with grid_eff=0.8 & max_grid_size=32,
             coincident delayed first activation, staggered sibling start rejection
  - wrflowinp limit check with multiple sibling init files on level 1
"""

from pathlib import Path
import netCDF4 as nc
import numpy as np


BASE_DATE = "2024-08-05_12:00:00"
DELAY_DATE = "2024-08-05_12:00:10"
NSOIL = 4
Z_TOP = 6000.0
GRAV = 9.81
R_D = 287.0
CP_D = 1004.5

T00 = 290.0
P00 = 100000.0
TLP = 50.0
TISO = 200.0
TLP_STRAT = -11.0
P_STRAT = 0.0

DZS_VALUES = np.array([0.10, 0.30, 0.60, 1.00], dtype=np.float32)
ZS_VALUES = np.array([0.05, 0.25, 0.70, 1.50], dtype=np.float32)


def wrf_base_pressure(z):
    toa = T00 / TLP
    disc = np.maximum(toa * toa - 2.0 * GRAV * z / (TLP * R_D), 0.0)
    return P00 * np.exp(-toa + np.sqrt(disc))


def write_wrfinput(
    path,
    *,
    grid_id,
    parent_id,
    nx,
    ny,
    nz=12,
    dx=1500.0,
    ratio=2,
    i_parent_start=2,
    j_parent_start=2,
    h0=105.0,
    hx=2.0,
    hy=1.0,
    u_val=2.0,
    lat0=39.6,
    lon0=-100.4,
    tsk_val=290.0,
    tmn_val=284.0,
    tslb_vals=(289.0, 287.5, 286.0, 284.5),
    smois_val=0.32,
    ivgtyp_val=1,
    isltyp_val=6,
    vegfra_val=75.0,
    shdmax_val=85.0,
    shdmin_val=40.0,
    lai_val=3.5,
    theta_sfc=291.0,
    date_str=BASE_DATE,
):
    path = Path(path)
    with nc.Dataset(path, "w", format="NETCDF4_CLASSIC") as ds:
        for name, size in (
            ("Time", 1),
            ("DateStrLen", len(date_str)),
            ("west_east", nx),
            ("west_east_stag", nx + 1),
            ("south_north", ny),
            ("south_north_stag", ny + 1),
            ("bottom_top", nz),
            ("bottom_top_stag", nz + 1),
            ("soil_layers_stag", NSOIL),
        ):
            ds.createDimension(name, size)

        int_attrs = {
            "WEST-EAST_GRID_DIMENSION": nx + 1,
            "SOUTH-NORTH_GRID_DIMENSION": ny + 1,
            "BOTTOM-TOP_GRID_DIMENSION": nz + 1,
            "WEST-EAST_PATCH_START_UNSTAG": 1,
            "WEST-EAST_PATCH_END_UNSTAG": nx,
            "WEST-EAST_PATCH_START_STAG": 1,
            "WEST-EAST_PATCH_END_STAG": nx + 1,
            "SOUTH-NORTH_PATCH_START_UNSTAG": 1,
            "SOUTH-NORTH_PATCH_END_UNSTAG": ny,
            "SOUTH-NORTH_PATCH_START_STAG": 1,
            "SOUTH-NORTH_PATCH_END_STAG": ny + 1,
            "I_PARENT_START": i_parent_start,
            "J_PARENT_START": j_parent_start,
            "PARENT_GRID_RATIO": ratio,
            "PARENT_ID": parent_id,
            "GRID_ID": grid_id,
            "grid_id": grid_id,
            "USE_THETA_M": 0,
            "MAP_PROJ": 0,
            "ISWATER": 17,
            "ISLAKE": 21,
            "ISICE": 15,
            "ISURBAN": 13,
        }
        for name, val in int_attrs.items():
            ds.setncattr(name, np.int32(val))

        float_attrs = {
            "DX": dx,
            "DY": dx,
            "TRUELAT1": 30.0,
            "TRUELAT2": 60.0,
            "STAND_LON": -100.0,
            "CEN_LAT": 40.0,
            "CEN_LON": -100.0,
            "MOAD_CEN_LAT": 40.0,
        }
        for name, val in float_attrs.items():
            ds.setncattr(name, np.float32(val))

        ds.setncattr("TITLE", "SYNTHETIC WRFINPUT FOR MULTILEVEL EDGE CASES")
        ds.setncattr("START_DATE", date_str)
        ds.setncattr("SIMULATION_START_DATE", date_str)
        ds.setncattr("MMINLU", "MODIFIED_IGBP_MODIS_NOAH")

        xy = ("Time", "south_north", "west_east")
        xyz = ("Time", "bottom_top", "south_north", "west_east")
        zface = ("Time", "bottom_top_stag", "south_north", "west_east")
        soil3d = ("Time", "soil_layers_stag", "south_north", "west_east")

        def put(name, dims, data, dtype="f4", units="1"):
            var = ds.createVariable(name, dtype, dims)
            var.setncattr("units", units)
            var[:] = np.broadcast_to(np.asarray(data, dtype=dtype), var.shape)

        ds.createVariable("Times", "S1", ("Time", "DateStrLen"))[0, :] = np.array(
            list(date_str), dtype="S1"
        )

        for name, val, units in (
            ("T00", T00, "K"),
            ("P00", P00, "Pa"),
            ("TLP", TLP, "K"),
            ("TISO", TISO, "K"),
            ("TLP_STRAT", TLP_STRAT, "K"),
            ("P_STRAT", P_STRAT, "Pa"),
        ):
            put(name, ("Time",), np.array([val], dtype=np.float32), units=units)

        ii = np.arange(nx, dtype=np.float64)[None, :] + 0.5
        jj = np.arange(ny, dtype=np.float64)[:, None] + 0.5
        z_sfc = h0 + hx * ii + hy * jj

        frac = np.linspace(0.0, 1.0, nz + 1, dtype=np.float64)[:, None, None]
        z_faces = z_sfc[None, :, :] + frac * (Z_TOP - z_sfc[None, :, :])
        z_cc = 0.5 * (z_faces[:-1, :, :] + z_faces[1:, :, :])

        p_b = wrf_base_pressure(z_cc)
        p_sfc = wrf_base_pressure(z_sfc)
        p_top = wrf_base_pressure(Z_TOP)
        mub = p_sfc - p_top

        theta = theta_sfc + 0.003 * (z_cc - z_sfc[None, :, :])
        t_actual = theta * np.power(p_b / P00, R_D / CP_D)
        alb = R_D * t_actual / p_b

        put("PH", zface, 0.0, units="m2 s-2")
        put("PHB", zface, (GRAV * z_faces)[None, :, :, :], units="m2 s-2")
        put("HGT", xy, z_sfc[None, :, :], units="m")

        put("PB", xyz, p_b[None, :, :, :], units="Pa")
        put("P", xyz, 0.0, units="Pa")
        put("ALB", xyz, alb[None, :, :, :], units="m3 kg-1")
        put("AL", xyz, 0.0, units="m3 kg-1")
        put("THM", xyz, (theta - 300.0)[None, :, :, :], units="K")

        put("U", ("Time", "bottom_top", "south_north", "west_east_stag"), u_val, units="m s-1")
        put("V", ("Time", "bottom_top", "south_north_stag", "west_east"), 1.0, units="m s-1")
        put("W", zface, 0.0, units="m s-1")
        put("QVAPOR", xyz, 0.005, units="kg kg-1")
        put("QCLOUD", xyz, 0.0, units="kg kg-1")

        put("PSFC", xy, p_sfc[None, :, :], units="Pa")
        put("MUB", xy, mub[None, :, :], units="Pa")
        put("C1H", ("Time", "bottom_top"), 1.0, units="Dimensionless")
        put("C2H", ("Time", "bottom_top"), 0.0, units="Pa")
        put("RDNW", ("Time", "bottom_top"), -1.0 / nz, units="Dimensionless")

        put("MAPFAC_M", xy, 1.0, units="1")
        put("MAPFAC_MX", xy, 1.0, units="1")
        put("MAPFAC_MY", xy, 1.0, units="1")
        put("MAPFAC_U", ("Time", "south_north", "west_east_stag"), 1.0, units="1")
        put("MAPFAC_V", ("Time", "south_north_stag", "west_east"), 1.0, units="1")

        xlat = lat0 + 0.01 * np.arange(ny, dtype=np.float32)[:, None] + np.zeros((1, nx), dtype=np.float32)
        xlong = lon0 + 0.01 * np.arange(nx, dtype=np.float32)[None, :] + np.zeros((ny, 1), dtype=np.float32)
        put("XLAT", xy, xlat[None, :, :], units="degree_north")
        put("XLONG", xy, xlong[None, :, :], units="degree_east")

        put("LANDMASK", xy, 1.0, units="1")
        put("XLAND", xy, 1.0, units="1")
        put("SST", xy, tsk_val, units="K")
        put("TSK", xy, tsk_val, units="K")
        put("TMN", xy, tmn_val, units="K")
        put("IVGTYP", xy, ivgtyp_val, dtype="i4", units="1")
        put("ISLTYP", xy, isltyp_val, dtype="i4", units="1")

        put("SEAICE", xy, 0.0, units="1")
        put("SNOW", xy, 0.0, units="kg m-2")
        put("SNOWH", xy, 0.0, units="m")
        put("SNOWC", xy, 0.0, units="1")
        put("CANWAT", xy, 0.0, units="kg m-2")

        put("VEGFRA", xy, vegfra_val, units="1")
        put("SHDMAX", xy, shdmax_val, units="1")
        put("SHDMIN", xy, shdmin_val, units="1")
        put("LAI", xy, lai_val, units="m2 m-2")

        tslb_arr = np.asarray(tslb_vals, dtype=np.float32)[None, :, None, None]
        put("TSLB", soil3d, tslb_arr, units="K")
        put("SMOIS", soil3d, smois_val, units="m3 m-3")
        put("SH2O", soil3d, smois_val, units="m3 m-3")
        put("ZS", ("Time", "soil_layers_stag"), ZS_VALUES[None, :], units="m")
        put("DZS", ("Time", "soil_layers_stag"), DZS_VALUES[None, :], units="m")


def write_low(path, nx, ny):
    with nc.Dataset(path, "w", format="NETCDF4_CLASSIC") as ds:
        ds.createDimension("Time", 1)
        ds.createDimension("DateStrLen", len(BASE_DATE))
        ds.createDimension("south_north", ny)
        ds.createDimension("west_east", nx)
        ds.createVariable("Times", "S1", ("Time", "DateStrLen"))[0, :] = np.array(
            list(BASE_DATE), dtype="S1"
        )
        ds.createVariable("SST", "f4", ("Time", "south_north", "west_east"))[:] = 294.0


def main():
    # Base level 0
    write_wrfinput(
        "wrfinput_d01", grid_id=1, parent_id=0, nx=16, ny=16, dx=3000.0, ratio=1,
        i_parent_start=1, j_parent_start=1, h0=40.0, hx=1.0, hy=0.5,
        lat0=39.5, lon0=-100.5, tsk_val=294.0, tmn_val=286.0,
        tslb_vals=(292.0, 290.0, 288.0, 286.0), smois_val=0.28,
        ivgtyp_val=10, isltyp_val=8, vegfra_val=55.0, shdmax_val=80.0, shdmin_val=15.0, lai_val=2.0,
        theta_sfc=296.0,
    )
    # Level 1 siblings (separated)
    write_wrfinput(
        "wrfinput_d02", grid_id=2, parent_id=1, nx=12, ny=12, dx=1500.0, ratio=2,
        i_parent_start=2, j_parent_start=2, h0=105.0, hx=2.0, hy=1.0,
        lat0=39.6, lon0=-100.4, tsk_val=290.0, tmn_val=284.0,
        tslb_vals=(289.0, 287.5, 286.0, 284.5), smois_val=0.32,
        ivgtyp_val=1, isltyp_val=6, vegfra_val=75.0, shdmax_val=85.0, shdmin_val=40.0, lai_val=3.5,
        theta_sfc=291.0,
    )
    write_wrfinput(
        "wrfinput_d03", grid_id=3, parent_id=1, nx=12, ny=12, dx=1500.0, ratio=2,
        i_parent_start=10, j_parent_start=10, h0=320.0, hx=3.0, hy=2.0,
        lat0=40.2, lon0=-99.6, tsk_val=306.0, tmn_val=296.0,
        tslb_vals=(304.0, 301.0, 298.5, 296.5), smois_val=0.16,
        ivgtyp_val=16, isltyp_val=3, vegfra_val=5.0, shdmax_val=10.0, shdmin_val=1.0, lai_val=0.2,
        theta_sfc=305.0,
    )

    # Issue 2: face-touching, corner-touching, overlapping d03 variants
    write_wrfinput(
        "wrfinput_d03_face", grid_id=3, parent_id=1, nx=12, ny=12, dx=1500.0, ratio=2,
        i_parent_start=8, j_parent_start=2, h0=320.0, hx=3.0, hy=2.0, u_val=4.0,
        tsk_val=306.0, smois_val=0.16, ivgtyp_val=16, isltyp_val=3, theta_sfc=305.0,
    )
    write_wrfinput(
        "wrfinput_d03_corner", grid_id=3, parent_id=1, nx=12, ny=12, dx=1500.0, ratio=2,
        i_parent_start=8, j_parent_start=8, h0=320.0, hx=3.0, hy=2.0, u_val=4.0,
        tsk_val=306.0, smois_val=0.16, ivgtyp_val=16, isltyp_val=3, theta_sfc=305.0,
    )
    write_wrfinput(
        "wrfinput_d03_overlap", grid_id=3, parent_id=1, nx=12, ny=12, dx=1500.0, ratio=2,
        i_parent_start=7, j_parent_start=2, h0=320.0, hx=3.0, hy=2.0, u_val=4.0,
        tsk_val=306.0, smois_val=0.16, ivgtyp_val=16, isltyp_val=3, theta_sfc=305.0,
    )

    # Issue 3 & 4: level 2 children
    # Child under d02 (GRID_ID=2): parent-relative (3,3) -> 0-based (2,2) -> global L2 (8..15, 8..15)
    write_wrfinput(
        "wrfinput_d04_p2", grid_id=4, parent_id=2, nx=8, ny=8, dx=750.0, ratio=2,
        i_parent_start=3, j_parent_start=3, h0=115.0, hx=1.0, hy=0.5,
        lat0=39.65, lon0=-100.35, tsk_val=288.0, tmn_val=283.0,
        tslb_vals=(287.0, 286.0, 285.0, 284.0), smois_val=0.35,
        ivgtyp_val=1, isltyp_val=6, vegfra_val=80.0, shdmax_val=90.0, shdmin_val=45.0, lai_val=4.0,
        theta_sfc=289.0,
    )
    # Child under d03 (GRID_ID=3): parent-relative (3,3) -> 0-based (2,2) -> global L2 (40..47, 40..47)
    write_wrfinput(
        "wrfinput_d05_p3", grid_id=5, parent_id=3, nx=8, ny=8, dx=750.0, ratio=2,
        i_parent_start=3, j_parent_start=3, h0=340.0, hx=1.5, hy=1.0,
        lat0=40.25, lon0=-99.55, tsk_val=309.0, tmn_val=298.0,
        tslb_vals=(307.0, 304.0, 301.0, 298.0), smois_val=0.14,
        ivgtyp_val=16, isltyp_val=3, vegfra_val=4.0, shdmax_val=8.0, shdmin_val=1.0, lai_val=0.15,
        theta_sfc=308.0,
    )
    # Second separated child under d02 (GRID_ID=2): parent-relative (8,8) -> global L2 (18..21, 18..21)
    write_wrfinput(
        "wrfinput_d04b_p2", grid_id=6, parent_id=2, nx=4, ny=4, dx=750.0, ratio=2,
        i_parent_start=8, j_parent_start=8, h0=130.0, hx=1.0, hy=0.5,
        lat0=39.70, lon0=-100.30, tsk_val=293.0, tmn_val=286.0,
        tslb_vals=(292.0, 290.0, 288.0, 286.0), smois_val=0.26,
        ivgtyp_val=10, isltyp_val=8, vegfra_val=50.0, shdmax_val=75.0, shdmin_val=15.0, lai_val=2.0,
        theta_sfc=294.0,
    )
    # Invalid vertical layer count (nz=24 vs d01 nz=12)
    write_wrfinput(
        "wrfinput_d04_bad_nz", grid_id=4, parent_id=2, nx=8, ny=8, nz=24, dx=750.0, ratio=2,
        i_parent_start=3, j_parent_start=3,
    )
    # Invalid PARENT_ID=3 for single-chain test where only parent is d02 (GRID_ID=2)
    write_wrfinput(
        "wrfinput_d04_bad_pid", grid_id=4, parent_id=3, nx=8, ny=8, dx=750.0, ratio=2,
        i_parent_start=3, j_parent_start=3,
    )

    # Issue 5: narrow 1-parent-cell horizontal gap (i_parent_start=9, j=2 -> L1 16..27, gap 14..15)
    write_wrfinput(
        "wrfinput_d03_narrow_gap", grid_id=3, parent_id=1, nx=12, ny=12, dx=1500.0, ratio=2,
        i_parent_start=9, j_parent_start=2, h0=320.0, hx=3.0, hy=2.0,
        lat0=39.6, lon0=-99.8, tsk_val=306.0, tmn_val=296.0,
        tslb_vals=(304.0, 301.0, 298.5, 296.5), smois_val=0.16,
        ivgtyp_val=16, isltyp_val=3, vegfra_val=5.0, shdmax_val=10.0, shdmin_val=1.0, lai_val=0.2,
        theta_sfc=305.0,
    )
    # Issue 5: delayed start siblings (12:00:10)
    write_wrfinput(
        "wrfinput_d02_delayed", grid_id=2, parent_id=1, nx=12, ny=12, dx=1500.0, ratio=2,
        i_parent_start=2, j_parent_start=2, h0=105.0, hx=2.0, hy=1.0,
        lat0=39.6, lon0=-100.4, tsk_val=290.0, tmn_val=284.0,
        tslb_vals=(289.0, 287.5, 286.0, 284.5), smois_val=0.32,
        ivgtyp_val=1, isltyp_val=6, vegfra_val=75.0, shdmax_val=85.0, shdmin_val=40.0, lai_val=3.5,
        theta_sfc=291.0, date_str=DELAY_DATE,
    )
    write_wrfinput(
        "wrfinput_d03_delayed", grid_id=3, parent_id=1, nx=12, ny=12, dx=1500.0, ratio=2,
        i_parent_start=10, j_parent_start=10, h0=320.0, hx=3.0, hy=2.0,
        lat0=40.2, lon0=-99.6, tsk_val=306.0, tmn_val=296.0,
        tslb_vals=(304.0, 301.0, 298.5, 296.5), smois_val=0.16,
        ivgtyp_val=16, isltyp_val=3, vegfra_val=5.0, shdmax_val=10.0, shdmin_val=1.0, lai_val=0.2,
        theta_sfc=305.0, date_str=DELAY_DATE,
    )
    # Delayed level-2 child (12:00:20) of delayed level-1 parent (12:00:10)
    write_wrfinput(
        "wrfinput_d04_p2_delayed20", grid_id=4, parent_id=2, nx=8, ny=8, dx=750.0, ratio=2,
        i_parent_start=3, j_parent_start=3, h0=115.0, hx=1.0, hy=0.5,
        lat0=39.65, lon0=-100.35, tsk_val=288.0, tmn_val=283.0,
        tslb_vals=(287.0, 286.0, 285.0, 284.0), smois_val=0.35,
        ivgtyp_val=1, isltyp_val=6, vegfra_val=80.0, shdmax_val=90.0, shdmin_val=45.0, lai_val=4.0,
        theta_sfc=289.0, date_str="2024-08-05_12:00:20",
    )

    # 4:1 ratio siblings for coarsenable box-splitting & TwoWay coupling verification
    write_wrfinput(
        "wrfinput_d02_r4", grid_id=2, parent_id=1, nx=12, ny=12, dx=750.0, ratio=4,
        i_parent_start=2, j_parent_start=2, h0=105.0, hx=2.0, hy=1.0,
        lat0=39.6, lon0=-100.4, tsk_val=290.0, tmn_val=284.0,
        tslb_vals=(289.0, 287.5, 286.0, 284.5), smois_val=0.32,
        ivgtyp_val=1, isltyp_val=6, vegfra_val=75.0, shdmax_val=85.0, shdmin_val=40.0, lai_val=3.5,
        theta_sfc=291.0,
    )
    write_wrfinput(
        "wrfinput_d03_r4", grid_id=3, parent_id=1, nx=12, ny=12, dx=750.0, ratio=4,
        i_parent_start=10, j_parent_start=10, h0=320.0, hx=3.0, hy=2.0,
        lat0=40.2, lon0=-99.6, tsk_val=306.0, tmn_val=296.0,
        tslb_vals=(304.0, 301.0, 298.5, 296.5), smois_val=0.16,
        ivgtyp_val=16, isltyp_val=3, vegfra_val=5.0, shdmax_val=10.0, shdmin_val=1.0, lai_val=0.2,
        theta_sfc=305.0,
    )

    write_low("wrflowinp_d01", 16, 16)
    write_low("wrflowinp_d02", 12, 12)
    print("Generated all multilevel edge-case wrfinput/wrflowinp fixtures")


if __name__ == "__main__":
    main()
