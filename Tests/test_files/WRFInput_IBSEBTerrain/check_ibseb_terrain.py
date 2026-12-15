#!/usr/bin/env python3
"""Check the WRFInput + terrain-fitted IBSEB ground-shadow regression."""

import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
for directory in (_here, os.path.join(_here, "..", "..", "..", "Exec", "Tools"),
                  os.environ.get("ERF_TOOLS", "")):
    if directory:
        sys.path.insert(0, directory)

import erf_plotfile  # noqa: E402


def main():
    plot2d, plot3d = sys.argv[1:3]
    header2d, fields2d = erf_plotfile.read_fields(plot2d, ["ibseb_ground_shadow"])
    lo, hi = header2d["domains"][0]
    shadow = fields2d["ibseb_ground_shadow"]

    shaded = []
    uphill_shaded = []
    bad_values = []
    for i in range(lo[0], hi[0] + 1):
        for j in range(lo[1], hi[1] + 1):
            value = shadow[i - lo[0]][j - lo[1]][0]
            if value not in (0.0, 1.0):
                bad_values.append((i, j, value))
            if value == 1.0:
                shaded.append((i, j))
                if i >= 9:
                    uphill_shaded.append((i, j))

    header3d, fields3d = erf_plotfile.read_fields(plot3d, ["z_phys"])
    lo3, _ = header3d["domains"][0]
    z = fields3d["z_phys"]
    west = z[0 - lo3[0]][0 - lo3[1]][0 - lo3[2]]
    east = z[11 - lo3[0]][0 - lo3[1]][0 - lo3[2]]

    errors = []
    if bad_values:
        errors.append(f"ground shadow has values other than zero or one: {bad_values[:5]}")
    if not shaded:
        errors.append("the immersed building casts no overhead-sun footprint shadow")
    if len(shaded) > 16:
        errors.append(f"{len(shaded)} of 96 columns are shaded by the small building: {shaded[:20]}")
    if uphill_shaded:
        errors.append(f"open uphill columns start below their local ground and are shaded: {uphill_shaded}")
    if not east - west > 10.0:
        errors.append(f"the WRFInput mesh is not appreciably sloped: west z={west}, east z={east}")

    if errors:
        print("\n".join(f"ERROR: {error}" for error in errors))
        return 1
    print(f"PASS: WRFInput terrain rises {east - west:.6g} m across the domain; "
          f"the building shades {len(shaded)} columns and no open uphill column")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
