#!/usr/bin/env python3
"""Write terrain.txt and buildings.txt for TwoStream_SEBTerrainShading.

terrain.txt is a ridge along y; buildings.txt a 30 m wall of buildings along y east of it,
between x = 650 and 700 m, whose shadow (the sun is in the east) falls on the sunlit slope.

h(x) = H exp(-((x - x0) / L)^2), the same at every y. Both files are in ERF's text terrain
format (erf.terrain_file_name, erf.buildings_file_name): nx and ny on a line each, the x
nodes, the y nodes, then the heights with y varying fastest (index i * ny + j).
"""
import math
import os
import sys

H, X0, L = 100.0, 400.0, 150.0
XS = [25.0 * i for i in range(33)]          # 0 ... 800 m, on the deck's nodes (dx = 50)
YS = [0.0, 100.0, 200.0]


def height(x):
    return H * math.exp(-((x - X0) / L) ** 2)


BUILDING = 30.0


def building(x):
    return BUILDING if 650.0 <= x <= 700.0 else 0.0


def write(path, z):
    with open(path, "w") as f:
        f.write(f"{len(XS)}\n{len(YS)}\n")
        f.writelines(f"{x}\n" for x in XS)
        f.writelines(f"{y}\n" for y in YS)
        for x in XS:
            for _ in YS:
                f.write(f"{z(x):.12f}\n")


def main(folder):
    write(os.path.join(folder, "terrain.txt"), height)
    write(os.path.join(folder, "buildings.txt"), building)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__)))
