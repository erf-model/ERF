"""Regression test for Cloud Chamber SuperDroplets near-wall velocity interpolation and RK2 advection."""
import argparse
import math
from pathlib import Path
import re
import shlex
import struct
import subprocess
import tempfile

NAN_TOKEN_RE = re.compile(r"(?<![A-Za-z])nan(?![A-Za-z])", re.IGNORECASE)


def read_particles(plotfile: Path, container: str = "super_droplets_moisture"):
    """Read (id, cpu) -> (x, y, z, vx, vy, vz) for every super-droplet in an AMReX plotfile."""
    directory = plotfile / container
    header = directory / "Header"
    assert header.is_file(), f"Missing particle Header: {header}"
    with header.open() as stream:
        version = stream.readline().strip()
        assert int(stream.readline()) == 3
        nr = int(stream.readline())
        real_names = [stream.readline().strip() for _ in range(nr)]
        ni = int(stream.readline())
        int_names = [stream.readline().strip() for _ in range(ni)]
        assert int(stream.readline()) == 1
        total = int(stream.readline())
        stream.readline()  # next particle id
        finest = int(stream.readline())
        grids = [int(stream.readline()) for _ in range(finest + 1)]
        chunks = [
            [tuple(map(int, stream.readline().split())) for _ in range(n)]
            for n in grids
        ]

    real_code = "d" if version.endswith("_double") else "f"
    real_width = struct.calcsize(real_code)
    int_stride = 2 + ni
    real_stride = 3 + nr

    idx_vx = 3 + real_names.index("xvel")
    idx_vy = 3 + real_names.index("yvel")
    idx_vz = 3 + real_names.index("zvel")
    idx_active = 2 + int_names.index("int_comp0")

    particles = {}
    for level, entries in enumerate(chunks):
        for which, count, offset in entries:
            if count == 0:
                continue
            data_path = directory / f"Level_{level}" / f"DATA_{which:05d}"
            with data_path.open("rb") as stream:
                stream.seek(offset)
                idata = struct.unpack(
                    "=" + "i" * (count * int_stride),
                    stream.read(4 * count * int_stride),
                )
                rdata = struct.unpack(
                    "=" + real_code * (count * real_stride),
                    stream.read(real_width * count * real_stride),
                )
            for p in range(count):
                ints = idata[p * int_stride : (p + 1) * int_stride]
                reals = rdata[p * real_stride : (p + 1) * real_stride]
                key = (ints[0], ints[1])
                particles[key] = (
                    reals[0],
                    reals[1],
                    reals[2],
                    reals[idx_vx],
                    reals[idx_vy],
                    reals[idx_vz],
                    ints[idx_active],
                )
    assert len(particles) == total, (plotfile, len(particles), total)
    return particles


def max_position_diff(p_a: dict, p_b: dict) -> float:
    """Maximum Euclidean distance between matched particles in two runs."""
    assert set(p_a.keys()) == set(p_b.keys()), "Particle ID sets do not match across runs"
    max_d = 0.0
    for k, va in p_a.items():
        vb = p_b[k]
        d = math.sqrt((va[0] - vb[0]) ** 2 + (va[1] - vb[1]) ** 2 + (va[2] - vb[2]) ** 2)
        if d > max_d:
            max_d = d
    return max_d


def assert_physical_particles(name: str, p_init: dict, p_final: dict, text: str):
    """Verify particle count conservation, strict domain containment, finite values, and motion."""
    assert len(p_init) == 8 * 8 * 8 * 2, f"Unexpected initial SD count in {name}: {len(p_init)}"
    assert len(p_final) == len(p_init), (
        f"Active super-droplet count changed in {name}: {len(p_init)} -> {len(p_final)}"
    )
    assert "Number of deactivated super-droplets: 0 (" in text, (
        f"Expected zero deactivated super-droplets in {name}"
    )

    for key, (x, y, z, vx, vy, vz, active) in p_final.items():
        for val in (x, y, z, vx, vy, vz):
            assert math.isfinite(val), f"Non-finite particle state in {name} for {key}"
        assert active == 1, f"Inactive particle {key} in {name}"
        assert 0.0 < x < 2.0, f"Particle {key} x={x} crossed x-walls in {name}"
        assert 0.0 < y < 2.0, f"Particle {key} y={y} crossed y-walls in {name}"
        assert 0.0 < z < 1.0, f"Particle {key} z={z} crossed z=0 or z=1 in {name}"

    disp = max_position_diff(p_init, p_final)
    assert disp > 0.0, f"Particles did not move at all in {name}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--mpi-exec", default="")
    parser.add_argument("--mpi-numproc-flag", default="-n")
    parser.add_argument("--mpi-preflags", default="")
    parser.add_argument("--ranks", default="1")
    args = parser.parse_args()

    launch = shlex.split(args.mpi_exec)
    if launch:
        launch += [args.mpi_numproc_flag, args.ranks, *shlex.split(args.mpi_preflags)]

    root = Path(tempfile.mkdtemp(dir=Path.cwd(), prefix="sdm-wall-interp-"))
    print(f"CloudChamber SDM wall-interp test directory: {root}", flush=True)
    prefix = "super_droplets_moisture."

    def run_case(name, extra_opts, expect_fail_substr=None, check_plt=True):
        case_dir = root / name
        case_dir.mkdir(parents=True, exist_ok=True)
        log = case_dir / f"{name}.log"
        cmd = [*launch, args.exe, str(args.input), *extra_opts]
        with log.open("w") as f:
            res = subprocess.run(
                cmd, cwd=case_dir, stdout=f, stderr=subprocess.STDOUT, timeout=240, check=False
            )
        text = log.read_text()
        if expect_fail_substr is not None:
            assert res.returncode != 0, f"Expected failure for {name}, but exited 0:\n{text[-2000:]}"
            assert expect_fail_substr in text, (
                f"Expected '{expect_fail_substr}' in failure log for {name}, got:\n{text[-2000:]}"
            )
            return text, None, None
        if res.returncode != 0:
            raise RuntimeError(f"Case {name} failed (rc={res.returncode}):\n{text[-3000:]}")
        m = NAN_TOKEN_RE.search(text)
        assert m is None, f"Unexpected NaN token '{m.group(0)}' in {name} log"
        if not check_plt:
            return text, None, None
        assert (case_dir / "plt00008" / "Header").is_file(), f"Missing plt00008/Header in {name}"
        p0 = read_particles(case_dir / "plt00000")
        p8 = read_particles(case_dir / "plt00008")
        assert_physical_particles(name, p0, p8, text)
        return text, p0, p8

    # 1. Default input file (divfree_consistent + divfree_noslip + rk2)
    txt, _, p_divfree_rk2 = run_case("divfree_default_deck", [])
    assert "Advection integrator: rk2" in txt
    assert "Wall-normal velocity interp: divfree_consistent" in txt
    assert "Wall-tangential velocity interp: divfree_noslip" in txt

    # 2. Same spatial reconstruction with forward_euler (isolates RK2 vs Euler difference)
    txt, _, p_divfree_euler = run_case(
        "divfree_euler",
        [
            prefix + "advection_integrator=forward_euler",
        ],
    )
    assert "Advection integrator: forward_euler" in txt
    assert "Wall-normal velocity interp: divfree_consistent" in txt
    assert "Wall-tangential velocity interp: divfree_noslip" in txt

    # 3. Explicit linear + ext_dir + forward_euler
    txt, _, p_linear_euler = run_case(
        "linear_euler",
        [
            prefix + "wall_normal_interp=linear",
            prefix + "wall_tangential_interp=ext_dir",
            prefix + "advection_integrator=forward_euler",
        ],
    )
    assert "Advection integrator: forward_euler" in txt
    assert "Wall-normal velocity interp: linear" in txt
    assert "Wall-tangential velocity interp: ext_dir" in txt

    # 4. lagrange_3node_noslip + reflect_odd + rk2 (via midpoint alias)
    txt, _, p_lagrange_noslip_rk2 = run_case(
        "lagrange_noslip_reflect_odd",
        [
            prefix + "wall_normal_interp=lagrange_3node_noslip",
            prefix + "wall_tangential_interp=reflect_odd",
            prefix + "advection_integrator=midpoint",
        ],
    )
    assert "Advection integrator: rk2" in txt
    assert "Wall-normal velocity interp: lagrange_3node_noslip" in txt
    assert "Wall-tangential velocity interp: reflect_odd" in txt

    # 5. lagrange_3node_onesided + foextrap + euler alias
    txt, _, p_lagrange_onesided_euler = run_case(
        "lagrange_onesided_foextrap",
        [
            prefix + "wall_normal_interp=lagrange_3node_onesided",
            prefix + "wall_tangential_interp=foextrap",
            prefix + "advection_integrator=euler",
        ],
    )
    assert "Advection integrator: forward_euler" in txt
    assert "Wall-normal velocity interp: lagrange_3node_onesided" in txt
    assert "Wall-tangential velocity interp: foextrap" in txt

    # Verify that the new interpolation modes and RK2 integrator produce distinct physical trajectories
    diff_divfree_vs_linear = max_position_diff(p_divfree_euler, p_linear_euler)
    diff_onesided_vs_linear = max_position_diff(p_lagrange_onesided_euler, p_linear_euler)
    diff_noslip_vs_divfree = max_position_diff(p_lagrange_noslip_rk2, p_divfree_rk2)
    diff_rk2_vs_euler = max_position_diff(p_divfree_rk2, p_divfree_euler)

    assert diff_divfree_vs_linear > 1.0e-12, (
        f"Expected divfree_consistent to differ from linear, got max diff {diff_divfree_vs_linear}"
    )
    assert diff_onesided_vs_linear > 1.0e-12, (
        f"Expected lagrange_3node_onesided+foextrap to differ from linear+ext_dir, got {diff_onesided_vs_linear}"
    )
    assert diff_noslip_vs_divfree > 1.0e-12, (
        f"Expected lagrange_3node_noslip+reflect_odd to differ from divfree_consistent, got {diff_noslip_vs_divfree}"
    )
    assert diff_rk2_vs_euler > 1.0e-12, (
        f"Expected rk2 to differ from forward_euler, got max diff {diff_rk2_vs_euler}"
    )

    # 6. Startup warning check on stretched vertical grid + negative startup checks
    txt_stretched, _, _ = run_case(
        "warn_stretched_divfree",
        [
            "max_step=0",
            "erf.prob_name=StretchedGridCheck",
            "erf.init_type=Uniform",
            "erf.use_gravity=false",
            "erf.compressibility_type=FullyCompressible",
            "erf.timestepping_type=RK3_NoSubstepping",
            "erf.terrain_type=StaticFittedMesh",
            "erf.initial_dz=0.1",
            "erf.grid_stretching_ratio=1.05",
        ],
        check_plt=False,
    )
    assert "exact pointwise nabla . v = 0 does not hold on stretched-dz or terrain-fitted grids" in txt_stretched

    run_case(
        "reject_divfree_ext_dir",
        [
            "max_step=0",
            prefix + "wall_normal_interp=divfree_consistent",
            prefix + "wall_tangential_interp=ext_dir",
        ],
        expect_fail_substr="wall_normal_interp = divfree_consistent requires a cell-average-preserving wall_tangential_interp",
    )
    run_case(
        "reject_foextrap_moving_wall",
        [
            "max_step=0",
            "erf.prob_name=MovingWallCheck",
            "erf.init_type=Uniform",
            "zlo.velocity=1.0 0.0 0.0",
            prefix + "wall_normal_interp=linear",
            prefix + "wall_tangential_interp=foextrap",
        ],
        expect_fail_substr="wall_tangential_interp = foextrap ignores the wall velocity and cannot be used with a moving NoSlipWall",
    )
    run_case(
        "reject_invalid_norm",
        ["max_step=0", prefix + "wall_normal_interp=bogus_mode"],
        expect_fail_substr="invalid choice for wall_normal_interp",
    )
    run_case(
        "reject_invalid_integrator",
        ["max_step=0", prefix + "advection_integrator=rk99"],
        expect_fail_substr="invalid choice for advection_integrator",
    )


if __name__ == "__main__":
    main()
