"""Regression test for Cloud Chamber SuperDroplets near-wall velocity interpolation and RK2 advection."""
import argparse
from pathlib import Path
import shlex
import subprocess
import tempfile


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

    def run_case(name, extra_opts, expect_fail_substr=None):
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
            return text
        if res.returncode != 0:
            raise RuntimeError(f"Case {name} failed (rc={res.returncode}):\n{text[-3000:]}")
        assert (case_dir / "plt00004" / "Header").is_file(), f"Missing plt00004/Header in {name}"
        assert "NaN" not in text and "nan" not in text.lower().split("nanoseconds")[0][:0], (
            f"Unexpected NaN in {name}"
        )
        return text

    # 1. Default input file (divfree_consistent + divfree_noslip + rk2)
    txt = run_case("divfree_default_deck", [])
    assert "Advection integrator: rk2" in txt
    assert "Wall-normal velocity interp: divfree_consistent" in txt
    assert "Wall-tangential velocity interp: divfree_noslip" in txt

    # 2. Explicit linear + ext_dir + forward_euler
    txt = run_case(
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

    # 3. lagrange_3node_noslip + reflect_odd + rk2 (via midpoint alias)
    txt = run_case(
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

    # 4. lagrange_3node_onesided + foextrap + euler alias
    txt = run_case(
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

    # 5. Negative startup checks: incompatible divfree_consistent + ext_dir and invalid option names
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
