#!/usr/bin/env python3
"""Compare each processor point with its serial and shared copies."""

import os
import re
import shutil
import subprocess
import tempfile
from math import cos, dist, pi, prod, sin
from pathlib import Path

project = Path(os.environ["WM_PROJECT_DIR"])
tests = project / "test/pointMeshMovers/vemDisplacement"
tutorials = project / "tutorials/movingMesh"
root = Path(tempfile.mkdtemp(prefix="vemMPI-", dir=Path.cwd()))
print("Cases:", root, flush=True)


def run(case, log, command, failure=False):
    path = case / log
    with path.open("w") as output:
        status = subprocess.run(
            command,
            cwd=case,
            stdout=output,
            stderr=subprocess.STDOUT,
            timeout=120,
        ).returncode
    data = path.read_text()
    if bool(status) != failure:
        raise RuntimeError(f"{path}\n{data[-1800:]}")
    return data


def values(path):
    raw = path.read_text().split("}", 1)[1]
    raw = re.sub(r"//.*", "", raw).strip()
    size, body = raw.split("(", 1)
    return int(size), body.rsplit(")", 1)[0]


def points(path):
    size, body = values(path)
    result = [
        tuple(map(float, s.split())) for s in re.findall(r"\(([^()]+)\)", body)
    ]
    if len(result) != size or not all(len(x) == 3 for x in result):
        raise ValueError(path)
    return result


def compare(serial, case, count, last):
    maps = []
    for rank in range(count):
        part = case / f"processor{rank}"
        size, body = values(part / "constant/polyMesh/pointProcAddressing")
        labels = list(map(int, body.split()))
        if len(labels) != size:
            raise ValueError(part)
        maps.append((part, labels))

    mismatch = jump = 0.0
    for time in range(1, last + 1):
        path = f"{time}/polyMesh/points"
        ref = points(serial / path)
        seen = {}
        for part, labels in maps:
            local = points(part / path)
            if len(local) != len(labels):
                raise ValueError(part / path)
            for i, x in zip(labels, local):
                err = dist(ref[i], x)
                gap = dist(seen.setdefault(i, x), x)
                if not (err < 1e-8 and gap < 1e-12):
                    raise ValueError((part, time, i, err, gap))
                mismatch = max(mismatch, err)
                jump = max(jump, gap)
        if set(seen) != set(range(len(ref))):
            raise ValueError("Incomplete point addressing")
    return mismatch, jump


def check(serial, name, last, split, method="simple"):
    count = prod(split)
    case = root / f"{name}-{count}"
    case.mkdir()
    for sub in ("0", "constant", "system"):
        shutil.copytree(serial / sub, case / sub)
    (case / "system/decomposeParDict").write_text(f"""
FoamFile
{{
    format ascii;
    class dictionary;
    object decomposeParDict;
}}
numberOfSubdomains {count};
method {method};
simpleCoeffs
{{
    n ({" ".join(map(str, split))});
    delta 0.001;
}}
""")
    run(case, "log.decompose", ["decomposePar"])
    mpi = ["mpirun", "--oversubscribe", "-np", str(count)]
    motion = run(
        case,
        "log.motion",
        mpi + ["foamRun", "-parallel", "-solver", "movingMesh"],
        name in ("rollback", "short", "unconstrained"),
    )
    if name == "unconstrained":
        if "Insufficient constraints in region" not in motion:
            raise ValueError(case / "log.motion")
        print(f"{name} ranks={count} rejected as expected PASS", flush=True)
        return
    pattern = r"VEM (?:attempt=\d+|accepted) substeps=\d+"
    if re.findall(pattern, motion) != re.findall(
        pattern, (serial / "log.motion").read_text()
    ):
        raise ValueError(f"Trial sequence differs in {case}")
    if name in ("rollback", "short"):
        if "previous mesh retained" not in motion or any(
            case.glob(f"processor*/{last + 1}/polyMesh/points")
        ):
            raise ValueError(f"Rollback failed in {case}")
        if not last:
            if "invalid pyramid" not in motion:
                raise ValueError(case / "log.motion")
            print(
                f"{name} ranks={count} rejected as expected PASS", flush=True
            )
            return
    err, jump = compare(serial, case, count, last)
    times = ",".join(map(str, range(1, last + 1)))
    mesh = run(
        case, "log.check", mpi + ["checkMesh", "-parallel", "-time", times]
    )
    if mesh.count("Mesh OK") != last:
        raise ValueError(case / "log.check")
    print(
        f"{name} ranks={count} maxError={err:.6g} shared={jump:.6g} "
        f"MeshOK={last} PASS",
        flush=True,
    )


def verify_voronoi(serial, last):
    ref = points(serial / "constant/polyMesh/points")
    error = 0.0
    for time in range(1, last + 1):
        current = points(serial / f"{time}/polyMesh/points")
        if len(current) != len(ref):
            raise ValueError(serial)
        angle = pi / 3 * sin(pi * time / 8)
        for (x, y, z), point in zip(ref, current):
            if last == 1:
                expected = (
                    1.04 * x + 0.07 * z + 0.015,
                    -0.03 * x + 1.02 * y - 0.01,
                    0.03 * y + 0.96 * z,
                )
            elif time % 8 == 0 or abs(z) < 1e-12:
                expected = (x, y, z)
            elif abs(z - 1) < 1e-12:
                expected = (
                    x * cos(angle) - y * sin(angle),
                    x * sin(angle) + y * cos(angle),
                    z,
                )
            else:
                continue
            delta = dist(point, expected)
            if not delta < 1e-8:
                raise ValueError((serial, time, delta))
            error = max(error, delta)
    print(f"{serial.name} referenceError={error:.6g} PASS", flush=True)


cycle = root / "cycle"
cycle.mkdir()
for sub in ("0", "constant", "system"):
    shutil.copytree(tutorials / "vemDisplacement" / sub, cycle / sub)
solver = ["foamRun", "-solver", "movingMesh"]
run(cycle, "log.motion", solver)
check(cycle, "cycle", 4, (2, 1, 1))
check(cycle, "cycle", 4, (2, 2, 1))

run(
    root,
    "log.generate",
    ["python3", tutorials / "vemVoronoi/generate.py", "voronoi"],
)
for name, last in (("affine", 1), ("twist", 16)):
    serial = root / "voronoi" / name
    run(serial, "log.motion", solver)
    verify_voronoi(serial, last)
    check(serial, name, last, (1, 1, 2))
    check(serial, name, last, (1, 1, 4) if name == "twist" else (2, 2, 1))

run(root, "log.serial", ["python3", tests / "run.py", "retry", "rollback"])
reference = next(root.glob("vemDisplacement-*"))
for name in ("retry", "rollback"):
    check(reference / name, name, 1, (2, 2, 1))

run(
    root,
    "log.short",
    [
        "python3",
        tutorials / "vemVoronoi/generate.py",
        "short",
        "--short-edges",
    ],
)
short = root / "short/twist"
run(short, "log.motion", solver, failure=True)
check(short, "short", 0, (1, 1, 4))

run(root, "log.flange", ["python3", tests / "flange.py"])
flange = next(root.glob("vemDisplacement-*/flange"))
check(flange, "flange", 1, (2, 2, 1), "scotch")

# Only one of the two disconnected blocks has displacement constraints.
# Both blocks span both processors.
blocks = root / "blocks"
shutil.copytree(cycle / "system", blocks / "system")
(blocks / "system/blockMeshDict").write_text("""
FoamFile
{
    format ascii;
    class dictionary;
    object blockMeshDict;
}
vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0)
    (0 0 1) (1 0 1) (1 1 1) (0 1 1)
    (2 0 0) (3 0 0) (3 1 0) (2 1 0)
    (2 0 1) (3 0 1) (3 1 1) (2 1 1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (2 2 2) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) (2 2 2) simpleGrading (1 1 1)
);
defaultPatch { name free; type patch; }
boundary
(
    anchor { type wall; faces ((0 3 2 1)); }
);
""")
(blocks / "constant").mkdir()
(blocks / "constant/dynamicMeshDict").write_text("""
FoamFile
{
    format ascii;
    class dictionary;
    object dynamicMeshDict;
}
mover { type vemDisplacement; libs ("libpointMeshMovers.so"); }
""")
(blocks / "0").mkdir()
(blocks / "0/pointDisplacement").write_text("""
FoamFile
{
    format ascii;
    class pointVectorField;
    object pointDisplacement;
}
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    anchor { type fixedValue; value uniform (0 0 0); }
    free { type calculated; }
}
""")
run(blocks, "log.mesh", ["blockMesh"])
check(blocks, "unconstrained", 0, (1, 1, 2))
