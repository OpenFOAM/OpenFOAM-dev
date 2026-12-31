#!/usr/bin/env python3
"""Run from an OpenFOAM-dev shell. Every run uses a fresh directory."""

import re
import subprocess
import sys
import tempfile
from math import cos, dist, pi, sin
from pathlib import Path

root = Path(tempfile.mkdtemp(prefix="vemDisplacement-", dir=Path.cwd()))
print("Cases:", root, flush=True)
N = 16
radii = [1, 1.06, 1.18, 1.42, 1.85, 2.5, 3.4, 4.4, 5.5]
nr = len(radii)
nz = 3


def v(i, j, k):
    return (k * nr + i) * N + j % N


xyz = [
    (r * cos(2 * pi * j / N), r * sin(2 * pi * j / N), k * 0.6)
    for k in range(nz + 1)
    for r in radii
    for j in range(N)
]


def polygons(i):
    for j in range(N):
        a, b, c, d = (i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)
        if i == 4 and j % 2 == 0:
            yield [a, b, c]
            yield [a, c, d]
        elif i == 6 and j % 2 == 0:
            yield [a, b, c, (i + 1, j + 2), (i, j + 2), d]
        elif i != 6:
            yield [a, b, c, d]


faces = {}
nc = 0
for k in range(nz):
    for i in range(nr - 1):
        for poly in polygons(i):
            lo = [v(a, b, k) for a, b in poly]
            hi = [v(a, b, k + 1) for a, b in poly]
            fs = [lo[::-1], hi] + [
                [lo[j - 1], lo[j], hi[j], hi[j - 1]] for j in range(len(lo))
            ]
            for f in fs:
                key = tuple(sorted(f))
                if key in faces:
                    faces[key].append(nc)
                else:
                    faces[key] = [f, nc]
            nc += 1
internal = sorted(
    (f for f in faces.values() if len(f) == 3), key=lambda x: x[1:]
)
patches = {"inner": [], "outer": [], "ends": []}
for entry in faces.values():
    if len(entry) == 2:
        rs = {a // N % nr for a in entry[0]}
        patches[
            "inner" if rs == {0} else "outer" if rs == {nr - 1} else "ends"
        ].append(entry)
ordered = internal.copy()
boundary = []
for name, entries in patches.items():
    boundary.append(
        f"{name} {{ type wall; nFaces {len(entries)}; startFace {len(ordered)}; }}"
    )
    ordered += entries


def vec(x):
    return "(" + " ".join(f"{t:.16g}" for t in x) + ")"


def seq(items):
    items = list(items)
    return f"{len(items)}\n(\n" + "\n".join(items) + "\n)\n"


def write(path, body, cls="dictionary"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        f"FoamFile\n{{\nversion 2.0;\nformat ascii;\nclass {cls};\nobject {path.name};\n}}\n"
        + body
        + "\n"
    )


def points(path):
    text = path.read_text().split("}", 1)[1]
    return [
        tuple(map(float, m.split()))
        for m in re.findall(r"\(([^()]+)\)", text)
        if len(m.split()) == 3
    ]


def execute(folder, args, log, expected=True):
    with open(folder / log, "w") as fp:
        result = subprocess.run(
            args, cwd=folder, stdout=fp, stderr=subprocess.STDOUT
        )
    s = (folder / log).read_text()
    if (result.returncode == 0) != expected:
        print(s[-2300:])
        raise RuntimeError(
            f"{folder.name}: {args} returned {result.returncode}"
        )
    return s


def affine(x, y, z):
    return (
        0.04 * x + 0.06 * y + 0.12,
        -0.03 * x + 0.02 * z - 0.03,
        0.02 * y - 0.015 * z + 0.02,
    )


def flex(x, y, z):
    return (0.45 * (z / 1.8) ** 2, 0.07 * sin(z), 0)


def rigid(x, y, z):
    return (0.33, -0.18, 0.07)


def offset(x, y, z):
    return (1.25, 0, 0)


def zero(x, y, z):
    return (0, 0, 0)


def fixed(name, fn):
    ids = list(dict.fromkeys(a for f, c in patches[name] for a in f))
    return (
        "type fixedValue; value nonuniform List<vector>\n"
        + seq(vec(fn(*xyz[i])) for i in ids)
        + ";"
    )


def make(case):
    folder = root / case
    mesh = folder / "constant/polyMesh"
    write(mesh / "points", seq(map(vec, xyz)), "vectorField")
    write(
        mesh / "faces",
        seq(
            str(len(f)) + "(" + " ".join(map(str, f)) + ")"
            for f, *_ in ordered
        ),
        "faceList",
    )
    write(mesh / "owner", seq(str(x[1]) for x in ordered), "labelList")
    write(mesh / "neighbour", seq(str(x[2]) for x in internal), "labelList")
    write(mesh / "boundary", seq(boundary), "polyBoundaryMesh")
    system = folder / "system"
    rotating = case in ("rotation", "cycle", "retry")
    last = 4 if case == "cycle" else 2 if case == "rollback" else 1
    write(
        system / "controlDict",
        f"""
solver movingMesh;
libs ("libfvMotionSolvers.so");
startFrom startTime;
startTime 0;
stopAt endTime;
endTime {last};
deltaT 1;
writeControl timeStep;
writeInterval 1;
writeFormat ascii;
writePrecision 15;
runTimeModifiable false;""",
    )
    write(system / "fvSolution", "solvers {}\nPIMPLE {}")
    write(
        system / "fvSchemes",
        """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }""",
    )
    patchtest = case in ("affine", "rigid")
    rotation = (
        "rotationPatch inner; origin (0 0 0); axis (0 0 1);"
        if rotating
        else ""
    )
    wall = (
        ""
        if patchtest
        else "protectedPatches (inner); wallRange 0.45; wallBoost 8;"
    )
    if case == "unprotected":
        wall = "protectedPatches (inner); wallBoost 0;"
    action = "reject" if case in ("reject", "rollback") else "warn"
    limit = 1e-7 if case in ("reject", "warn") else 0.3
    if case == "rollback":
        limit = 0.02
    write(
        folder / "constant/dynamicMeshDict",
        f"""
mover
{{
    type vemDisplacement;
    libs ("libpointMeshMovers.so");
    poisson 0.3;
    sizePower {0 if patchtest else 1};
    tolerance 1e-11;
    maxCuts {2 if case in ("reject", "impossible", "rollback") else 5};
    thicknessTolerance {limit};
    thicknessAction {action};
    maxAngle {180 if case == "retry" else 15};
    {wall}
    {rotation}
}}""",
    )
    amp = 110 if case == "retry" else 60
    field = "dimensions [0 1 0 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
    for name in patches:
        if patchtest:
            body = fixed(name, affine if case == "affine" else rigid)
        elif name == "ends":
            body = "type calculated;"
        elif name == "outer":
            body = fixed(name, zero)
        elif rotating:
            body = f"""type angularOscillatingDisplacement; origin (0 0 0);
            axis (0 0 1); angle0 0; amplitude {amp * pi / 180}; omega {pi / 2};
            value uniform (0 0 0);"""
        elif case == "rollback":
            body = f"type oscillatingDisplacement; amplitude (2.5 0 0); omega {pi / 8}; value uniform (0 0 0);"
        elif case == "impossible":
            body = fixed(name, lambda x, y, z: (6, 0, 0))
        else:
            body = fixed(name, flex if case == "flex" else offset)
        field += name + "\n{\n" + body + "\n}\n"
    write(folder / "0/pointDisplacement", field + "}\n", "pointVectorField")
    failure = case in ("reject", "impossible", "rollback")
    log = execute(
        folder, ["foamRun", "-solver", "movingMesh"], "log.motion", not failure
    )
    if failure:
        assert (
            "previous mesh retained" in log
            and not (folder / f"{last}/polyMesh/points").exists()
        )
        assert "attempt=3" in log and log.count("VEM accepted") == last - 1
        if last == 2:
            xs = points(folder / "1/polyMesh/points")
            assert abs(xs[0][0] - 1 - 2.5 * sin(pi / 8)) < 1e-10
            assert "Mesh OK" in execute(
                folder, ["checkMesh", "-time", "1"], "log.check"
            )
        print(case, "PASS rejected, last valid grid retained", flush=True)
        return
    if case == "warn":
        assert "layer tolerance exceeded" in log
    if case == "retry":
        assert "attempt=2" in log
    for step in range(1, last + 1):
        xs = points(folder / f"{step}/polyMesh/points")
        assert len(xs) == len(xyz)
        errors = []
        for a, (x, y, z) in enumerate(xyz):
            if patchtest:
                d = (affine if case == "affine" else rigid)(x, y, z)
            elif case == "cycle" and step in (2, 4):
                d = zero(x, y, z)
            elif a // N % nr == nr - 1:
                d = zero(x, y, z)
            elif a // N % nr != 0:
                continue
            elif rotating:
                t = amp * pi / 180 * sin(pi / 2 * step)
                d = (
                    x * cos(t) - y * sin(t) - x,
                    x * sin(t) + y * cos(t) - y,
                    0,
                )
            else:
                d = (flex if case == "flex" else offset)(x, y, z)
            errors.append(dist(xs[a], (x + d[0], y + d[1], z + d[2])))
        err = max(errors)
        assert err < 1e-7, (case, step, err)
    result = execute(
        folder,
        ["checkMesh", "-time", ",".join(map(str, range(1, last + 1)))],
        "log.check",
    )
    print(
        case,
        "max error",
        f"{err:.3g}",
        re.findall(r"VEM accepted substeps=\d+", log),
        "Mesh OK",
        result.count("Mesh OK"),
        flush=True,
    )
    assert result.count("Mesh OK") == last, folder
    if case in ("translation", "unprotected"):
        variation = float(re.search(r"maxLayerChange=(\S+)", log)[1])
        print(case, "layer variation", variation)
        return variation


if __name__ == "__main__":
    print(nc, "cells", len(xyz), "points")
    results = {}
    for c in sys.argv[1:] or [
        "affine",
        "rigid",
        "translation",
        "unprotected",
        "flex",
        "rotation",
        "cycle",
        "warn",
        "reject",
        "impossible",
        "retry",
        "rollback",
    ]:
        results[c] = make(c)
    if "translation" in results and "unprotected" in results:
        assert results["translation"] < results["unprotected"]
