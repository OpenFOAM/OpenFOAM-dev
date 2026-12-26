#!/usr/bin/env python3
"""Build a bounded 3-D Euclidean Voronoi mesh by clipping against Voronoi bisectors."""

import sys
from collections import Counter
from itertools import product
from math import atan2, dist, pi
from pathlib import Path
from random import Random

dest = Path(sys.argv[1])
dest.mkdir(parents=True, exist_ok=False)
rng = Random(4521)
dims = (6, 6, 10)
scale = 0.1
seeds = []
if "--short-edges" in sys.argv[2:]:
    for idx in product(*(range(d) for d in dims)):
        for offset in (0.25, 0.75):
            seeds.append(
                tuple(
                    max(0.345, min(d - 0.345, i + offset))
                    + rng.uniform(-0.034, 0.034)
                    for i, d in zip(idx, dims)
                )
            )
else:
    for offset in (0, 0.5):
        for idx in product(*(range(d + int(offset == 0)) for d in dims)):
            seeds.append(
                tuple(
                    max(0.08, min(d - 0.08, i + offset))
                    + rng.uniform(-0.042, 0.042)
                    for i, d in zip(idx, dims)
                )
            )


def sq(a, b):
    x, y, z = a[0] - b[0], a[1] - b[1], a[2] - b[2]
    return x * x + y * y + z * z


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def mid(a, b):
    return tuple((x + y) * 0.5 for x, y in zip(a, b))


def key(v):
    return tuple(round(x, 9) for x in v)


def centre(p):
    return tuple(sum(x) / len(p) for x in zip(*p))


def cycle(p, n):
    c = centre(p)
    u = sub(p[0], c)
    v = cross(n, u)
    return sorted(p, key=lambda a: atan2(dot(sub(a, c), v), dot(sub(a, c), u)))


box = []
for k in range(3):
    for j in (0, 1):
        pts = [
            p for p in product(*[(0, d) for d in dims]) if p[k] == dims[k] * j
        ]
        box.append(
            (
                -(k * 2 + j + 1),
                cycle(pts, [(2 * j - 1) if a == k else 0 for a in range(3)]),
            )
        )


def cell(i, p):
    fs = box
    radius2 = max(sq(p, q) for _, face in fs for q in face)
    for d, j in sorted((sq(p, s), j) for j, s in enumerate(seeds) if i != j):
        if d > 4 * radius2 + 1e-10:
            break
        normal = sub(seeds[j], p)
        m = mid(p, seeds[j])
        old = {v: dot(normal, sub(v, m)) for _, face in fs for v in face}
        if max(old.values()) < 1e-12:
            continue
        rim = {}
        new = []
        for label, face in fs:
            polygon = []
            for t, b in enumerate(face):
                a = face[t - 1]
                da, db = old[a], old[b]
                if (da > 0) != (db > 0):
                    r = da / (da - db)
                    v = tuple(x + r * (y - x) for x, y in zip(a, b))
                    rim[key(v)] = v
                    polygon.append(v)
                if db <= 0:
                    polygon.append(b)
            if len(polygon) >= 3:
                new.append((label, polygon))
        assert len(rim) >= 3
        new.append((j, cycle(list(rim.values()), normal)))
        fs = new
        radius2 = max(sq(p, q) for _, face in fs for q in face)
    return fs


coords = []
lookup = {}
internal = {}
boundary = {"bottom": [], "top": [], "sides": []}
edges = set()
cnt = Counter()


def vertex(v):
    if key(v) not in lookup:
        lookup[key(v)] = len(coords)
        coords.append(v)
    return lookup[key(v)]


def phys(v):
    return tuple(
        (v[k] - (dims[k] / 2 if k < 2 else 0)) * scale for k in range(3)
    )


for i, p in enumerate(seeds):
    fs = cell(i, p)
    cnt[len(fs)] += 1
    check = Counter()
    for j, vs in fs:
        face = [vertex(v) for v in vs]
        assert len(face) == len(set(face))
        for k, v in enumerate(face):
            check[tuple(sorted((v, face[k - 1])))] += 1
        if j < 0:
            patch = {-5: "bottom", -6: "top"}.get(j, "sides")
            boundary[patch].append((i, -1, face))
        elif j > i:
            internal[i, j] = face
            assert all(abs(sq(p, q) - sq(seeds[j], q)) < 1e-9 for q in vs)
        else:
            assert set(face) == set(internal[j, i])
    assert set(check.values()) == {2}
    edges.update(check)


def vec(v):
    return "(" + " ".join(f"{x:.16g}" for x in v) + ")"


def write(path, body, cls="dictionary"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        f"FoamFile\n{{\n format ascii;\n class {cls};\n object {path.name};\n}}\n"
        + body
        + "\n"
    )


def seq(data):
    items = list(data)
    return str(len(items)) + "\n(\n" + "\n".join(items) + "\n)\n"


order = [(i, j, internal[i, j]) for i, j in sorted(internal)]
patchlist = []
for name, faces in boundary.items():
    patchlist.append(
        f"{name}\n{{\n type wall;\n nFaces {len(faces)};\n startFace {len(order)};\n}}"
    )
    order += faces
assert len(coords) - len(edges) + len(order) - len(seeds) == 1
print(
    "cells,points,faces,internal,facesPerCell,minEdge:",
    len(seeds),
    len(coords),
    len(order),
    len(internal),
    cnt,
    min(dist(coords[a], coords[b]) for a, b in edges) * scale,
)
(dest / "seeds.csv").write_text(
    "x,y,z\n" + "".join(",".join(map(str, phys(p))) + "\n" for p in seeds)
)
for case in ("twist", "affine"):
    root = dest / case
    mesh = root / "constant/polyMesh"
    write(mesh / "points", seq(vec(phys(v)) for v in coords), "vectorField")
    write(
        mesh / "faces",
        seq(
            str(len(f)) + "(" + " ".join(map(str, f)) + ")"
            for i, j, f in order
        ),
        "faceList",
    )
    write(mesh / "owner", seq(str(i) for i, j, f in order), "labelList")
    write(
        mesh / "neighbour",
        seq(str(j) for i, j in sorted(internal)),
        "labelList",
    )
    write(mesh / "boundary", seq(patchlist), "polyBoundaryMesh")
    twist = case == "twist"
    system = root / "system"
    write(
        system / "controlDict",
        f"""
solver movingMesh;
libs ("libfvMotionSolvers.so");
startFrom startTime;
startTime 0;
stopAt endTime;
endTime {16 if twist else 1};
deltaT 1;
writeControl timeStep;
writeInterval 1;
writeFormat ascii;
writePrecision 16;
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
    options = (
        "rotationPatch top; axis (0 0 1); origin (0 0 0); maxAngle 15; sizePower 1;"
        if twist
        else "sizePower 0;"
    )
    write(
        root / "constant/dynamicMeshDict",
        f"""
mover
{{
    type vemDisplacement;
    libs ("libpointMeshMovers.so");
    poisson 0.3;
    stabilization 1;
    tolerance {1e-9 if twist else 1e-12};
    maxIter 2000;
    maxCuts 3;
    {options}
}}""",
    )
    disp = "dimensions [0 1 0 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
    for name, faces in boundary.items():
        if twist:
            bc = {
                "bottom": "type fixedValue; value uniform (0 0 0);",
                "top": f"type angularOscillatingDisplacement;\n  origin (0 0 0); axis (0 0 1);\n  angle0 0; amplitude {pi / 3}; omega {pi / 8};\n  value uniform (0 0 0);",
                "sides": "type calculated;",
            }[name]
        else:
            ids = list(dict.fromkeys(a for i, j, f in faces for a in f))

            def u(x, y, z):
                return (
                    0.04 * x + 0.07 * z + 0.015,
                    -0.03 * x + 0.02 * y - 0.01,
                    0.03 * y - 0.04 * z,
                )

            bc = (
                "type fixedValue;\n  value nonuniform List<vector>\n"
                + seq(vec(u(*phys(coords[a]))) for a in ids)
                + ";"
            )
        disp += f" {name}\n {{\n  {bc}\n }}\n"
    write(root / "0/pointDisplacement", disp + "}\n", "pointVectorField")
