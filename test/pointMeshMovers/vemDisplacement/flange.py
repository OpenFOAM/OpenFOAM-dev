#!/usr/bin/env python3
"""Regenerate the OpenFOAM-dev flange mesh and run a 3D shear / bending test."""

import os
import re
import shutil
from pathlib import Path

from run import execute, points, root, seq, vec, write

tut = Path(os.environ["FOAM_TUTORIALS"])
case = root / "flange"
shutil.copytree(
    tut / "mesh/snappyHexMesh/flange",
    case,
    ignore=shutil.ignore_patterns("polyMesh", "log.*", "[1-9]*"),
)
shutil.copy(
    tut / "resources/geometry/flange.stl.gz", case / "constant/geometry"
)
ctl = case / "system/controlDict"
ctl.write_text(
    re.sub(r"writePrecision\s+\d+;", "writePrecision 15;", ctl.read_text())
)
for tool in (
    ["blockMesh"],
    ["surfaceFeatures"],
    ["snappyHexMesh", "-overwrite"],
):
    execute(case, tool, "log." + tool[0])
mesh = case / "constant/polyMesh"
xyz = points(mesh / "points")
faces = [
    list(map(int, s.split()))
    for s in re.findall(r"\d+\s*\(([\d\s]+)\)", (mesh / "faces").read_text())
]
wall = (mesh / "boundary").read_text()
field = "dimensions [0 1 0 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
prescribed = {}


def motion(x, y, z):
    return (0.045 * z, 0.015 * x, 0.0008 * (x / 0.025) ** 2)


for name, count, start in re.findall(
    r"(flange_patch\d+)\s*\{[^}]*?nFaces\s+(\d+);[^}]*?startFace\s+(\d+);",
    wall,
):
    ids = list(
        dict.fromkeys(
            i for f in faces[int(start) : int(start) + int(count)] for i in f
        )
    )
    prescribed.update({i: motion(*xyz[i]) for i in ids})
    field += (
        name
        + "\n{\ntype fixedValue;\nvalue nonuniform List<vector>\n"
        + seq(vec(prescribed[i]) for i in ids)
        + ";\n}\n"
    )
assert 0 < len(prescribed) < len(xyz)
write(case / "0/pointDisplacement", field + "}\n", "pointVectorField")
write(
    case / "constant/dynamicMeshDict",
    """
mover
{
    type vemDisplacement;
    libs ("libpointMeshMovers.so");
    protectedPatches (flange_patch2);
    wallRange 0.001;
    wallBoost 3;
    maxCuts 3;
}
""",
)
write(
    ctl,
    """solver movingMesh;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 1;
deltaT 1;
writeControl timeStep;
writeInterval 1;
writeFormat ascii;
writePrecision 15;
""",
)
write(case / "system/fvSolution", "solvers {}\nPIMPLE {}")
write(
    case / "system/fvSchemes",
    """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }""",
)
log = execute(case, ["foamRun", "-solver", "movingMesh"], "log.motion")
print(log[-780:])
xs = points(case / "1/polyMesh/points")
assert len(xs) == len(xyz)
err = max(
    abs(xs[i][j] - xyz[i][j] - d[j])
    for i, d in prescribed.items()
    for j in range(3)
)
print("max boundary error", err)
assert err < 1e-10
result = execute(case, ["checkMesh", "-latestTime"], "log.check")
print(
    "\n".join(
        s
        for s in result.splitlines()
        if any(
            key in s
            for key in (
                "cells:",
                "polyhedra:",
                "Mesh OK",
                "Failed",
                "***",
                "non-orthogonality",
                "skewness",
            )
        )
    )
)
assert "Mesh OK" in result
