# Voronoi mesh motion

Build the point mesh movers with `wmake libso src/pointMeshMovers` in an OpenFOAM-dev
shell. Run `./Allrun` from this directory with Python 3.8 or later. The script
creates a new working directory and prints its location.

The generator intersects Voronoi half-spaces with a 0.6 x 0.6 x 1 m box
using a perturbed body-centred cubic set of 899 sites. Both cases use the
same initial mesh. The affine case prescribes a linear displacement plus a
translation on the boundary. The twist case clamps the bottom, rotates the
top through +/-60 degrees about the z axis and leaves the sides free.
The 16 s cycle uses 1 s output intervals. The mesh connectivity is fixed.

For a separate short-edge stress test, run
`python3 generate.py /path/to/new/directory --short-edges`. The 720-site
mesh passes the initial mesh check, but the default twist motion fails the
face pyramid check at the first step. This is a known limitation. The
stress test is excluded from Allrun.
