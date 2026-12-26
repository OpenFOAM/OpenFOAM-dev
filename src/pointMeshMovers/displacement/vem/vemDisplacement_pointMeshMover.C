/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | SPDX-License-Identifier: GPL-3.0-or-later
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "vemDisplacement_pointMeshMover.H"
#include "addToRunTimeSelectionTable.H"
#include "fixedValuePointPatchField.H"
#include "mathematicalConstants.H"
#include "syncTools.H"
#include "PstreamReduceOps.H"
#include "regionSplit.H"
#include "processorPolyPatch.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace pointMeshMovers
{
    defineTypeNameAndDebug(vemDisplacement, 0);

    addToRunTimeSelectionTable
    (
        pointMeshMover,
        vemDisplacement,
        dictionary
    );
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::pointMeshMovers::vemDisplacement::checkConstraints() const
{
    // A component needs three non-collinear prescribed points. Find a
    // reference point and a maximal baseline, then test the off-axis span.
    const regionSplit regions(poly());
    const labelListList& ids = poly().cellPoints();
    const pointField& ref = points0();
    const label n = regions.nRegions();

    List<point> origin(n, point(great, great, great));
    List<vector> baseline(n, vector(Zero));
    scalarList area(n, scalar(0));

    forAll(ids, celli)
    {
        for (const label i : ids[celli])
        {
            if (fixed_[i])
            {
                minMagSqrEqOp()(origin[regions[celli]], ref[i]);
            }
        }
    }

    Pstream::listCombineGather(origin, minMagSqrEqOp());
    Pstream::listCombineScatter(origin);

    forAll(ids, celli)
    {
        const label region = regions[celli];

        for (const label i : ids[celli])
        {
            if (fixed_[i])
            {
                maxMagSqrEqOp()(baseline[region], ref[i] - origin[region]);
            }
        }
    }

    Pstream::listCombineGather(baseline, maxMagSqrEqOp());
    Pstream::listCombineScatter(baseline);

    forAll(ids, celli)
    {
        const label region = regions[celli];

        for (const label i : ids[celli])
        {
            if (fixed_[i])
            {
                const vector arm = ref[i] - origin[region];
                area[region] = max(area[region], mag(arm ^ baseline[region]));
            }
        }
    }

    Pstream::listCombineGather(area, maxEqOp());
    Pstream::listCombineScatter(area);

    forAll(area, region)
    {
        if (area[region] <= small*magSqr(baseline[region]))
        {
            FatalErrorInFunction
                << "Insufficient constraints in region " << region
                << ". Prescribe three non-collinear points."
                << exit(FatalError);
        }
    }
}


Foam::point Foam::pointMeshMovers::vemDisplacement::rotated
(
    const point& x,
    const scalar theta
) const
{
    const vector a = x - origin_;

    return
        origin_
      + cos(theta)*a
      + sin(theta)*(axis_ ^ a)
      + (1 - cos(theta))*(axis_ & a)*axis_;
}


Foam::scalar Foam::pointMeshMovers::vemDisplacement::angle
(
    const pointField& target
) const
{
    if (rotationPatch_ < 0)
    {
        return 0;
    }

    vector2D components(Zero);

    forAll(rotating_, i)
    {
        if (rotating_[i] && elasticity_.master(i))
        {
            const vector a = points0()[i] - origin_;
            const vector b = target[i] - origin_;

            components.x() += (axis_ ^ a) & (axis_ ^ b);
            components.y() += axis_ & (a ^ b);
        }
    }

    reduce(components, sumOp());
    const scalar theta = atan2(components.y(), components.x());

    forAll(rotating_, i)
    {
        if
        (
            rotating_[i]
         && mag(rotated(points0()[i], theta) - target[i]) > 1e-7*length_
        )
        {
            FatalErrorInFunction
                << "Inconsistent rotation about " << axis_
                << " through " << origin_ << " at point " << i
                << exit(FatalError);
        }
    }

    return theta;
}


Foam::pointField Foam::pointMeshMovers::vemDisplacement::targetPoints()
{
    pointDisplacement_.correctBoundaryConditions();

    const auto& boundary = pointDisplacement_.boundaryField();
    pointField target(points0());
    boolList assigned(target.size(), false);

    forAll(boundary, patchi)
    {
        if (!isA<fixedValuePointPatchField<vector>>(boundary[patchi]))
        {
            continue;
        }

        const auto& patchField =
            refCast<const fixedValuePointPatchField<vector>>(boundary[patchi]);
        const labelList& ids = patchField.patch().meshPoints();

        forAll(ids, j)
        {
            const label i = ids[j];
            const point x = points0()[i] + patchField[j];

            if (assigned[i] && mag(target[i] - x) > 1e-9*length_)
            {
                FatalErrorInFunction
                    << "Conflicting displacement at shared point " << i
                    << " on " << patchField.patch().name()
                    << exit(FatalError);
            }

            target[i] = x;
            assigned[i] = true;
        }
    }

    if (Pstream::parRun())
    {
        // A processor can own a point without owning any of the faces
        // prescribing its value. Propagate values, never add displacements.
        const point unset(-great, -great, -great);
        pointField shared(target.size(), unset);

        forAll(assigned, i)
        {
            if (assigned[i])
            {
                shared[i] = target[i];
            }
        }

        syncTools::syncPointList(poly(), shared, maxEqOp(), unset);

        forAll(fixed_, i)
        {
            if (fixed_[i])
            {
                if (assigned[i] && mag(target[i] - shared[i]) > 1e-9*length_)
                {
                    FatalErrorInFunction
                        << "Conflicting processor boundary displacements at "
                        << points0()[i] << exit(FatalError);
                }

                target[i] = shared[i];
            }
        }
    }

    return target;
}


bool Foam::pointMeshMovers::vemDisplacement::tryMotion
(
    const pointField& target,
    const scalar theta,
    const label nSteps,
    pointField& trial
)
{
    // Always start from the reference mesh, including after a rejected step.
    const pointField& ref = points0();
    trial = ref;
    vem::cellGeometry geometry(elasticity_.reference());
    vectorField du(ref.size(), Zero);

    for (label step = 1; step <= nSteps; ++step)
    {
        const scalar fraction = scalar(step)/nSteps;
        du = Zero;

        forAll(du, i)
        {
            if (fixed_[i])
            {
                const point x =
                    step == nSteps
                  ? target[i]
                  : ref[i] + fraction*(target[i] - ref[i]);

                du[i] = x - trial[i];
            }
        }

        // The same arc must be used on every processor sharing a point.
        if (rotationPatch_ >= 0 && step != nSteps)
        {
            forAll(rotating_, i)
            {
                if (rotating_[i])
                {
                    du[i] = rotated(ref[i], fraction*theta) - trial[i];
                }
            }
        }

        if (!elasticity_.solve(trial, geometry, fixed_, du))
        {
            return false;
        }

        trial += du;

        if (!elasticity_.valid(trial, geometry, step == nSteps))
        {
            return false;
        }
    }

    return true;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::pointMeshMovers::vemDisplacement::vemDisplacement
(
    const polyMesh& mesh,
    const dictionary& dict
)
:
    displacement(mesh, dict, typeName),
    options_(mesh, dict),
    rotationPatch_
    (
        dict.found("rotationPatch")
      ? mesh.boundary().findIndex(dict.lookup<word>("rotationPatch"))
      : -1
    ),
    axis_(normalised(dict.lookupOrDefault<vector>("axis", vector(0, 0, 1)))),
    origin_(dict.lookupOrDefault<point>("origin", point(Zero))),
    maxAngle_(dict.lookupOrDefault<scalar>("maxAngle", 15)),
    initialSteps_(dict.lookupOrDefault<label>("initialSteps", 1)),
    length_(boundBox(points0(), true).mag()),
    fixed_(mesh.nPoints(), false),
    rotating_(mesh.nPoints(), false),
    elasticity_(mesh, options_, points0())
{
    if (mesh.nGeometricD() != 3)
    {
        FatalErrorInFunction
            << typeName << " requires a 3D mesh" << exit(FatalError);
    }

    if
    (
        initialSteps_ < 1 || initialSteps_ > 4096
     || !(maxAngle_ >= 0.1 && maxAngle_ <= 180)
     ||
        (
            dict.found("rotationPatch")
         && (rotationPatch_ < 0 || mag(axis_) < 0.99)
        )
    )
    {
        FatalIOErrorInFunction(dict)
            << "Invalid rotation or substep options" << exit(FatalIOError);
    }

    const auto& boundary = pointDisplacement_.boundaryField();

    forAll(boundary, patchi)
    {
        const auto& pf = boundary[patchi];

        const polyPatch& patch = mesh.boundary()[patchi];

        if (patch.type() == processorPolyPatch::typeName)
        {
            continue;
        }

        if (patch.coupled())
        {
            FatalErrorInFunction
                << "Unsupported coupled patch " << patch.name()
                << " (" << patch.type() << ')' << exit(FatalError);
        }

        if (isA<fixedValuePointPatchField<vector>>(pf))
        {
            for (const label i : pf.patch().meshPoints())
            {
                fixed_[i] = true;

                if (patchi == rotationPatch_)
                {
                    rotating_[i] = true;
                }
            }
        }
        else if (pf.type() != "calculated" || patchi == rotationPatch_)
        {
            FatalErrorInFunction
                << "Unsupported pointDisplacement patch " << pf.patch().name()
                << " (" << pf.type() << "). Use prescribed displacement"
                << " or calculated (free)." << exit(FatalError);
        }
    }

    if (Pstream::parRun())
    {
        syncTools::syncPointList(mesh, fixed_, orEqOp(), false);
        syncTools::syncPointList(mesh, rotating_, orEqOp(), false);
    }

    checkConstraints();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::pointField>
Foam::pointMeshMovers::vemDisplacement::newPoints()
{
    const pointField target(targetPoints());
    const scalar theta = angle(target);
    const scalar angularSteps =
        mag(theta)*180/(constant::mathematical::pi*maxAngle_);

    label nSteps = max(initialSteps_, label(ceil(angularSteps - 1e-12)));
    tmp<pointField> tTrial(new pointField(points0().size()));
    pointField& trial = tTrial.ref();

    for (label cut = 0; cut <= options_.maxCuts; ++cut)
    {
        Info<< "VEM attempt=" << cut + 1 << " substeps=" << nSteps << endl;

        if (tryMotion(target, theta, nSteps, trial))
        {
            pointDisplacement_.primitiveFieldRef() = trial - points0();
            Info<< "VEM accepted substeps=" << nSteps << endl;
            return tTrial;
        }

        nSteps *= 2;
    }

    pointDisplacement_.primitiveFieldRef() = poly().points() - points0();

    FatalErrorInFunction
        << "VEM rejected target after " << options_.maxCuts + 1
        << " attempts; previous mesh retained. See preceding diagnostics."
        << exit(FatalError);

    return tmp<pointField>(new pointField(poly().points()));
}


void Foam::pointMeshMovers::vemDisplacement::topoChange
(
    const polyTopoChangeMap&
)
{
    FatalErrorInFunction
        << typeName << " requires fixed mesh topology" << exit(FatalError);
}


void Foam::pointMeshMovers::vemDisplacement::distribute
(
    const polyDistributionMap&
)
{
    FatalErrorInFunction
        << typeName << " requires a fixed decomposition" << exit(FatalError);
}


// ************************************************************************* //
