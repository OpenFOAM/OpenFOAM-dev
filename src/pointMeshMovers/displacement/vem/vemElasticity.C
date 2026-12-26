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

#include "vemElasticity.H"
#include "syncTools.H"
#include "PstreamReduceOps.H"
#include "DynamicList.H"
#include <cmath>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace pointMeshMovers
{
namespace vem
{

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

bool elasticity::geometry
(
    const pointField& points,
    cellGeometry& data
) const
{
    scalarField& volumes = data.volumes;
    vectorField& centres = data.centres;
    const faceList& faces = mesh_.faces();
    const labelList& owner = mesh_.faceOwner();
    vectorField areas(faces.size());
    pointField faceCentres(faces.size());

    forAll(faces, facei)
    {
        areas[facei] = faces[facei].area(points);
        faceCentres[facei] = faces[facei].centre(points);
    }

    forAll(cellPoints_, celli)
    {
        const cell& c = mesh_.cells()[celli];
        const labelList& ids = cellPoints_[celli];
        point x(Zero);
        point estimate(Zero);

        for (const label i : ids)
        {
            x += points[i];
        }
        x /= ids.size();

        for (const label facei : c)
        {
            estimate += faceCentres[facei];
        }
        estimate /= c.size();

        // The face fan defines both VEM volumes and mean gradients.
        // Also check the finite volume geometry for warped faces.
        scalar volume = 0;
        scalar threeVol = 0;
        vector moment(Zero);

        for (const label facei : c)
        {
            const face& f = faces[facei];
            const scalar sign = owner[facei] == celli ? 1 : -1;
            const vector offset = faceCentres[facei] - estimate;
            const scalar pyramid = sign*(areas[facei] & offset);

            threeVol += pyramid;
            moment += pyramid*offset;

            vector q(Zero);
            for (const label i : f)
            {
                q += points[i] - x;
            }
            q /= f.size();

            forAll(f, fp)
            {
                const vector a = points[f[fp]] - x;
                const vector b = points[f.nextLabel(fp)] - x;
                volume += sign*(q & (a ^ b))/6;
            }
        }

        if
        (
            !(volume > vSmall && threeVol > vSmall)
         || !std::isfinite(volume + threeVol)
        )
        {
            Pout<< "VEM invalid cell " << celli << " volumes "
                << volume << ' ' << threeVol/3 << endl;
            return false;
        }

        volumes[celli] = volume;
        centres[celli] = estimate + 0.75*moment/threeVol;

        for (const label facei : c)
        {
            const scalar sign = owner[facei] == celli ? 1 : -1;
            const vector d = faceCentres[facei] - centres[celli];
            const scalar pyramid = sign*(areas[facei] & d);

            if (!(pyramid > vSmall) || !std::isfinite(pyramid))
            {
                Pout<< "VEM invalid pyramid cell " << celli
                    << " face " << facei << endl;
                return false;
            }
        }
    }

    return true;
}


scalar elasticity::height
(
    const label facei,
    const pointField& points,
    const vectorField& centres
) const
{
    const face& wall = mesh_.faces()[facei];
    const label celli = mesh_.faceOwner()[facei];
    const cell& c = mesh_.cells()[celli];
    const vector n = normalised(wall.area(points));
    const point x = wall.centre(points);
    const scalar estimate = 2*(n & (x - centres[celli]));

    if (c.size() != wall.size() + 2)
    {
        return estimate;
    }

    label opposite = -1;
    for (const label otheri : c)
    {
        const face& other = mesh_.faces()[otheri];

        if (other.size() != wall.size())
        {
            continue;
        }

        bool shared = false;
        for (const label i : other)
        {
            if (findIndex(wall, i) >= 0)
            {
                shared = true;
                break;
            }
        }

        if (!shared)
        {
            if (opposite >= 0)
            {
                return estimate;
            }

            opposite = otheri;
        }
    }

    if (opposite < 0)
    {
        return estimate;
    }

    return n & (x - mesh_.faces()[opposite].centre(points));
}


scalarField elasticity::wallDistance
(
    const pointField& points,
    const vectorField& centres
) const
{
    scalarField distance(mesh_.nCells(), great);

    if (!hasWalls_)
    {
        return distance;
    }

    const labelList& owner = mesh_.faceOwner();
    const labelListList& neighbours = mesh_.cellCells();
    boolList queued(mesh_.nCells(), false);
    DynamicList<label> front;
    DynamicList<label> next;

    // Queue a cell only once per sweep, even at a patch corner.
    const auto relax = [&](const label celli, const scalar candidate)
    {
        if (candidate < distance[celli])
        {
            distance[celli] = candidate;

            if (!queued[celli])
            {
                queued[celli] = true;
                next.append(celli);
            }
        }
    };

    for (const label facei : controls_.wallFaces)
    {
        const label celli = owner[facei];
        const scalar d =
            controls_.wallRange > 0
          ? mag(centres[celli] - mesh_.faces()[facei].centre(points))
          : 0;

        relax(celli, d);
    }

    if (controls_.wallRange == 0)
    {
        return distance;
    }

    vectorField remoteCentres;
    scalarField remoteDistance;

    if (Pstream::parRun())
    {
        syncTools::swapBoundaryCellPositions(mesh_, centres, remoteCentres);
    }

    // Exhaust the local front before crossing processor boundaries.
    // A remote source can improve a local path more than once.
    do
    {
        while (next.size())
        {
            front.transfer(next);

            for (const label i : front)
            {
                queued[i] = false;

                for (const label j : neighbours[i])
                {
                    relax(j, distance[i] + mag(centres[j] - centres[i]));
                }
            }
        }

        if (!Pstream::parRun())
        {
            break;
        }

        syncTools::swapBoundaryCellList(mesh_, distance, remoteDistance);

        for (const polyPatch& patch : mesh_.boundary())
        {
            if (!patch.coupled())
            {
                continue;
            }

            forAll(patch, i)
            {
                const label facei = patch.start() + i;
                const label bFacei = facei - mesh_.nInternalFaces();
                const label celli = owner[facei];

                relax
                (
                    celli,
                    remoteDistance[bFacei]
                  + mag(remoteCentres[bFacei] - centres[celli])
                );
            }
        }
    } while (returnReduce(next.size() != 0, orOp()));

    return distance;
}


void elasticity::assemble
(
    const pointField& points,
    const scalarField& volumes,
    const vectorField& centres
)
{
    const scalarField distance(wallDistance(points, centres));
    const scalar meanVolume = returnReduce(sum(volumes), sumOp())/nCells_;
    labelList local(points.size(), -1);
    diagonal_ = Zero;

    forAll(cellPoints_, celli)
    {
        element& e = elements_[celli];
        const labelList& ids = cellPoints_[celli];
        const label n = ids.size();
        const scalar volume = volumes[celli];
        e.gradients.setSize(n);
        e.gradients = Zero;
        e.offsets.setSize(n);

        point x(Zero);
        forAll(ids, i)
        {
            local[ids[i]] = i;
            x += points[ids[i]];
        }
        x /= n;

        forAll(ids, i)
        {
            e.offsets[i] = points[ids[i]] - x;
        }

        // Integrate the vertex basis over each face fan. Distribute the
        // contribution at its centre equally among the face vertices.
        for (const label facei : mesh_.cells()[celli])
        {
            const face& f = mesh_.faces()[facei];
            const scalar sign = mesh_.faceOwner()[facei] == celli ? 1 : -1;
            point q(Zero);
            vector centreWeight(Zero);

            for (const label i : f)
            {
                q += points[i] - x;
            }
            q = x + q/f.size();

            forAll(f, fp)
            {
                const label i = f[fp];
                const label j = f.nextLabel(fp);
                const vector w =
                    (sign/(6*volume))*((points[i] - q) ^ (points[j] - q));

                e.gradients[local[i]] += w;
                e.gradients[local[j]] += w;
                centreWeight += w;
            }

            for (const label i : f)
            {
                e.gradients[local[i]] += centreWeight/f.size();
            }
        }

        const scalar proximity =
            controls_.wallRange > 0
          ? exp(-distance[celli]/controls_.wallRange)
          : scalar(distance[celli] == 0);

        const scalar stiffness = min
        (
            controls_.maxStiffness,
            pow(max(scalar(1), meanVolume/volume), controls_.sizePower/3)
           *(1 + controls_.wallBoost*proximity)
        );

        e.muV = volume*stiffness/(2*(1 + controls_.nu));
        e.lambdaV = 2*controls_.nu*e.muV/(1 - 2*controls_.nu);

        // Scale the stabilisation by the mean consistency diagonal.
        const scalar factor = (4*e.muV + e.lambdaV)/3;
        e.alpha = controls_.stabilization*factor*sum(magSqr(e.gradients))/n;

        forAll(ids, i)
        {
            diagonal_[ids[i]] += factor*magSqr(e.gradients[i]) + e.alpha;
        }
    }

    if (Pstream::parRun())
    {
        syncTools::syncPointList(mesh_, diagonal_, addEqOp(), scalar(0));
    }
}


void elasticity::apply(const vectorField& u, vectorField& y) const
{
    y = Zero;

    forAll(cellPoints_, celli)
    {
        const element& e = elements_[celli];
        const labelList& ids = cellPoints_[celli];
        tensor grad(Zero);
        tensor moment(Zero);
        vector mean(Zero);

        forAll(ids, i)
        {
            const vector& ui = u[ids[i]];
            grad += ui*e.gradients[i];
            mean += ui;
            moment += ui*e.offsets[i];
        }
        mean /= ids.size();

        const tensor stress =
            e.muV*(grad + grad.T()) + e.lambdaV*tr(grad)*tensor::I;

        // Apply (I - P)^T (I - P) without forming the dense projector.
        forAll(ids, i)
        {
            moment -= (grad & e.offsets[i])*e.offsets[i];
        }

        forAll(ids, i)
        {
            const vector residual = u[ids[i]] - mean - (grad & e.offsets[i]);

            y[ids[i]] +=
                (stress & e.gradients[i])
              + e.alpha*(residual - (moment & e.gradients[i]));
        }
    }

    if (Pstream::parRun())
    {
        syncTools::syncPointList(mesh_, y, addEqOp(), vector(Zero));
    }
}


vector2D elasticity::precondition(const vectorField& r, vectorField& z) const
{
    vector2D products(Zero);

    forAll(r, i)
    {
        z[i] = r[i]/diagonal_[i];

        if (master_[i])
        {
            products.x() += magSqr(r[i]);
            products.y() += r[i] & z[i];
        }
    }

    reduce(products, sumOp());

    return products;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

controls::controls(const polyMesh& mesh, const dictionary& dict)
:
    nu(dict.lookupOrDefault<scalar>("poisson", 0.3)),
    stabilization(dict.lookupOrDefault<scalar>("stabilization", 1)),
    sizePower(dict.lookupOrDefault<scalar>("sizePower", 1)),
    wallBoost(dict.lookupOrDefault<scalar>("wallBoost", 10)),
    wallRange(dict.lookupOrDefault<scalar>("wallRange", 0)),
    maxStiffness(dict.lookupOrDefault<scalar>("maxStiffness", 1000)),
    tolerance(dict.lookupOrDefault<scalar>("tolerance", 1e-9)),
    minVolumeRatio(dict.lookupOrDefault<scalar>("minVolumeRatio", 1e-6)),
    thicknessTolerance(dict.lookupOrDefault<scalar>("thicknessTolerance", 0.1)),
    maxIter(dict.lookupOrDefault<label>("maxIter", 1000)),
    maxCuts(dict.lookupOrDefault<label>("maxCuts", 6)),
    reject(false)
{
    const word action(dict.lookupOrDefault<word>("thicknessAction", "warn"));
    reject = action == "reject";

    if
    (
        !(nu > -1 && nu < 0.5)
     || !(stabilization > 0 && sizePower >= 0)
     || !(wallBoost >= 0 && wallRange >= 0 && maxStiffness >= 1)
     || !(tolerance > 0 && tolerance < 1)
     || !(minVolumeRatio > 0 && minVolumeRatio <= 1)
     || !(thicknessTolerance >= 0 && maxIter > 0)
     || maxCuts < 0 || maxCuts > 16
     || (!reject && action != "warn")
    )
    {
        FatalIOErrorInFunction(dict)
            << "Invalid VEM coefficients" << exit(FatalIOError);
    }

    const wordList names
    (
        dict.lookupOrDefault<wordList>("protectedPatches", wordList())
    );
    DynamicList<label> selected;

    for (const word& name : names)
    {
        const label patchi = mesh.boundary().findIndex(name);

        if (patchi < 0 || mesh.boundary()[patchi].coupled())
        {
            FatalIOErrorInFunction(dict)
                << "Expected a physical patch, found " << name
                << exit(FatalIOError);
        }

        const polyPatch& patch = mesh.boundary()[patchi];

        forAll(patch, i)
        {
            selected.append(patch.start() + i);
        }
    }

    wallFaces.transfer(selected);
}


elasticity::elasticity
(
    const polyMesh& mesh,
    const controls& options,
    const pointField& ref
)
:
    mesh_(mesh),
    controls_(options),
    cellPoints_(mesh.cellPoints()),
    master_(syncTools::getMasterPoints(mesh)),
    nCells_(returnReduce(mesh.nCells(), sumOp())),
    hasWalls_(returnReduce(options.wallFaces.size() != 0, orOp())),
    elements_(mesh.nCells()),
    diagonal_(mesh.nPoints()),
    reference_(mesh.nCells()),
    initialHeights_(options.wallFaces.size())
{
    if (!returnReduce(geometry(ref, reference_), andOp()))
    {
        FatalErrorInFunction
            << "Invalid VEM reference mesh" << exit(FatalError);
    }

    forAll(options.wallFaces, i)
    {
        initialHeights_[i] =
            height(options.wallFaces[i], ref, reference_.centres);

        if (!(initialHeights_[i] > vSmall))
        {
            FatalErrorInFunction
                << "Invalid reference layer at face " << options.wallFaces[i]
                << exit(FatalError);
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool elasticity::valid
(
    const pointField& points,
    cellGeometry& data,
    const bool report
) const
{
    if (!returnReduce(geometry(points, data), andOp()))
    {
        return false;
    }

    scalar ratio = great;
    scalar change = 0;
    label worst = -1;
    bool ok = true;

    forAll(data.volumes, celli)
    {
        const scalar relative = data.volumes[celli]/reference_.volumes[celli];

        if (!(relative >= controls_.minVolumeRatio))
        {
            Pout<< "VEM volume ratio " << relative << " at cell " << celli
                << endl;
            ok = false;
            break;
        }

        ratio = min(ratio, relative);
    }

    forAll(controls_.wallFaces, i)
    {
        const label facei = controls_.wallFaces[i];
        const scalar h = height(facei, points, data.centres);

        if (!(h > 0) || !std::isfinite(h))
        {
            Pout<< "VEM invalid layer height on face " << facei << endl;
            ok = false;
            break;
        }

        const scalar error = mag(h/initialHeights_[i] - 1);

        if (error > change)
        {
            change = error;
            worst = facei;
        }
    }

    // No processor may leave a trial before all have decided its outcome.
    if (!returnReduce(ok, andOp()))
    {
        return false;
    }

    if (!report && !controls_.reject)
    {
        return true;
    }

    const scalar worstChange = returnReduce(change, maxOp());

    if (report)
    {
        reduce(ratio, minOp());
        Info<< "VEM minV/V0=" << ratio
            << " maxLayerChange=" << worstChange << nl;
    }

    if (worstChange > controls_.thicknessTolerance)
    {
        if (change == worstChange)
        {
            Pout<< "VEM layer tolerance exceeded at local face " << worst
                << " relative change " << change
                << (controls_.reject ? " reject" : " warn") << endl;
        }

        return !controls_.reject;
    }

    return true;
}


bool elasticity::solve
(
    const pointField& points,
    const cellGeometry& data,
    const boolList& fixed,
    vectorField& u
)
{
    assemble(points, data.volumes, data.centres);

    vectorField r(u.size());
    vectorField z(u.size());
    vectorField q(u.size());

    apply(u, r);

    forAll(r, i)
    {
        if (!(diagonal_[i] > 0) || !std::isfinite(diagonal_[i]))
        {
            FatalErrorInFunction
                << "Invalid VEM diagonal at point " << i << exit(FatalError);
        }

        r[i] = fixed[i] ? vector(Zero) : -r[i];
    }

    vector2D products = precondition(r, z);
    const scalar initial = products.x();

    if (initial == 0)
    {
        return true;
    }

    vectorField d(z);

    for (label iter = 0; iter < controls_.maxIter; ++iter)
    {
        apply(d, q);

        scalar dq = 0;
        forAll(d, i)
        {
            if (master_[i])
            {
                dq += d[i] & q[i];
            }
        }
        reduce(dq, sumOp());

        if (!(dq > 0) || !std::isfinite(dq))
        {
            break;
        }

        const scalar rz = products.y();
        const scalar step = rz/dq;

        forAll(u, i)
        {
            if (!fixed[i])
            {
                u[i] += step*d[i];
                r[i] -= step*q[i];
            }
        }

        products = precondition(r, z);

        if (products.x() <= initial*sqr(controls_.tolerance))
        {
            Info<< "VEM PCG iterations=" << iter + 1 << " relResidual="
                << sqrt(products.x()/initial) << nl;
            return true;
        }

        const scalar beta = products.y()/rz;

        forAll(d, i)
        {
            d[i] = z[i] + beta*d[i];
        }
    }

    Info<< "VEM PCG did not converge" << nl;
    return false;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace vem
} // End namespace pointMeshMovers
} // End namespace Foam

// ************************************************************************* //
