/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2026 OpenFOAM Foundation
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

#include "zonalExtrapolated_surfaceInterpolationScheme.H"
#include "UCompactListList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    enum class zonalExtrapolatedSide
    {
        behind,
        ahead
    };

    NamedEnum<zonalExtrapolatedSide, 2> zonalExtrapolatedSideNames
    {
        "behind",
        "ahead"
    };
}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

template<class Type>
Foam::List<Foam::Tuple2<Foam::label, bool>>
Foam::zonalExtrapolated<Type>::readZoneSides
(
    const fvMesh& mesh,
    Istream& schemeData
) const
{
    const dictionary zoneSidesDict(schemeData);

    DynamicList<Tuple2<label, bool>> dynResult(zoneSidesDict.size());

    forAllConstIter(dictionary, zoneSidesDict, iter)
    {
        const wordRe zoneName(iter().keyword());

        const bool side =
            zonalExtrapolatedSideNames.read(iter().stream())
         == zonalExtrapolatedSide::behind ? false : true;

        if (zoneName.isPattern())
        {
            bool found = false;

            forAll(mesh.faceZones(), zonei)
            {
                if (zoneName.match(mesh.faceZones()[zonei].name()))
                {
                    dynResult.append(Tuple2<label, bool>(zonei, side));

                    found = true;
                }
            }

            if (!found)
            {
                FatalIOErrorInFunction(schemeData)
                    << "Cannot find any " << faceZone::typeName
                    << "s named " << zoneName
                    << exit(FatalIOError);
            }
        }
        else
        {
            const label zonei = mesh.faceZones().findIndex(zoneName);

            if (zonei == -1)
            {
                FatalIOErrorInFunction(schemeData)
                    << "Cannot find " << faceZone::typeName
                    << " named " << zoneName
                    << exit(FatalIOError);
            }

            dynResult.append(Tuple2<label, bool>(zonei, side));
        }
    }

    List<Tuple2<label, bool>> result;
    result.transfer(dynResult);
    return result;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::zonalExtrapolated<Type>::zonalExtrapolated
(
    const fvMesh& mesh,
    const surfaceScalarField& faceFlux,
    Istream& schemeData
)
:
    surfaceInterpolationScheme<Type>(mesh),
    tScheme_
    (
        surfaceInterpolationScheme<Type>::New
        (
            mesh,
            faceFlux,
            schemeData
        )
    ),
    zoneSides_(readZoneSides(mesh, schemeData))
{}


template<class Type>
Foam::zonalExtrapolated<Type>::zonalExtrapolated
(
    const fvMesh& mesh,
    Istream& schemeData
)
:
    surfaceInterpolationScheme<Type>(mesh),
    tScheme_
    (
        surfaceInterpolationScheme<Type>::New
        (
            mesh,
            schemeData
        )
    ),
    zoneSides_(readZoneSides(mesh, schemeData))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::surfaceScalarField>
Foam::zonalExtrapolated<Type>::weights(const VolField<Type>& vf) const
{
    tmp<surfaceScalarField> tw(tScheme_().weights(vf).ptr());
    surfaceScalarField& w = tw.ref();

    const fvMesh& mesh = this->mesh();
    const faceZoneList& faceZones = mesh.faceZones();

    forAll(zoneSides_, i)
    {
        const faceZone& faces = faceZones[zoneSides_[i].first()];
        const bool flip = zoneSides_[i].second();
        const boolList& flips = faces.flipMap();

        forAll(faces, i)
        {
            const label facei = faces[i];

            if (mesh.isInternalFace(facei))
            {
                w[facei] = flips[i] == flip ? 1 : 0;
            }
            else
            {
                const label bFacei = facei - mesh.nInternalFaces();
                const labelUList patches = mesh.polyBFacePatches()[bFacei];
                const labelUList patchFaces =
                    mesh.polyBFacePatchFaces()[bFacei];
                forAll(patches, j)
                {
                    w.boundaryFieldRef()[patches[j]][patchFaces[j]] =
                        flips[i] == flip ? 1 : 0;
                }
            }
        }
    }

    return tw;
}


template<class Type>
bool Foam::zonalExtrapolated<Type>::corrected() const
{
    return tScheme_().corrected();
}


template<class Type>
Foam::tmp<Foam::SurfaceField<Type>>
Foam::zonalExtrapolated<Type>::correction(const VolField<Type>& vf) const
{
    if (!corrected())
    {
        return tmp<SurfaceField<Type>>(nullptr);
    }

    tmp<SurfaceField<Type>> tcorr(tScheme_().correction(vf).ptr());
    SurfaceField<Type>& corr = tcorr.ref();

    const fvMesh& mesh = this->mesh();
    const faceZoneList& faceZones = mesh.faceZones();

    forAll(zoneSides_, i)
    {
        const faceZone& faces = faceZones[zoneSides_[i].first()];

        forAll(faces, i)
        {
            const label facei = faces[i];

            if (mesh.isInternalFace(facei))
            {
                corr[facei] = Zero;
            }
            else
            {
                const label bFacei = facei - mesh.nInternalFaces();
                const labelUList patches = mesh.polyBFacePatches()[bFacei];
                const labelUList patchFaces =
                    mesh.polyBFacePatchFaces()[bFacei];
                forAll(patches, j)
                {
                    corr.boundaryFieldRef()[patches[j]][patchFaces[j]] = Zero;
                }
            }
        }
    }

    return tcorr;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makeSurfaceInterpolationScheme(zonalExtrapolated);
}

// ************************************************************************* //
