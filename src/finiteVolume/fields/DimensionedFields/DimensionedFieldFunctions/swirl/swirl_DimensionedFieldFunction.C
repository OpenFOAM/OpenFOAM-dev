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

#include "swirl_DimensionedFieldFunction.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace DimensionedFieldFunctions
{
    defineTypeNameAndDebug(swirl, 0);

    typedef DimensionedFieldFunction<DimensionedField<vector, fvMesh>>
        vectorFvMeshDimensionedFieldFunction;
    addToRunTimeSelectionTable
    (
        vectorFvMeshDimensionedFieldFunction,
        swirl,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::DimensionedFieldFunctions::swirl::swirl
(
    const dictionary& dict,
    DimensionedField<vector, fvMesh>& field
)
:
    DimensionedFieldFunction<DimensionedField<vector, fvMesh>>(dict, field),
    origin_(dict.lookup<vector>( "origin", dimensions::length)),
    axis_(dict.lookup<vector>("axis", dimless)),
    axialVelocity_
    (
        dict.found("axialVelocity")
      ? Function1<scalar>::New
        (
            "axialVelocity",
            dimensions::length,
            dimensions::velocity,
            dict
        )
      : autoPtr<Function1<scalar>>(nullptr)
    ),
    tangentialVelocity_
    (
        dict.found("tangentialVelocity")
      ? Function1<scalar>::New
        (
            "tangentialVelocity",
            dimensions::length,
            dimensions::velocity,
            dict
        )
      : autoPtr<Function1<scalar>>(nullptr)
    ),
    omega_
    (
        dict.lookupOrDefault<scalar>
        (
            "omega",
            units::radians/dimensions::time,
            0
        )
    )
{}


Foam::DimensionedFieldFunctions::swirl::swirl
(
    const swirl& dff,
    DimensionedField<vector, fvMesh>& field
)
:
    DimensionedFieldFunction<DimensionedField<vector, fvMesh>>(dff, field),
    origin_(dff.origin_),
    axis_(dff.axis_),
    axialVelocity_(dff.axialVelocity_, false),
    tangentialVelocity_(dff.tangentialVelocity_, false),
    omega_(dff.omega_)
{}


Foam::autoPtr
<
    Foam::DimensionedFieldFunction
    <
        Foam::DimensionedField<Foam::vector, Foam::fvMesh>
    >
>
Foam::DimensionedFieldFunctions::swirl::clone
(
    DimensionedField<vector, fvMesh>& field
) const
{
    return autoPtr<DimensionedFieldFunction<DimensionedField<vector, fvMesh>>>
    (
        new swirl(*this, field)
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::DimensionedFieldFunctions::swirl::evaluate()
{
    vectorField& field = this->field_;

    const vectorField& C = this->field_.mesh().C();

    const vector axisHat = normalised(axis_);
    const vectorField d(C - origin_);
    const vectorField r(d - (axisHat & d)*axisHat);
    const scalarField magR(mag(r));
    const vectorField rHat(normalised(r));

    // Evaluate individual velocity components
    const scalarField tangentialVelocity
    (
        tangentialVelocity_.valid()
      ? tangentialVelocity_->value(magR)
      : omega_*magR
    );

    // Combine components the complete vector velocity
    if (axialVelocity_.valid())
    {
        field =
            axialVelocity_->value(magR)*axisHat
          + tangentialVelocity*(axisHat ^ rHat);
    }
    else
    {
        field = tangentialVelocity*(axisHat ^ rHat);
    }
}


void Foam::DimensionedFieldFunctions::swirl::write
(
    Ostream& os
) const
{
    writeEntry(os, "origin", origin_);
    writeEntry(os, "axis", axis_);

    if (axialVelocity_.valid())
    {
        writeEntry
        (
            os,
            dimensions::length,
            dimensions::velocity,
            axialVelocity_()
        );
    }

    if (tangentialVelocity_.valid())
    {
        writeEntry
        (
            os,
            dimensions::length,
            dimensions::velocity,
            tangentialVelocity_()
        );
    }

    if (omega_ != 0)
    {
        writeEntry(os, "omega", omega_);
    }
}


// ************************************************************************* //
