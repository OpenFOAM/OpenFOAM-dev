/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2026 OpenFOAM Foundation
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

#include "NutWallFunctionFvPatchScalarField.H"
#include "momentumTransportModel.H"
#include "fieldMapper.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class WallFunction>
Foam::NutWallFunctionFvPatchScalarField<WallFunction>::
NutWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const dictionary& dict
)
:
    nutWallFunctionFvPatchScalarField(p, iF, dict),
    wallFunction_(p, iF, dict)
{}


template<class WallFunction>
Foam::NutWallFunctionFvPatchScalarField<WallFunction>::
NutWallFunctionFvPatchScalarField
(
    const NutWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    nutWallFunctionFvPatchScalarField(ptf, p, iF, mapper),
    wallFunction_(ptf.wallFunction_, p, iF, mapper)
{}


template<class WallFunction>
Foam::NutWallFunctionFvPatchScalarField<WallFunction>::
NutWallFunctionFvPatchScalarField
(
    const NutWallFunctionFvPatchScalarField& ptf,
    const DimensionedField<scalar, fvMesh>& iF
)
:
    nutWallFunctionFvPatchScalarField(ptf, iF),
    wallFunction_(ptf.wallFunction_, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class WallFunction>
Foam::tmp<Foam::scalarField>
Foam::NutWallFunctionFvPatchScalarField<WallFunction>::uPlus
(
    const scalarField& yPlus
) const
{
    const label patchi = patch().index();

    const momentumTransportModel& turbModel =
        db().template lookupType<momentumTransportModel>
        (
            internalField().group()
        );

    const scalarField& y = turbModel.yb()[patchi];

    tmp<scalarField> tuPlus(new scalarField(patch().size(), 0.0));
    scalarField& uPlus = tuPlus.ref();

    forAll(yPlus, facei)
    {
        const scalar ry0 = yPlus[facei]/y[facei];
        const scalar E = wallFunction_.E(ry0, facei);
        uPlus[facei] = wallFunction_.uPlus(yPlus[facei], E);
    }

    return tuPlus;
}


template<class WallFunction>
void Foam::NutWallFunctionFvPatchScalarField<WallFunction>::map
(
    const fvPatchScalarField& ptf,
    const fieldMapper& mapper
)
{
    nutWallFunctionFvPatchScalarField::map(ptf, mapper);

    const NutWallFunctionFvPatchScalarField<WallFunction>& nrwfpsf =
        refCast<const NutWallFunctionFvPatchScalarField<WallFunction>>(ptf);

    wallFunction_.map(nrwfpsf.wallFunction_, mapper);
}


template<class WallFunction>
void Foam::NutWallFunctionFvPatchScalarField<WallFunction>::reset
(
    const fvPatchScalarField& ptf
)
{
    nutWallFunctionFvPatchScalarField::reset(ptf);

    const NutWallFunctionFvPatchScalarField<WallFunction>& nrwfpsf =
        refCast<const NutWallFunctionFvPatchScalarField<WallFunction>>(ptf);

    wallFunction_.reset(nrwfpsf.wallFunction_);
}


template<class WallFunction>
void Foam::NutWallFunctionFvPatchScalarField<WallFunction>::write
(
    Ostream& os
) const
{
    fvPatchField<scalar>::write(os);
    writeLocalEntries(os);
    wallFunction_.write(os);
    writeEntry(os, "value", *this);
}


// ************************************************************************* //
