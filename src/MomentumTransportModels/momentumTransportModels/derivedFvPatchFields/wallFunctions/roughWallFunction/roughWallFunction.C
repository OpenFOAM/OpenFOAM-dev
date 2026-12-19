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

#include "roughWallFunction.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::roughWallFunction::roughWallFunction
(
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const dictionary& dict
)
:
    smoothWallFunction(p, iF, dict),
    r_(iF.name(), "r", p, dimensions::length, dict),
    R_(dict.lookupOrDefault<scalar>("R", dimless, 0)),
    r0Plus_(exp(kappa_*(C_ - B_)))
{}


Foam::roughWallFunction::roughWallFunction
(
    const roughWallFunction& rwf,
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    smoothWallFunction(rwf, p, iF, mapper),
    r_(rwf.r_, p, mapper),
    R_(rwf.R_),
    r0Plus_(rwf.r0Plus_)
{}


Foam::roughWallFunction::roughWallFunction
(
    const roughWallFunction& rwf,
    const DimensionedField<scalar, fvMesh>& iF
)
:
    smoothWallFunction(rwf, iF),
    r_(rwf.r_),
    R_(rwf.R_),
    r0Plus_(rwf.r0Plus_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::roughWallFunction::update() const
{
    r_.update();
}


void Foam::roughWallFunction::map
(
    const roughWallFunction& rwf,
    const fieldMapper& mapper
)
{
    r_.map(rwf.r_, mapper);
}


void Foam::roughWallFunction::reset(const roughWallFunction& rwf)
{
    r_.reset();
}


void Foam::roughWallFunction::write(Ostream& os) const
{
    smoothWallFunction::write(os);
    writeEntry(os, "R", R_);
    writeEntry(os, r_);
}


// ************************************************************************* //
