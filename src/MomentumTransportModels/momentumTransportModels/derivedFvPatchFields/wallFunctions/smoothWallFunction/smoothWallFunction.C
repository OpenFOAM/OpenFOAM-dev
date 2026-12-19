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

#include "smoothWallFunction.H"

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::smoothWallFunction::calcyPlusLam
(
    const scalar kappa,
    const scalar E
)
{
    const scalar ypl0 = 12;

    int iter = 0;
    scalar ypl = ypl0;
    scalar yplLast = ypl;

    do
    {
        yplLast = ypl;
        ypl -= (ypl - log(E*ypl)/kappa)/(1 - 1/(kappa*ypl));
    } while(mag(ypl - yplLast) > 1e-4 && ++iter < 10);

    return ypl;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::smoothWallFunction::smoothWallFunction
(
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const dictionary& dict
)
:
    kappa_(dict.lookupOrDefault<scalar>("kappa", dimless, 0.41)),
    B_(dict.lookupOrDefault<scalar>("B", dimless, 5.63)),
    E_(dict.lookupOrDefault<scalar>("E", dimless, exp(kappa_*B_))),
    yPlusLam_(calcyPlusLam(kappa_, E_))
{}


Foam::smoothWallFunction::smoothWallFunction
(
    const smoothWallFunction& swf,
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    kappa_(swf.kappa_),
    B_(swf.B_),
    E_(swf.E_),
    yPlusLam_(swf.yPlusLam_)
{}


Foam::smoothWallFunction::smoothWallFunction
(
    const smoothWallFunction& swf,
    const DimensionedField<scalar, fvMesh>& iF
)
:
    kappa_(swf.kappa_),
    B_(swf.B_),
    E_(swf.E_),
    yPlusLam_(swf.yPlusLam_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::smoothWallFunction::map
(
    const smoothWallFunction& swf,
    const fieldMapper& mapper
)
{}


void Foam::smoothWallFunction::reset(const smoothWallFunction& swf)
{}


void Foam::smoothWallFunction::write(Ostream& os) const
{
    // kappa is written by nutWallFunctionFvPatchScalarField
    // writeEntry(os, "kappa", kappa_);
    writeEntry(os, "B", B_);
}


// ************************************************************************* //
