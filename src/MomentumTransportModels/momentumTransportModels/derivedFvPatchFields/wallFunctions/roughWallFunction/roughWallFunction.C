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
#include "fieldMapper.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::roughWallFunction::roughWallFunction
(
    const dictionary& dict,
    const label size
)
:
    smoothWallFunction(dict, size),
    r_("r", dimensions::length, dict, size),
    R_(dict.lookupOrDefault<scalar>("R", dimless, 0)),
    r0Plus_(exp(kappa_*(C_ - B_)))
{}


Foam::roughWallFunction::roughWallFunction
(
    const roughWallFunction& rwf,
    const fieldMapper& mapper
)
:
    smoothWallFunction(rwf),
    r_(mapper(rwf.r_)),
    R_(rwf.R_),
    r0Plus_(rwf.r0Plus_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::roughWallFunction::map
(
    const roughWallFunction& rwf,
    const fieldMapper& mapper
)
{
    mapper(r_, rwf.r_);
}


void Foam::roughWallFunction::reset(const roughWallFunction& rwf)
{
    r_.reset(rwf.r_);
}


void Foam::roughWallFunction::write(Ostream& os) const
{
    smoothWallFunction::write(os);
    writeEntry(os, "R", R_);
    writeEntry(os, "r", r_);
}


// ************************************************************************* //
