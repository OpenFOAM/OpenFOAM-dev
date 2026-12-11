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
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

inline Foam::scalar Foam::roughWallFunction::E() const
{
    NotImplemented;
    return 0;
}


inline Foam::scalar Foam::roughWallFunction::E
(
    const scalar ry0,
    const label i
) const
{
    const scalar rPlus = ry0*r_[i];

    if (R_ > 0)
    {
        return E_/(pow((1 + rPlus/r0Plus_), sqr(rPlus)/(sqr(rPlus) + R_)));
    }
    else
    {
        return E_/(1 + rPlus/r0Plus_);
    }
}


inline Foam::scalar Foam::roughWallFunction::yPlusLam() const
{
    NotImplemented;
    return 0;
}


inline Foam::scalar Foam::roughWallFunction::yPlusLam
(
    const scalar yPlus,
    const scalar E
) const
{
    scalar yPlusLam = smoothWallFunction::yPlusLam_;

    if (E > constant::mathematical::e)
    {
        if (yPlus < yPlusLam)
        {
            yPlusLam = calcyPlusLam(kappa_, E);
        }
    }
    else
    {
        yPlusLam = 0;
    }

    return yPlusLam;
}


inline Foam::scalar Foam::roughWallFunction::yPlusLam
(
    const scalar yPlus,
    const scalar ry0,
    const label facei
) const
{
    return yPlusLam(yPlus, E(ry0, facei));
}


inline Foam::scalar Foam::roughWallFunction::uPlus
(
    const scalar yPlus,
    const scalar E
) const
{
    return log(E*yPlus)/kappa_;
}


inline Foam::scalar Foam::roughWallFunction::yPlusUplusPrime
(
    const scalar yPlus,
    const scalar ry0,
    const label i
) const
{
    const scalar rPlus = ry0*r_[i];

    const scalar a = 1 + rPlus/r0Plus_;
    const scalar b = sqr(rPlus);
    const scalar c = b + R_;

    if (R_ > 0)
    {
        return
        (
            1
          - (
                (rPlus/(r0Plus_*a))*b
              + log(a)*2*b*R_/c
            )/c
        )/kappa_;
    }
    else
    {
        return (1 - (rPlus/(r0Plus_*a)))/kappa_;
    }
}


// ************************************************************************* //
