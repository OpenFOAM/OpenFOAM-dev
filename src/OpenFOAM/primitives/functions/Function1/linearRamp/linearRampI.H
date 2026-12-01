/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2017-2026 OpenFOAM Foundation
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

#include "linearRamp.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

inline Foam::scalar Foam::Function1s::linearRamp::value
(
    const scalar t
) const
{
    return Ramp<linearRamp>::linearRamp(t);
}


inline Foam::scalar Foam::Function1s::linearRamp::derivative
(
    const scalar t
) const
{
    return pos(t - start_)*pos(end() - t)*dLinearRampDt();
}


inline Foam::scalar Foam::Function1s::linearRamp::integral
(
    const scalar t1,
    const scalar t2
) const
{
    const scalar l1 = Ramp<linearRamp>::linearRamp(t1);
    const scalar l2 = Ramp<linearRamp>::linearRamp(t2);

    return
        (sqr(l2) - sqr(l1))/2/dLinearRampDt()
      + (max(t2 - end(), 0) - max(t1 - end(), 0));
}


// ************************************************************************* //
