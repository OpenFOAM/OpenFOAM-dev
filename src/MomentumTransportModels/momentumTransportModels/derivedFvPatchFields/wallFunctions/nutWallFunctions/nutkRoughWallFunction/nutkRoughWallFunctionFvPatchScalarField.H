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

Class
    Foam::nutkRoughWallFunctionFvPatchScalarField

Description
    Turbulent viscosity rough wall-function boundary condition
    for high Reynolds number flows based on near-wall turbulence kinetic energy.

    Reference:
    \verbatim
        Greenshields, C. J., & Weller, H. G. (2026).
        Notes on Computational Fluid Dynamics: General Principles.
        Second Edition.
        CFD Direct Ltd.: Reading, UK.
    \endverbatim

Usage
    \table
        Property     | Description             | Required    | Default value
        r            | Roughness height [m]    | yes         |
        R            | Roughness regularity coefficient | no | 0
    \endtable

    Parameter ranges
    - Roughness height r = 0 for smooth walls
    - Roughness regularity coefficient R = 0 - ~120
      - Fully irregular: 0
      - Regular sand roughness: 120

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            nutkRoughWallFunction;
        r               uniform 1e-5;
        value           uniform 0;
    }
    \endverbatim

See also
    Foam::nutWallFunctionFvPatchScalarField

SourceFiles
    nutkRoughWallFunctionFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef nutkRoughWallFunctionFvPatchScalarField_H
#define nutkRoughWallFunctionFvPatchScalarField_H

#include "NutkWallFunctionFvPatchScalarField.H"
#include "roughWallFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    typedef NutkWallFunctionFvPatchScalarField<roughWallFunction>
        nutkRoughWallFunctionFvPatchScalarField;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
