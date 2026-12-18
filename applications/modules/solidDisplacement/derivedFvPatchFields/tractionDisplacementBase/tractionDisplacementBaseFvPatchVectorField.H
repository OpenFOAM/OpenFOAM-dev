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
    Foam::tractionDisplacementBaseFvPatchVectorField

Description
    Fixed traction boundary condition base class
    for the standard linear elastic, fixed coefficient displacement equation.

SourceFiles
    tractionDisplacementBaseFvPatchVectorField.C

\*---------------------------------------------------------------------------*/

#ifndef tractionDisplacementBaseFvPatchVectorField_H
#define tractionDisplacementBaseFvPatchVectorField_H

#include "fixedGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Class tractionDisplacementFvPatch Declaration
\*---------------------------------------------------------------------------*/

class tractionDisplacementBaseFvPatchVectorField
:
    public fixedGradientFvPatchVectorField
{

protected:

        //- Update the coefficients associated with the patch field
        //  for the given pressure
        template<class Ptype, class Ttype>
        void updateCoeffs(const Ptype& pressure, const Ttype& traction);


public:

    // Constructors

        //- Construct from patch and internal field
        tractionDisplacementBaseFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, fvMesh>&
        );

        //- Construct by mapping given
        //  tractionDisplacementBaseFvPatchVectorField onto a new patch
        tractionDisplacementBaseFvPatchVectorField
        (
            const tractionDisplacementBaseFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, fvMesh>&,
            const fieldMapper&
        );

        //- Disallow copy without setting internal field reference
        tractionDisplacementBaseFvPatchVectorField
        (
            const tractionDisplacementBaseFvPatchVectorField&
        ) = delete;

        //- Copy constructor setting internal field reference
        tractionDisplacementBaseFvPatchVectorField
        (
            const tractionDisplacementBaseFvPatchVectorField&,
            const DimensionedField<vector, fvMesh>&
        );


    // Member Functions

        using fixedGradientFvPatchVectorField::updateCoeffs;


    // Member Operators

        //- Inherit assignment
        using fixedGradientFvPatchVectorField::operator=;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "tractionDisplacementBaseFvPatchVectorFieldTemplates.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
