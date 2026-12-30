/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2013-2026 OpenFOAM Foundation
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
    Foam::functionalFixedGradientFvPatchField

Description
    Gradient boundary condition with the gradient specified as a
    UFunctionalDimensionedField to support time and/or spacial variation.

Usage
    \table
        Property     | Description             | Required    | Default value
        gradient     | Gradient function       | yes         |
    \endtable

    Example of the boundary condition specification:
    \verbatim
    <patchName>
    {
        type            fixedGradient;
        gradient        constant 0.2;
    }
    \endverbatim

    Note:
        The gradient entry is a Function1 type, able to describe time
        varying functions.  The example above gives the usage for supplying a
        constant value.

See also
    Foam::Function1s
    Foam::fixedGradientFvPatchField

SourceFiles
    functionalFixedGradientFvPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef functionalFixedGradientFvPatchField_H
#define functionalFixedGradientFvPatchField_H

#include "fixedGradientFvPatchFields.H"
#include "UFunctionalDimensionedField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
              Class functionalFixedGradientFvPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class functionalFixedGradientFvPatchField
:
    public fixedGradientFvPatchField<Type>
{
    // Private Data

        //- Gradient
        UFunctionalDimensionedField<Type, fvPatch> gradient_;


public:

    //- Runtime type information
    TypeName("fixedGradient");


    // Constructors

        //- Construct from patch, internal field and dictionary
        functionalFixedGradientFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, fvMesh>&,
            const dictionary&
        );

        //- Construct by mapping given functionalFixedGradientFvPatchField
        //  onto a new patch
        functionalFixedGradientFvPatchField
        (
            const functionalFixedGradientFvPatchField<Type>&,
            const fvPatch&,
            const DimensionedField<Type, fvMesh>&,
            const fieldMapper&
        );

        //- Disallow copy without setting internal field reference
        functionalFixedGradientFvPatchField
        (
            const functionalFixedGradientFvPatchField<Type>&
        ) = delete;

        //- Copy constructor setting internal field reference
        functionalFixedGradientFvPatchField
        (
            const functionalFixedGradientFvPatchField<Type>&,
            const DimensionedField<Type, fvMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchField<Type>> clone
        (
            const DimensionedField<Type, fvMesh>& iF
        ) const
        {
            return tmp<fvPatchField<Type>>
            (
                new functionalFixedGradientFvPatchField<Type>(*this, iF)
            );
        }


    // Member Functions

        using fvPatchField<Type>::time;
        using fvPatchField<Type>::patch;
        using fvPatchField<Type>::internalField;


        // Mapping functions

            //- Map the given fvPatchField onto this fvPatchField
            virtual void map(const fvPatchField<Type>&, const fieldMapper&);


        // Evaluation functions

            //- Update the coefficients associated with the patch field
            virtual void updateCoeffs();


        //- Write
        virtual void write(Ostream&) const;


    // Member Operators

        //- Inherit assignment
        using fixedGradientFvPatchField<Type>::operator=;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "functionalFixedGradientFvPatchField.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
