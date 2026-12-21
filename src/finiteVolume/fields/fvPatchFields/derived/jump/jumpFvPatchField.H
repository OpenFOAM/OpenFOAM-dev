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
    Foam::jumpFvPatchField

Description
    This boundary condition provides a jump condition, using the \c cyclic
    condition as a base. The jump is specified as the difference between the
    neighbour patch and the owner patch value (i.e., neighbour minus owner).
    The jump DimensionedFieldFunction can vary in space across the patch and/or
    time.

Usage
    \table
        Property     | Description             | Required    | Default value
        patchType    | underlying patch type (should be \c cyclic) | yes |
        jump         | jump DimensionedFieldFunction | yes         |
    \endtable

    Example of the boundary condition specification with a
    constant uniform jump:
    \verbatim
    <patchName>
    {
        type            jump;
        patchType       cyclic;
        jump            uniform 10;
    }
    \endverbatim

    Example of the boundary condition specification with a
    time-varying uniform jump:
    \verbatim
    <patchName>
    {
        type            jump;
        patchType       cyclic;
        jump
        {
            type            timeFunction;

            function
            {
                type            table;
                values
                (
                    (0 0)
                    (0.1 10)
                    (0.9 10)
                    (1 0)
                );
            }
        }
    }
    \endverbatim

See also
    Foam::fixedJumpFvPatchField

SourceFiles
    jumpFvPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef jumpFvPatchField_H
#define jumpFvPatchField_H

#include "fixedJumpFvPatchField.H"
#include "UFunctionalDimensionedField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class jumpFvPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class jumpFvPatchField
:
    public fixedJumpFvPatchField<Type>
{
    // Private data

        //- The jump function
        autoPtr<UFunctionalDimensionedField<Type, fvPatch>> jump_;


public:

    //- Runtime type information
    TypeName("jump");


    // Constructors

        //- Construct from patch, internal field and dictionary
        jumpFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, fvMesh>&,
            const dictionary&
        );

        //- Construct by mapping given jumpFvPatchField onto a
        //  new patch
        jumpFvPatchField
        (
            const jumpFvPatchField<Type>&,
            const fvPatch&,
            const DimensionedField<Type, fvMesh>&,
            const fieldMapper&
        );

        //- Disallow copy without setting internal field reference
        jumpFvPatchField(const jumpFvPatchField<Type>&) = delete;

        //- Copy constructor setting internal field reference
        jumpFvPatchField
        (
            const jumpFvPatchField<Type>&,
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
                new jumpFvPatchField<Type>(*this, iF)
            );
        }


    // Member Functions

        using fvPatchField<Type>::time;
        using fvPatchField<Type>::internalField;


        //- Update the coefficients
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;


    // Member Operators

        //- Inherit assignment
        using fixedJumpFvPatchField<Type>::operator=;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "jumpFvPatchField.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
