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
    Foam::calculatedFixedValueFvPatchField

Description
    Fixed value boundary condition constructed explicitly with the values are
    set by the calling code.

    Should not be selected directly by the user.

See also
    Foam::fixedValueFvPatchField

SourceFiles
    calculatedFixedValueFvPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef calculatedFixedValueFvPatchField_H
#define calculatedFixedValueFvPatchField_H

#include "fixedValueFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class calculatedFixedValueFvPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class calculatedFixedValueFvPatchField
:
    public fixedValueFvPatchField<Type>
{
public:

    //- Runtime type information
    TypeName("calculatedFixedValue");


    // Constructors

        //- Construct from patch and internal field
        calculatedFixedValueFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, fvMesh>&
        );

        //- Construct from patch, internal field and dictionary
        calculatedFixedValueFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, fvMesh>&,
            const dictionary&,
            const bool valueRequired=true
        );

        //- Construct by mapping given calculatedFixedValueFvPatchField
        //  onto a new patch
        calculatedFixedValueFvPatchField
        (
            const calculatedFixedValueFvPatchField<Type>&,
            const fvPatch&,
            const DimensionedField<Type, fvMesh>&,
            const fieldMapper&,
            const bool mappingRequired=true
        );

        //- Disallow copy without setting internal field reference
        calculatedFixedValueFvPatchField
        (
            const calculatedFixedValueFvPatchField<Type>&
        ) = delete;

        //- Copy constructor setting internal field reference
        calculatedFixedValueFvPatchField
        (
            const calculatedFixedValueFvPatchField<Type>&,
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
                new calculatedFixedValueFvPatchField<Type>(*this, iF)
            );
        }


    // Member Operators

        //- Inherit assignment
        using fixedValueFvPatchField<Type>::operator=;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "calculatedFixedValueFvPatchField.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
