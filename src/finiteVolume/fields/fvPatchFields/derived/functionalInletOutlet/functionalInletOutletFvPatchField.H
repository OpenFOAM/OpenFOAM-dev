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
    Foam::functionalInletOutletFvPatchField

Description
    Variant of inletOutlet boundary condition with inletValue specified as a
    UFunctionalDimensionedField to support time and/or spacial variation.

Usage
    \table
        Property     | Description             | Required    | Default value
        phi          | flux field name         | no          | phi
        inletValue   | inlet value function for reverse flow | yes    |
    \endtable

    Example of the boundary condition specification with a constant uniform
    inlet value of 0:
    \verbatim
    <patchName>
    {
        type                inletOutlet;
        inletValue          uniform 0;
        value               uniform 0;
    }
    \endverbatim

    The mode of operation is determined by the sign of the flux across the
    patch faces.

    Note:
        Sign conventions:
      - positive flux (out of domain): apply zero-gradient condition
      - negative flux (into of domain): apply the user-specified fixed value

See also
    Foam::inletOutletFvPatchField
    Foam::Function1s

SourceFiles
    functionalInletOutletFvPatchField.C

\*---------------------------------------------------------------------------*/

#ifndef functionalInletOutletFvPatchField_H
#define functionalInletOutletFvPatchField_H

#include "inletOutletFvPatchField.H"
#include "UFunctionalDimensionedField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class functionalInletOutletFvPatchField Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class functionalInletOutletFvPatchField
:
    public inletOutletFvPatchField<Type>
{

protected:

    // Protected data

        //- Inlet value
        UFunctionalDimensionedField<Type, fvPatch> inletValue_;

        void map
        (
            const functionalInletOutletFvPatchField<Type>& ptf,
            const fieldMapper& mapper
        );


public:

    //- Runtime type information
    TypeName("inletOutlet");


    // Constructors

        //- Construct from patch, internal field and dictionary
        functionalInletOutletFvPatchField
        (
            const fvPatch&,
            const DimensionedField<Type, fvMesh>&,
            const dictionary&
        );

        //- Construct by mapping given functionalInletOutletFvPatchField
        //  onto a new patch
        functionalInletOutletFvPatchField
        (
            const functionalInletOutletFvPatchField<Type>&,
            const fvPatch&,
            const DimensionedField<Type, fvMesh>&,
            const fieldMapper&
        );

        //- Disallow copy without setting internal field reference
        functionalInletOutletFvPatchField
        (
            const functionalInletOutletFvPatchField<Type>&
        ) = delete;

        //- Copy constructor setting internal field reference
        functionalInletOutletFvPatchField
        (
            const functionalInletOutletFvPatchField<Type>&,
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
                new functionalInletOutletFvPatchField<Type>(*this, iF)
            );
        }


    // Member Functions

        using fvPatchField<Type>::time;
        using fvPatchField<Type>::patch;
        using fvPatchField<Type>::internalField;


        // Attributes

            //- Return true: this patch field is altered by assignment
            virtual bool assignable() const
            {
                return true;
            }


        // Mapping functions

            //- Map the given fvPatchField onto this fvPatchField
            virtual void map(const fvPatchField<Type>&, const fieldMapper&);

            //- Reset the fvPatchField to the given fvPatchField
            //  Used for mesh to mesh mapping
            virtual void reset(const fvPatchField<Type>&);


        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;


    // Member Operators

        //- Inherit assignment
        using inletOutletFvPatchField<Type>::operator=;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "functionalInletOutletFvPatchField.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
