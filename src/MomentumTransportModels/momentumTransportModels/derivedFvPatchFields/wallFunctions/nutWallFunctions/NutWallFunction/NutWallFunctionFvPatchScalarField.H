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
    Foam::NutWallFunctionFvPatchScalarField

Description
    Base class for turbulent viscosity smooth and rough wall-function
    boundary conditions

See also
    Foam::nutWallFunctionFvPatchScalarField

SourceFiles
    NutWallFunctionFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef NutWallFunctionFvPatchScalarField_H
#define NutWallFunctionFvPatchScalarField_H

#include "nutWallFunctionFvPatchScalarField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class NutWallFunctionFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

template<class WallFunction>
class NutWallFunctionFvPatchScalarField
:
    public nutWallFunctionFvPatchScalarField
{
protected:

    //- Wall-function
    WallFunction wallFunction_;


public:

    // Constructors

        //- Construct from patch, internal field and dictionary
        NutWallFunctionFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, fvMesh>&,
            const dictionary&
        );

        //- Construct by mapping given
        //  NutWallFunctionFvPatchScalarField
        //  onto a new patch
        NutWallFunctionFvPatchScalarField
        (
            const NutWallFunctionFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, fvMesh>&,
            const fieldMapper&
        );

        //- Disallow copy without setting internal field reference
        NutWallFunctionFvPatchScalarField
        (
            const NutWallFunctionFvPatchScalarField&
        ) = delete;

        //- Copy constructor setting internal field reference
        NutWallFunctionFvPatchScalarField
        (
            const NutWallFunctionFvPatchScalarField&,
            const DimensionedField<scalar, fvMesh>&
        );


    // Member Functions

        //- Return smooth wall E
        //  Only defined for smooth wall functions
        virtual scalar E() const
        {
            return wallFunction_.E();
        }

        //- Return the Y+ at the edge of the laminar sublayer
        //  for a smooth wall
        virtual scalar yPlusLam() const
        {
            return wallFunction_.yPlusLam();
        }

        //- Return the Y+ at the edge of the laminar sublayer
        virtual scalar yPlusLam
        (
            const scalar yPlus,
            const scalar ry0,
            const label facei
        ) const
        {
            return wallFunction_.yPlusLam(yPlus, ry0, facei);
        }

        //- Calculate and return the yPlus at the boundary
        virtual tmp<scalarField> yPlus() const = 0;

        //- Calculate and return the uPlus at the boundary
        virtual scalar uPlus
        (
            const scalar yPlus,
            const scalar ry0,
            const label facei
        ) const
        {
            return wallFunction_.uPlus(yPlus, wallFunction_.E(ry0, facei));
        }

        //- Calculate and return the uPlus at the boundary
        virtual tmp<scalarField> uPlus(const scalarField& yPlus) const;


        // Mapping functions

            //- Map the given fvPatchField onto this fvPatchField
            virtual void map(const fvPatchScalarField&, const fieldMapper&);

            //- Reset the fvPatchField to the given fvPatchField
            //  Used for mesh to mesh mapping
            virtual void reset(const fvPatchScalarField&);


        // I-O

            //- Write
            virtual void write(Ostream&) const;


    // Member Operators

        //- Inherit assignment
        using nutWallFunctionFvPatchScalarField::operator=;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "NutWallFunctionFvPatchScalarField.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
