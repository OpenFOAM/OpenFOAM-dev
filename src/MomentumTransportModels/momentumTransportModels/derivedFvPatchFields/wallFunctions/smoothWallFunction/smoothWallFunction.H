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
    Foam::smoothWallFunction

Description
    Wall-function for smooth walls

Usage
    \table
        Property  | Description         | Required   | Default value
        kappa     | Von Karman constant | no         | 0.41
        B         | B coefficient       | no         | 5.63
        E         | E coefficient       | no         | exp(kappa*B)
    \endtable

    Reference:
    \verbatim
        Greenshields, C. J., & Weller, H. G. (2026).
        Notes on Computational Fluid Dynamics: General Principles.
        Second Edition.
        CFD Direct Ltd.: Reading, UK.
    \endverbatim

SourceFiles
    smoothWallFunction.C

\*---------------------------------------------------------------------------*/

#ifndef smoothWallFunction_H
#define smoothWallFunction_H

#include "dictionary.H"
#include "fvPatch.H"
#include "DimensionedField.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class fieldMapper;

/*---------------------------------------------------------------------------*\
                      Class smoothWallFunction Declaration
\*---------------------------------------------------------------------------*/

class smoothWallFunction
{

protected:

    // Protected Data

        //- Von Karman constant
        scalar kappa_;

        //- B coefficient
        scalar B_;

        //- E coefficient
        scalar E_;

        //- Y+ at the edge of the laminar sublayer
        scalar yPlusLam_;


    // Protected Member Functions

        //- Calculate the Y+ at the edge of the laminar sublayer
        static scalar calcyPlusLam(const scalar kappa, const scalar E);


public:

    // Constructors

        //- Construct from dictionary
        smoothWallFunction
        (
            const fvPatch&,
            const DimensionedField<scalar, fvMesh>&,
            const dictionary&
        );

        //- Construct by mapping given smoothWallFunction
        smoothWallFunction
        (
            const smoothWallFunction&,
            const fvPatch&,
            const DimensionedField<scalar, fvMesh>&,
            const fieldMapper&
        );

        //- Disallow copy without setting internal field reference
        smoothWallFunction(const smoothWallFunction&) = delete;

        //- Copy constructor setting internal field reference
        smoothWallFunction
        (
            const smoothWallFunction&,
            const DimensionedField<scalar, fvMesh>&
        );


    // Member Functions

        //- Return smooth wall E
        inline scalar E() const
        {
            return E_;
        }

        //- Return the roughness dependent E
        inline scalar E(const scalar ry0, const label facei) const
        {
            return E_;
        }

        //- Return the Y+ at the edge of the laminar sublayer
        inline scalar yPlusLam() const
        {
            return yPlusLam_;
        }

        //- Calculate the y+ at the edge of the laminar sublayer
        inline scalar yPlusLam(const scalar yPlus, const scalar E) const
        {
            return yPlusLam_;
        }

        //- Return the Y+ at the edge of the laminar sublayer
        inline scalar yPlusLam
        (
            const scalar yPlus,
            const scalar ry0,
            const label facei
        ) const
        {
            return yPlusLam_;
        }

        //- Calculate the u+
        inline scalar uPlus(const scalar yPlus, const scalar E) const;

        //- Calculate the y+ d(u+)/d(y+)
        inline scalar yPlusUplusPrime
        (
            const scalar yPlus,
            const scalar ry0,
            const label i
        ) const;

        //- Dummy update
        inline void update() const
        {}


        // Mapping functions

            //- Map the given smoothWallFunction onto this smoothWallFunction
            void map(const smoothWallFunction&, const fieldMapper&);

            //- Reset the smoothWallFunction to the given smoothWallFunction
            void reset(const smoothWallFunction&);


        // I-O

            //- Write
            void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "smoothWallFunctionI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
