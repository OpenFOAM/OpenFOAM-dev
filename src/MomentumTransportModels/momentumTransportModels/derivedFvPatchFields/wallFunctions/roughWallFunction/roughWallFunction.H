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
    Foam::roughWallFunction

Description
    Wall-function for rough walls

    Reference:
    \verbatim
        Greenshields, C. J., & Weller, H. G. (2026).
        Notes on Computational Fluid Dynamics: General Principles.
        Second Edition.
        CFD Direct Ltd.: Reading, UK.
    \endverbatim

SourceFiles
    roughWallFunction.C

\*---------------------------------------------------------------------------*/

#ifndef roughWallFunction_H
#define roughWallFunction_H

#include "smoothWallFunction.H"
#include "primitiveFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class roughWallFunction Declaration
\*---------------------------------------------------------------------------*/

class roughWallFunction
:
    public smoothWallFunction
{

protected:

    // Protected Data

        //- Roughness height
        scalarField r_;

        //- Roughness regularity coefficient
        scalar R_;

        //- Roughness offset coefficient
        scalar r0Plus_;

        //- Limiting Roughness coefficient
        static constexpr scalar C_ = 8.54;


public:

    // Constructors

        //- Construct from dictionary
        roughWallFunction(const dictionary&, const label size);

        //- Construct by mapping given roughWallFunction
        roughWallFunction(const roughWallFunction& rwf, const fieldMapper&);


    // Member Functions

        //- Smooth wall E is not defined for rough walls
        inline scalar E() const;

        //- Return the roughness dependent E
        inline scalar E(const scalar ry0, const label facei) const;

        //- There is no unique value of yPlusLam for rough walls
        inline scalar yPlusLam() const;

        //- Calculate the Y+ at the edge of the laminar sublayer
        inline scalar yPlusLam(const scalar yPlus, const scalar E) const;

        //- Return the Y+ at the edge of the laminar sublayer
        inline scalar yPlusLam
        (
            const scalar yPlus,
            const scalar ry0,
            const label facei
        ) const;

        //- Calculate the u+
        inline scalar uPlus(const scalar yPlus, const scalar E) const;

        //- Calculate the y+ d(u+)/d(y+)
        inline scalar yPlusUplusPrime
        (
            const scalar yPlus,
            const scalar ry0,
            const label i
        ) const;


        // Mapping functions

            //- Map the given roughWallFunction onto this roughWallFunction
            void map(const roughWallFunction&, const fieldMapper&);

            //- Reset the roughWallFunction to the given roughWallFunction
            void reset(const roughWallFunction&);


        // I-O

            //- Write
            void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "roughWallFunctionI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
