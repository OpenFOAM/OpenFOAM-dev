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
    Foam::dragModels::Darcy

Description
    Darcy model for drag within a stationary porous phase

Usage
    Example specification, in constant/momentumTransfer:
    \verbatim
    drag
    {
        porous_dispersedIn_gas
        {
            type            Darcy;

            // Permeability of the porous media
            k               100 [um^2];

            // Alternatively, the "Darcy coefficient" can be specified, which
            // is just the reciprocal of the permeability
            //d               0.01 [um^-2];
        }
    }
    \endverbatim

SourceFiles
    Darcy.C

\*---------------------------------------------------------------------------*/

#ifndef Darcy_H
#define Darcy_H

#include "dragModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace dragModels
{

/*---------------------------------------------------------------------------*\
                            Class Darcy Declaration
\*---------------------------------------------------------------------------*/

class Darcy
:
    public dragModel
{
    // Private Data

        //- Interface
        const dispersedPhaseInterface interface_;

        //- "Darcy coefficient" [1/m^2]
        const dimensionedScalar d_;


    // Private Member Functions

        //- Read the Darcy coefficient
        dimensionedScalar readD(const dictionary& dict) const;


public:

    //- Runtime type information
    TypeName("Darcy");


    // Constructors

        //- Construct from a dictionary and an interface
        Darcy
        (
            const dictionary& dict,
            const phaseInterface& interface,
            const bool registerObject
        );


    //- Destructor
    virtual ~Darcy();


    // Member Functions

        //- The drag function used in the momentum equation
        virtual tmp<volScalarField> K() const;

        //- The drag function Kf used in the face-momentum equations
        virtual tmp<surfaceScalarField> Kf() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace dragModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
