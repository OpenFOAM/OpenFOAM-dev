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
    Foam::DimensionedFieldFunctions::swirl

Description
    swirl internal and patch velocity field initialisation function

    creating axial and tangential components of the velocity field specified
    by functions of radius or by a given angular speed.

Usage
    \table
        Property      | Description                  | Required | Default value
        origin        | Origin of rotation             | yes  |
        axis          | Axis of rotation               | yes  |
        axialVelocity | Axial velocity [m/s]           | no   | 0
        tangentialVelocity | Tangential velocity [m/s] | no   | 0
        omega         | Angular velocity of the frame  | no   | 0
    \endtable

    To initialise the velocity internal field with 10 rad/s swirl around the
    x-axis with no axial flow:
    \verbatim
    internalField
    {
        type        swirl;

        origin      (0 0 0);
        axis        (1 0 0);

        omega       10 [rad/s];
    }
    \endverbatim

SourceFiles
    swirl_DimensionedFieldFunction.C

\*---------------------------------------------------------------------------*/

#ifndef swirl_DimensionedFieldFunction_H
#define swirl_DimensionedFieldFunction_H

#include "DimensionedFieldFunction.H"
#include "fvMesh.H"
#include "Function1.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace DimensionedFieldFunctions
{

/*---------------------------------------------------------------------------*\
                            Class swirl Declaration
\*---------------------------------------------------------------------------*/

class swirl
:
    public DimensionedFieldFunction<DimensionedField<vector, fvMesh>>
{
    // Private Data

        //- Origin of the rotation
        const vector origin_;

        //- Axis of the rotation
        const vector axis_;

        //- Optional axial velocity
        autoPtr<Function1<scalar>> axialVelocity_;

        //- Optional tangential velocity
        autoPtr<Function1<scalar>> tangentialVelocity_;

        //- Optional angular velocity of the frame
        scalar omega_;


public:

    //- Runtime type information
    TypeName("swirl");


    // Constructors

        //- Construct with dictionary to initialise given field
        swirl
        (
            const dictionary& dict,
            DimensionedField<vector, fvMesh>& field
        );

        //- Construct a copy for the given field
        swirl
        (
            const swirl& dff,
            DimensionedField<vector, fvMesh>& field
        );

        //- Construct and return a clone for the specified field
        virtual autoPtr
        <
            DimensionedFieldFunction<DimensionedField<vector, fvMesh>>
        >
        clone(DimensionedField<vector, fvMesh>& field) const;


    //- Destructor
    virtual ~swirl()
    {}


    // Member Functions

        //- Evaluate the function and set the field
        virtual void evaluate();

        //- Write data to dictionary stream
        virtual void write(Ostream& os) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace DimensionedFieldFunctions
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
