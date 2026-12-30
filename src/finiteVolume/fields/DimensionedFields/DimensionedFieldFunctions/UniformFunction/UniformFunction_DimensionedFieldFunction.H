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
    Foam::DimensionedFieldFunctions::UniformFunction

Description
    Time dependent internal and patch field initialisation and update function

    The field is initialised by evaluating the specified Foam::Function1
    for the current time.

Usage
    To coded pulsed inlet using the \c functionalFixedValue boundary condition:
    \verbatim
    inlet
    {
        type            functionalFixedValue;

        value
        {
            type        uniform;
            value       10.1;
        }
    }
    \endverbatim

SourceFiles
    UniformFunction_DimensionedFieldFunction.C

\*---------------------------------------------------------------------------*/

#ifndef UniformFunction_DimensionedFieldFunction_H
#define UniformFunction_DimensionedFieldFunction_H

#include "DimensionedFieldFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace DimensionedFieldFunctions
{

/*---------------------------------------------------------------------------*\
                            Class UniformFunction Declaration
\*---------------------------------------------------------------------------*/

template<class DimensionedFieldType>
class UniformFunction
:
    public DimensionedFieldFunction<DimensionedFieldType>
{
    // Private Data

        //- Uniform value
        typename DimensionedFieldType::Type_ value_;


public:

    //- Runtime type information
    TypeName("uniform");


    // Constructors

        //- Construct with dictionary to initialise given field
        UniformFunction
        (
            const dictionary& dict,
            DimensionedFieldType& field
        );

        //- Construct with dictionary entry stream to initialise given field
        UniformFunction
        (
            const dictionary& dict,
            Istream& is,
            DimensionedFieldType& field
        );

        //- Construct a copy for the given field
        UniformFunction
        (
            const UniformFunction& dff,
            DimensionedFieldType& field
        );

        //- Construct and return a clone for the specified field
        virtual autoPtr<DimensionedFieldFunction<DimensionedFieldType>>
        clone(DimensionedFieldType& field) const;


    //- Destructor
    virtual ~UniformFunction()
    {}


    // Member Functions

        //- Set the field to the uniform value
        virtual void evaluate();

        //- Write data to dictionary stream
        virtual void write(Ostream& os) const;

        //- Write entry to dictionary stream
        virtual void write(Ostream& os, const word& key) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace DimensionedFieldFunctions
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
#include "UniformFunction_DimensionedFieldFunction.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
