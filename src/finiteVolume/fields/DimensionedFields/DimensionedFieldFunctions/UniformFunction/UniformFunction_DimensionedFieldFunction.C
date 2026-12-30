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

\*---------------------------------------------------------------------------*/

#include "UniformFunction_DimensionedFieldFunction.H"
#include "DimensionedField.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class DimensionedFieldType>
Foam::DimensionedFieldFunctions::UniformFunction<DimensionedFieldType>::
UniformFunction
(
    const dictionary& dict,
    DimensionedFieldType& field
)
:
    DimensionedFieldFunction<DimensionedFieldType>(dict, field),
    value_
    (
        dict.lookup<typename DimensionedFieldType::Type_>
        (
            "value",
            field.dimensions()
        )
    )
{}


template<class DimensionedFieldType>
Foam::DimensionedFieldFunctions::UniformFunction<DimensionedFieldType>::
UniformFunction
(
    const dictionary& dict,
    Istream& is,
    DimensionedFieldType& field
)
:
    DimensionedFieldFunction<DimensionedFieldType>(dict, field),
    value_
    (
        readAndConvert<typename DimensionedFieldType::Type_>
        (
            is,
            field.dimensions()
        )
    )
{}


template<class DimensionedFieldType>
Foam::DimensionedFieldFunctions::UniformFunction<DimensionedFieldType>::
UniformFunction
(
    const UniformFunction& dff,
    DimensionedFieldType& field
)
:
    DimensionedFieldFunction<DimensionedFieldType>(dff, field),
    value_(dff.value_)
{}


template<class DimensionedFieldType>
Foam::autoPtr<Foam::DimensionedFieldFunction<DimensionedFieldType>>
Foam::DimensionedFieldFunctions::UniformFunction<DimensionedFieldType>::clone
(
    DimensionedFieldType& field
) const
{
    return autoPtr<DimensionedFieldFunction<DimensionedFieldType>>
    (
        new UniformFunction<DimensionedFieldType>(*this, field)
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class DimensionedFieldType>
void Foam::DimensionedFieldFunctions::UniformFunction<DimensionedFieldType>::
evaluate()
{
    this->field_.primitiveFieldRef() = value_;
}


template<class DimensionedFieldType>
void Foam::DimensionedFieldFunctions::
UniformFunction<DimensionedFieldType>::write
(
    Ostream& os
) const
{
    writeEntry(os, "value", this->field_.dimensions(), value_);
}


template<class DimensionedFieldType>
void Foam::DimensionedFieldFunctions::
UniformFunction<DimensionedFieldType>::write
(
    Ostream& os,
    const word& key
) const
{
    writeKeyword(os, key);
    writeEntry(os, type(), this->field_.dimensions(), value_);
}


// ************************************************************************* //
