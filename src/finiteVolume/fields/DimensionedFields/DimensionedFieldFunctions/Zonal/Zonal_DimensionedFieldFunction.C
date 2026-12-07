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

#include "Zonal_DimensionedFieldFunction.H"
#include "DimensionedField.H"
#include "zoneGenerator.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class DimensionedFieldType>
Foam::DimensionedFieldFunctions::Zonal<DimensionedFieldType>::
Zonal
(
    const dictionary& dict,
    DimensionedFieldType& field
)
:
    DimensionedFieldFunction<DimensionedFieldType>(dict, field),
    dict_(dict)
{}


template<class DimensionedFieldType>
Foam::DimensionedFieldFunctions::Zonal<DimensionedFieldType>::
Zonal
(
    const Zonal& dff,
    DimensionedFieldType& field
)
:
    DimensionedFieldFunction<DimensionedFieldType>(dff, field),
    dict_(dff.dict_)
{}


template<class DimensionedFieldType>
Foam::autoPtr<Foam::DimensionedFieldFunction<DimensionedFieldType>>
Foam::DimensionedFieldFunctions::Zonal<DimensionedFieldType>::clone
(
    DimensionedFieldType& field
) const
{
    return autoPtr<DimensionedFieldFunction<DimensionedFieldType>>
    (
        new Zonal<DimensionedFieldType>(*this, field)
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class DimensionedFieldType>
void Foam::DimensionedFieldFunctions::Zonal<DimensionedFieldType>::evaluate()
{
    DimensionedFieldType& field = this->field_;

    const polyMesh& mesh(field.mesh()());

    if (dict_.isDict("defaultValue"))
    {
        autoPtr<DimensionedFieldFunction<DimensionedFieldType>> func
        (
            DimensionedFieldFunction<DimensionedFieldType>::New
            (
                dict_.subDict("defaultValue"),
                field
            )
        );

        func->evaluate();
    }
    else
    {
        field.primitiveFieldRef() = dict_.lookup<Type>
        (
            "defaultValue",
            typeUnits<Type>(this->field_.dimensions())
        );
    }

    const dictionary& zonesDict(dict_.subDict("zones"));

    forAllConstIter(dictionary, zonesDict, iter)
    {
        const dictionary& zoneDict = iter().dict();

        autoPtr<zoneGenerator> zg;

        if (zoneDict.found("zoneType"))
        {
            zg = zoneGenerator::New(iter().keyword(), mesh, zoneDict);
        }
        else
        {
            zg = zoneGenerator::New
            (
                iter().keyword(),
                zoneType<Zone>(),
                mesh,
                zoneDict
            );
        }

        const zoneSet zs(zg->generate());

        if (zs.valid<Zone>())
        {
            const labelList& selected = zs.zone<Zone>();

            if (zoneDict.isDict("value"))
            {
                DimensionedFieldType zoneField(field);

                autoPtr<DimensionedFieldFunction<DimensionedFieldType>> func
                (
                    DimensionedFieldFunction<DimensionedFieldType>::New
                    (
                        zoneDict.subDict("value"),
                        zoneField
                    )
                );

                func->evaluate();

                if (&selected == &labelList::null())
                {
                    field.primitiveFieldRef() = zoneField.primitiveFieldRef();
                }
                else
                {
                    forAll(selected, i)
                    {
                        field[selected[i]] = zoneField[selected[i]];
                    }
                }
            }
            else
            {
                const Type value
                (
                    zoneDict.lookup<Type>
                    (
                        "value",
                        typeUnits<Type>(field.dimensions())
                    )
                );

                if (&selected == &labelList::null())
                {
                    field.primitiveFieldRef() = value;
                }
                else
                {
                    forAll(selected, i)
                    {
                        field[selected[i]] = value;
                    }
                }
            }
        }
    }
}


template<class DimensionedFieldType>
void Foam::DimensionedFieldFunctions::Zonal<DimensionedFieldType>::write
(
    Ostream& os
) const
{
    dict_.write(os, false);
}


// ************************************************************************* //
