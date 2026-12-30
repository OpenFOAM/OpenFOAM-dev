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

\*---------------------------------------------------------------------------*/

#include "functionalFixedGradientFvPatchField.H"
#include "setSizeFieldMapper.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::functionalFixedGradientFvPatchField<Type>::
functionalFixedGradientFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, fvMesh>& iF,
    const dictionary& dict
)
:
    fixedGradientFvPatchField<Type>(p, iF),
    gradient_
    (
        iF.name(),
        "gradient",
        p,
        iF.dimensions(),
        this->gradient(),
        dict
    )
{
    if (dict.found("value"))
    {
        Field<Type>::operator=
        (
            Field<Type>("value", iF.dimensions(), dict, p.size())
        );
    }
    else
    {
        this->evaluate();
    }
}


template<class Type>
Foam::functionalFixedGradientFvPatchField<Type>::
functionalFixedGradientFvPatchField
(
    const functionalFixedGradientFvPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    fixedGradientFvPatchField<Type>(ptf, p, iF, mapper),
    gradient_(ptf.gradient_, p, this->gradient())
{}


template<class Type>
Foam::functionalFixedGradientFvPatchField<Type>::
functionalFixedGradientFvPatchField
(
    const functionalFixedGradientFvPatchField<Type>& ptf,
    const DimensionedField<Type, fvMesh>& iF
)
:
    fixedGradientFvPatchField<Type>(ptf, iF),
    gradient_(ptf.gradient_, this->gradient())
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::functionalFixedGradientFvPatchField<Type>::map
(
    const fvPatchField<Type>& ptf,
    const fieldMapper& mapper
)
{
    gradient_.map(!mapper.direct());

    // Evaluate since value not mapped
    this->evaluate();
}


template<class Type>
void Foam::functionalFixedGradientFvPatchField<Type>::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    gradient_.update();

    fixedGradientFvPatchField<Type>::updateCoeffs();
}


template<class Type>
void Foam::functionalFixedGradientFvPatchField<Type>::write(Ostream& os) const
{
    fixedGradientFvPatchField<Type>::write(os);
    writeEntry(os, gradient_);
    writeEntry(os, "value", *this);
}


// ************************************************************************* //
