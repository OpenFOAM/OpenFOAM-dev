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

#include "jumpFvPatchField.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::jumpFvPatchField<Type>::jumpFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, fvMesh>& iF,
    const dictionary& dict
)
:
    fixedJumpFvPatchField<Type>(p, iF, dict, false),
    jump_
    (
        this->cyclicPatch().owner()
      ? new UFunctionalDimensionedField<Type, fvPatch>
        (
            iF.name(),
            "jump",
            p,
            iF.dimensions(),
            this->jumpRef(),
            dict
        )
      : nullptr
    )
{
    this->evaluateNoUpdateCoeffs();
}


template<class Type>
Foam::jumpFvPatchField<Type>::jumpFvPatchField
(
    const jumpFvPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    fixedJumpFvPatchField<Type>(ptf, p, iF, mapper),
    jump_
    (
        this->cyclicPatch().owner()
      ? new UFunctionalDimensionedField<Type, fvPatch>
        (
            ptf.jump_,
            p,
            this->jumpRef()
        )
      : nullptr
    )
{}


template<class Type>
Foam::jumpFvPatchField<Type>::jumpFvPatchField
(
    const jumpFvPatchField<Type>& ptf,
    const DimensionedField<Type, fvMesh>& iF
)
:
    fixedJumpFvPatchField<Type>(ptf, iF),
    jump_
    (
        this->cyclicPatch().owner()
      ? new UFunctionalDimensionedField<Type, fvPatch>
        (
            ptf.jump_,
            this->jumpRef()
        )
      : nullptr
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::jumpFvPatchField<Type>::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    if (this->cyclicPatch().owner())
    {
        jump_->update();
    }

    fixedJumpFvPatchField<Type>::updateCoeffs();
}


template<class Type>
void Foam::jumpFvPatchField<Type>::write(Ostream& os) const
{
    fvPatchField<Type>::write(os);

    if (this->cyclicPatch().owner())
    {
        writeEntry(os, jump_());
    }
}


// ************************************************************************* //
