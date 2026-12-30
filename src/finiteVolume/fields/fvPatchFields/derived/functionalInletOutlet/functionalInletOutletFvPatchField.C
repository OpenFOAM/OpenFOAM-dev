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

#include "functionalInletOutletFvPatchField.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::functionalInletOutletFvPatchField<Type>::functionalInletOutletFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, fvMesh>& iF,
    const dictionary& dict
)
:
    inletOutletFvPatchField<Type>(p, iF, dict, false),
    inletValue_
    (
        iF.name(),
        "inletValue",
        p,
        iF.dimensions(),
        this->refValue(),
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
        Field<Type>::operator=(this->refValue());
    }

    this->refGrad() = Zero;
    this->valueFraction() = 0.0;
}


template<class Type>
Foam::functionalInletOutletFvPatchField<Type>::functionalInletOutletFvPatchField
(
    const functionalInletOutletFvPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    inletOutletFvPatchField<Type>(ptf, p, iF, mapper, false), // Don't map
    inletValue_(ptf.inletValue_, p, this->refValue())
{
    map(ptf, mapper);
}


template<class Type>
Foam::functionalInletOutletFvPatchField<Type>::functionalInletOutletFvPatchField
(
    const functionalInletOutletFvPatchField<Type>& ptf,
    const DimensionedField<Type, fvMesh>& iF
)
:
    inletOutletFvPatchField<Type>(ptf, iF),
    inletValue_(ptf.inletValue_, this->refValue())
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::functionalInletOutletFvPatchField<Type>::map
(
    const functionalInletOutletFvPatchField<Type>& ptf,
    const fieldMapper& mapper
)
{
    mapper(*this, ptf, [&](){ return this->patchInternalField(); });

    if (mapper.direct())
    {
        mapper(this->refValue(), ptf.refValue());
    }
    else
    {
        inletValue_.map(true);
    }

    // Unmapped faces are considered zero-gradient
    mapper(this->refGrad(), ptf.refGrad(), pTraits<Type>::zero);
    mapper(this->valueFraction(), ptf.valueFraction(), scalar(0));
}


template<class Type>
void Foam::functionalInletOutletFvPatchField<Type>::map
(
    const fvPatchField<Type>& ptf,
    const fieldMapper& mapper
)
{
    const functionalInletOutletFvPatchField<Type>& ctptf =
        refCast<const functionalInletOutletFvPatchField<Type>>(ptf);

    map(ctptf, mapper);
}


template<class Type>
void Foam::functionalInletOutletFvPatchField<Type>::reset
(
    const fvPatchField<Type>& ptf
)
{
    inletOutletFvPatchField<Type>::reset(ptf);
    inletValue_.reset();
}


template<class Type>
void Foam::functionalInletOutletFvPatchField<Type>::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    inletValue_.update();

    const Field<scalar>& phip =
        patch().template lookupPatchField<surfaceScalarField, scalar>
        (
            this->phiName_
        );

    this->valueFraction() = neg(phip);

    inletOutletFvPatchField<Type>::updateCoeffs();
}


template<class Type>
void Foam::functionalInletOutletFvPatchField<Type>::write(Ostream& os) const
{
    fvPatchField<Type>::write(os);
    if (this->phiName_ != "phi")
    {
        writeEntry(os, "phi", this->phiName_);
    }
    writeEntry(os, inletValue_);
    writeEntry(os, "value", *this);
}


// ************************************************************************* //
