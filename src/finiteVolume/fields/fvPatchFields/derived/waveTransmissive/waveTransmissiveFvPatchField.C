/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2011-2026 OpenFOAM Foundation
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

#include "waveTransmissiveFvPatchField.H"
#include "addToRunTimeSelectionTable.H"
#include "fieldMapper.H"
#include "volFields.H"
#include "EulerDdtScheme.H"
#include "CrankNicolsonDdtScheme.H"
#include "backwardDdtScheme.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::waveTransmissiveFvPatchField<Type>::waveTransmissiveFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, fvMesh>& iF,
    const dictionary& dict
)
:
    advectiveFvPatchField<Type>(p, iF, dict),
    psiName_(dict.lookupOrDefault<word>("psi", "psi")),
    CpName_(IOobject::groupName("Cp", IOobject::group(psiName_))),
    CvName_(IOobject::groupName("Cv", IOobject::group(psiName_)))
{}


template<class Type>
Foam::waveTransmissiveFvPatchField<Type>::waveTransmissiveFvPatchField
(
    const waveTransmissiveFvPatchField& psf,
    const fvPatch& p,
    const DimensionedField<Type, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    advectiveFvPatchField<Type>(psf, p, iF, mapper),
    psiName_(psf.psiName_),
    CpName_(psf.CpName_),
    CvName_(psf.CvName_)
{}


template<class Type>
Foam::waveTransmissiveFvPatchField<Type>::waveTransmissiveFvPatchField
(
    const waveTransmissiveFvPatchField& psf,
    const DimensionedField<Type, fvMesh>& iF
)
:
    advectiveFvPatchField<Type>(psf, iF),
    psiName_(psf.psiName_),
    CpName_(psf.CpName_),
    CvName_(psf.CvName_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
Foam::tmp<Foam::scalarField>
Foam::waveTransmissiveFvPatchField<Type>::advectionSpeed() const
{
    // Lookup the velocity and compressibility of the patch
    const fvPatchField<scalar>& psip =
        patch().template lookupPatchField<volScalarField, scalar>(psiName_);

    const fvPatchField<scalar>& Cpp =
        patch().template lookupPatchField<volScalarField, scalar>(CpName_);

    const fvPatchField<scalar>& Cvp =
        patch().template lookupPatchField<volScalarField, scalar>(CvName_);

    const scalarField gamma(Cpp/Cvp);

    const surfaceScalarField& phi =
        db().template lookupObject<surfaceScalarField>(this->phiName_);

    scalarField phip
    (
        patch().template
            lookupPatchField<surfaceScalarField, scalar>(this->phiName_)
    );

    if (phi.dimensions() == dimensions::massFlux)
    {
        const fvPatchScalarField& rhop =
            patch().template
                lookupPatchField<volScalarField, scalar>(this->rhoName_);

        phip /= rhop;
    }

    // Calculate the speed of the field wave w
    // by summing the component of the velocity normal to the boundary
    // and the speed of sound (sqrt(gamma/psi)).
    return phip/patch().magSf() + sqrt(gamma/psip);
}


template<class Type>
void Foam::waveTransmissiveFvPatchField<Type>::write(Ostream& os) const
{
    advectiveFvPatchField<Type>::writeData(os);
    writeEntryIfDifferent<word>(os, "psi", "psi", psiName_);
    writeEntry(os, "value", *this);
}


// ************************************************************************* //
