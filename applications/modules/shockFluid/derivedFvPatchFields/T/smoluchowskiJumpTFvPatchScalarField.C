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

#include "smoluchowskiJumpTFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fieldMapper.H"
#include "volFields.H"
#include "basicThermo.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::smoluchowskiJumpTFvPatchScalarField::smoluchowskiJumpTFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF, dict, false),
    UName_(dict.lookupOrDefault<word>("U", "U")),
    rhoName_(dict.lookupOrDefault<word>("rho", "rho")),
    psiName_(dict.lookupOrDefault<word>("psi", "psi")),
    CpName_(IOobject::groupName("Cp", IOobject::group(psiName_))),
    CvName_(IOobject::groupName("Cv", IOobject::group(psiName_))),
    muName_(dict.lookupOrDefault<word>("mu", "mu")),
    accommodationCoeff_(dict.lookup<scalar>("accommodationCoeff", dimless)),
    Twall_("Twall", dimensions::temperature, dict, p.size())
{
    if (mag(accommodationCoeff_) < small || mag(accommodationCoeff_) > 2.0)
    {
        FatalIOErrorInFunction(dict)
            << "unphysical accommodationCoeff specified"
            << "(0 < accommodationCoeff <= 2)" << endl
            << exit(FatalIOError);
    }

    if (dict.found("value"))
    {
        Field<scalar>::operator=
        (
            scalarField("value", iF.dimensions(), dict, p.size())
        );
    }
    else
    {
        Field<scalar>::operator=(patchInternalField());
    }

    refValue() = *this;
    refGrad() = 0.0;
    valueFraction() = 0.0;
}


Foam::smoluchowskiJumpTFvPatchScalarField::smoluchowskiJumpTFvPatchScalarField
(
    const smoluchowskiJumpTFvPatchScalarField& psf,
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    mixedFvPatchScalarField(psf, p, iF, mapper),
    UName_(psf.UName_),
    rhoName_(psf.rhoName_),
    psiName_(psf.psiName_),
    CpName_(psf.CpName_),
    CvName_(psf.CvName_),
    muName_(psf.muName_),
    accommodationCoeff_(psf.accommodationCoeff_),
    Twall_(mapper(psf.Twall_))
{}


Foam::smoluchowskiJumpTFvPatchScalarField::smoluchowskiJumpTFvPatchScalarField
(
    const smoluchowskiJumpTFvPatchScalarField& psf,
    const DimensionedField<scalar, fvMesh>& iF
)
:
    mixedFvPatchScalarField(psf, iF),
    UName_(psf.UName_),
    rhoName_(psf.rhoName_),
    psiName_(psf.psiName_),
    CpName_(psf.CpName_),
    CvName_(psf.CvName_),
    muName_(psf.muName_),
    accommodationCoeff_(psf.accommodationCoeff_),
    Twall_(psf.Twall_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::smoluchowskiJumpTFvPatchScalarField::map
(
    const fvPatchField<scalar>& psf,
    const fieldMapper& mapper
)
{
    mixedFvPatchField<scalar>::map(psf, mapper);

    const smoluchowskiJumpTFvPatchScalarField& ptpsf =
        refCast<const smoluchowskiJumpTFvPatchScalarField>(psf);

    mapper(Twall_, ptpsf.Twall_);
}


void Foam::smoluchowskiJumpTFvPatchScalarField::reset
(
    const fvPatchField<scalar>& psf
)
{
    mixedFvPatchField<scalar>::reset(psf);

    const smoluchowskiJumpTFvPatchScalarField& ptpsf =
        refCast<const smoluchowskiJumpTFvPatchScalarField>(psf);

    Twall_.reset(ptpsf.Twall_);
}


void Foam::smoluchowskiJumpTFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const fvPatchScalarField& pmu =
        patch().lookupPatchField<volScalarField, scalar>(muName_);
    const fvPatchScalarField& prho =
        patch().lookupPatchField<volScalarField, scalar>(rhoName_);
    const fvPatchField<scalar>& ppsi =
        patch().lookupPatchField<volScalarField, scalar>(psiName_);
    const fvPatchField<scalar>& Cpp =
        patch().lookupPatchField<volScalarField, scalar>(CpName_);
    const fvPatchField<scalar>& Cvp =
        patch().lookupPatchField<volScalarField, scalar>(CvName_);
    const fvPatchVectorField& pU =
        patch().lookupPatchField<volVectorField, vector>(UName_);

    // Prandtl number reading consistent with rhoCentralFoam
    const dictionary& thermophysicalProperties =
        db().lookupObject<IOdictionary>(physicalProperties::typeName);

    const dimensionedScalar Pr
    (
        "Pr",
        dimless,
        thermophysicalProperties.subDict("mixture").subDict("transport")
        .lookup("Pr")
    );

    const scalarField gamma(Cpp/Cvp);

    const scalarField C2
    (
        pmu/prho
        *sqrt(ppsi*constant::mathematical::piByTwo)
        *2.0*gamma/Pr.value()/(gamma + 1.0)
        *(2.0 - accommodationCoeff_)/accommodationCoeff_
    );

    const scalarField aCoeff(prho.snGrad() - prho/C2);
    const scalarField KEbyRho(0.5*magSqr(pU));

    valueFraction() = (1.0/(1.0 + patch().deltaCoeffs()*C2));
    refValue() = Twall_;
    refGrad() = 0.0;

    mixedFvPatchScalarField::updateCoeffs();
}


void Foam::smoluchowskiJumpTFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);

    writeEntryIfDifferent<word>(os, "U", "U", UName_);
    writeEntryIfDifferent<word>(os, "rho", "rho", rhoName_);
    writeEntryIfDifferent<word>(os, "psi", "psi", psiName_);
    writeEntryIfDifferent<word>(os, "mu", "mu", muName_);

    writeEntry(os, "accommodationCoeff", accommodationCoeff_);
    writeEntry(os, "Twall", Twall_);
    writeEntry(os, "value", *this);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        smoluchowskiJumpTFvPatchScalarField
    );
}


// ************************************************************************* //
