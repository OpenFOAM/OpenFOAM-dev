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

#include "dynamicPressureFvPatchScalarField.H"
#include "fieldMapper.H"
#include "volFields.H"
#include "surfaceFields.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(dynamicPressureFvPatchScalarField, 0);
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

void Foam::dynamicPressureFvPatchScalarField::updateCoeffs
(
    const scalarField& p0p,
    const scalarField& K0mKp
)
{
    if (updated())
    {
        return;
    }

    if (internalField().dimensions() == dimensions::pressure)
    {
        if (psiName_ == "none")
        {
            // Variable density and low-speed compressible flow

            const fvPatchField<scalar>& rho =
                patch().lookupPatchField<volScalarField, scalar>(rhoName_);

            operator==(p0p + rho*K0mKp);
        }
        else
        {
            // High-speed compressible flow

            const fvPatchField<scalar>& psip =
                patch().lookupPatchField<volScalarField, scalar>(psiName_);

            const fvPatchField<scalar>& Cpp =
                patch().lookupPatchField<volScalarField, scalar>(CpName_);

            const fvPatchField<scalar>& Cvp =
                patch().lookupPatchField<volScalarField, scalar>(CvName_);

            const scalarField gamma(Cpp/Cvp);
            const scalarField gM1ByG = (gamma - 1)/gamma;

            operator==
            (
                p0p/pow(scalar(1) - psip*gM1ByG*K0mKp, 1/gM1ByG)
            );
        }
    }
    else if (internalField().dimensions() == dimensions::kinematicPressure)
    {
        // Incompressible flow

        operator==(p0p + K0mKp);
    }
    else
    {
        FatalErrorInFunction
            << " Incorrect pressure dimensions " << internalField().dimensions()
            << nl
            << "    Should be " << dimensions::pressure
            << " for compressible/variable density flow" << nl
            << "    or " << dimensions::kinematicPressure
            << " for incompressible flow," << nl
            << "    on patch " << patch().name()
            << " of field " << internalField().name()
            << " in file " << internalField().objectPath()
            << exit(FatalError);
    }

    fixedValueFvPatchScalarField::updateCoeffs();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::dynamicPressureFvPatchScalarField::dynamicPressureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict, false),
    rhoName_(dict.lookupOrDefault<word>("rho", "rho")),
    psiName_(dict.lookupOrDefault<word>("psi", "none")),
    CpName_(IOobject::groupName("Cp", IOobject::group(psiName_))),
    CvName_(IOobject::groupName("Cv", IOobject::group(psiName_))),
    p0_("p0", iF.dimensions(), dict, p.size())
{
    if (dict.found("value"))
    {
        Field<scalar>::operator=
        (
            scalarField("value", iF.dimensions(), dict, p.size())
        );
    }
    else
    {
        Field<scalar>::operator=(p0_);
    }
}


Foam::dynamicPressureFvPatchScalarField::dynamicPressureFvPatchScalarField
(
    const dynamicPressureFvPatchScalarField& psf,
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(psf, p, iF, mapper),
    rhoName_(psf.rhoName_),
    psiName_(psf.psiName_),
    CpName_(psf.CpName_),
    CvName_(psf.CvName_),
    p0_(mapper(psf.p0_))
{}


Foam::dynamicPressureFvPatchScalarField::dynamicPressureFvPatchScalarField
(
    const dynamicPressureFvPatchScalarField& psf,
    const DimensionedField<scalar, fvMesh>& iF
)
:
    fixedValueFvPatchScalarField(psf, iF),
    rhoName_(psf.rhoName_),
    psiName_(psf.psiName_),
    CpName_(psf.CpName_),
    CvName_(psf.CvName_),
    p0_(psf.p0_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::dynamicPressureFvPatchScalarField::map
(
    const fvPatchScalarField& psf,
    const fieldMapper& mapper
)
{
    fixedValueFvPatchScalarField::map(psf, mapper);

    const dynamicPressureFvPatchScalarField& dpsf =
        refCast<const dynamicPressureFvPatchScalarField>(psf);

    mapper(p0_, dpsf.p0_);
}


void Foam::dynamicPressureFvPatchScalarField::reset
(
    const fvPatchScalarField& psf
)
{
    fixedValueFvPatchScalarField::reset(psf);

    const dynamicPressureFvPatchScalarField& dpsf =
        refCast<const dynamicPressureFvPatchScalarField>(psf);

    p0_.reset(dpsf.p0_);
}


void Foam::dynamicPressureFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    writeEntry(os, "rho", rhoName_);
    writeEntry(os, "psi", psiName_);
    writeEntry(os, "p0", p0_);
    writeEntry(os, "value", *this);
}


// ************************************************************************* //
