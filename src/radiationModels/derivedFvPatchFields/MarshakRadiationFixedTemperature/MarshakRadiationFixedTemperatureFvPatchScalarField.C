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

#include "MarshakRadiationFixedTemperatureFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fieldMapper.H"
#include "volFields.H"
#include "radiationModel.H"
#include "physicoChemicalConstants.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::MarshakRadiationFixedTemperatureFvPatchScalarField::
MarshakRadiationFixedTemperatureFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF, dict, false),
    radiationCoupledBase(p, dict),
    Trad_(iF.name(), "Trad", p, dimensions::temperature, dict)
{
    // refValue updated on each call to updateCoeffs()
    refValue() =
        4.0*constant::physicoChemical::sigma.value()
       *pow4(Trad_.primitiveField());

    // zero gradient
    refGrad() = 0;

    valueFraction() = 1;

    scalarField::operator=(refValue());
}


Foam::MarshakRadiationFixedTemperatureFvPatchScalarField::
MarshakRadiationFixedTemperatureFvPatchScalarField
(
    const MarshakRadiationFixedTemperatureFvPatchScalarField& psf,
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    mixedFvPatchScalarField(psf, p, iF, mapper),
    radiationCoupledBase
    (
        p,
        psf.emissivityMethod(),
        psf.emissivity_,
        mapper
    ),
    Trad_(psf.Trad_, p, mapper)
{}


Foam::MarshakRadiationFixedTemperatureFvPatchScalarField::
MarshakRadiationFixedTemperatureFvPatchScalarField
(
    const MarshakRadiationFixedTemperatureFvPatchScalarField& psf,
    const DimensionedField<scalar, fvMesh>& iF
)
:
    mixedFvPatchScalarField(psf, iF),
    radiationCoupledBase
    (
        psf.patch(),
        psf.emissivityMethod(),
        psf.emissivity_
    ),
    Trad_(psf.Trad_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::MarshakRadiationFixedTemperatureFvPatchScalarField::map
(
    const fvPatchScalarField& psf,
    const fieldMapper& mapper
)
{
    mixedFvPatchScalarField::map(psf, mapper);
    radiationCoupledBase::map(psf, mapper);
    const MarshakRadiationFixedTemperatureFvPatchScalarField& mrpsf =
        refCast<const MarshakRadiationFixedTemperatureFvPatchScalarField>(psf);

    Trad_.map(mrpsf.Trad_, mapper);
}


void Foam::MarshakRadiationFixedTemperatureFvPatchScalarField::reset
(
    const fvPatchScalarField& psf
)
{
    mixedFvPatchScalarField::reset(psf);
    radiationCoupledBase::reset(psf);
    Trad_.reset();
}


void Foam::MarshakRadiationFixedTemperatureFvPatchScalarField::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    Trad_.update();

    // Since we're inside initEvaluate/evaluate there might be processor
    // comms underway. Change the tag we use.
    int oldTag = UPstream::msgType();
    UPstream::msgType() = oldTag+1;

    // Re-calc reference value
    refValue() =
        4.0*constant::physicoChemical::sigma.value()
       *pow4(Trad_.primitiveField());

    // Diffusion coefficient - created by radiation model's ::updateCoeffs()
    const scalarField& gamma =
        patch().lookupPatchField<volScalarField, scalar>("gammaRad");

    const scalarField emissivity(this->emissivity());

    const scalarField Ep(emissivity/(2*(2 - emissivity)));

    // Set value fraction
    valueFraction() = 1.0/(1.0 + gamma*patch().deltaCoeffs()/Ep);

    // Restore tag
    UPstream::msgType() = oldTag;

    mixedFvPatchScalarField::updateCoeffs();
}


void Foam::MarshakRadiationFixedTemperatureFvPatchScalarField::write
(
    Ostream& os
) const
{
    mixedFvPatchScalarField::write(os);
    radiationCoupledBase::write(os);
    writeEntry(os, Trad_);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        MarshakRadiationFixedTemperatureFvPatchScalarField
    );
}


// ************************************************************************* //
