/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2020-2026 OpenFOAM Foundation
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

#include "tractionDisplacementBaseFvPatchVectorField.H"
#include "solidDisplacementThermo.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Ptype, class Ttype>
void Foam::tractionDisplacementBaseFvPatchVectorField::updateCoeffs
(
    const Ptype& pressure,
    const Ttype& traction
)
{
    const label patchi = patch().index();

    const solidDisplacementThermo& thermo =
        db().lookupObject<solidDisplacementThermo>
        (
            physicalProperties::typeName
        );

    const scalarField& E = thermo.E(patchi);
    const scalarField& nu = thermo.nu(patchi);

    const vectorField n(patch().nf());

    const fvPatchField<symmTensor>& sigmaD =
        patch().lookupPatchField<volSymmTensorField, symmTensor>("sigmaD");

    const fvPatchField<scalar>& D =
        internalField().dimensions() == dimensions::velocity
      ? patch().lookupPatchField<volScalarField, scalar>("DU")
      : patch().lookupPatchField<volScalarField, scalar>("DD");

    if (internalField().dimensions() == dimensions::velocity)
    {
        const fvPatchField<symmTensor>& sigmaU =
            patch().lookupPatchField<volSymmTensorField, tensor>("sigmaU");

        gradient() =
        (
            traction - pressure*n
          + D*fvPatchField<vector>::snGrad()
          - (n & (sigmaU + sigmaD))
        )/D;
    }
    else
    {
        gradient() =
        (
            traction - pressure*n
          + D*fvPatchField<vector>::snGrad()
          - (n & sigmaD)
        )/D;
    }

    if (thermo.thermalStress())
    {
        const scalarField threeK
        (
            thermo.planeStress()
          ? eval(E/(1 - nu))
          : eval(E/(1 - 2*nu))
        );

        const scalarField& alphav = thermo.alphav(patchi);

        gradient() +=
            n*threeK*alphav*thermo.T().boundaryField()[patchi]/D;
    }

    fixedGradientFvPatchVectorField::updateCoeffs();
}


// ************************************************************************* //
