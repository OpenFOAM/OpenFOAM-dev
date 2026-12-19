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

#include "NutkWallFunctionFvPatchScalarField.H"
#include "momentumTransportModel.H"

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class WallFunction>
Foam::tmp<Foam::scalarField>
Foam::NutkWallFunctionFvPatchScalarField<WallFunction>::nut() const
{
    const label patchi = this->patch().index();

    const momentumTransportModel& turbModel =
        this->db().template lookupType<momentumTransportModel>
        (this->internalField().group());

    const scalarField& y = turbModel.yb()[patchi];
    const tmp<volScalarField> tk = turbModel.k();
    const volScalarField& k = tk();
    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    const scalar Cmu25 = pow025(this->Cmu_);

    tmp<scalarField> tnutw(new scalarField(this->patch().size(), 0.0));
    scalarField& nutw = tnutw.ref();

    this->wallFunction_.update();

    forAll(nutw, facei)
    {
        const label celli = this->patch().faceCells()[facei];

        const scalar ry0 = Cmu25*sqrt(k[celli])/nuw[facei];
        const scalar yPlus = ry0*y[facei];
        const scalar E = this->wallFunction_.E(ry0, facei);
        const scalar yPlusLam = this->wallFunction_.yPlusLam(yPlus, E);

        if (yPlus > yPlusLam)
        {
            nutw[facei] =
                nuw[facei]*(yPlus/this->wallFunction_.uPlus(yPlus, E) - 1);
        }

        if (debug)
        {
            Info<< "yPlus = " << yPlus
                << ", E = " << E
                << ", yPlusLam " << yPlusLam
                << ", nutw = " << nutw[facei]
                << endl;
        }
    }

    return tnutw;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class WallFunction>
Foam::NutkWallFunctionFvPatchScalarField<WallFunction>::
NutkWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const dictionary& dict
)
:
    NutWallFunctionFvPatchScalarField<WallFunction>(p, iF, dict)
{}


template<class WallFunction>
Foam::NutkWallFunctionFvPatchScalarField<WallFunction>::
NutkWallFunctionFvPatchScalarField
(
    const NutkWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    NutWallFunctionFvPatchScalarField<WallFunction>(ptf, p, iF, mapper)
{}


template<class WallFunction>
Foam::NutkWallFunctionFvPatchScalarField<WallFunction>::
NutkWallFunctionFvPatchScalarField
(
    const NutkWallFunctionFvPatchScalarField& ptf,
    const DimensionedField<scalar, fvMesh>& iF
)
:
    NutWallFunctionFvPatchScalarField<WallFunction>(ptf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class WallFunction>
Foam::tmp<Foam::scalarField>
Foam::NutkWallFunctionFvPatchScalarField<WallFunction>::yPlus() const
{
    const label patchi = this->patch().index();

    const momentumTransportModel& turbModel =
        this->db().template lookupType<momentumTransportModel>
        (this->internalField().group());

    const scalarField& y = turbModel.yb()[patchi];

    const tmp<volScalarField> tk = turbModel.k();
    const volScalarField& k = tk();
    tmp<scalarField> kwc = k.boundaryField()[patchi].patchInternalField();
    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    return pow025(this->Cmu_)*y*sqrt(kwc)/nuw;
}


// ************************************************************************* //
