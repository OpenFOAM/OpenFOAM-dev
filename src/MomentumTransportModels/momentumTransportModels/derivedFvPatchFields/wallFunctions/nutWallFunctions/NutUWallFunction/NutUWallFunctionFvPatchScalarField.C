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

#include "NutUWallFunctionFvPatchScalarField.H"
#include "momentumTransportModel.H"

// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class WallFunction>
Foam::tmp<Foam::scalarField>
Foam::NutUWallFunctionFvPatchScalarField<WallFunction>::yPlus
(
    const scalarField& magUp
) const
{
    const label patchi = this->patch().index();

    const momentumTransportModel& turbModel =
        this->db().template lookupType<momentumTransportModel>
        (this->internalField().group());

    const scalarField& y = turbModel.yb()[patchi];
    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    tmp<scalarField> tyPlus(new scalarField(this->patch().size(), 0.0));
    scalarField& yPlus = tyPlus.ref();

    forAll(yPlus, facei)
    {
        const scalar Re = magUp[facei]*y[facei]/nuw[facei];

        int iter = 0;
        scalar yp = this->wallFunction_.smoothWallFunction::yPlusLam();
        scalar yPlusLast = yp;

        do
        {
            yPlusLast = yp;

            const scalar ry0 = yp/y[facei];
            const scalar E = this->wallFunction_.E(ry0, facei);
            const scalar yPlusLam = this->wallFunction_.yPlusLam(yp, E);

            if (yp > yPlusLam)
            {
                const scalar yPlusUplusPrime =
                    this->wallFunction_.yPlusUplusPrime(yp, ry0, facei);

                yp =(Re + yp*yPlusUplusPrime)
                   /(this->wallFunction_.uPlus(yp, E) + yPlusUplusPrime);
            }
            else
            {
                yp = sqrt(Re);
            }
        } while(mag(yp - yPlusLast) > 1e-4 && ++iter < 20);

        yPlus[facei] = yp;
    }

    return tyPlus;
}


template<class WallFunction>
Foam::tmp<Foam::scalarField>
Foam::NutUWallFunctionFvPatchScalarField<WallFunction>::nut() const
{
    const label patchi = this->patch().index();

    const momentumTransportModel& turbModel =
        this->db().template lookupType<momentumTransportModel>
        (this->internalField().group());

    const scalarField& y = turbModel.yb()[patchi];
    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    const fvPatchVectorField& Uw = turbModel.U().boundaryField()[patchi];
    const scalarField magUp(mag(Uw.patchInternalField() - Uw));

    const scalarField yPlus(this->yPlus(magUp));

    tmp<scalarField> tnutw(new scalarField(this->patch().size(), 0.0));
    scalarField& nutw = tnutw.ref();

    forAll(yPlus, facei)
    {
        const scalar Re = magUp[facei]*y[facei]/nuw[facei];

        if (sqr(yPlus[facei]) > Re)
        {
            nutw[facei] = nuw[facei]*(sqr(yPlus[facei])/Re - 1);
        }
        else
        {
            nutw[facei] = 0;
        }
    }

    return tnutw;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class WallFunction>
Foam::NutUWallFunctionFvPatchScalarField<WallFunction>::
NutUWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const dictionary& dict
)
:
    NutWallFunctionFvPatchScalarField<WallFunction>(p, iF, dict)
{}


template<class WallFunction>
Foam::NutUWallFunctionFvPatchScalarField<WallFunction>::
NutUWallFunctionFvPatchScalarField
(
    const NutUWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    NutWallFunctionFvPatchScalarField<WallFunction>(ptf, p, iF, mapper)
{}


template<class WallFunction>
Foam::NutUWallFunctionFvPatchScalarField<WallFunction>::
NutUWallFunctionFvPatchScalarField
(
    const NutUWallFunctionFvPatchScalarField& ptf,
    const DimensionedField<scalar, fvMesh>& iF
)
:
    NutWallFunctionFvPatchScalarField<WallFunction>(ptf, iF)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class WallFunction>
Foam::tmp<Foam::scalarField>
Foam::NutUWallFunctionFvPatchScalarField<WallFunction>::yPlus() const
{
    const label patchi = this->patch().index();

    const momentumTransportModel& turbModel =
        this->db().template lookupType<momentumTransportModel>
        (this->internalField().group());

    const fvPatchVectorField& Uw = turbModel.U().boundaryField()[patchi];
    const scalarField magUp(mag(Uw.patchInternalField() - Uw));

    return yPlus(magUp);
}


// ************************************************************************* //
