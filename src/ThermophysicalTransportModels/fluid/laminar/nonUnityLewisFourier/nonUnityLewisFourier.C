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

#include "nonUnityLewisFourier.H"
#include "fviDiv.H"
#include "fviLaplacian.H"
#include "fvcSnGrad.H"
#include "fvmSup.H"
#include "surfaceInterpolate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace laminarThermophysicalTransportModels
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class laminarThermophysicalTransportModel>
nonUnityLewisFourier<laminarThermophysicalTransportModel>::
nonUnityLewisFourier
(
    const momentumTransportModel& momentumTransport,
    const thermoModel& thermo,
    const word& type
)
:
    LewisFourier<laminarThermophysicalTransportModel>
    (
        type,
        momentumTransport,
        thermo
    ),

    Le_("Le", dimless, this->typeDict(type))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class laminarThermophysicalTransportModel>
bool
nonUnityLewisFourier<laminarThermophysicalTransportModel>::read()
{
    if (LewisFourier<laminarThermophysicalTransportModel>::read())
    {
        Le_.read(this->typeDict());
        return true;
    }
    else
    {
        return false;
    }
}


template<class laminarThermophysicalTransportModel>
tmp<surfaceScalarField>
nonUnityLewisFourier<laminarThermophysicalTransportModel>::q() const
{
    tmp<surfaceScalarField> tmpq
    (
        surfaceScalarField::New
        (
            IOobject::groupName
            (
                "q",
                this->thermo().phaseName()
            ),
           -fvc::interpolate(this->alpha()*this->kappaEff())
           *fvc::snGrad(this->thermo().T())
        )
    );

    const PtrList<volScalarField>& Y = this->thermo().Y();

    if (Y.size())
    {
        const volScalarField& p = this->thermo().p();
        const volScalarField& T = this->thermo().T();

        surfaceScalarField hGradY
        (
            surfaceScalarField::New
            (
                "hGradY",
                Y[0].mesh(),
                dimensionedScalar
                (
                    dimensions::specificEnergy/dimensions::length,
                    0
                )
            )
        );

        forAll(Y, i)
        {
            const volScalarField hi(this->thermo().hsi(i, p, T));

            hGradY += fvc::interpolate(hi)*fvc::snGrad(Y[i]);
        }

        tmpq.ref() -= fvc::interpolate(this->alpha()*DEff(Y[0]))*hGradY;
    }

    return tmpq;
}


template<class laminarThermophysicalTransportModel>
tmp<scalarField>
nonUnityLewisFourier<laminarThermophysicalTransportModel>::q
(
    const label patchi
) const
{
    tmp<scalarField> tmpq
    (
      - (
            this->alpha().boundaryField()[patchi]
           *this->kappaEff(patchi)
           *this->thermo().T().boundaryField()[patchi].snGrad()
        )
    );

    const PtrList<volScalarField>& Y = this->thermo().Y();

    if (Y.size())
    {
        const fvPatchScalarField& p =
            this->thermo().p().boundaryField()[patchi];

        const fvPatchScalarField& T =
            this->thermo().T().boundaryField()[patchi];

        scalarField hGradY(tmpq->size(), scalar(0));

        forAll(Y, i)
        {
            const scalarField hi(this->thermo().hsi(i, p, T));

            hGradY += hi*Y[i].boundaryField()[patchi].snGrad();
        }

        tmpq.ref() -=
            this->alpha().boundaryField()[patchi]*DEff(Y[0], patchi)*hGradY;
    }

    return tmpq;
}


template<class laminarThermophysicalTransportModel>
tmp<fvScalarMatrix>
nonUnityLewisFourier<laminarThermophysicalTransportModel>::divq
(
    volScalarField& he
) const
{
    tmp<fvScalarMatrix> tmpDivq
    (
        fvm::Su
        (
            -fvi::laplacian(this->alpha()*this->kappaEff(), this->thermo().T()),
            he
        )
    );

    tmpDivq.ref() -=
        fvm::laplacianCorrection(this->alpha()*this->alphaEff(), he);

    const PtrList<volScalarField>& Y = this->thermo().Y();

    if (Y.size())
    {
        surfaceScalarField hGradY
        (
            surfaceScalarField::New
            (
                "hGradY",
                he.mesh(),
                dimensionedScalar(he.dimensions()/dimensions::length, 0)
            )
        );

        forAll(Y, i)
        {
            const volScalarField hi
            (
                this->thermo().hsi(i, this->thermo().p(), this->thermo().T())
            );

            hGradY += fvc::interpolate(hi)*fvc::snGrad(Y[i]);
        }

        tmpDivq.ref() -= fvi::div
        (
            fvc::interpolate(this->alpha()*DEff(Y[0]))*hGradY*he.mesh().magSf()
        );
    }

    return tmpDivq;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace laminarThermophysicalTransportModels
} // End namespace Foam

// ************************************************************************* //
