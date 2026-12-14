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

#include "LewisFourier.H"
#include "fvmLaplacian.H"
#include "fvcSnGrad.H"
#include "surfaceInterpolate.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace laminarThermophysicalTransportModels
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicThermophysicalTransportModel>
LewisFourier<BasicThermophysicalTransportModel>::LewisFourier
(
    const momentumTransportModel& momentumTransport,
    const thermoModel& thermo
)
:
    LewisFourier
    (
        typeName,
        momentumTransport,
        thermo
    )
{}


template<class BasicThermophysicalTransportModel>
LewisFourier<BasicThermophysicalTransportModel>::LewisFourier
(
    const word& type,
    const momentumTransportModel& momentumTransport,
    const thermoModel& thermo
)
:
    laminarThermophysicalTransportModel<BasicThermophysicalTransportModel>
    (
        type,
        momentumTransport,
        thermo
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicThermophysicalTransportModel>
bool LewisFourier<BasicThermophysicalTransportModel>::read()
{
    return true;
}


template<class BasicThermophysicalTransportModel>
tmp<surfaceScalarField> LewisFourier<BasicThermophysicalTransportModel>::j
(
    const volScalarField& Yi
) const
{
    return surfaceScalarField::New
    (
        IOobject::groupName
        (
            word("j(", Yi.name(), ')'),
            this->thermo().phaseName()
        ),
       -fvc::interpolate(this->alpha()*this->DEff(Yi))
       *fvc::snGrad(Yi)
    );
}


template<class BasicThermophysicalTransportModel>
tmp<scalarField> LewisFourier<BasicThermophysicalTransportModel>::j
(
    const volScalarField& Yi,
    const label patchi
) const
{
    return
      - (
            this->alpha().boundaryField()[patchi]
           *this->DEff(Yi, patchi)
           *Yi.boundaryField()[patchi].snGrad()
        );
}


template<class BasicThermophysicalTransportModel>
tmp<fvScalarMatrix>
LewisFourier<BasicThermophysicalTransportModel>::
divj(volScalarField& Yi) const
{
    return -fvm::laplacian(this->alpha()*this->DEff(Yi), Yi);
}


template<class BasicThermophysicalTransportModel>
void LewisFourier<BasicThermophysicalTransportModel>::predict()
{
    laminarThermophysicalTransportModel
    <
        BasicThermophysicalTransportModel
    >::predict();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace laminarThermophysicalTransportModels
} // End namespace Foam

// ************************************************************************* //
