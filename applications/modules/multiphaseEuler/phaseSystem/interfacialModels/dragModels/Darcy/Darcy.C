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

#include "Darcy.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace dragModels
{
    defineTypeNameAndDebug(Darcy, 0);
    addToRunTimeSelectionTable(dragModel, Darcy, dictionary);
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::dimensionedScalar Foam::dragModels::Darcy::readD
(
    const dictionary& dict
) const
{
    const bool haveD = dict.found("d"), haveK = dict.found("k");

    if (haveD == haveK)
    {
        FatalIOErrorInFunction(dict)
            << (haveD ? "both" : "neither") << " of keywords "
            << "d " << (haveD ? "and" : "or")
            << " k defined in dictionary " << dict.name()
            << exit(FatalIOError);
    }

    return
        haveD
      ? dimensionedScalar("d", inv(dimensions::area), dict)
      : 1/dimensionedScalar("k", dimensions::area, dict);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::dragModels::Darcy::Darcy
(
    const dictionary& dict,
    const phaseInterface& interface,
    const bool registerObject
)
:
    dragModel(dict, interface, registerObject),
    interface_(interface.modelCast<dragModel, dispersedPhaseInterface>()),
    d_(readD(dict))
{
    if (!interface_.dispersed().stationary())
    {
        FatalIOErrorInFunction(dict)
            << typeName << " drag model applied to non-stationary dispersed "
            << "phase " << interface_.dispersed().name() << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::dragModels::Darcy::~Darcy()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField> Foam::dragModels::Darcy::K() const
{
    const volScalarField& alphaPorous = interface_.dispersed().alpha();

    return
        sqr(1 - alphaPorous)
       *d_
       *interface_.continuous().fluidThermo().mu();
}


Foam::tmp<Foam::surfaceScalarField> Foam::dragModels::Darcy::Kf() const
{
    const surfaceScalarField alphaPorous
    (
        fvc::interpolate(interface_.dispersed().alpha())
    );

    return
        sqr(1 - alphaPorous)
       *d_
       *fvc::interpolate(interface_.continuous().fluidThermo().mu());
}


// ************************************************************************* //
