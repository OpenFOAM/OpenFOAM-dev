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

#include "porousEquilibriumVelocity.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(porousEquilibriumVelocity, 0);
    addToRunTimeSelectionTable
    (
        fvConstraint,
        porousEquilibriumVelocity,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fv::porousEquilibriumVelocity::porousEquilibriumVelocity
(
    const word& name,
    const word& modelType,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    fvConstraint(name, modelType, mesh, dict),
    fluid_(mesh().lookupObject<phaseSystem>(phaseSystem::propertiesName)),
    zone_(mesh, dict)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::wordList Foam::fv::porousEquilibriumVelocity::constrainedFields() const
{
    wordList result(fluid_.movingPhases().size());

    forAll(fluid_.movingPhases(), movingPhasei)
    {
        result[movingPhasei] =
            fluid_.movingPhases()[movingPhasei].URef().name();
    }

    return result;
}


bool Foam::fv::porousEquilibriumVelocity::constrainsField
(
    const word& fieldName
) const
{
    const word phaseName = IOobject::group(fieldName);

    if (!fluid_.phases().found(phaseName)) return false;

    const phaseModel& phase = fluid_.phases()[phaseName];

    if (phase.stationary()) return false;

    return phase.URef().name() == fieldName;
}


bool Foam::fv::porousEquilibriumVelocity::constrain
(
    fvMatrix<vector>& UEqn,
    const word& fieldName
) const
{
    const phaseModel& phase = fluid_.phases()[UEqn.psi().group()];
    const fvMatrix<vector> ddtU
    (
        fvm::ddt(phase.alpha(), phase.rho(), phase.URef())
    );
    const volScalarField A(UEqn.A());
    const volVectorField H(UEqn.H());

    forAll(zone_.zone(), i)
    {
        const label celli = zone_.zone()[i];
        const scalar V = mesh().V()[celli];
        UEqn.diag()[celli] += ddtU.diag()[celli] - V*A[celli];
        UEqn.source()[celli] += ddtU.source()[celli] - V*H[celli];
    }

    return true;
}


bool Foam::fv::porousEquilibriumVelocity::movePoints()
{
    return true;
}


void Foam::fv::porousEquilibriumVelocity::topoChange
(
    const polyTopoChangeMap&
)
{}


void Foam::fv::porousEquilibriumVelocity::mapMesh
(
    const polyMeshMap&
)
{}


void Foam::fv::porousEquilibriumVelocity::distribute
(
    const polyDistributionMap&
)
{}


// ************************************************************************* //
