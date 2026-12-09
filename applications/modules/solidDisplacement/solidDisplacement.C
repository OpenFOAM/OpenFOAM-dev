/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Copyright (C) 2023-2026 OpenFOAM Foundation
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

#include "solidDisplacement.H"
#include "EulerDdtScheme.H"
#include "CrankNicolsonDdtScheme.H"
#include "fviGrad.H"
#include "fvcGrad.H"
#include "fviDiv.H"
#include "fviLaplacian.H"
#include "fvmD2dt2.H"
#include "fvmLaplacian.H"
#include "fviDomainIntegrate.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solvers
{
    defineTypeNameAndDebug(solidDisplacement, 0);
    addToRunTimeSelectionTable(solver, solidDisplacement, fvMesh);
}
}


// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

bool Foam::solvers::solidDisplacement::dependenciesModified() const
{
    return solid::dependenciesModified() || mesh.solution().modified();
}


bool Foam::solvers::solidDisplacement::read()
{
    solid::read();

    nCorr = pimple.dict().lookupOrDefault<int>("nCorrectors", 1);

    convergenceTolerance = pimple.dict().lookupOrDefault<scalar>
    (
        largeDeformation ? U_().name() : D_.name(), 0
    );

    compactNormalStress =
        pimple.dict().lookupOrDefault("compactNormalStress", false);
    accFac = pimple.dict().lookupOrDefault<scalar>("accelerationFactor", 1);

    return true;
}


Foam::dimensionedScalar Foam::solvers::solidDisplacement::dt() const
{
    return
    (
        CrankNicolson_
      ? 0.5*runTime.deltaT()
      : runTime.deltaT()
    );
}


void Foam::solvers::solidDisplacement::pressureCorrectorD()
{
    volVectorField& D(D_);

    const volScalarField& rho = thermo_.rho();

    int iCorr = 0;
    scalar initialResidual = 0;

    do
    {
        {
            fvVectorMatrix DEqn
            (
                fvm::d2dt2(rho, D)
             ==
                fvm::laplacian(DD, D)
              + divSigmaExp
              + rho*fvModels().d2dt2(D)
            );

            if (thermo.thermalStress())
            {
                DEqn += fvi::grad(threeKalpha*T);
            }

            fvConstraints().constrain(DEqn);

            initialResidual = DEqn.solve().max().initialResidual();

            // For steady-state optionally accelerate the solution
            // by over-relaxing the displacement
            if (mesh.schemes().steady() && accFac > 1)
            {
                D += (accFac - 1)*(D - D.oldTime());
            }

            if (!compactNormalStress)
            {
                divSigmaExp = fvi::div(DEqn.flux());
            }
        }

        const volTensorField gradD(fvc::grad(D));
        sigmaD = mu*twoSymm(gradD) + (lambda*I)*tr(gradD);

        if (compactNormalStress)
        {
            divSigmaExp = fvi::div(sigmaD - DD*gradD, "div(sigmaD)");
        }
        else
        {
            divSigmaExp += fvi::div(sigmaD);
        }

    } while (initialResidual > convergenceTolerance && ++iCorr < nCorr);
}


void Foam::solvers::solidDisplacement::pressureCorrectorU()
{
    volVectorField& D(D_);
    volVectorField& U(U_.ref());
    volSymmTensorField& sigmaU = sigmaU_.ref();

    const volScalarField& rho = thermo_.rho();

    int iCorr = 0;
    scalar initialResidual = 0;

    const dimensionedScalar dt = this->dt();

    // Add the old-time part of the stress
    // for Crank-Nicolson time discretisation
    if (CrankNicolson_)
    {
        sigmaD = sigmaD.oldTime() + sigmaU.oldTime();
    }

    const volScalarField DU("DU", dt*DD);

    do
    {
        fvVectorMatrix UEqn
        (
            (
                CrankNicolson_
              ? fv::EulerDdtScheme<vector>(mesh).fvmDdt(rho, U)
              : fvm::ddt(rho, U)
            )
         ==
            fvm::laplacian(DU, U)
          + divSigmaExp
          + fvi::div(sigmaU + sigmaD)
          + rho*fvModels().source(U)
        );

        if (thermo.thermalStress())
        {
            UEqn += fvi::grad(threeKalpha*T);
        }

        fvConstraints().constrain(UEqn);

        initialResidual = UEqn.solve().max().initialResidual();

        divSigmaExp = fvi::div(UEqn.flux());

        const volTensorField gradU(fvc::grad(U));
        sigmaU = dt*(mu*twoSymm(gradU) + (lambda*I)*tr(gradU));

    } while (initialResidual > convergenceTolerance && ++iCorr < nCorr);

    if (CrankNicolson_)
    {
        D = D.oldTime() + dt*(U + U.oldTime());
        sigmaD += sigmaU;
    }
    else
    {
        D = D.oldTime() + dt*U;
        sigmaD = sigmaD.oldTime() + sigmaU;
    }

    if (mesh.schemes().steady())
    {
        const dimensionedScalar kineticPower = fvi::domainIntegrate
        (
            fv::EulerDdtScheme<vector>(mesh).fviDdt(rho, U) & U()
        );

        Info<< "kineticPower = " << kineticPower.value() << "\n" << endl;

        if (kineticPower.value() < -small)
        {
            Info<< "Resetting U to 0 for steady-state" << endl;
            U == Zero;
            divSigmaExp = Zero;
            sigmaU = Zero;
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solvers::solidDisplacement::solidDisplacement(fvMesh& mesh)
:
    solid
    (
        mesh,
        autoPtr<solidThermo>(new solidDisplacementThermo(mesh))
    ),

    thermo_(refCast<solidDisplacementThermo>(solid::thermo_)),

    largeDeformation
    (
        pimple.dict().lookupOrDefault("largeDeformation", false)
    ),

    compactNormalStress
    (
        pimple.dict().lookupOrDefault("compactNormalStress", false)
    ),

    D_
    (
        IOobject
        (
            "D",
            runTime.name(),
            mesh,
            largeDeformation ? IOobject::READ_IF_PRESENT : IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedVector(dimensions::length, Zero)
    ),

    U_
    (
        largeDeformation
      ? new volVectorField
        (
            IOobject
            (
                "U",
                runTime.name(),
                mesh,
                IOobject::MUST_READ,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensions::velocity
        )
      : nullptr
    ),

    CrankNicolson_
    (
        largeDeformation
      ? word(mesh.schemes().ddt("U"))
     == fv::CrankNicolsonDdtScheme<vector>::typeName
      : false
    ),

    E(thermo_.E()),
    nu(thermo_.nu()),

    mu(E/(2*(1 + nu))),

    lambda
    (
        thermo_.planeStress()
      ? eval(nu*E/((1 + nu)*(1 - nu)))
      : eval(nu*E/((1 + nu)*(1 - 2*nu)))
    ),

    DD("DD", 2*mu + lambda),

    threeK
    (
        thermo_.planeStress()
      ? eval(E/(1 - nu))
      : eval(E/(1 - 2*nu))
    ),

    threeKalpha("threeKalpha", threeK*thermo_.alphav()),

    sigmaD
    (
        IOobject
        (
            "sigmaD",
            runTime.name(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mu*twoSymm(fvc::grad(D_)) + lambda*(I*tr(fvc::grad(D_)))
    ),

    sigmaU_
    (
        largeDeformation
      ? new volSymmTensorField
        (
            IOobject
            (
                "sigmaU",
                runTime.name(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            dt()*(mu*twoSymm(fvc::grad(U_())) + (lambda*I)*tr(fvc::grad(U_())))
        )
      : nullptr
    ),

    divSigmaExp
    (
        IOobject
        (
            "divSigmaExp",
            runTime.name(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        largeDeformation
      ? eval(-dt()*fvi::laplacian(DD, U_()))
      : eval
        (
            fvi::div(sigmaD)
          - (
                compactNormalStress
              ? fvi::div(DD*fvc::grad(D_), "div(sigmaD)")
              : fvi::laplacian(DD, D_)
          )
        )
    ),

    thermo(thermo_),
    D(D_)
{
    mesh.schemes().setFluxRequired(D.name());

    if (largeDeformation)
    {
        mesh.schemes().setFluxRequired(U_().name());
    }

    // Read the controls
    read();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::solvers::solidDisplacement::~solidDisplacement()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::solvers::solidDisplacement::prePredictor()
{
    if (thermo.thermalStress())
    {
        solid::prePredictor();
    }
}


void Foam::solvers::solidDisplacement::thermophysicalPredictor()
{
    if (thermo.thermalStress())
    {
        solid::thermophysicalPredictor();
    }
}


void Foam::solvers::solidDisplacement::pressureCorrector()
{
    if (largeDeformation)
    {
        pressureCorrectorU();
    }
    else
    {
        pressureCorrectorD();
    }
}


void Foam::solvers::solidDisplacement::thermophysicalTransportCorrector()
{
    if (thermo.thermalStress())
    {
        solid::thermophysicalTransportCorrector();
    }
}


void Foam::solvers::solidDisplacement::postSolve()
{
    if (runTime.writeTime())
    {
        volSymmTensorField sigma
        (
            IOobject
            (
                "sigma",
                runTime.name(),
                mesh
            ),
            sigmaD
        );

        if (thermo.thermalStress())
        {
            sigma = sigma - I*(threeKalpha*thermo.T());
        }

        // For planeStress set the normal component of sigma to 0
        if (thermo_.planeStress())
        {
            sigma.replace
            (
                thermo.planeStressCmpt(),
                dimensionedScalar(sigma.dimensions(), 0)
            );
        }

        volScalarField sigmaEq
        (
            IOobject
            (
                "sigmaEq",
                runTime.name(),
                mesh
            ),
            sqrt((3.0/2.0)*magSqr(dev(sigma)))
        );

        sigma.write();
        sigmaEq.write();
    }
}


// ************************************************************************* //
