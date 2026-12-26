/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | SPDX-License-Identifier: GPL-3.0-or-later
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

Class
    Foam::pointMeshMovers::vemDisplacement

Description
    Point displacement from a first-order virtual element discretisation of
    incremental linear elasticity on a fixed, three-dimensional mesh.

    Prescribe total pointDisplacement relative to points0. Each candidate
    motion is checked before moving the mesh. Invalid trial meshes are
    discarded and the load is reapplied in smaller increments.
    Processor patches share point degrees of freedom. Prescribed patch
    values and unconstrained calculated points are supported. Physical
    cyclic and other coupled patch constraints are not implemented.

Usage
    \verbatim
    mover
    {
        type            vemDisplacement;
        libs            ("libpointMeshMovers.so");

        poisson         0.3;
        stabilization   1;
        maxCuts         6;
    }
    \endverbatim

SourceFiles
    vemDisplacement_pointMeshMover.C

\*---------------------------------------------------------------------------*/

#ifndef vemDisplacement_pointMeshMover_H
#define vemDisplacement_pointMeshMover_H

#include "displacement_pointMeshMover.H"
#include "vemElasticity.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace pointMeshMovers
{

/*---------------------------------------------------------------------------*\
                      Class vemDisplacement Declaration
\*---------------------------------------------------------------------------*/

class vemDisplacement
:
    public displacement
{
    // Private Data

        //- Material, solver and mesh quality controls
        const vem::controls options_;

        //- Optional patch constrained to rotate about a fixed axis
        const label rotationPatch_;
        const vector axis_;
        const point origin_;

        //- Maximum rotation per increment in degrees
        const scalar maxAngle_;

        //- Minimum number of load increments
        const label initialSteps_;

        //- Reference length for geometric tolerances
        const scalar length_;

        //- Points with a prescribed displacement
        boolList fixed_;

        //- Rotating patch membership on all copies of a shared point
        boolList rotating_;

        //- Virtual element operator on the original cell connectivity
        vem::elasticity elasticity_;


    // Private Member Functions

        //- Check the rigid modes of each connected cell region
        void checkConstraints() const;

        //- Rotate a reference point by an angle in radians
        point rotated(const point&, const scalar) const;

        //- Return the signed shortest rotation to the target configuration
        scalar angle(const pointField&) const;

        //- Evaluate the prescribed displacements and check shared points
        pointField targetPoints();

        //- Apply the complete load in the specified number of increments
        bool tryMotion
        (
            const pointField& target,
            const scalar theta,
            const label nSteps,
            pointField& trial
        );


public:

    //- Runtime type information
    TypeName("vemDisplacement");


    // Constructors

        //- Construct from mesh and dictionary
        vemDisplacement(const polyMesh&, const dictionary&);

        //- Disallow default bitwise copy construction
        vemDisplacement(const vemDisplacement&) = delete;


    // Member Functions

        //- Return point locations for the current boundary displacement
        virtual tmp<pointField> newPoints() override;


        //- Reject changes that invalidate the reference cell addressing
        virtual void topoChange(const polyTopoChangeMap&) override;

        //- Reject redistribution of an active mover
        virtual void distribute(const polyDistributionMap&) override;


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const vemDisplacement&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace pointMeshMovers
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
