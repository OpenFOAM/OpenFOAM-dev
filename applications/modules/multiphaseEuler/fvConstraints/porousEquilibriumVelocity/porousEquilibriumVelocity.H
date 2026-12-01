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

Class
    Foam::fv::porousEquilibriumVelocity

Description
    Constraint which enforces the porous equilibrium limit on the velocity of
    the moving phases. This only makes sense in regions where a stationary
    phase porous media is present. The constraint greatly lessens numerical
    artefacts at the boundary of the porous region.

    The constraint works simply by reducing the effect of the momentum equation
    to zero in the region of interest. At the point at which this constraint is
    applied, the momentum equation has been constructed for intra-phase
    transport effects only, and without the pressure gradient. So removing
    these effects means the solver then only considers what is added later;
    i.e., the inter-phase forces, and the pressure force. This results in the
    solver reproducing an equilibrium between these later-added effects.

Usage
    Example usage:
    \verbatim
    porousEquilibriumVelocity1
    {
        type            porousEquilibriumVelocity;
        libs            ("libmultiphaseEulerFvConstraints.so");
        cellZone        porous;
    }
    \endverbatim

    Note that for good reproduction of the velocity field near the boundary of
    the porous media it is also necessary to correct interpolation to faces at
    the surface of the porous zone. This can be done in \c fvSchemes as
    follows:
    \verbatim
    laplacianSchemes
    {
        default         Gauss zonalExtrapolated linear
        {
            porousSurface behind; // <-- assumes face zone 'porousSurface' is
                                  // defined around the porous zone and is
                                  // oriented such that its face normals point
                                  // out of the zone
        } corrected;
    }

    interpolationSchemes
    {
        default         zonalExtrapolated linear
        {
            porousSurface behind; // <-- (as above)
        };
    }
    \endverbatim

SourceFiles
    porousEquilibriumVelocity.C

\*---------------------------------------------------------------------------*/

#ifndef porousEquilibriumVelocity_H
#define porousEquilibriumVelocity_H

#include "fvConstraint.H"
#include "phaseSystem.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fv
{

/*---------------------------------------------------------------------------*\
                  Class porousEquilibriumVelocity Declaration
\*---------------------------------------------------------------------------*/

class porousEquilibriumVelocity
:
    public fvConstraint
{
    // Private Data

        //- Phase system
        const phaseSystem& fluid_;

        //- Zone in which to apply the constraint
        const generatedCellZone zone_;


public:

    //- Runtime type information
    TypeName("porousEquilibriumVelocity");


    // Constructors

        //- Construct from components
        porousEquilibriumVelocity
        (
            const word& name,
            const word& modelType,
            const fvMesh& mesh,
            const dictionary& dict
        );

        //- Disallow default bitwise copy construction
        porousEquilibriumVelocity
        (
            const porousEquilibriumVelocity&
        ) = delete;


    //- Destructor
    virtual ~porousEquilibriumVelocity()
    {}


    // Member Functions

        //- Return the list of fields constrained
        virtual wordList constrainedFields() const;

        //- Return true if the given field is constrained
        virtual bool constrainsField(const word& fieldName) const;

        //- Apply constraint to the momentum equation
        virtual bool constrain
        (
            fvMatrix<vector>& UEqn,
            const word& fieldName
        ) const;

        //- Update for mesh motion
        virtual bool movePoints();

        //- Update topology using the given map
        virtual void topoChange(const polyTopoChangeMap&);

        //- Update from another mesh using the given map
        virtual void mapMesh(const polyMeshMap&);

        //- Redistribute or update using the given distribution map
        virtual void distribute(const polyDistributionMap&);


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const porousEquilibriumVelocity&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fv
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
