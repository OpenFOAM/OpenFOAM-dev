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
    Foam::pointMeshMovers::vem::elasticity

Description
    Matrix-free first-order virtual element operator for mesh motion.

    Each cell contributes on its owning processor. Shared vertices carry
    the assembled operator action on every copy, but contribute to global
    dot products only on the master copy. All trial geometry is local to
    the mover until the final displacement is accepted.

SourceFiles
    vemElasticity.C

\*---------------------------------------------------------------------------*/

#ifndef vemElasticity_H
#define vemElasticity_H

#include "polyMesh.H"
#include "PackedBoolList.H"
#include "vector2D.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace pointMeshMovers
{
namespace vem
{

//- Elasticity, mesh quality and linear solver controls
struct controls
{
    scalar nu;
    scalar stabilization;
    scalar sizePower;
    scalar wallBoost;
    scalar wallRange;
    scalar maxStiffness;
    scalar tolerance;
    scalar minVolumeRatio;
    scalar thicknessTolerance;
    label maxIter;
    label maxCuts;
    bool reject;
    labelList wallFaces;

    controls(const polyMesh&, const dictionary&);
};


//- Verified cell geometry reused for the next load increment
struct cellGeometry
{
    scalarField volumes;
    vectorField centres;

    explicit cellGeometry(const label size)
    :
        volumes(size),
        centres(size)
    {}
};


/*---------------------------------------------------------------------------*\
                         Class elasticity Declaration
\*---------------------------------------------------------------------------*/

class elasticity
{
    // Private Data

        //- Projection data in cell point order
        struct element
        {
            vectorField gradients;
            vectorField offsets;
            scalar muV;
            scalar lambdaV;
            scalar alpha;
        };

        const polyMesh& mesh_;
        const controls& controls_;
        const labelListList& cellPoints_;
        const PackedBoolList master_;
        const label nCells_;
        const bool hasWalls_;

        List<element> elements_;
        scalarField diagonal_;
        cellGeometry reference_;
        scalarField initialHeights_;


    // Private Member Functions

        //- Calculate local geometry. No collective inside this function.
        bool geometry(const pointField&, cellGeometry&) const;

        //- Normal distance to the opposite layer face, with a centre fallback
        scalar height(const label, const pointField&, const vectorField&) const;

        //- Shortest paths over cell centres, including processor faces
        scalarField wallDistance(const pointField&, const vectorField&) const;

        //- Assemble local projection data and the shared diagonal
        void assemble
        (
            const pointField&,
            const scalarField&,
            const vectorField&
        );

        //- Accumulate the operator action at every vertex
        void apply(const vectorField&, vectorField&) const;

        //- Apply diagonal scaling and reduce both residual products together
        vector2D precondition(const vectorField&, vectorField&) const;


public:

    // Constructors

        //- Construct on the reference mesh
        elasticity(const polyMesh&, const controls&, const pointField&);


    // Member Functions

        //- True for exactly one copy of a shared point
        bool master(const label pointi) const
        {
            return master_[pointi];
        }

        //- Initial geometry for each new trial
        const cellGeometry& reference() const
        {
            return reference_;
        }

        //- Update trial geometry and return a common decision on all ranks
        bool valid(const pointField&, cellGeometry&, const bool report) const;

        //- Solve for a displacement increment with prescribed point values
        bool solve
        (
            const pointField&,
            const cellGeometry&,
            const boolList&,
            vectorField&
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace vem
} // End namespace pointMeshMovers
} // End namespace Foam

#endif

// ************************************************************************* //
