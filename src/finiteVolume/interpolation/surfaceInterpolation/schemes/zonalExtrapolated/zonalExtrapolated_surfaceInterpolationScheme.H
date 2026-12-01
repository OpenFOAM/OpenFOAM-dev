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
    Foam::zonalExtrapolated

Description
    Zonal discretisation scheme which interpolates the given \c VolField to the
    mesh faces using a default scheme and then extrapolates the adjacent cell
    value onto the given set of \c faceZones.

    This can be useful in cases with porosity or stationary phases in ensuring
    that certain quantities are interpolated in such a way as to give a
    specific value to the faces at the boundary of the porous zone. Typically,
    in order to minimise numerical disturbance at these transitions, the value
    from within the porous part is extrapolated to these faces.

Usage
    Example, setting the default scheme to \c linear and extrapolating from
    behind to \c faceZone \c fz1 and from in front to \c faceZone \c fz2:
    \verbatim
    default Gauss zonalExtrapolated linear
    {
        fz1     behind;
        fz2     ahead;
    };
    \endverbatim

SourceFiles
    zonalExtrapolated_surfaceInterpolationScheme.C

\*---------------------------------------------------------------------------*/

#ifndef zonalExtrapolated_surfaceInterpolationScheme_H
#define zonalExtrapolated_surfaceInterpolationScheme_H

#include "surfaceInterpolationScheme.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class zonalExtrapolated Declaration
\*---------------------------------------------------------------------------*/

template<class Type>
class zonalExtrapolated
:
    public surfaceInterpolationScheme<Type>
{
    // Private Data

        //- The base interpolation scheme
        tmp<surfaceInterpolationScheme<Type>> tScheme_;

        //- List of zone index and side from which to extrapolate
        const List<Tuple2<label, bool>> zoneSides_;


    // Private Member Functions

        //- Read the zone sides
        List<Tuple2<label, bool>> readZoneSides
        (
            const fvMesh& mesh,
            Istream& schemeData
        ) const;


public:

    //- Runtime type information
    TypeName("zonalExtrapolated");


    // Constructors

        //- Construct from mesh, faceFlux and Istream
        zonalExtrapolated
        (
            const fvMesh& mesh,
            const surfaceScalarField& faceFlux,
            Istream& schemeData
        );

        //- Construct from mesh and Istream
        zonalExtrapolated(const fvMesh& mesh, Istream& schemeData);

        //- Disallow default bitwise copy construction
        zonalExtrapolated(const zonalExtrapolated&) = delete;


    // Member Functions

        //- Return the interpolation weighting factors
        tmp<surfaceScalarField> weights(const VolField<Type>& vf) const;

        //- Return true if this scheme uses an explicit correction
        virtual bool corrected() const;

        //- Return the explicit correction to the face-interpolate
        //  set to zero on the near-boundary faces where upwind is applied
        virtual tmp<SurfaceField<Type>>
        correction(const VolField<Type>& vf) const;


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const zonalExtrapolated&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
