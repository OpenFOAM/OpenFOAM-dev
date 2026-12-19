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

#include "radiationCoupledBase.H"
#include "opaqueSolid.H"
#include "absorptionEmissionModel.H"
#include "mappedFvPatchBaseBase.H"

// * * * * * * * * * * * * * Static Member Data  * * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(radiationCoupledBase, 0);
}

const Foam::NamedEnum
<
    Foam::radiationCoupledBase::emissivityMethodType,
    2
> Foam::radiationCoupledBase::emissivityMethodTypeNames_
{
    "solidRadiation",
    "lookup"
};


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::radiationCoupledBase::radiationCoupledBase
(
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const dictionary& dict
)
:
    patch_(p),
    method_(emissivityMethodTypeNames_.read(dict.lookup("emissivityMode"))),
    emissivity_
    (
        method_ == LOOKUP
      ? new FunctionalDimensionedField<scalar, fvPatch>
        (
            iF.name(),
            "emissivity",
            p,
            dimless,
            dict
        )
      : nullptr
    )
{}


Foam::radiationCoupledBase::radiationCoupledBase
(
    const radiationCoupledBase& rcb,
    const fvPatch& p,
    const DimensionedField<scalar, fvMesh>& iF,
    const fieldMapper& mapper
)
:
    patch_(p),
    method_(rcb.method_),
    emissivity_
    (
        rcb.emissivity_.valid()
      ? new FunctionalDimensionedField<scalar, fvPatch>
        (
            rcb.emissivity_(),
            p,
            mapper
        )
      : nullptr
    )
{}


Foam::radiationCoupledBase::radiationCoupledBase
(
    const radiationCoupledBase& rcb,
    const DimensionedField<scalar, fvMesh>& iF
)
:
    patch_(rcb.patch_),
    method_(rcb.method_),
    emissivity_
    (
        rcb.emissivity_.valid()
      ? new FunctionalDimensionedField<scalar, fvPatch>(rcb.emissivity_())
      : nullptr
    )
{}



// * * * * * * * * * * * * * * * * Destructor    * * * * * * * * * * * * * * //

Foam::radiationCoupledBase::~radiationCoupledBase()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::scalarField> Foam::radiationCoupledBase::emissivity() const
{
    switch (method_)
    {
        case SOLIDRADIATION:
        {
            // Get the mapper and the neighbouring mesh and patch
            const mappedFvPatchBaseBase& mapper =
                mappedFvPatchBaseBase::getMap(patch_);
            const fvMesh& nbrMesh = mapper.nbrMesh();
            const fvPatch& nbrPatch = mapper.nbrFvPatch();

            const radiationModels::opaqueSolid& radiation =
                nbrMesh.lookupObject<radiationModels::opaqueSolid>
                (
                    "radiationProperties"
                );

            // NOTE: for an opaqueSolid the absorptionEmission model returns the
            // emissivity of the surface rather than the emission coefficient
            // and the input specification MUST correspond to this.
            return
                mapper.fromNeighbour
                (
                    radiation.absorptionEmission().e()().boundaryField()
                    [
                        nbrPatch.index()
                    ]
                );
        }
        break;

        case LOOKUP:
        {
            emissivity_->update();

            // Return local value
            return emissivity_();
        }
        break;
    }

    return scalarField(0);
}


void Foam::radiationCoupledBase::map
(
    const fvPatchScalarField& ptf,
    const fieldMapper& mapper
)
{
    if (emissivity_.valid())
    {
        const radiationCoupledBase& mrptf =
            refCast<const radiationCoupledBase>(ptf);

        emissivity_->map(mrptf.emissivity_, mapper);
    }
}


void Foam::radiationCoupledBase::reset
(
    const fvPatchScalarField& ptf
)
{
    if (emissivity_.valid())
    {
        emissivity_->reset();
    }
}


void Foam::radiationCoupledBase::write(Ostream& os) const
{
    writeEntry(os, "emissivityMode", emissivityMethodTypeNames_[method_]);

    if (emissivity_.valid())
    {
        writeEntry(os, emissivity_());
    }
}


// ************************************************************************* //
