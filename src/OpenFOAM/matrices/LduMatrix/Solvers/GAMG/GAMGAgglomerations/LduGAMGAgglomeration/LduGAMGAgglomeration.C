/*---------------------------------------------------------------------------*\\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Cineca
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

#include "LduGAMGAgglomeration.H"
#include "algebraicPairLduGAMGAgglomeration.H"
#include "polyMesh.H"
#include "dictionary.H"
#include "Time.H"

namespace Foam
{

defineTypeNameAndDebug(LduGAMGAgglomeration, 0);


LduGAMGAgglomeration::LduGAMGAgglomeration
(
    const lduMesh& mesh,
    const dictionary& controlDict
)
:
    MeshObject_type
    (
        controlDict.getOrDefault<word>
        (
            "name",
            LduGAMGAgglomeration::typeName
        ),
        mesh
    ),
    maxLevels_(50),
    updateInterval_(controlDict.getOrDefault<label>("updateInterval", 1)),
    requireUpdate_(false),
    nCellsInCoarsestLevel_
    (
        controlDict.getOrDefault<label>("nCellsInCoarsestLevel", 10)
    ),
    mesh_(mesh),
    meshInterfaces_(mesh.interfaces()),
    nCells_(maxLevels_),
    restrictAddressing_(maxLevels_),
    nFaces_(maxLevels_),
    faceRestrictAddressing_(maxLevels_),
    faceFlipMap_(maxLevels_),
    nPatchFaces_(maxLevels_),
    patchFaceRestrictAddressing_(maxLevels_),
    meshLevels_(maxLevels_)
{
    nCellsInCoarsestLevel_ =
        max(1, min(mesh.lduAddr().size()/2, nCellsInCoarsestLevel_));

    reduce(nCellsInCoarsestLevel_, minOp<label>());

    // Processor agglomeration controls (masterCoarsest strategy only)
    doProcessorAgglomerate_ = false;
    nProcessorsPerMaster_ = 0;

    const word procAgglomeratorType
    (
        controlDict.getOrDefault<word>("processorAgglomerator", "none")
    );

    if (procAgglomeratorType == "masterCoarsest")
    {
        doProcessorAgglomerate_ = true;

        nProcessorsPerMaster_ =
            controlDict.getOrDefault<label>
            (
                "nProcessorsPerMaster",
                0,
                keyType::LITERAL
            );

        const auto* ePtr =
            controlDict.findEntry("nMasters", keyType::LITERAL);

        if (ePtr)
        {
            if (nProcessorsPerMaster_ > 0)
            {
                FatalIOErrorInFunction(controlDict)
                    << "Cannot specify both \"nMasters\" and"
                    << " \"nProcessorsPerMaster\"" << exit(FatalIOError);
            }

            const label nMasters(readLabel(ePtr->stream()));

            if (nMasters <= 0)
            {
                FatalIOErrorInFunction(controlDict)
                    << "Illegal value \"nMasters\" "
                    << nMasters << exit(FatalIOError);
            }

            nProcessorsPerMaster_ =
                (UPstream::nProcs(mesh.comm()) + nMasters - 1) / nMasters;
        }

        if (nProcessorsPerMaster_ < 0)
        {
            FatalIOErrorInFunction(controlDict)
                << "Illegal value \"nProcessorsPerMaster\" "
                << nProcessorsPerMaster_ << exit(FatalIOError);
        }
    }
    else if (procAgglomeratorType != "none")
    {
        FatalErrorInFunction
            << "Unsupported LduMatrix GAMG processor agglomerator '"
            << procAgglomeratorType << "'. Only 'masterCoarsest' is"
            << " implemented in the native path" << exit(FatalError);
    }
}


bool LduGAMGAgglomeration::requiresUpdate() const
{
    return
        (updateInterval_ > 0)
     && ((mesh_.thisDb().time().timeIndex() % updateInterval_) == 0);
}


bool LduGAMGAgglomeration::movePoints()
{
    if (requiresUpdate())
    {
        requireUpdate_ = true;
    }

    return requireUpdate_;
}


bool LduGAMGAgglomeration::useFaceAreaPair(const dictionary& controlDict)
{
    const word agglomeratorType
    (
        controlDict.getOrDefault<word>
        (
            "agglomerator",
            algebraicPairLduGAMGAgglomeration::typeName()
        )
    );

    if (agglomeratorType == "faceAreaPair")
    {
        return true;
    }

    if (agglomeratorType != algebraicPairLduGAMGAgglomeration::typeName())
    {
        FatalIOErrorInFunction(controlDict)
            << "Unsupported LduMatrix GAMG agglomerator '" << agglomeratorType
            << "'. Available: " << algebraicPairLduGAMGAgglomeration::typeName()
            << " faceAreaPair"
            << exit(FatalIOError);
    }

    return false;
}


scalarField LduGAMGAgglomeration::faceAreaPairWeights(const lduMesh& mesh)
{
    const polyMesh* pMesh = dynamic_cast<const polyMesh*>(&mesh);

    if
    (
        !pMesh
     || pMesh->nInternalFaces() != mesh.lduAddr().upperAddr().size()
    )
    {
        FatalErrorInFunction
            << "faceAreaPair requires a polyMesh with matching internal faces"
            << exit(FatalError);
    }

    // Same perturbation as faceAreaPairGAMGAgglomeration on static meshes
    const vectorField Sf
    (
        SubField<vector>(pMesh->faceAreas(), pMesh->nInternalFaces())
    );

    return mag(cmptMultiply(Sf/sqrt(mag(Sf)), vector(1, 1.01, 1.02)));
}


autoPtr<LduGAMGAgglomeration> LduGAMGAgglomeration::New
(
    const lduMesh& mesh,
    const scalarField& faceWeights,
    const dictionary& controlDict
)
{
    return autoPtr<LduGAMGAgglomeration>
    (
        new algebraicPairLduGAMGAgglomeration(mesh, faceWeights, controlDict)
    );
}


void LduGAMGAgglomeration::compactLevels
(
    const label nCreatedLevels,
    const bool doProcessorAgglomerate
)
{
    nCells_.setSize(nCreatedLevels, 0);
    restrictAddressing_.setSize(nCreatedLevels);
    nFaces_.setSize(nCreatedLevels, 0);
    faceRestrictAddressing_.setSize(nCreatedLevels);
    faceFlipMap_.setSize(nCreatedLevels);
    nPatchFaces_.setSize(nCreatedLevels);
    patchFaceRestrictAddressing_.setSize(nCreatedLevels);
    meshLevels_.setSize(nCreatedLevels);

    // Have procCommunicator_ always, even if not procAgglomerating
    procCommunicator_.setSize(nCreatedLevels + 1, -1);

    if (doProcessorAgglomerate && doProcessorAgglomerate_)
    {
        procAgglomMap_.setSize(nCreatedLevels);
        agglomProcIDs_.setSize(nCreatedLevels);
        procAgglomCommunicator_.setSize(nCreatedLevels);
        procCellOffsets_.setSize(nCreatedLevels);
        procFaceMap_.setSize(nCreatedLevels);
        procBoundaryMap_.setSize(nCreatedLevels);
        procBoundaryFaceMap_.setSize(nCreatedLevels);

        procAgglomerate();
    }
}


bool LduGAMGAgglomeration::continueAgglomerating
(
    const label nCellsInCoarsestLevel,
    const label nFineCells,
    const label nCoarseCells,
    const label comm
) const
{
    const label nTotalCoarseCells =
        returnReduce(nCoarseCells, sumOp<label>(), UPstream::msgType(), comm);

    if (nTotalCoarseCells < Pstream::nProcs(comm)*nCellsInCoarsestLevel)
    {
        return false;
    }

    const label nTotalFineCells =
        returnReduce(nFineCells, sumOp<label>(), UPstream::msgType(), comm);

    return nTotalCoarseCells < nTotalFineCells;
}


const lduMesh& LduGAMGAgglomeration::meshLevel(const label leveli) const
{
    return leveli ? meshLevels_[leveli - 1] : mesh_;
}


bool LduGAMGAgglomeration::hasMeshLevel(const label leveli) const
{
    return !leveli || meshLevels_.set(leveli - 1);
}


const lduInterfacePtrsList& LduGAMGAgglomeration::interfaceLevel
(
    const label leveli
) const
{
    return leveli ? meshLevels_[leveli - 1].rawInterfaces() : meshInterfaces_;
}

} // End namespace Foam


// ************************************************************************* //