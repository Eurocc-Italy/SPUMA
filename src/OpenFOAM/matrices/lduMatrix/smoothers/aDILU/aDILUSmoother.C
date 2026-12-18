/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2015 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
    Copyright (C) 2025-2026 Cineca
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

#include "aDILUSmoother.H"
#include "aDILUPreconditioner.H"
#include "PrecisionAdaptor.H"
#include <algorithm>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(aDILUSmoother, 0);

    lduMatrix::smoother::addasymMatrixConstructorToTable<aDILUSmoother>
        addaDILUSmootherAsymMatrixConstructorToTable_;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::aDILUSmoother::aDILUSmoother
(
    const word& fieldName,
    const lduMatrix& matrix,
    const std::shared_ptr<SparseMatrix> cMatrix,
    const FieldField<Field, scalar>& interfaceBouCoeffs,
    const FieldField<Field, scalar>& interfaceIntCoeffs,
    const lduInterfaceFieldPtrsList& interfaces,
    const dictionary& solverControls
)
:
    lduMatrix::smoother
    (
        fieldName,
        matrix,
        cMatrix,
        interfaceBouCoeffs,
        interfaceIntCoeffs,
        interfaces,
        solverControls
    ),
    rD_(matrix_.diag().size())
{
    aDILUPreconditioner::calcReciprocalD(rD_, matrix_);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::aDILUSmoother::smooth
(
    solveScalarField& psi,
    const scalarField& source,
    const direction cmpt,
    const label nSweeps
) const
{
    const solveScalar* const __restrict__ rDPtr = rD_.cbegin();

    const label* const __restrict__ uPtr =
        matrix_.lduAddr().upperAddr().cbegin();
    const label* const __restrict__ lPtr =
        matrix_.lduAddr().lowerAddr().cbegin();

    const scalar* const __restrict__ upperPtr = matrix_.upper().cbegin();
    const scalar* const __restrict__ lowerPtr = matrix_.lower().cbegin();

    // CSR-style addressing: faces for which a cell is the owner (native
    // face order) and faces for which a cell is the neighbour (via the
    // losort permutation). Used to gather face contributions per-cell
    // instead of scattering them with an atomic add.
    const label* const __restrict__ ownStartPtr =
        matrix_.lduAddr().ownerStartAddr().cbegin();
    const label* const __restrict__ losortStartPtr =
        matrix_.lduAddr().losortStartAddr().cbegin();
    const label* const __restrict__ losortPtr =
        matrix_.lduAddr().losortAddr().cbegin();

    const label nCells = rD_.size();

    // Temporary storage for the residual
    solveScalarField rA(nCells);
    solveScalar* __restrict__ rAPtr = rA.begin();

    for (label sweep=0; sweep<nSweeps; sweep++)
    {
        matrix_.residual
        (
            rA,
            psi,
            source,
            interfaceBouCoeffs_,
            interfaces_,
            cmpt
        );

        foamExecutor exec;

        {
            const auto kernel = [=](const label celli)
            {
                rAPtr[celli] *= rDPtr[celli];
            };
            exec.parallelFor(kernel, nCells);
        }

        tmp<solveScalarField> rATmp = tmp<solveScalarField>::New(rA);
        solveScalarField& rAtmp = rATmp.ref();
        solveScalar* __restrict__ rAtmpPtr = rAtmp.begin();

        // Sweep 1 (forward substitution): gather contributions onto each cell
        // from the faces for which it is the neighbour, using the lower
        // coefficient (reads only the owner-side wA values, which are
        // untouched during this sweep).
        {
            const auto kernel = [=](const label celli)
            {
                solveScalar val = rAPtr[celli];

                const label fStart = losortStartPtr[celli];
                const label fEnd = losortStartPtr[celli + 1];

                for (label i = fStart; i < fEnd; ++i)
                {
                    const label facei = losortPtr[i];
                    val -= rDPtr[celli]*lowerPtr[facei]*rAPtr[lPtr[facei]];
                }

                rAtmpPtr[celli] = val;
            };
            exec.parallelFor(kernel, nCells);
        }

        rA = rAtmp;

        // Sweep 2 (backward substitution): gather contributions onto each cell
        // from the faces for which it is the owner, using the upper coefficient
        // (reads only the neighbour-side wA values, as just updated by sweep 1).
        {
            const auto kernel = [=](const label celli)
            {
                solveScalar val = rAPtr[celli];

                const label fStart = ownStartPtr[celli];
                const label fEnd = ownStartPtr[celli + 1];

                for (label facei = fStart; facei < fEnd; ++facei)
                {
                    val -= rDPtr[celli]*upperPtr[facei]*rAPtr[uPtr[facei]];
                }

                rAtmpPtr[celli] = val;
            };
            exec.parallelFor(kernel, nCells);
        }

        rA = rAtmp;

        psi += rA;
    }
}


void Foam::aDILUSmoother::scalarSmooth
(
    solveScalarField& psi,
    const solveScalarField& source,
    const direction cmpt,
    const label nSweeps
) const
{
    smooth
    (
        psi,
        ConstPrecisionAdaptor<scalar, solveScalar>(source),
        cmpt,
        nSweeps
    );
}


// ************************************************************************* //
