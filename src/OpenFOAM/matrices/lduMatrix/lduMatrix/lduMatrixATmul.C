/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2017-2024 OpenCFD Ltd.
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

Description
    Multiply a given vector (second argument) by the matrix or its transpose
    and return the result in the first argument.

\*---------------------------------------------------------------------------*/

#include "lduMatrix.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void Foam::lduMatrix::Amul
(
    solveScalarField& Apsi,
    const tmp<solveScalarField>& tpsi,
    const FieldField<Field, scalar>& interfaceBouCoeffs,
    const lduInterfaceFieldPtrsList& interfaces,
    const direction cmpt
) const
{
    const auto& addr = lduAddr();

    solveScalar* __restrict__ ApsiPtr = Apsi.begin();

    const solveScalarField& psi = tpsi();
    const solveScalar* const __restrict__ psiPtr = psi.begin();

    const scalar* const __restrict__ diagPtr = diag().begin();

    const label* const __restrict__ uPtr = addr.upperAddr().begin();
    const label* const __restrict__ lPtr = addr.lowerAddr().begin();

    const scalar* const __restrict__ upperPtr = upper().begin();
    const scalar* const __restrict__ lowerPtr = lower().begin();

    const label startRequest = UPstream::nRequests();

    foamExecutor exec;

    // Initialise the update of interfaced interfaces
    initMatrixInterfaces
    (
        true,
        interfaceBouCoeffs,
        interfaces,
        psi,
        Apsi,
        cmpt
    );

    const label nCells = diag().size();

    if (useLowerCSR())
    {
        // Use cell-based looping
        if (debug == 2) PoutInFunction<< "Amul: cell-based looping" << endl;

        const label* const __restrict__ oStartPtr =
            addr.ownerStartAddr().begin();
        const label* const __restrict__ loStartPtr =
            addr.losortStartAddr().begin();
        const label* const __restrict__ lcsrPtr =
            addr.lowerCSRAddr().begin();

        // Note: lowerCSR constructed from lower if available, upper otherwise
        //       so is handling symmetric()
        const scalar* const __restrict__ lowercsrPtr =
            lowerCSR().begin();

        const auto kernel = [=](const label celli)
        {
            solveScalar val = diagPtr[celli]*psiPtr[celli];

            // Add lower contributions
            {
                const label start = loStartPtr[celli];
                const label end = loStartPtr[celli+1];

                for (label i = start; i < end; i++)
                {
                    const label nbrCell = lcsrPtr[i];
                    val += lowercsrPtr[i]*psiPtr[nbrCell];
                }
            }

            // Add upper contributions
            {
                const label start = oStartPtr[celli];
                const label end = oStartPtr[celli+1];

                for (label i = start; i < end; i++)
                {
                    const label nbrCell = uPtr[i];
                    val += upperPtr[i]*psiPtr[nbrCell];
                }
            }

            ApsiPtr[celli] = val;
        };
        exec.parallelFor(kernel, nCells);
    }
    else
    {
        if (debug == 2) PoutInFunction<< "Amul: ldu-based looping" << endl;

        const label nFaces = upper().size();

        {
            const auto kernel = [=](const label celli)
            {
                ApsiPtr[celli] = diagPtr[celli]*psiPtr[celli];
            };
            exec.parallelFor(kernel, nCells);
        }

        {
            const auto kernel = [=](const label facei)
            {
                foamAtomic::AtomicAdd(ApsiPtr[uPtr[facei]], lowerPtr[facei]*psiPtr[lPtr[facei]]);
                foamAtomic::AtomicAdd(ApsiPtr[lPtr[facei]], upperPtr[facei]*psiPtr[uPtr[facei]]);
            };
            exec.parallelFor(kernel, nFaces);
        }
    }

    //Update interface interfaces
    updateMatrixInterfaces
    (
        true,
        interfaceBouCoeffs,
        interfaces,
        psi,
        Apsi,
        cmpt,
        startRequest
    );

    tpsi.clear();
}


void Foam::lduMatrix::Lmul
(
    solveScalarField& Apsi,
    const solveScalarField& psi,
    const solveScalarField& rD,
    const scalar omega
) const
{
    const auto& addr = lduAddr();

    solveScalar* __restrict__ ApsiPtr = Apsi.begin();

    const solveScalar* const __restrict__ psiPtr = psi.begin();
    const solveScalar* const __restrict__ rDPtr = rD.begin();

    foamExecutor exec;

    // --- Multiply psi by the matrix omega * D^-1 * L
    if (useLowerCSR())
    {
        const label *const __restrict__ loStartPtr =
            addr.losortStartAddr().begin();
        const label *const __restrict__ lcsrPtr =
            addr.lowerCSRAddr().begin();
        const scalar *const __restrict__ lowercsrPtr =
            lowerCSR().begin();

        const label nCells = diag().size();

        {
            const auto kernel = [=](const label celli)
            {
                const label start = loStartPtr[celli];
                const label end = loStartPtr[celli + 1];

                solveScalar val = 0.;

                for (label i = start; i < end; i++)
                {
                    const label nbrCell = lcsrPtr[i];
                    val += lowercsrPtr[i] * psiPtr[nbrCell];
                }

                val *= omega * rDPtr[celli];
                ApsiPtr[celli] += val;
            };
            exec.parallelFor(kernel, nCells);
        }
    }
    else
    {
        const label* const __restrict__ uPtr = addr.upperAddr().begin();
        const label* const __restrict__ lPtr = addr.lowerAddr().begin();

        const scalar* const __restrict__ lowerPtr = lower().begin();

        const label nInternalFaces = upper().size();

        {
            const auto kernel = [=](const label facei)
            {
                foamAtomic::AtomicAdd
                (
                    ApsiPtr[uPtr[facei]],
                    omega * rDPtr[uPtr[facei]] * lowerPtr[facei] * psiPtr[lPtr[facei]]
                );
            };
            exec.parallelFor(kernel, nInternalFaces);
        }
    }
}


void Foam::lduMatrix::Tmul
(
    solveScalarField& Tpsi,
    const tmp<solveScalarField>& tpsi,
    const FieldField<Field, scalar>& interfaceIntCoeffs,
    const lduInterfaceFieldPtrsList& interfaces,
    const direction cmpt
) const
{
    solveScalar* __restrict__ TpsiPtr = Tpsi.begin();

    const solveScalarField& psi = tpsi();
    const solveScalar* const __restrict__ psiPtr = psi.begin();

    const scalar* const __restrict__ diagPtr = diag().begin();

    const label* const __restrict__ uPtr = lduAddr().upperAddr().begin();
    const label* const __restrict__ lPtr = lduAddr().lowerAddr().begin();

    const scalar* const __restrict__ lowerPtr = lower().begin();
    const scalar* const __restrict__ upperPtr = upper().begin();

    foamExecutor exec;
    const label startRequest = UPstream::nRequests();

    // Initialise the update of interfaced interfaces
    initMatrixInterfaces
    (
        true,
        interfaceIntCoeffs,
        interfaces,
        psi,
        Tpsi,
        cmpt
    );

    const label nCells = diag().size();
    auto LambdaDiag = [=](label cell)
    {
        TpsiPtr[cell] = diagPtr[cell]*psiPtr[cell];
    };
    exec.parallelFor(LambdaDiag, nCells);

    const label nFaces = upper().size();

    auto LambdaOffDiag = [=](label face)
    {
        foamAtomic::AtomicAdd(TpsiPtr[uPtr[face]], upperPtr[face]*psiPtr[lPtr[face]]);
        foamAtomic::AtomicAdd(TpsiPtr[lPtr[face]], lowerPtr[face]*psiPtr[uPtr[face]]);
    };
    exec.parallelFor(LambdaOffDiag,nFaces);

    // Update interface interfaces
    updateMatrixInterfaces
    (
        true,
        interfaceIntCoeffs,
        interfaces,
        psi,
        Tpsi,
        cmpt,
        startRequest
    );

    tpsi.clear();
}


void Foam::lduMatrix::sumA
(
    solveScalarField& sumA,
    const FieldField<Field, scalar>& interfaceBouCoeffs,
    const lduInterfaceFieldPtrsList& interfaces
) const
{
    const auto& addr = lduAddr();

    solveScalar* __restrict__ sumAPtr = sumA.begin();

    const scalar* __restrict__ diagPtr = diag().begin();

    const label* __restrict__ uPtr = lduAddr().upperAddr().begin();
    const label* __restrict__ lPtr = lduAddr().lowerAddr().begin();

    const scalar* __restrict__ lowerPtr = lower().begin();
    const scalar* __restrict__ upperPtr = upper().begin();

    const label nCells = diag().size();
    const label nFaces = upper().size();

    foamExecutor exec;

    if (useLowerCSR())
    {
        // Use cell-based looping
        if (debug == 2) PoutInFunction<< "sumA: cell-based looping" << endl;

        const label* const __restrict__ oStartPtr =
            addr.ownerStartAddr().begin();
        const label* const __restrict__ loStartPtr =
            addr.losortStartAddr().begin();

        // Note: lowerCSR constructed from lower if available, upper otherwise
        //       so is handling symmetric()
        const scalar* const __restrict__ lowercsrPtr = lowerCSR().begin();

        auto LambdaAmul = [=](label cell)
        {
            solveScalar val = diagPtr[cell];

            // Add lower contributions
            {
                const label start = loStartPtr[cell];
                const label end = loStartPtr[cell+1];

                for (label i = start; i < end; i++)
                {
                    val += lowercsrPtr[i];
                }
            }

            // Add upper contributions
            {
                const label start = oStartPtr[cell];
                const label end = oStartPtr[cell+1];

                for (label i = start; i < end; i++)
                {
                    val += upperPtr[i];
                }
            }

            sumAPtr[cell] = val;
        };
        exec.parallelFor(LambdaAmul, nCells);
    }
    else
    {
        if (debug == 2) PoutInFunction<< "sumA: ldu-based looping" << endl;

        auto LambdaDiag = [=](label cell)
        {
            sumAPtr[cell] = diagPtr[cell];
        };
        exec.parallelFor(LambdaDiag,nCells);

        auto LambdaOffDiag = [=](label face)
        {
            foamAtomic::AtomicAdd(sumAPtr[uPtr[face]], lowerPtr[face]);
            foamAtomic::AtomicAdd(sumAPtr[lPtr[face]], upperPtr[face]);
        };
        exec.parallelFor(LambdaOffDiag,nFaces);
    }

    // Add the interface internal coefficients to diagonal
    // and the interface boundary coefficients to the sum-off-diagonal
    forAll(interfaces, patchi)
    {
        if (interfaces.set(patchi))
        {
            const labelUList& pa = lduAddr().patchAddr(patchi);
            const scalarField& pCoeffs = interfaceBouCoeffs[patchi];

            const auto pap = pa.cbegin();
            const auto pCoeffsp = pCoeffs.cbegin();
            auto Lambda = [=](label face)
            {
                foamAtomic::AtomicAdd(sumAPtr[pap[face]], -pCoeffsp[face]);
            };
            exec.parallelFor(Lambda,pa.size());
        }
    }
}


void Foam::lduMatrix::residual
(
    solveScalarField& rA,
    const solveScalarField& psi,
    const scalarField& source,
    const FieldField<Field, scalar>& interfaceBouCoeffs,
    const lduInterfaceFieldPtrsList& interfaces,
    const direction cmpt
) const
{
    const auto& addr = lduAddr();

    solveScalar* __restrict__ rAPtr = rA.begin();

    const solveScalar* const __restrict__ psiPtr = psi.begin();
    const scalar* const __restrict__ diagPtr = diag().begin();
    const scalar* const __restrict__ sourcePtr = source.begin();

    const label* const __restrict__ uPtr = lduAddr().upperAddr().begin();
    const label* const __restrict__ lPtr = lduAddr().lowerAddr().begin();

    const scalar* const __restrict__ upperPtr = upper().begin();
    const scalar* const __restrict__ lowerPtr = lower().begin();

    foamExecutor exec;

    // Parallel boundary initialisation.
    // Note: there is a change of sign in the coupled
    // interface update.  The reason for this is that the
    // internal coefficients are all located at the l.h.s. of
    // the matrix whereas the "implicit" coefficients on the
    // coupled boundaries are all created as if the
    // coefficient contribution is of a source-kind (i.e. they
    // have a sign as if they are on the r.h.s. of the matrix.
    // To compensate for this, it is necessary to turn the
    // sign of the contribution.

    const label startRequest = UPstream::nRequests();

    // Initialise the update of interfaced interfaces
    initMatrixInterfaces
    (
        false,
        interfaceBouCoeffs,
        interfaces,
        psi,
        rA,
        cmpt
    );

    const label nCells = diag().size();

    if (useLowerCSR())
    {
        // Use cell-based looping
        if (debug == 2) PoutInFunction<< "residual: cell-based looping" << endl;

        const label* const __restrict__ oStartPtr =
            addr.ownerStartAddr().begin();
        const label* const __restrict__ loStartPtr =
            addr.losortStartAddr().begin();
        const label* const __restrict__ lcsrPtr =
            addr.lowerCSRAddr().begin();

        // Note: lowerCSR constructed from lower if available, upper otherwise
        //       so is handling symmetric()
        const scalar* const __restrict__ lowercsrPtr = lowerCSR().begin();

        auto LambdaAmul = [=](label cell)
        {
            solveScalar val = sourcePtr[cell] - diagPtr[cell]*psiPtr[cell];

            // Add lower contributions
            {
                const label start = loStartPtr[cell];
                const label end = loStartPtr[cell+1];

                for (label i = start; i < end; i++)
                {
                    const label nbrCell = lcsrPtr[i];
                    val -= lowercsrPtr[i]*psiPtr[nbrCell];
                }
            }
            // Add upper contributions
            {
                const label start = oStartPtr[cell];
                const label end = oStartPtr[cell+1];

                for (label i = start; i < end; i++)
                {
                    const label nbrCell = uPtr[i];
                    val -= upperPtr[i]*psiPtr[nbrCell];
                }
            }

            rAPtr[cell] = val;
        };
        exec.parallelFor(LambdaAmul, nCells);
    }
    else
    {
        if (debug == 2) PoutInFunction<< "residual: ldu-based looping" << endl;

        auto LambdaDiag = [=](label cell)
        {
            rAPtr[cell] = sourcePtr[cell] - diagPtr[cell]*psiPtr[cell];
        };
        exec.parallelFor(LambdaDiag, nCells);

        const label nFaces = upper().size();

        auto LambdaOffDiag = [=](label face)
        {
            foamAtomic::AtomicAdd(rAPtr[uPtr[face]], -lowerPtr[face]*psiPtr[lPtr[face]]);
            foamAtomic::AtomicAdd(rAPtr[lPtr[face]], -upperPtr[face]*psiPtr[uPtr[face]]);
        };
        exec.parallelFor(LambdaOffDiag,nFaces);
    }

    // Update interface interfaces
    updateMatrixInterfaces
    (
        false,
        interfaceBouCoeffs,
        interfaces,
        psi,
        rA,
        cmpt,
        startRequest
    );
}


Foam::tmp<Foam::Field<Foam::solveScalar>> Foam::lduMatrix::residual
(
    const solveScalarField& psi,
    const scalarField& source,
    const FieldField<Field, scalar>& interfaceBouCoeffs,
    const lduInterfaceFieldPtrsList& interfaces,
    const direction cmpt
) const
{
    auto trA = tmp<solveScalarField>::New(psi.size());
    residual(trA.ref(), psi, source, interfaceBouCoeffs, interfaces, cmpt);
    return trA;
}


Foam::tmp<Foam::scalarField> Foam::lduMatrix::H1() const
{
    auto tH1 = tmp<scalarField>::New(lduAddr().size(), Zero);

    if (lowerPtr_ || upperPtr_)
    {
        scalar* __restrict__ H1Ptr = tH1.ref().begin();

        const label* __restrict__ uPtr = lduAddr().upperAddr().begin();
        const label* __restrict__ lPtr = lduAddr().lowerAddr().begin();

        const scalar* __restrict__ lowerPtr = lower().begin();
        const scalar* __restrict__ upperPtr = upper().begin();

        const label nFaces = upper().size();

        auto Lambda = [=](label face)
        {
            foamAtomic::AtomicAdd(H1Ptr[uPtr[face]], -lowerPtr[face]);
            foamAtomic::AtomicAdd(H1Ptr[lPtr[face]], -upperPtr[face]);
        };

        foamExecutor exec;
        exec.parallelFor(Lambda,nFaces);
    }

    return tH1;
}


// ************************************************************************* //
