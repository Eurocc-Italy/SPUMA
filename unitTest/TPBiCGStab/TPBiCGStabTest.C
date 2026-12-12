// Run in serial on a small fvMesh. Only one cell has a non-zero RHS.
#include "fvCFD.H"
#include "LduMatrix.H"
#include "tensor4.H"
#include "vector4.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::noParallel();
    #include "setRootCase.H"
    #include "initDevice.H"
    #include "createMemoryPool.H"
    #include "createTime.H"
    #include "createMesh.H"

    using BlockMatrix = LduMatrix<vector4, tensor4, tensor4>;
    BlockMatrix A(mesh);
    // Keep both triangles allocated to exercise the asymmetric solver.
    A.upper() = Zero;
    A.lower() = Zero;
    const tensor4 unit
    (
        1, 0, 0, 0,
        0, 1, 0, 0,
        0, 0, 1, 0,
        0, 0, 0, 1
    );
    A.diag() = unit;

    dictionary controls;
    controls.set("solver", word("PBiCGStab"));
    controls.set("preconditioner", word("none"));
    controls.set("norm", word("none"));
    controls.set("minIter", label(1));
    controls.set("maxIter", label(1));
    controls.set("tolerance", vector4(Zero));

    const vector4 e(1, 0, 0, 0);
    const vector4 zeroValue(Zero);
    const auto check =
    [&]
    (
        const word& name,
        const vector4& rhs,
        const vector4& expected,
        const label iterations,
        const bool converged,
        const bool singular
    )
    {
        A.source()[0] = rhs;
        Field<vector4> x(mesh.nCells(), Zero);
        auto solver = BlockMatrix::solver::New(name, A, controls);
        const auto perf = solver->solve(x);
        Info<< perf << endl;

        const vector4 residual(rhs - (A.diag()[0] & expected));
        for (direction cmpt = 0; cmpt < 4; ++cmpt)
        {
            if
            (
                perf.converged() != converged
             || perf.singular() != singular
             || perf.nIterations()[cmpt] != iterations
             || perf.finalResidual()[cmpt] != mag(residual[cmpt])
             || x[0][cmpt] != expected[cmpt]
            )
            {
                FatalErrorInFunction
                    << name << " failed, x = " << x[0] << exit(FatalError);
            }
        }
    };

    // All operations below are exact in binary arithmetic.
    check("initial", zeroValue, zeroValue, 0, true, false);
    check("halfStep", e, e, 1, true, false);

    tensor4& D = A.diag()[0];
    D(1, 0) = 1;
    D(0, 0) = 0;
    check("orthogonal", e, zeroValue, 0, false, true);

    D(0, 0) = 1;
    D(1, 1) = 0;
    check("nullT", e, zeroValue, 0, false, true);

    D(0, 1) = 1;
    check("zeroOmega", e, zeroValue, 0, false, true);

    const vector4 x1(1, -0.5, 0, 0);
    D(1, 1) = 1;
    check("maxIter", e, x1, 1, false, false);

    D(0, 1) = 0;
    D(1, 1) = 2;
    check("lastStep", e, x1, 1, true, false);

    // Check the existing vector/scalar registration and a non-zero
    // tolerance on the same solver implementation.
    using VectorMatrix = LduMatrix<vector, scalar, scalar>;
    VectorMatrix B(mesh);
    B.upper() = Zero;
    B.lower() = Zero;
    B.diag() = scalar(2);
    B.source()[0] = vector(2, 4, 6);
    controls.set("tolerance", vector::uniform(1e-8));
    Field<vector> x(mesh.nCells(), Zero);
    auto solver = VectorMatrix::solver::New("U", B, controls);
    const auto perf = solver->solve(x);
    if (!perf.converged() || perf.singular() || x[0] != vector(1, 2, 3))
    {
        FatalErrorInFunction << perf << exit(FatalError);
    }

    Info<< "TPBiCGStab test passed" << endl;
    return 0;
}
