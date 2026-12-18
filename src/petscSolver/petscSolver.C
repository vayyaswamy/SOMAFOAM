/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     4.0
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
    PETSc linear solver for lduMatrix (see petscSolver.H). The PETSc objects
    of a field (matrix, vectors, KSP) are kept between solves in a table
    keyed by the field name and the matrix size, since OpenFOAM constructs a
    new solver object for every solve.
\*---------------------------------------------------------------------------*/

#include "petscSolver.H"
#include "addToRunTimeSelectionTable.H"
#include "processorLduInterface.H"
#include "cyclicLduInterface.H"
#include "Pstream.H"
#include "PstreamReduceOps.H"
#include "OSspecific.H"
#include "Switch.H"

#include <petscksp.h>
#include <fenv.h>
#include <map>
#include <vector>
#include <cctype>
#include <string>
#include <cstdlib>

namespace Foam
{
    defineTypeNameAndDebug(petscSolver, 0);

    lduSolver::addsymMatrixConstructorToTable<petscSolver>
        addpetscSolverSymMatrixConstructorToTable_;

    lduSolver::addasymMatrixConstructorToTable<petscSolver>
        addpetscSolverAsymMatrixConstructorToTable_;
}


namespace
{

// foam-extend traps floating-point exceptions; PETSc and hypre may raise
// harmless ones inside, so the trap is off while PETSc works
class noFpeTrap
{
    int saved_;

public:

    noFpeTrap()
    :
        saved_(fegetexcept())
    {
        fedisableexcept(FE_ALL_EXCEPT);
    }

    ~noFpeTrap()
    {
        feclearexcept(FE_ALL_EXCEPT);
        feenableexcept(saved_);
    }
};


void check(const PetscErrorCode ierr, const char* what)
{
    if (ierr)
    {
        Foam::FatalErrorIn("petscSolver")
            << "PETSc error " << int(ierr) << " in " << what
            << Foam::exit(Foam::FatalError);
    }
}


bool petscOwnsMpi = false;

void finalisePetsc()
{
    noFpeTrap guard;
    PetscFinalize();
}

void initialisePetsc()
{
    PetscBool initialised = PETSC_FALSE;
    PetscInitialized(&initialised);
    if (initialised)
    {
        return;
    }
    noFpeTrap guard;
    int mpiUp = 0;
    MPI_Initialized(&mpiUp);
    petscOwnsMpi = !mpiUp;      // a serial run: PETSc starts MPI itself
    check(PetscInitializeNoArguments(), "PetscInitialize");
    PetscPopSignalHandler();
    if (petscOwnsMpi)
    {
        std::atexit(finalisePetsc);
    }
}


// PETSc objects of one field
struct context
{
    Mat A;
    Vec x;
    Vec b;
    KSP ksp;
    PetscInt start;
    PetscInt nLocal;
    PetscInt nGlobal;
    bool assembled;

    context()
    :
        A(nullptr), x(nullptr), b(nullptr), ksp(nullptr),
        start(0), nLocal(0), nGlobal(0), assembled(false)
    {}
};

std::map<std::string, context*> contexts;

} // End anonymous namespace


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::petscSolver::petscSolver
(
    const word& fieldName,
    const lduMatrix& matrix,
    const FieldField<Field, scalar>& coupleBouCoeffs,
    const FieldField<Field, scalar>& coupleIntCoeffs,
    const lduInterfaceFieldPtrsList& interfaces,
    const dictionary& dict
)
:
    lduSolver
    (
        fieldName,
        matrix,
        coupleBouCoeffs,
        coupleIntCoeffs,
        interfaces,
        dict
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::lduSolverPerformance Foam::petscSolver::solve
(
    scalarField& x,
    const scalarField& b,
    const direction cmpt
) const
{
    lduSolverPerformance solverPerf(typeName, fieldName());

    const label nCells = x.size();

    // OpenFOAM residual before the solve
    scalarField wA(nCells);
    scalarField pA(nCells);
    matrix_.Amul(wA, x, coupleBouCoeffs_, interfaces_, cmpt);
    const scalar normFactor = this->normFactor(x, b, wA, pA, cmpt);
    solverPerf.initialResidual() = gSumMag(b - wA)/normFactor;
    solverPerf.finalResidual() = solverPerf.initialResidual();

    if (stop(solverPerf))
    {
        return solverPerf;
    }

    initialisePetsc();

    // Global numbering: the cells of processor 0, then 1, ...
    labelList nOf(Pstream::nProcs(), 0);
    nOf[Pstream::myProcNo()] = nCells;
    if (Pstream::parRun())
    {
        Pstream::gatherList(nOf);
        Pstream::scatterList(nOf);
    }
    label start = 0;
    for (label p = 0; p < Pstream::myProcNo(); p++)
    {
        start += nOf[p];
    }
    label nGlobal = sum(nOf);

    // Global row of the neighbour cell of every coupled interface face
    const lduAddressing& addr = matrix_.lduAddr();
    const unallocLabelList& l = addr.lowerAddr();
    const unallocLabelList& u = addr.upperAddr();

    labelField globalRow(nCells);
    forAll(globalRow, i)
    {
        globalRow[i] = start + i;
    }

    List<labelField> nbrRow(interfaces_.size());
    forAll(interfaces_, i)
    {
        if (!interfaces_.set(i))
        {
            continue;
        }
        const lduInterface& itf = interfaces_[i].coupledInterface();
        if
        (
            !isA<processorLduInterface>(itf)
         && !isA<cyclicLduInterface>(itf)
         && gMax(mag(coupleBouCoeffs_[i])) > 0
        )
        {
            FatalErrorIn("petscSolver::solve")
                << "field " << fieldName() << ": the coupled interface "
                << i << " is neither a processor nor a cyclic interface; "
                << "use a built-in solver for this field" << exit(FatalError);
        }
        itf.initInternalFieldTransfer(Pstream::blocking, globalRow);
    }
    forAll(interfaces_, i)
    {
        if (interfaces_.set(i))
        {
            nbrRow[i] =
                interfaces_[i].coupledInterface().internalFieldTransfer
                (
                    Pstream::blocking,
                    globalRow
                );
        }
    }

    // PETSc objects of this field, created once per field and size
    const std::string key =
        std::string(fieldName()) + "_" + std::to_string(nGlobal)
      + "_" + std::to_string(int(cmpt));

    noFpeTrap guard;

    context*& c = contexts[key];
    if (!c)
    {
        c = new context();
        c->start = start;
        c->nLocal = nCells;
        c->nGlobal = nGlobal;

        // exact preallocation: 1 + internal neighbours, interface faces
        std::vector<PetscInt> dnz(nCells, 1), onz(nCells, 0);
        forAll(l, f)
        {
            dnz[l[f]]++;
            dnz[u[f]]++;
        }
        forAll(interfaces_, i)
        {
            if (!interfaces_.set(i)) continue;
            const unallocLabelList& fc =
                interfaces_[i].coupledInterface().faceCells();
            forAll(fc, k)
            {
                const label col = nbrRow[i][k];
                if (col >= start && col < start + nCells) dnz[fc[k]]++;
                else onz[fc[k]]++;
            }
        }
        for (label i = 0; i < nCells; i++)
        {
            dnz[i] = std::min<PetscInt>(dnz[i], nCells);
        }

        check
        (
            MatCreateAIJ
            (
                PETSC_COMM_WORLD, nCells, nCells, nGlobal, nGlobal,
                0, dnz.data(), 0, onz.data(), &c->A
            ),
            "MatCreateAIJ"
        );
        check(MatSetOption(c->A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE), "MatSetOption");
        check(MatCreateVecs(c->A, &c->x, &c->b), "MatCreateVecs");

        check(KSPCreate(PETSC_COMM_WORLD, &c->ksp), "KSPCreate");
        std::string prefix(fieldName());
        for (char& ch : prefix)
        {
            if (!isalnum(ch)) ch = '_';
        }
        prefix += "_";
        check(KSPSetOptionsPrefix(c->ksp, prefix.c_str()), "KSPSetOptionsPrefix");

        const bool sym = matrix_.symmetric();
        const word kspType = dict().lookupOrDefault<word>("ksp", sym ? "cg" : "bcgs");
        const word pcType = dict().lookupOrDefault<word>("pc", "hypre");
        check(KSPSetType(c->ksp, kspType.c_str()), "KSPSetType");
        PC pc;
        check(KSPGetPC(c->ksp, &pc), "KSPGetPC");
        check(PCSetType(pc, pcType.c_str()), "PCSetType");
        if (pcType == "hypre")
        {
            check
            (
                PCHYPRESetType(pc, dict().lookupOrDefault<word>("hypre", "boomeramg").c_str()),
                "PCHYPRESetType"
            );
        }
        if (dict().found("options"))
        {
            string opts;
            dict().lookup("options") >> opts;
            check(PetscOptionsInsertString(nullptr, opts.c_str()), "PetscOptionsInsertString");
        }
        check(KSPSetInitialGuessNonzero(c->ksp, PETSC_TRUE), "KSPSetInitialGuessNonzero");
        check(KSPSetFromOptions(c->ksp), "KSPSetFromOptions");

        Info<< "petsc: " << fieldName() << " with " << kspType << "/" << pcType
            << " on " << nGlobal << " rows" << endl;
    }
    else if (c->nLocal != nCells || c->start != start)
    {
        FatalErrorIn("petscSolver::solve")
            << "field " << fieldName() << ": the decomposition changed"
            << exit(FatalError);
    }

    // Assembly
    if (c->assembled)
    {
        check(MatZeroEntries(c->A), "MatZeroEntries");
    }

    const scalarField& diag = matrix_.diag();
    const scalarField& upper = matrix_.upper();
    const scalarField& lower = matrix_.lower();

    for (label i = 0; i < nCells; i++)
    {
        check(MatSetValue(c->A, start + i, start + i, diag[i], ADD_VALUES), "MatSetValue");
    }
    forAll(l, f)
    {
        // A(l,u) = upper, A(u,l) = lower (lduMatrix::Amul)
        check(MatSetValue(c->A, start + l[f], start + u[f], upper[f], ADD_VALUES), "MatSetValue");
        check(MatSetValue(c->A, start + u[f], start + l[f], lower[f], ADD_VALUES), "MatSetValue");
    }
    forAll(interfaces_, i)
    {
        if (!interfaces_.set(i)) continue;
        const unallocLabelList& fc = interfaces_[i].coupledInterface().faceCells();
        const scalarField& bc = coupleBouCoeffs_[i];
        forAll(fc, k)
        {
            // Amul subtracts coupleBouCoeffs times the neighbour value
            check
            (
                MatSetValue(c->A, start + fc[k], nbrRow[i][k], -bc[k], ADD_VALUES),
                "MatSetValue"
            );
        }
    }
    check(MatAssemblyBegin(c->A, MAT_FINAL_ASSEMBLY), "MatAssemblyBegin");
    check(MatAssemblyEnd(c->A, MAT_FINAL_ASSEMBLY), "MatAssemblyEnd");
    c->assembled = true;

    // Right-hand side and initial guess
    {
        PetscScalar* pb;
        PetscScalar* px;
        check(VecGetArray(c->b, &pb), "VecGetArray");
        check(VecGetArray(c->x, &px), "VecGetArray");
        for (label i = 0; i < nCells; i++)
        {
            pb[i] = b[i];
            px[i] = x[i];
        }
        check(VecRestoreArray(c->b, &pb), "VecRestoreArray");
        check(VecRestoreArray(c->x, &px), "VecRestoreArray");
    }

    // Tolerances: the l1 OpenFOAM residual is at most sqrt(N) times the l2
    // norm, so an l2 bound of tolerance*normFactor/sqrt(N) meets tolerance
    const scalar atol = tolerance()*normFactor/Foam::sqrt(scalar(max(nGlobal, label(1))));
    const scalar rtol = relTolerance() > 0 ? relTolerance() : 1e-50;
    check(KSPSetTolerances(c->ksp, rtol, atol, PETSC_DEFAULT, maxIter()), "KSPSetTolerances");

    check(KSPSetOperators(c->ksp, c->A, c->A), "KSPSetOperators");
    check
    (
        KSPSetReusePreconditioner
        (
            c->ksp,
            dict().lookupOrDefault<Switch>("reusePreconditioner", false) ? PETSC_TRUE : PETSC_FALSE
        ),
        "KSPSetReusePreconditioner"
    );
    check(KSPSolve(c->ksp, c->b, c->x), "KSPSolve");

    PetscInt its = 0;
    check(KSPGetIterationNumber(c->ksp, &its), "KSPGetIterationNumber");
    KSPConvergedReason reason;
    check(KSPGetConvergedReason(c->ksp, &reason), "KSPGetConvergedReason");

    {
        const PetscScalar* px;
        check(VecGetArrayRead(c->x, &px), "VecGetArrayRead");
        for (label i = 0; i < nCells; i++)
        {
            x[i] = px[i];
        }
        check(VecRestoreArrayRead(c->x, &px), "VecRestoreArrayRead");
    }

    // OpenFOAM residual after the solve
    matrix_.Amul(wA, x, coupleBouCoeffs_, interfaces_, cmpt);
    solverPerf.finalResidual() = gSumMag(b - wA)/normFactor;
    solverPerf.nIterations() = its;
    converged(solverPerf);      // sets the converged flag from tolerance and relTol
    if (reason < 0)
    {
        WarningIn("petscSolver::solve")
            << "field " << fieldName() << ": KSP did not converge (reason "
            << int(reason) << ") after " << its << " iterations" << endl;
    }

    return solverPerf;
}


// ************************************************************************* //
