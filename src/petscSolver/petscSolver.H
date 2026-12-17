/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     4.0
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
Class
    Foam::petscSolver

Description
    Linear solver that hands an lduMatrix to PETSc (KSP), selected in
    system/fvSolution like any other solver:

        Phi
        {
            solver          petsc;
            tolerance       1e-10;
            relTol          0;
            maxIter         1000;
            ksp             cg;         // default: cg (symmetric), bcgs (asymmetric)
            pc              hypre;      // default: hypre (BoomerAMG); also gamg, bjacobi, ilu, ...
            options         "-pc_hypre_boomeramg_strong_threshold 0.5";
            reusePreconditioner no;     // keep the preconditioner of the previous solve
        }

    with libs ("libsomaPetsc.so"); in system/controlDict. Further PETSc
    options are read from PETSC_OPTIONS; options for one field take the
    prefix <field>_ (for example -Phi_ksp_monitor).

    The matrix is assembled with global rows (the cells of every processor
    in turn) from the diagonal, the upper and lower coefficients and the
    coefficients of processor and cyclic interfaces. Other coupled
    interfaces (regionCouple, ggi, ...) are refused, so that a solve never
    silently differs from the one of the built-in solvers. The convergence
    reported is the OpenFOAM normalised residual, computed after the solve.

SourceFiles
    petscSolver.C

\*---------------------------------------------------------------------------*/

#ifndef petscSolver_H
#define petscSolver_H

#include "lduMatrix.H"

namespace Foam
{

class petscSolver
:
    public lduMatrix::solver
{
    // Private Member Functions

        petscSolver(const petscSolver&);
        void operator=(const petscSolver&);


public:

    TypeName("petsc");


    // Constructors

        petscSolver
        (
            const word& fieldName,
            const lduMatrix& matrix,
            const FieldField<Field, scalar>& coupleBouCoeffs,
            const FieldField<Field, scalar>& coupleIntCoeffs,
            const lduInterfaceFieldPtrsList& interfaces,
            const dictionary& dict
        );


    virtual ~petscSolver()
    {}


    // Member Functions

        virtual lduSolverPerformance solve
        (
            scalarField& x,
            const scalarField& b,
            const direction cmpt = 0
        ) const;
};


} // End namespace Foam

#endif

// ************************************************************************* //
