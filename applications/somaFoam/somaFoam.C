/*---------------------------------------------------------------------------*\
Copyright (C) 2018 by the LUEUR authors

License
This project is licensed under The 3-Clause BSD License. For further information
look for license file include with distribution.

Application
    somaFoam

Description
    plasma/dielectric
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "Tuple2.H"
#include "coupledFvMatrices.H"
#include "regionCouplePolyPatch.H"
#include "multivariateScheme.H"
#include "regionProperties.H"
#include "zeroGradientFvPatchFields.H"
#include "multiSpeciesPlasmaModel.H"
#include "plasmaEnergyModel.H"
#include "thermoPhysicsTypes.H"
#include "emcModels.H"
#include "pimpleControl.H"
#include "simpleControl.H"
#include "turbulenceModel.H"
#include "bound.H"
#include "dynamicFvMesh.H"
#include "magLongDelta.H"
#include "staticFvMesh.H"
#include "plasmaPotential.H"
#include "fvBlockMatrix.H"
#include "volVectorNFields.H"
#include "inductiveField.H"
#include "currentTimeStepControl.H"
#include "OFstream.H"
#include "stepSnapshot.H"
#include "convergenceStop.H"
#include "solverTimers.H"
#include "photoionization.H"
#define SOMAFOAM_PHOTOIONIZATION    // plasmaEqn.H corrects photo
#include "ODEChemistryModel.H"
#include "psiChemistryModel.H"
#include "thermoPhysicsTypes.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "runElectronBoltzmann.H"

    #include "createPlasmaMesh.H"


    #include "createFields.H"
    #include "createInductiveFields.H"

    // Photoionization (constant/photoionizationProperties, optional)
    photoionization photo(mesh);

    // Wall-clock time of the parts of a step (solverTimers.H)
    const Switch timingReport
    (
        runTime.controlDict().lookupOrDefault<Switch>("timingReport", false)
    );
    #include "correctSpeciesWallFractions.H"
    #include "createFlowFields.H"

    pimpleControl pimple(mesh);

    // Optional stop at a steady or periodic state (convergenceStop in
    // system/controlDict)
    convergenceStop stopCheck(mesh);

    // The plasma equations store the previous iterations of the fields they
    // relax (relaxFinal): pimpleControl need not copy every field in every
    // outer iteration (storePrevIter yes in PIMPLE restores it)
    if
    (
        mesh.solutionDict().found("PIMPLE")
     && !mesh.solutionDict().subDict("PIMPLE").found("storePrevIter")
    )
    {
        mesh.solutionDict().subDict("PIMPLE").add("storePrevIter", false);
    }


    if (solutionDomain == "plasmaDielectric")
    {
        // The plasma-dielectric coupling needs a fixed mesh, except for 1D
        // refinement of the plasma mesh (dynamicRefine1DFvMesh): it never
        // splits the boundary faces, so the interface to the dielectric
        // stays the same. The dielectric mesh is not refined.
        if (!isA<staticFvMesh>(mesh) && mesh.type() != "dynamicRefine1DFvMesh")
        {
            FatalErrorIn(args.executable())
                << "A dynamic mesh (" << mesh.type() << ") is selected in"
                << " constant/dynamicMeshDict, but mesh changes are only"
                << " supported for solutionDomain plasma (and dynamicRefine1DFvMesh"
                << " for plasmaDielectric)." << nl
                << "Remove constant/dynamicMeshDict or select staticFvMesh."
                << exit(FatalError);
        }


        #include "createDielectricMesh.H"
        #include "createDielectricFields.H"
        #include "createTotalCurrentFields.H"
        #include "createPlasmaPower.H"
        #include "createCycleJump.H"
        #include "createSlowJump.H"
        #include "createResidence.H"
        #include "createHenryExchange.H"
        #include "createGasHeating.H"
        #include "createRateTally.H"
        #include "createReplay.H"
        #include "createStepWindows.H"
        #include "createModeDiagnostics.H"

        // Set when the plasma mesh changes (1D refinement)
        bool dielectricWeightsOutdated = false;

        // Upper limit of the step after a rejected step (see below); GREAT
        // when none
        scalar deltaTRejectionCap = GREAT;

        // Optional bound on the ionization number (controlDict
        // maxIonizationNumber, default 0 = off): the largest net ionization
        // frequency of the electrons (d(electron source)/dNe, positive part)
        // times the step. Backward Euler for dN/dt = nu N gives
        // N_new = N_old/(1 - nu dt), which is negative for nu dt > 1, so
        // breakdown at high reduced fields needs nu dt well below 1. A
        // converged step above the bound is rejected and retried with a
        // smaller step (with stepRejection), and the next step is at most
        // maxIonizationNumber/nu.
        const scalar maxIonizationNumber =
            runTime.controlDict().lookupOrDefault<scalar>
            (
                "maxIonizationNumber",
                0
            );

        // Cells whose electron temperature is at its upper limit TeMax are
        // not counted: there the electron energy equation has no solution
        // within the limits (electrons near the density floor), and the
        // rates at TeMax mean nothing. Optionally also only cells with at
        // least ionizationNumberMinDensity electrons [1/m3] (default 0);
        // note that a growing avalanche starts from low densities.
        const scalar ionizationNumberMinDensity =
            runTime.controlDict().lookupOrDefault<scalar>
            (
                "ionizationNumberMinDensity",
                0
            );

        const label ionizationElectronI = mspm().species()["electron"];

        // Largest positive net ionization frequency of the electrons [1/s]
        scalar nuIonizationMax = 0;

        // Optional upper limit of the step while the discharge conducts
        // (controlDict deltaTMaxDischarge [s], dischargeCurrent [A]): when
        // the conduction current through any gas face is above
        // dischargeCurrent, the step is at most deltaTMaxDischarge. The
        // electrode current alone cannot see events inside the gap: in the
        // decaying tail of a pulse it changes slowly and lets the step grow
        // to deltaTMax, and a change in the gap (e.g. the ion front
        // reaching an electrode) then falls into one large step, which
        // gives a wrong total current for that step (air DBD at 1 MHz: up
        // to 6% of the peak at 1e-9 s steps, none at 1e-10 s).
        const scalar deltaTMaxDischarge =
            runTime.controlDict().lookupOrDefault<scalar>
            (
                "deltaTMaxDischarge",
                GREAT
            );

        const scalar dischargeCurrent =
            runTime.controlDict().lookupOrDefault<scalar>
            (
                "dischargeCurrent",
                0
            );

        solverTimers::start = solverTimers::now();

        while (runTime.run())
        {

            runTime++;

            solverTimers::steps++;

            Info<< "Simulation Time = " << runTime.timeName() << "s" << tab << "CPU Time = "
                    << runTime.elapsedCpuTime() << "s" << endl;

            // Inductive field and heating of the ICP option; no action for CCP
            #include "solveInductive.H"

            // Adaptive 1D refinement of the plasma mesh, with the plasma side
            // of the interface detached (as for the plasma equations)
            #include "prolongStore.H"

            if (mesh.update())
            {
                #include "prolongApply.H"

                // The reaction rates are held per cell of the old mesh
                mspm().setChemistryOutdated();

                // The interface face is never split, but the plasma cell
                // behind it can be: the dielectric interpolation weights and
                // distances, which use the cell centres across the
                // interface, are recalculated after the next attach (below)
                dielectricWeightsOutdated = true;

                Info<< "Mesh changed: "
                    << returnReduce(mesh.nCells(), sumOp<label>())
                    << " cells" << endl;
            }

            photo.correct(mspm(), thermo.Te(), thermo.p());

            // Outer iterations. With chargedSpeciesTolerance in PIMPLE they
            // continue until the charged species stop changing: the largest
            // change of a charged density in an iteration, divided by the
            // largest total charged density sum |z| N, below the tolerance
            // (multiSpeciesPlasmaModel::chargedSpeciesResidual). One more,
            // final, iteration then follows (relaxation factors
            // "<field>Final"), as in pimpleControl. pimpleControl's own
            // residualControl takes the last solve of each field, which for
            // species with inner passes is always converged, and normalised
            // residuals stay near 1 for species near the density floor, so
            // neither can judge this. Reactions between charged species
            // conserve charge only when all species are converged to one
            // state.
            //
            // Step rejection (stepRejection, default on with
            // chargedSpeciesTolerance): a step whose outer iterations do not
            // converge within nOuterCorrectors is undone (all registered
            // fields back to the start of the step) and retried with half
            // the step, down to deltaTMin. A relative change above 1 after
            // the second iteration (larger than the total charged density)
            // ends the iterations at once. At deltaTMin an unconverged step
            // is accepted with a warning; a diverging one stops the run.
            // The retry stays at the same time index, so the old-time fields
            // keep the start of the step (Euler time stepping only).
            const dictionary& pimpleDict = mesh.solutionDict().subDict("PIMPLE");

            const scalar chargedSpeciesTolerance =
                pimpleDict.lookupOrDefault<scalar>("chargedSpeciesTolerance", 0);

            bool stepRejected = false;

            // Set when the outer loop has solved the electron energy equation
            bool TeSolvedInOuterLoop = false;

            if (chargedSpeciesTolerance > 0)
            {
                const label nOuterMax =
                    pimpleDict.lookupOrDefault<label>("nOuterCorrectors", 1);

                const Switch stepRejection
                (
                    pimpleDict.lookupOrDefault<Switch>("stepRejection", true)
                );

                // Optional (electronTemperatureInOuterLoop, default off):
                // electron energy equation in every outer iteration, so that
                // the species fluxes (mobility, rates) and the electron
                // temperature converge together. By default it is solved
                // once after the loop and the species use the electron
                // temperature of the start of the step, a splitting error of
                // first order in the step. In the 1 MHz air DBD both converge
                // to the same pulse as the step goes to zero; in the loop the
                // step costs 2-3 times more and is not more accurate at large
                // steps. With it on, the loop also needs the electron energy
                // density Ne*Te to stop changing: largest change in a cell
                // over its largest value (cells without electrons, whose Te
                // is not determined, do not hold it up).
                const Switch electronTemperatureInOuterLoop
                (
                    pimpleDict.lookupOrDefault<Switch>
                    (
                        "electronTemperatureInOuterLoop",
                        false
                    )
                );

                const label electronI = mspm().species()["electron"];

                TeSolvedInOuterLoop = electronTemperatureInOuterLoop;

                const scalar tStart = runTime.value() - runTime.deltaTValue();

                PtrList<stepSnapshot> snapshots(dielectricRegions.size() + 1);

                if (stepRejection)
                {
                    snapshots.set(0, new stepSnapshot(mesh));

                    forAll(dielectricRegions, i)
                    {
                        snapshots.set
                        (
                            i + 1,
                            new stepSnapshot(dielectricRegions[i])
                        );
                    }

                    forAll(snapshots, i)
                    {
                        snapshots[i].store();
                    }
                }

                label outerI = 0;
                scalar lastOuterChange = 0;

                while (true)
                {
                    outerI = 0;
                    bool finalOuter = false;
                    bool outerConverged = false;
                    bool outerDiverged = false;

                    while (true)
                    {
                        outerI++;

                        if (finalOuter || outerI >= nOuterMax)
                        {
                            finalOuter = true;
                            mesh.solutionDict().add("finalIteration", true);
                        }

                        #include "plasmaDielectricOuterIteration.H"

                        scalar change = mspm().chargedSpeciesResidual();

                        if (electronTemperatureInOuterLoop)
                        {
                            const scalarField NeTePrev
                            (
                                mspm().N(electronI).internalField()
                               *thermo.Te().internalField()
                            );

                            {
                                const double tTimerE = solverTimers::now();

                                pem.ecorrect(chemistry, E);

                                solverTimers::energy += solverTimers::now() - tTimerE;
                            }

                            const scalarField NeTe
                            (
                                mspm().N(electronI).internalField()
                               *thermo.Te().internalField()
                            );

                            change = max
                            (
                                change,
                                gMax(mag(NeTe - NeTePrev))
                               /max(gMax(NeTe), VSMALL)
                            );
                        }

                        lastOuterChange = change;

                        if (finalOuter)
                        {
                            // nOuterCorrectors 1: a single pass, accepted as it is
                            // (0D, where a second pass would repeat the first)
                            if (nOuterMax == 1)
                            {
                                outerConverged = true;
                            }

                            mesh.solutionDict().remove("finalIteration");
                            break;
                        }

                        if (outerI > 1 && change < chargedSpeciesTolerance)
                        {
                            finalOuter = true;
                            outerConverged = true;
                        }
                        else if
                        (
                            stepRejection && outerI > 2
                         && (change > 1 || change != change)
                        )
                        {
                            outerDiverged = true;
                            break;
                        }
                    }

                    if (outerConverged)
                    {
                        Info<< "Outer iterations: " << outerI
                            << ", converged" << endl;

                        if (maxIonizationNumber <= 0)
                        {
                            break;
                        }

                        {
                            const scalarField nu
                            (
                                chemistry.dRRDi(ionizationElectronI)()
                               .internalField()
                            );
                            const scalarField& Ne =
                                mspm().N(ionizationElectronI).internalField();
                            const scalarField& TeCells =
                                thermo.Te().internalField();
                            const scalar TeLimit = 0.999*mspm().TeMax();

                            scalar nuMax = 0;
                            forAll(nu, celli)
                            {
                                if
                                (
                                    Ne[celli] >= ionizationNumberMinDensity
                                 && TeCells[celli] < TeLimit
                                )
                                {
                                    nuMax = max(nuMax, nu[celli]);
                                }
                            }
                            nuIonizationMax = returnReduce(nuMax, maxOp<scalar>());
                        }

                        const scalar deltaT = runTime.deltaTValue();
                        const scalar ionNumber = nuIonizationMax*deltaT;

                        if
                        (
                            ionNumber <= maxIonizationNumber
                         || !stepRejection
                         || deltaT <= deltaTMin*(1 + SMALL)
                        )
                        {
                            break;
                        }

                        // Undo the step and retry with a step within the bound
                        forAll(snapshots, i)
                        {
                            snapshots[i].restore();
                        }

                        const scalar deltaTRetry = max
                        (
                            min(0.5*deltaT, 0.9*maxIonizationNumber/nuIonizationMax),
                            deltaTMin
                        );

                        runTime.setDeltaT(deltaTRetry, false);
                        runTime.setTime(tStart + deltaTRetry, runTime.timeIndex());

                        stepRejected = true;

                        Info<< "Step rejected: ionization number " << ionNumber
                            << " > " << maxIonizationNumber
                            << ", retrying with deltaT = " << deltaTRetry
                            << ", Simulation Time = " << runTime.timeName()
                            << "s" << endl;

                        continue;
                    }

                    Info<< "Outer iterations: " << outerI
                        << ", NOT converged: relative change "
                        << lastOuterChange << " (tolerance "
                        << chargedSpeciesTolerance << ")" << endl;

                    const scalar deltaT = runTime.deltaTValue();

                    if (!stepRejection)
                    {
                        break;
                    }

                    if (deltaT <= deltaTMin*(1 + SMALL))
                    {
                        if (outerDiverged)
                        {
                            FatalErrorIn(args.executable())
                                << "Outer iterations diverge at deltaTMin = "
                                << deltaTMin << ", time " << runTime.value()
                                << exit(FatalError);
                        }

                        Info<< "Step accepted unconverged at deltaTMin"
                            << endl;
                        break;
                    }

                    // Undo the step and retry with half of it
                    forAll(snapshots, i)
                    {
                        snapshots[i].restore();
                    }

                    const scalar deltaTRetry = max(0.5*deltaT, deltaTMin);

                    runTime.setDeltaT(deltaTRetry, false);
                    runTime.setTime(tStart + deltaTRetry, runTime.timeIndex());

                    stepRejected = true;

                    Info<< "Step rejected: retrying with deltaT = "
                        << deltaTRetry << ", Simulation Time = "
                        << runTime.timeName() << "s" << endl;
                }

                // After a rejection the step is held at the accepted one and
                // then grows by at most deltaTIncreaseAfterRejection per step
                // (only on steps that converge within half of
                // nOuterCorrectors), instead of returning at once to the
                // current-limited step that failed
                if (stepRejected)
                {
                    deltaTRejectionCap = runTime.deltaTValue();
                }
                else if
                (
                    deltaTRejectionCap < GREAT
                 && (2*outerI <= nOuterMax || nOuterMax == 1)
                )
                {
                    deltaTRejectionCap *= pimpleDict.lookupOrDefault<scalar>
                    (
                        "deltaTIncreaseAfterRejection",
                        1.2
                    );

                    if (deltaTRejectionCap >= deltaTMax)
                    {
                        deltaTRejectionCap = GREAT;
                    }
                }
            }
            else
            {
                while (pimple.loop())
                {
                    #include "plasmaDielectricOuterIteration.H"
                }
            }

            gradTe = mspm().gradTe();


                scalar Cofactor = mspm().divFe();

                if (!TeSolvedInOuterLoop)
                {
                    {
                        const double tTimerE = solverTimers::now();

                        pem.ecorrect(chemistry, E);

                        solverTimers::energy += solverTimers::now() - tTimerE;
                    }
                }

                #include "postStepTotalCurrent.H"

                #include "postStepPlasmaPower.H"
                #include "cycleJump.H"
        #include "gasHeating.H"
        #include "rateTally.H"
                #include "slowJump.H"
                #include "residence.H"
                #include "henryExchange.H"
                #include "replay.H"
                #include "stepWindows.H"

                #include "postStepModeDiagnostics.H"

                #include "flowStep.H"

                scalar deltaTNew = MaxCo/(Cofactor+1e-10);

                // Current-based limit from the electrodes (optional)
                {
                    scalar deltaTI = currentLimitedDeltaT(Phi);

                    forAll(PhiD, i)
                    {
                        deltaTI = min(deltaTI, currentLimitedDeltaT(PhiD[i]));
                    }

                    if (deltaTI < GREAT)
                    {
                        Info<< "Current-limited deltaT = " << deltaTI
                            << endl;
                        deltaTNew = min(deltaTNew, deltaTI);
                    }
                }

                deltaTNew = min(deltaTNew,deltaTMax);

                deltaTNew = min(deltaTNew, deltaTRejectionCap);

                if (maxIonizationNumber > 0 && nuIonizationMax > 0)
                {
                    deltaTNew = min
                    (
                        deltaTNew,
                        maxIonizationNumber/nuIonizationMax
                    );
                }

                if (deltaTMaxDischarge < GREAT)
                {
                    const surfaceScalarField Ic(mspm().netChargeFaceFlux());

                    scalar maxIc = gMax(mag(Ic.internalField()));

                    // Local maxima, then one reduction: the number of patches
                    // (processor patches) differs between the ranks
                    forAll(Ic.boundaryField(), patchi)
                    {
                        const scalarField magIc(mag(Ic.boundaryField()[patchi]));
                        if (magIc.size()) { maxIc = max(maxIc, max(magIc)); }
                    }
                    reduce(maxIc, maxOp<scalar>());

                    if (maxIc > dischargeCurrent)
                    {
                        deltaTNew = min(deltaTNew, deltaTMaxDischarge);
                    }
                }

                deltaTNew = max(deltaTNew,deltaTMin);

                #include "replayDeltaT.H"
                #include "henryDeltaT.H"
                runTime.setDeltaT(deltaTNew);


            if (stopCheck.converged())
            {
                runTime.writeAndEnd();
            }

            if (timingReport && runTime.outputTime())
            {
                #include "reportTimers.H"
            }

            if (runTime.write() && restartCapabale)
            {

                thermo.Te().write();

                thermo.T().write();

                thermo.Tion().write();

                thermo.p().write();

                Phi.write();

                eps.write();


                surfC.write();

                forAll(dielectricRegions, i)
                {
                    PhiD[i].write();

                    ED[i].write();

                    epsD[i].write();


                }

                // Copy N(i) with its boundary conditions, so that their settings
                // (e.g. seec) are written and restarts read them back
                forAll(composition.Y(), i)
                {
                    volScalarField specN
                    (
                        IOobject
                        (
                            composition.species()[i],
                            runTime.timeName(),
                            mesh
                        ),
                        mspm().N(i)
                    );
                    specN.write();
                }
            }
        }
    }
    else if (solutionDomain == "plasma")
    {
        #include "refreshProcessorPatches.H"

        // Step controls of the converged outer loop (plasmaConvergedStep.H)
        #include "createStepControls.H"
        #include "createSlowJump.H"
        #include "createResidence.H"
        #include "createHenryExchange.H"
        #include "createGasHeating.H"
        #include "createRateTally.H"
        #include "createReplay.H"
        #include "createStepWindows.H"

        solverTimers::start = solverTimers::now();

        while (runTime.run())
        {


            runTime++;

            solverTimers::steps++;

            Info<< "Simulation Time = " << runTime.timeName() << "s" << tab << "CPU Time = "
                << runTime.elapsedCpuTime() << "s" << endl;

            // Adaptive mesh refinement: the fields are mapped onto the new
            // mesh, and the Poisson equation below is solved on it before
            // the plasma equations use the electric field
            #include "prolongStore.H"

            if (mesh.update())
            {
                #include "prolongApply.H"

                // The reaction rates are held per cell of the old mesh
                mspm().setChemistryOutdated();

                Info<< "Mesh changed: "
                    << returnReduce(mesh.nCells(), sumOp<label>())
                    << " cells" << endl;
            }


            // Inductive field and heating of the ICP option (electroMagnetics
            // dischargeType ICP); no action for CCP
            #include "solveInductive.H"

            // Outer iterations: with chargedSpeciesTolerance in PIMPLE the
            // converged outer loop with step rejection (plasmaConvergedStep.H,
            // as in the plasmaDielectric branch), otherwise the PIMPLE loop
            const dictionary& pimpleDict =
                mesh.solutionDict().subDict("PIMPLE");

            const scalar chargedSpeciesTolerance =
                pimpleDict.lookupOrDefault<scalar>("chargedSpeciesTolerance", 0);

            // Set when the outer loop has solved the electron energy
            // equation, with the step factor of its last solve
            bool TeSolvedInOuterLoop = false;
            scalar CofactorTe = 0;

            if (chargedSpeciesTolerance > 0)
            {
                #include "plasmaConvergedStep.H"
            }
            else
            {
                while (pimple.loop())
                {
                    #include "plasmaOuterIteration.H"
                }
            }

            // gradTe of plasmaEqn.H holds: the species do not change Te

            // The step limit from the fluxes is needed only for a variable
            // time step
            const bool variableDeltaT = deltaTMax > deltaTMin;

            scalar Cofactor1 = variableDeltaT ? mspm().divFe() : 0;

        // With a prescribed Te (zeroD) the electron energy equation is not
        // solved; with electronTemperatureInOuterLoop it was solved in the
        // outer loop
        const double tTimerE = solverTimers::now();

        scalar Cofactor2 = CofactorTe;

        if (!TeSolvedInOuterLoop)
        {
            Cofactor2 = mspm().fixesTe() ? 0 : pem.ecorrect(chemistry, E);
        }

        solverTimers::energy += solverTimers::now() - tTimerE;

        scalar Cofactor = max(Cofactor1,Cofactor2);

        if (runTime.outputTime())
        {
            meshSize = mspm().meshParameter();

            Info << "Mesh Size Reciprocal = " << gMax(meshSize) << endl;
        }

            #include "gasHeating.H"
            #include "rateTally.H"
            #include "slowJump.H"
            #include "residence.H"
            #include "henryExchange.H"
            #include "replay.H"
            #include "stepWindows.H"
            #include "flowStep.H"

            scalar deltaTNew = MaxCo/(Cofactor+1e-10);

            // Current-based limit from the electrodes (optional)
            {
                const scalar deltaTI = currentLimitedDeltaT(Phi);

                if (deltaTI < GREAT)
                {
                    Info<< "Current-limited deltaT = " << deltaTI
                        << endl;
                    deltaTNew = min(deltaTNew, deltaTI);
                }
            }

            deltaTNew = min(deltaTNew,deltaTMax);

            // Limits of the converged outer loop (plasmaConvergedStep.H):
            // the step after a rejection, the ionization number and the
            // step while the discharge conducts
            deltaTNew = min(deltaTNew, deltaTRejectionCap);

            if (maxIonizationNumber > 0 && nuIonizationMax > 0)
            {
                deltaTNew = min(deltaTNew, maxIonizationNumber/nuIonizationMax);
            }

            if (deltaTMaxDischarge < GREAT)
            {
                const surfaceScalarField Ic(mspm().netChargeFaceFlux());

                scalar maxIc = gMax(mag(Ic.internalField()));

                forAll(Ic.boundaryField(), patchi)
                {
                    const scalarField magIc(mag(Ic.boundaryField()[patchi]));
                    if (magIc.size()) { maxIc = max(maxIc, max(magIc)); }
                }
                reduce(maxIc, maxOp<scalar>());

                if (maxIc > dischargeCurrent)
                {
                    deltaTNew = min(deltaTNew, deltaTMaxDischarge);
                }
            }

            deltaTNew = max(deltaTNew,deltaTMin);

            #include "replayDeltaT.H"
            #include "henryDeltaT.H"
            runTime.setDeltaT(deltaTNew);

            Info << "New timestep = " << runTime.deltaTValue() << endl;


            if (stopCheck.converged())
            {
                runTime.writeAndEnd();
            }

            if (timingReport && runTime.outputTime())
            {
                #include "reportTimers.H"
            }

            if (runTime.write() && restartCapabale)
            {
                thermo.Te().write();

                thermo.T().write();

                thermo.Tion().write();

                thermo.p().write();

                Phi.write();

                forAll(composition.Y(), i)
                {
                    volScalarField specN
                    (
                        IOobject
                        (
                            composition.species()[i],
                            runTime.timeName(),
                            mesh
                        ),
                        mspm().N(i)
                    );
                    specN.write();
                }
            }
        }
    }
    if (timingReport)
    {
        #include "reportTimers.H"
    }

    return(0);
}


// ************************************************************************* //
