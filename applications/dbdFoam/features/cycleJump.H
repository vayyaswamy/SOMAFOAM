// Cycle jump: every relaxCycles periods the change of one period, at the same
// phase, is extrapolated over m periods, with one m for all charged species
// and the wall charge, so that Poisson's equation sees a consistent charge.
// m is limited to a change of maxChange of the largest density of any species.
// The electron temperature is kept. Not time accurate: for steady states only.
if (cjActive && !cjDone)
{
    const label k = label
    (
        ::floor((runTime.value() + 0.25*runTime.deltaTValue())/cjPeriod)
    );

    if (cjCycle < 0) { cjCycle = k; }

    if (k != cjCycle)
    {
        cjCycle = k;
        cjSince++;

        if (cjSpecies.empty())
        {
            forAll(composition.Y(), i)
            {
                if (mag(mspm().z(i)) > 0.5)
                {
                    cjSpecies.setSize(cjSpecies.size() + 1, i);
                }
            }
        }

        const label patchD = mesh.boundaryMesh().findPatchID(rp.dielectricRegionNames()[0]);

        if (cjN.size() && cjSince >= cjRelax)
        {
            scalar m = cjJump;
            scalar rate = 0;
            scalar cjLargest = 0;
            forAll(cjSpecies, s)
            {
                cjLargest = max(cjLargest, gMax(mspm().N(cjSpecies[s]).internalField()));
            }
            PtrList<scalarField> d(cjSpecies.size());

            forAll(cjSpecies, s)
            {
                const scalarField& N = mspm().N(cjSpecies[s]).internalField();
                d.set(s, new scalarField((N - cjN[s])/scalar(cjSince - cjSnap)));
                const scalar r = gMax(mag(d[s]))/max(gMax(N), VSMALL);
                Info<< "cycleJump: " << composition.species()[cjSpecies[s]]
                    << " max " << gMax(N) << " total "
                    << gSum(N*mesh.V().field())
                    << " change per cycle " << r << endl;

                // Species below 5% of the largest density do not limit m
                if (gMax(N) > 0.05*cjLargest) { rate = max(rate, r); }
            }

            m = min(m, cjMaxChange/max(rate, VSMALL));

            if (rate < cjTolerance)
            {
                cjDone = true;
                Info<< "cycleJump: converged, change per cycle " << rate << endl;
                runTime.writeAndEnd();
            }
            else if (m >= 1)
            {
                forAll(cjSpecies, s)
                {
                    const label i = cjSpecies[s];
                    volScalarField& N = const_cast<volScalarField&>(mspm().N(i));
                    scalarField& NI = N.internalField();

                    forAll(NI, c)
                    {
                        NI[c] = max(NI[c] + m*d[s][c], 0.5*NI[c]);
                    }

                    N.correctBoundaryConditions();
                    mspm().limitField(N, mspm().densityFloor());
                    thermo.composition().Y(i) =
                        N*mspm().W(i)/thermo.rho()/plasmaConstants::A;
                }

                scalarField& sg = surfC.boundaryField()[patchD];
                sg += m*(sg - cjSigma)/scalar(cjSince - cjSnap);
                mspm().setChemistryOutdated();
                cjEquivalent += m;
            }

            Info<< "cycleJump: t " << runTime.value() << " largest change per cycle "
                << rate << " jump " << (m >= 1 ? m : 0) << " cycles, skipped so far "
                << cjEquivalent << endl;

            cjSince = 0;
        }

        // Reference state, averageCycles before the next jump
        if (cjSince == max(cjRelax - cjAverage, 0))
        {
        cjSnap = cjSince;
        cjN.clear();
        cjN.setSize(cjSpecies.size());
        forAll(cjSpecies, s)
        {
            cjN.set(s, new scalarField(mspm().N(cjSpecies[s]).internalField()));
        }
        cjSigma = surfC.boundaryField()[patchD];
        }
    }
}
