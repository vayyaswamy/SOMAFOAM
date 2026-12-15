// Slow-species acceleration, see createSlowJump.H. At each period boundary the
// state of the slow species is stored averageCycles before the next jump; after
// relaxCycles periods their mean change per period d is extrapolated over m
// periods, N += m d. Fixed mode: one m for all species, limited so that no slow
// species changes by more than maxChange of its own maximum. Steady mode: one m per
// species from its estimated relaxation time (createSlowJump.H). Fast species, the
// electric field and the wall charge are not touched: they relax within a few
// periods to the new slow state.
if (sjActive && sjSpecies.size())
{
    const label k = label
    (
        ::floor((runTime.value() + 0.25*runTime.deltaTValue())/sjPeriod)
    );
    if (sjCycle < 0) { sjCycle = k; }

    if (k != sjCycle && runTime.value() < sjStartTime)
    {
        sjCycle = k; sjSince = 0; sjN.clear();
    }
    else if (k != sjCycle)
    {
        sjCycle = k;
        sjSince++;
        scalar m = 0, rate = 0, remain = -1;

        if (sjN.size() && sjSince >= sjRelax)
        {
            const scalarField& V = mesh.V().field();
            PtrList<scalarField> d(sjSpecies.size());
            scalarField tot(sjSpecies.size()), D(sjSpecies.size()), rs(sjSpecies.size());
            forAll(sjSpecies, s)
            {
                const scalarField& N = mspm().N(sjSpecies[s]).internalField();
                d.set(s, new scalarField((N - sjN[s])/scalar(sjSince - sjSnap)));
                rs[s] = gMax(mag(d[s]))/max(gMax(N), VSMALL);
                rate = max(rate, rs[s]);
                tot[s] = gSum(N*V);
                D[s] = gSum(d[s]*V);
            }
            const scalar mFixed = min(sjJump, sjMaxChange/max(rate, VSMALL));
            scalarField ms(sjSpecies.size(), mFixed);
            if (sjSteady)
            {
                // where no relaxation time is known (first jump, or a species still growing),
                // each species follows its own trend, limited by maxChange of itself: the common
                // mFixed is set by the fastest trace species and gave about one period for all
                forAll(sjSpecies, s)
                {
                    ms[s] = min(sjJump, sjMaxChange/max(rs[s], VSMALL));
                }
            }
            if (sjSteady && sjHavePrev)
            {
                bool all = true; remain = 0;
                forAll(sjSpecies, s)
                {
                    const scalar dD = D[s] - sjPrevD[s];
                    const scalar tau = mag(dD) > SMALL*max(mag(D[s]), VSMALL) ? -(tot[s] - sjPrevTot[s])/dD : -1;
                    if (tau > 0 && tau < GREAT)
                    {
                        ms[s] = min(sjDamp*tau, sjSteadyMax);
                        ms[s] = min(ms[s], sjSteadyChange/max(rs[s], VSMALL));
                        remain = max(remain, mag(tau*D[s])/max(mag(tot[s]), VSMALL));
                    }
                    else { all = false; }
                }
                if (!all) { remain = -1; }
                sjConverged = (sjTol > 0 && all && remain < sjTol) ? sjConverged + 1 : 0;
            }
            // local limit: no cell holding more than 1e-3 of the species maximum may lose more
            // than sjLocal of its own density in one jump. Without it the floor at 0.5 N below
            // clipped the losing cells only, so the jump raised the integral against its trend.
            forAll(sjSpecies, s)
            {
                const scalarField& N = mspm().N(sjSpecies[s]).internalField();
                const scalar nMax = gMax(N);
                scalar lim = GREAT;
                forAll(N, c)
                {
                    if (d[s][c] < 0 && N[c] > 1e-3*nMax) { lim = min(lim, N[c]/(-d[s][c])); }
                }
                reduce(lim, minOp<scalar>());
                ms[s] = min(ms[s], sjLocal*lim);
            }
            m = max(ms);
            if (m >= 1)
            {
                forAll(sjSpecies, s)
                {
                    if (ms[s] < 1) { continue; }
                    const label i = sjSpecies[s];
                    volScalarField& N = const_cast<volScalarField&>(mspm().N(i));
                    scalarField& NI = N.internalField();
                    const scalar before = gSum(NI*mesh.V().field());
                    forAll(NI, c) { NI[c] = max(NI[c] + ms[s]*d[s][c], 0.5*NI[c]); }
                    const scalar after = gSum(NI*mesh.V().field());
                    Info<< "slowJump: " << sjNames[s] << " m " << ms[s]
                        << " change " << after - before << " expected " << ms[s]*D[s] << endl;
                    N.correctBoundaryConditions();
                    mspm().limitField(N, mspm().densityFloor());
                    thermo.composition().Y(i) =
                        N*mspm().W(i)/thermo.rho()/plasmaConstants::A;
                }
                mspm().setChemistryOutdated();
                sjSkipped += m;
            }
            else { m = 0; }
            sjPrevTot = tot; sjPrevD = D; sjHavePrev = true;
            sjSince = 0;
            if (Pstream::master())
            {
                OFstream st(sjStateFile);
                st.precision(15);
                st << sjSkipped << " " << label(sjHavePrev) << " " << sjSpecies.size() << nl;
                forAll(sjSpecies, s) { st << sjPrevTot[s] << " "; }
                st << nl;
                forAll(sjSpecies, s) { st << sjPrevD[s] << " "; }
                st << nl;
            }
        }

        if (sjSince == max(sjRelax - sjAverage, 0))
        {
            sjSnap = sjSince;
            sjN.clear();
            sjN.setSize(sjSpecies.size());
            forAll(sjSpecies, s)
            {
                sjN.set(s, new scalarField(mspm().N(sjSpecies[s]).internalField()));
            }
        }

        const scalar teq = runTime.value() + sjSkipped*sjPeriod;
        Info<< "slowJump: t " << runTime.value() << " jump " << m
            << " periods, skipped " << sjSkipped << ", equivalent time " << teq
            << " s, largest change per period " << rate
            << ", predicted remaining change " << remain << endl;
        if (Pstream::master())
        {
            sjFile << runTime.value() << " " << sjSkipped << " " << teq << " " << m << " " << rate;
            forAll(sjSpecies, s)
            {
                sjFile << " " << gSum(mspm().N(sjSpecies[s]).internalField()*mesh.V().field());
            }
            sjFile << " " << remain << "\n";
            sjFile.flush();
        }
        else
        {
            forAll(sjSpecies, s) { gSum(mspm().N(sjSpecies[s]).internalField()*mesh.V().field()); }
        }
        if (teq >= sjEquivalentEnd)
        {
            Info<< "slowJump: equivalent time " << teq << " reached, stopping" << endl;
            runTime.writeAndEnd();
        }
        else if (sjConverged >= 2)
        {
            Info<< "slowJump: steady state reached (predicted remaining change "
                << remain << " < " << sjTol << " twice), stopping" << endl;
            runTime.writeAndEnd();
        }
    }
}
