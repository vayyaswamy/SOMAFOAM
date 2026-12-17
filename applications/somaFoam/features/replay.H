// Phase-resolved replay, see createReplay.H. Runs after every accepted full step.
// With stride M > 1 every replay step is M times the snapshot interval, so that a replayed
// cycle covers M periods and ends on a period boundary (tc0 + M*period).
if (rpActive)
{
    const scalar rpt = runTime.value();
    const scalarField& rpNe = mspm().N(rpElectron).internalField();
    const scalarField& rpTe = thermo.Te().internalField();
    bool rpBegin = false;

    if (rpMode == 0)
    {
        const scalar ph = rpt/rpT - std::floor(rpt/rpT + 0.5);
        if (rpt >= rpStart*rpT - rpTol && mag(ph)*rpT < rpTol) { rpBegin = true; }
    }
    else if (rpMode == 1)
    {
        // time integrals of the recorded fields over the step (end-of-step values, as the
        // implicit step of the full solver uses them)
        const scalar dt = runTime.deltaTValue();
        {
            forAll(rpCh, s)
            {
                const scalarField& N = mspm().N(rpCh[s]).internalField();
                forAll(N, c) { rpAcc[s*rpNc + c] += dt*N[c]; }
            }
            const label b = rpCh.size();
            const scalarField& Ti = thermo.Tion().internalField();
            const scalarField P(Jnet.internalField() & E.internalField());
            const vectorField& EI = E.internalField();
            forAll(rpTe, c)
            {
                rpAcc[b*rpNc + c] += dt*rpTe[c];
                rpAcc[(b + 1)*rpNc + c] += dt*Ti[c];
                rpAcc[(b + 2)*rpNc + c] += dt*P[c];
                rpAcc[(b + 3)*rpNc + c] += dt*EI[c].x();
                rpAcc[(b + 4)*rpNc + c] += dt*EI[c].y();
                rpAcc[(b + 5)*rpNc + c] += dt*EI[c].z();
            }
            rpAccDt += dt;
        }
        // largest relative change of the electron density and Te since the last snapshot
        const scalar neMax = gMax(rpNe);
        scalar ch = 0;
        forAll(rpNe, c)
        {
            if (rpNe[c] > 1e-3*neMax)
            {
                ch = max(ch, mag(rpNe[c] - rpLastNe[c])/max(rpLastNe[c], 1e-3*neMax));
                ch = max(ch, mag(rpTe[c] - rpLastTe[c])/max(rpLastTe[c], SMALL));
            }
        }
        reduce(ch, maxOp<scalar>());
        const bool endRec = (rpt >= rpT0 + rpT - rpTol);
        if (ch > rpThr || rpAccDt >= rpMaxSpacing*(1 - 1e-9) || endRec)
        {
            rpPhase.append(endRec ? rpT : rpt - rpT0);
            forAll(rpAcc, i) { rpData.append(rpAcc[i]/rpAccDt); }
            rpAcc = 0; rpAccDt = 0;
            rpLastNe = rpNe; rpLastTe = rpTe;
            if (rpPhase.size() > rpMaxSnap)
            {
                FatalErrorIn("replay") << "more than maxSnapshots = " << rpMaxSnap
                    << " snapshots in one cycle; raise threshold or maxSnapshots" << exit(FatalError);
            }
        }

        if (endRec)
        {
            const label K = rpPhase.size();
            // gas energy of the recorded cycle, volume mean [J/m3], and the length of the next replay
            scalar Erec = 0;
            {
                const label b = rpCh.size();
                const scalarField& V = mesh.V().field();
                const scalar Vt = gSum(V);
                for (label k = 0; k < K; k++)
                {
                    scalar Pm = 0;
                    forAll(V, c) { Pm += rpData[(k*rpNf + b + 2)*rpNc + c]*V[c]; }
                    reduce(Pm, sumOp<scalar>());
                    Erec += (rpPhase[k] - (k ? rpPhase[k - 1] : 0))*Pm/Vt;
                }
            }
            if (rpEprev > 0)
            {
                const scalar rel = mag(Erec - rpEprev)/rpEprev;
                if (rel < rpTolE) { rpCyclesNow = min(2*rpCyclesNow, rpMaxCycles); }
                else if (rel > 2*rpTolE) { rpCyclesNow = max(rpCyclesNow/2, label(1)); }
                Info<< "replay: gas energy of the cycle " << Erec << " J/m3, change " << rel
                    << ", next replay " << rpCyclesNow << " cycles" << endl;
            }
            rpEprev = Erec;
            rpERec = Erec;
            Info<< "replay: recorded the cycle from " << rpT0 << " s in " << K << " snapshots" << endl;

            // state at the end of the recorded cycle, restored after every replayed cycle
            PtrList<scalarField> endN(rpCh.size());
            forAll(rpCh, s) { endN.set(s, new scalarField(mspm().N(rpCh[s]).internalField())); }
            const scalarField endTe(thermo.Te().internalField());
            const scalarField endTi(thermo.Tion().internalField());
            const vectorField endE(E.internalField());

            PtrList<Switch>& ss = mspm().speciesSolutionSwitches();
            List<bool> ssOld(rpCh.size());
            forAll(rpCh, s) { ssOld[s] = ss[rpCh[s]]; ss[rpCh[s]] = Switch(false); }
            const scalar dtKeep = runTime.deltaTValue();
            const scalar tEnd = runTime.endTime().value();

            for (label cyc = 0; cyc < rpCyclesNow && runTime.value() < tEnd - rpTol; cyc++)
            {
                const double wall0 = solverTimers::now();
                const scalar tc0 = runTime.value();
                bool rpWrite = false;   // a write time was crossed in this replayed cycle
                DynamicList<word> rpPartial;   // partial time dirs written inside the cycle
                for (label k = 0; k < K && runTime.value() < tEnd - rpTol; k++)
                {
                    runTime.setDeltaT(tc0 + rpStride*rpPhase[k] - runTime.value(), false);
                    runTime++;
                    if (runTime.outputTime()) { rpWrite = true; rpPartial.append(runTime.timeName()); }
                    if (!gasThermoFixed)
                    {
                        thermo.correct();
                        if (!flowOn) { rho = thermo.rho(); }
                    }
                    const label o = k*rpNf*rpNc;
                    forAll(rpCh, s)
                    {
                        const label i = rpCh[s];
                        volScalarField& N = const_cast<volScalarField&>(mspm().N(i));
                        scalarField& NI = N.internalField();
                        forAll(NI, c) { NI[c] = rpData[o + s*rpNc + c]; }
                        N.correctBoundaryConditions();
                        thermo.composition().Y(i) = N*mspm().W(i)/thermo.rho()/plasmaConstants::A;
                    }
                    const label b = rpCh.size();
                    {
                        scalarField& TeI = thermo.Te().internalField();
                        scalarField& TiI = thermo.Tion().internalField();
                        vectorField& EI = E.internalField();
                        forAll(TeI, c)
                        {
                            TeI[c] = rpData[o + b*rpNc + c];
                            TiI[c] = rpData[o + (b + 1)*rpNc + c];
                            EI[c] = vector
                            (
                                rpData[o + (b + 3)*rpNc + c],
                                rpData[o + (b + 4)*rpNc + c],
                                rpData[o + (b + 5)*rpNc + c]
                            );
                        }
                        thermo.Te().correctBoundaryConditions();
                        thermo.Tion().correctBoundaryConditions();
                        E.correctBoundaryConditions();
                    }
                    mspm().setChemistryOutdated();
                    mspm().updateChemistryCollFreq(chemistry);
                    mspm().correct(Y, E, chemistry, fields);      // neutral species only
                    if (rpMix)
                    {
                        const scalarField& V = mesh.V().field();
                        const scalar Vt = gSum(V);
                        forAll(composition.species(), i)
                        {
                            const word& n = composition.species()[i];
                            if (n == "N2" || n == "O2" || mag(mspm().z(i)) > 0.5) { continue; }
                            volScalarField& N = const_cast<volScalarField&>(mspm().N(i));
                            N.internalField() = gSum(N.internalField()*V)/Vt;
                            N.correctBoundaryConditions();
                            thermo.composition().Y(i) = N*mspm().W(i)/thermo.rho()/plasmaConstants::A;
                        }
                        mspm().setChemistryOutdated();
                    }

                    if (ghActive)
                    {
                        volScalarField& Tg = thermo.T();
                        scalarField& TI = Tg.internalField();
                        const scalarField Told(TI);
                        const scalarField& pI = thermo.p().internalField();
                        const scalar dts = runTime.deltaTValue();
                        scalar Pmean = 0;
                        forAll(TI, c)
                        {
                            const scalar P = rpData[o + (b + 2)*rpNc + c];
                            const scalar ncp = 3.5*pI[c]/Told[c];
                            TI[c] = (Told[c] + dts*(ghFraction*max(P, 0.0)/ncp + ghTwall/ghTau))/(1 + dts/ghTau);
                            Pmean += P;
                        }
                        Tg.correctBoundaryConditions();
                        if (ghIsobaric)
                        {
                            const scalarField sc(Told/TI);
                            forAll(composition.species(), i)
                            {
                                const word& n = composition.species()[i];
                                if (n == "N2" || n == "O2" || mag(mspm().z(i)) > 0.5) { continue; }
                                volScalarField& N = const_cast<volScalarField&>(mspm().N(i));
                                N.internalField() *= sc;
                                N.correctBoundaryConditions();
                                thermo.composition().Y(i).internalField() *= sc;
                            }
                        }
                        mspm().setChemistryOutdated();
                        reduce(Pmean, sumOp<scalar>());
                        ghEnergy += dts*Pmean/returnReduce(TI.size(), sumOp<label>());
                    }
                    #include "residence.H"
                }

                // end of the replayed cycle: the charged species and fields of the end of the record
                forAll(rpCh, s)
                {
                    const label i = rpCh[s];
                    volScalarField& N = const_cast<volScalarField&>(mspm().N(i));
                    N.internalField() = endN[s];
                    N.correctBoundaryConditions();
                    thermo.composition().Y(i) = N*mspm().W(i)/thermo.rho()/plasmaConstants::A;
                }
                thermo.Te().internalField() = endTe; thermo.Te().correctBoundaryConditions();
                thermo.Tion().internalField() = endTi; thermo.Tion().correctBoundaryConditions();
                E.internalField() = endE; E.correctBoundaryConditions();
                mspm().setChemistryOutdated();
                mspm().updateChemistryCollFreq(chemistry);

                // restart set at the period boundary if a write time was crossed, or at the end
                if (rpWrite || runTime.value() >= tEnd - rpTol)
                {
                    #include "replayWrite.H"
                    // the step that crossed the write time left a partial directory (auto-written
                    // fields and function-object averages only), which a restart from latestTime
                    // would pick up; it is removed now that the complete set has been written
                    forAll(rpPartial, j)
                    {
                        if (rpPartial[j] != runTime.timeName()) { rmDir(runTime.path()/rpPartial[j]); }
                    }
                }

                const scalar wall = solverTimers::now() - wall0;
                Info<< "replay: replayed the cycle to " << runTime.value() << " s in " << K
                    << " steps, " << wall << " s" << endl;
                if (rpFile.valid())
                {
                    rpFile() << runTime.value() << " 2 " << K << " " << wall << " " << rpERec;
                    const char* names[] = {"O3", "O", "NO", "NO2", "N2O", "O2a"};
                    for (int j = 0; j < 6; j++)
                    {
                        scalar m = -1;
                        if (mspm().species().contains(names[j]))
                        {
                            const scalarField& N = mspm().N(word(names[j])).internalField();
                            m = gSum(N*mesh.V().field())/gSum(mesh.V().field());
                        }
                        rpFile() << " " << m;
                    }
                    rpFile() << endl;
                }
            }

            forAll(rpCh, s) { ss[rpCh[s]] = Switch(ssOld[s]); }
            runTime.setDeltaT(dtKeep, false);
            if (runTime.value() < tEnd - rpTol) { rpBegin = true; }
        }
    }

    if (rpBegin)
    {
        if (rpFile.valid() && rpMode == 1)
        {
            rpFile() << runTime.value() << " 1 " << rpPhase.size() << " 0 " << rpERec;
            const char* names[] = {"O3", "O", "NO", "NO2", "N2O", "O2a"};
            for (int j = 0; j < 6; j++)
            {
                scalar m = -1;
                if (mspm().species().contains(names[j]))
                {
                    const scalarField& N = mspm().N(word(names[j])).internalField();
                    m = gSum(N*mesh.V().field())/gSum(mesh.V().field());
                }
                rpFile() << " " << m;
            }
            rpFile() << endl;
        }
        rpMode = 1;
        rpT0 = runTime.value();
        rpPhase.clear(); rpData.clear();
        rpAcc = 0; rpAccDt = 0;
        rpLastNe = mspm().N(rpElectron).internalField();
        rpLastTe = thermo.Te().internalField();
        Info<< "replay: recording the cycle from " << rpT0 << " s" << endl;
    }
}
