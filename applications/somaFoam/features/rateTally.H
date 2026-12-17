// See createRateTally.H
if (rkActive)
{
    const scalar dt = runTime.deltaTValue();
    const PtrList<Reaction<constGasThermoPhysics> >& RX = rkChem->reactions();
    const PtrList<volScalarField>& YY = rkChem->Y();
    const label nS = YY.size();
    const scalarField rhoI(thermo.rho()().internalField());
    const scalarField& TI = thermo.T().internalField();
    const scalarField& pI = thermo.p().internalField();
    const scalarField& TeI = thermo.Te().internalField();
    const scalarField& TionI = thermo.Tion().internalField();
    const scalarField& VI = mesh.V();
    const scalar Vt = gSum(VI);
    scalarField c(nS);
    scalar pf, cf, pr, cr; label lRef, rRef;
    forAll(rhoI, ci)
    {
        for (label i = 0; i < nS; i++) { c[i] = max(rhoI[ci]*YY[i][ci]/rkChem->specieThermo()[i].W(), 0.0); }
        const scalar w = dt*VI[ci]/Vt;
        forAll(RX, j)
        {
            rkInt[j] += w*rkChem->omega(RX[j], c, TI[ci], pI[ci], TeI[ci], TionI[ci], pf, cf, lRef, pr, cr, rRef);
        }
    }
    if (runTime.value() >= rkNext - 1e-6*rkInterval)
    {
        scalarField s(rkInt);
        reduce(s, sumOp<scalarField>());
        if (rkFile.valid())
        {
            rkFile() << runTime.value();
            forAll(s, j) { rkFile() << " " << s[j]; }
            rkFile() << nl;
        }
        while (rkNext <= runTime.value() + 1e-6*rkInterval) { rkNext += rkInterval; }
    }
}
