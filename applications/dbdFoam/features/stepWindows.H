// Step limit from the drive, see createStepWindows.H: sets deltaTMax for the next step
if (swActive)
{
    const scalar t = runTime.value();
    const scalar tt = t - swPeriod*::floor(t/swPeriod);
    scalar dtNext = swDtOff;
    bool inside = false;
    scalar toNext = GREAT;
    forAll(swWindows, k)
    {
        const scalar s = swWindows[k].first();
        const scalar e = swWindows[k].second();
        if (tt >= s - 1e-15 && tt < e) { inside = true; }
        const scalar d = s > tt + 1e-15 ? s - tt : s + swPeriod - tt;
        toNext = min(toNext, d);
    }
    if (inside)
    {
        dtNext = swDtOn;
    }
    else
    {
        dtNext = max(min(swDtOff, toNext), swDtOn);
    }
    deltaTMax = dtNext;
    if (swSeed > 0)
    {
        const label ie = composition.species()[word("electron")];
        const label ii = composition.species()[swSeedIon];
        volScalarField& Ne = const_cast<volScalarField&>(mspm().N(ie));
        volScalarField& Ni = const_cast<volScalarField&>(mspm().N(ii));
        bool changed = false;
        forAll(Ne.internalField(), c)
        {
            const scalar add = swSeed - Ne.internalField()[c];
            if (add > 0)
            {
                Ne.internalField()[c] += add;
                Ni.internalField()[c] += add;
                changed = true;
            }
        }
        if (changed)
        {
            Ne.correctBoundaryConditions();
            Ni.correctBoundaryConditions();
            thermo.composition().Y(ie) = Ne*mspm().W(ie)/thermo.rho()/plasmaConstants::A;
            thermo.composition().Y(ii) = Ni*mspm().W(ii)/thermo.rho()/plasmaConstants::A;
            mspm().setChemistryOutdated();
        }
    }
}
