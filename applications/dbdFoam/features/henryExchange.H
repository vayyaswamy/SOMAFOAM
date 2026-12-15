// Henry's-law exchange with the gas, see createHenryExchange.H
if (hxActive && hxSpecies.size())
{
    const scalar dt = runTime.deltaTValue(), t = runTime.value();
    forAll(hxSpecies, s)
    {
        scalar sp;
        const scalar ng = hxGas(s, t, sp);
        if (hxGasSp[s] >= 0)
        {
            // value for the next step: n_g at its end
            scalar sp2;
            const scalar ngNext = hxGas(s, t + dt, sp2);
            volScalarField& G = const_cast<volScalarField&>(mspm().N(hxGasSp[s]));
            G.internalField() = max(ngNext, mspm().densityFloor());
            G.correctBoundaryConditions();
            thermo.composition().Y(hxGasSp[s]) = G*mspm().W(hxGasSp[s])/thermo.rho()/plasmaConstants::A;
            continue;
        }
        const label i = hxSpecies[s];
        const scalar f = dt*hxAV*hxKt[s]/hxH[s];
        volScalarField& N = const_cast<volScalarField&>(mspm().N(i));
        scalarField& NI = N.internalField();
        const scalar before = gAverage(NI);
        NI = (NI + f*hxH[s]*ng)/(1 + f);
        hxUptake[s] += gAverage(NI) - before;
        N.correctBoundaryConditions();
        mspm().limitField(N, mspm().densityFloor());
        thermo.composition().Y(i) = N*mspm().W(i)/thermo.rho()/plasmaConstants::A;
    }
    mspm().setChemistryOutdated();
    Info<< "henryExchange t " << t << " dt " << dt;
    forAll(hxSpecies, s)
    {
        scalar sp;
        Info<< " " << composition.species()[hxSpecies[s]] << " "
            << gAverage(mspm().N(hxSpecies[s]).internalField()) << " gas " << hxGas(s, t, sp)
            << " in " << hxUptake[s];
    }
    Info<< endl;
}
