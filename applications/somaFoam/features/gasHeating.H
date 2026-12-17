// Lumped gas temperature, see createGasHeating.H
if (ghActive)
{
    volScalarField& Tg = thermo.T();
    scalarField& TI = Tg.internalField();
    const scalarField Told(TI);
    const scalarField P(Jnet.internalField() & E.internalField());   // [W/m3]
    const scalarField& pI = thermo.p().internalField();
    const scalar dt = runTime.deltaTValue();
    forAll(TI, c)
    {
        const scalar ncp = 3.5*pI[c]/Told[c];   // [J/(m3 K)]
        TI[c] = (Told[c] + dt*(ghFraction*max(P[c], 0.0)/ncp + ghTwall/ghTau))/(1 + dt/ghTau);
    }
    Tg.correctBoundaryConditions();
    if (ghIsobaric)
    {
        const scalarField s(Told/TI);
        forAll(composition.species(), i)
        {
            const word& n = composition.species()[i];
            if (n == "N2" || n == "O2") { continue; }
            volScalarField& N = const_cast<volScalarField&>(mspm().N(i));
            N.internalField() *= s;
            N.correctBoundaryConditions();
            thermo.composition().Y(i).internalField() *= s;
        }
    }
    mspm().setChemistryOutdated();
    ghEnergy += dt*gAverage(P);
    if (ghFile.valid())
    {
        ghFile() << runTime.value() << " " << gAverage(TI) << " " << gMax(TI) << " " << gAverage(P) << " " << ghEnergy << nl;
    }
}
