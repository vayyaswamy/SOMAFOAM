// Residence-time exchange, see createResidence.H (implicit in the step).
if (rtActive && rtSpecies.size())
{
    const scalar f = runTime.deltaTValue()/rtTau;
    forAll(rtSpecies, s)
    {
        const label i = rtSpecies[s];
        volScalarField& N = const_cast<volScalarField&>(mspm().N(i));
        scalarField& NI = N.internalField();
        NI = (NI + f*rtIn[s])/(1 + f);
        N.correctBoundaryConditions();
        mspm().limitField(N, mspm().densityFloor());
        thermo.composition().Y(i) = N*mspm().W(i)/thermo.rho()/plasmaConstants::A;
    }
    mspm().setChemistryOutdated();
}
