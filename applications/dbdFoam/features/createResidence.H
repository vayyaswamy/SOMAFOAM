// Residence-time exchange (residence.H): the 1D cell is one slice of a flow reactor
// with residence time tau; each solved neutral relaxes towards its inlet density,
// N <- (N + dt Nin/tau)/(1 + dt/tau). controlDict:
// residence { active yes; tau 1e-2; species (O3 NO ...); inflow { O3 0; } }
// Without species, all neutral species except the background gases N2 and O2.
const dictionary rtDict
(
    runTime.controlDict().found("residence")
  ? runTime.controlDict().subDict("residence") : dictionary()
);
const bool rtActive = rtDict.lookupOrDefault<Switch>("active", false);
const scalar rtTau = rtDict.lookupOrDefault<scalar>("tau", GREAT);
const dictionary rtInflow(rtDict.found("inflow") ? rtDict.subDict("inflow") : dictionary());
labelList rtSpecies(0);
scalarList rtIn(0);
if (rtActive)
{
    const wordList names(rtDict.found("species") ? wordList(rtDict.lookup("species")) : wordList());
    forAll(composition.species(), i)
    {
        const word& n = composition.species()[i];
        bool take = names.size() ? false : (mag(mspm().z(i)) < 0.5 && n != "N2" && n != "O2");
        forAll(names, k) { if (names[k] == n) { take = true; } }
        if (take)
        {
            rtSpecies.setSize(rtSpecies.size() + 1, i);
            rtIn.setSize(rtIn.size() + 1, rtInflow.lookupOrDefault<scalar>(n, 0.0));
        }
    }
    Info<< "residence: tau " << rtTau << " s for";
    forAll(rtSpecies, s) { Info<< " " << composition.species()[rtSpecies[s]]; }
    Info<< endl;
}
