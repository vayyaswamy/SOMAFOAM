// Reaction-rate tally for the hybrid 1D-0D coupling (rateTally.H). Every step it adds
// dt * (volume-averaged net rate of each reaction) [kmol/m3] to a running integral and
// writes the integrals every 'interval' seconds, so that differences of successive rows give
// the gap-averaged rate of every reaction resolved within the cycle. controlDict:
// rateTally { active yes; interval 1e-7; }
const dictionary rkDict
(
    runTime.controlDict().found("rateTally")
  ? runTime.controlDict().subDict("rateTally") : dictionary()
);
const bool rkActive = rkDict.lookupOrDefault<Switch>("active", false);
const scalar rkInterval = rkDict.lookupOrDefault<scalar>("interval", 1e-7);
typedef ODEChemistryModel<psiChemistryModel, constGasThermoPhysics> rkChemType;
const rkChemType* rkChem = dynamic_cast<const rkChemType*>(&chemistry);
if (rkActive && !rkChem)
{
    FatalErrorIn("createRateTally") << "chemistry is not ODEChemistryModel<psiChemistryModel, constGasThermoPhysics>"
        << exit(FatalError);
}
scalarField rkInt(rkActive ? rkChem->reactions().size() : 0, 0.0);
scalar rkNext = runTime.value() + rkInterval;
autoPtr<OFstream> rkFile;
if (rkActive)
{
    Info<< "rateTally: " << rkInt.size() << " reactions, interval " << rkInterval << " s" << endl;
    if (Pstream::master())
    {
        mkDir(runTime.path()/"rateTally");
        OFstream rl(runTime.path()/"rateTally"/"reactions.txt");
        forAll(rkChem->reactions(), j) { rl << j << " " << rkChem->reactions()[j] << nl; }
        rkFile.reset(new OFstream(runTime.path()/"rateTally"/"rateTally.dat"));
        rkFile().precision(10);
        rkFile() << "# t [s], then for each reaction the running integral of the volume-averaged net rate [kmol/m3]" << nl;
    }
}
