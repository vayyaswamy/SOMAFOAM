// Lumped gas temperature (gasHeating.H), for the 0D model and as a cell-local
// model in 1D. In each cell
//     n cp dTg/dt = fraction*J.E - n cp (Tg - Twall)/tauCool,  n cp = 3.5 p/Tg,
// solved implicitly in the cooling term. With isobaric yes the gas expands at
// constant pressure: every solved species density (and its mass fraction) is
// multiplied by Tg_old/Tg_new each step. The background gases N2 and O2 must
// then appear only folded into the rate coefficients (conv_mech.py --foldAll),
// whose density factors carry (Tg/300)^-1. controlDict:
// gasHeating { active yes; fraction 1; tauCool 1e-3; Twall 300; isobaric yes; }
const dictionary ghDict
(
    runTime.controlDict().found("gasHeating")
  ? runTime.controlDict().subDict("gasHeating") : dictionary()
);
const bool ghActive = ghDict.lookupOrDefault<Switch>("active", false);
const scalar ghFraction = ghDict.lookupOrDefault<scalar>("fraction", 1.0);
const scalar ghTau = ghDict.lookupOrDefault<scalar>("tauCool", GREAT);
const scalar ghTwall = ghDict.lookupOrDefault<scalar>("Twall", 300.0);
const bool ghIsobaric = ghDict.lookupOrDefault<Switch>("isobaric", true);
autoPtr<OFstream> ghFile;
scalar ghEnergy = 0;    // deposited energy per unit volume, mean over cells [J/m3]
if (ghActive)
{
    Info<< "gasHeating: fraction " << ghFraction << ", tauCool " << ghTau
        << " s, Twall " << ghTwall << " K, isobaric " << ghIsobaric << endl;
    if (Pstream::master())
    {
        mkDir(runTime.path()/"gasHeating");
        ghFile.reset(new OFstream(runTime.path()/"gasHeating"/"gasHeating.dat"));
        ghFile() << "# t [s]  Tg mean [K]  Tg max [K]  power density mean [W/m3]  energy deposited [J/m3]" << nl;
    }
}
