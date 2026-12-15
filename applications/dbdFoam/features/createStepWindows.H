// Step limit from the drive (stepWindows.H): fine steps dtOn inside the
// windows of the drive period where power is deposited, coarse steps dtOff
// outside, shortened so that a step ends at the start of the next window.
// controlDict:
// stepWindows { active yes; period 1e-4; dtOn 2e-10; dtOff 2e-7; windows ((s0 e0) (s1 e1)); }
const dictionary swDict
(
    runTime.controlDict().found("stepWindows")
  ? runTime.controlDict().subDict("stepWindows") : dictionary()
);
const bool swActive = swDict.lookupOrDefault<Switch>("active", false);
const scalar swPeriod = swDict.lookupOrDefault<scalar>("period", GREAT);
const scalar swDtOn = swDict.lookupOrDefault<scalar>("dtOn", 1e-10);
const scalar swDtOff = swDict.lookupOrDefault<scalar>("dtOff", 1e-7);
// Residual ionization: the electron density is kept at least seedFloor [1/m3]
// (with the same density of seedIon added), standing for the electrons a real
// gap keeps between bursts; 0 switches it off
const scalar swSeed = swDict.lookupOrDefault<scalar>("seedFloor", 0.0);
const word swSeedIon = swDict.lookupOrDefault<word>("seedIon", "O2p");
List<Tuple2<scalar, scalar> > swWindows;
if (swActive)
{
    swWindows = List<Tuple2<scalar, scalar> >(swDict.lookup("windows"));
    Info<< "stepWindows: " << swWindows.size() << " windows per period " << swPeriod
        << " s, dtOn " << swDtOn << " s, dtOff " << swDtOff << " s" << endl;
}
