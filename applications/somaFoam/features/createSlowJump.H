// Slow-species acceleration (slowJump.H): long-lived neutrals (O3, NOx, ...) are
// extrapolated over many periods from their cycle-averaged change, while the
// discharge and the fast species are integrated normally. controlDict:
// slowJump { active yes; period 1e-4; relaxCycles 4; averageCycles 2;
//            jumpCycles 100; maxChange 0.05; species (O3 NO NO2 N2O NO3 N2O5);
//            equivalentEnd 0.1;
//            mode fixed;                    // fixed (default) or steady
//            startTime 0; }                 // no jumps (and no measurement) before this time
// mode steady: after the first (fixed) jump, each species jumps towards its own
// steady state. Near steady state dN/dperiod = (Nss - N)/tau, and two successive
// measurements of the gap totals give tau = -(N2 - N1)/(d2 - d1) periods; the jump
// is then m_s = damping*tau_s periods (N += m_s d_s), limited by maxJumpCycles and
// by maxChangeSteady (largest relative change of the species in one jump). Where
// tau cannot be estimated (d did not shrink, or noise) the fixed rule is used.
// Steady-mode entries: damping 0.7; maxJumpCycles 1e5; maxChangeSteady 1;
// maxLocalDecrease 0.5 (both modes: no cell loses more than this fraction in a jump);
// steadyTol 0.01 (stop when the predicted remaining change |tau d|/N of every
// species is below steadyTol in two successive jumps; 0 = never stop on it).
// In steady mode the equivalent time counts the largest m_s and is not a physical
// time; the steady state does not depend on it.
// Restarts: the skipped periods and the last measurement are kept in
// slowJump/state and slowJump.dat is appended to, so a run continued from its
// latest time keeps its equivalent time.
const dictionary sjDict
(
    runTime.controlDict().found("slowJump")
  ? runTime.controlDict().subDict("slowJump") : dictionary()
);
const bool sjActive = sjDict.lookupOrDefault<Switch>("active", false);
const scalar sjPeriod = sjDict.lookupOrDefault<scalar>("period", 1e-4);
const label sjRelax = sjDict.lookupOrDefault<label>("relaxCycles", 4);
const label sjAverage = sjDict.lookupOrDefault<label>("averageCycles", 2);
const scalar sjJump = sjDict.lookupOrDefault<scalar>("jumpCycles", 100);
const scalar sjMaxChange = sjDict.lookupOrDefault<scalar>("maxChange", 0.05);
const scalar sjEquivalentEnd = sjDict.lookupOrDefault<scalar>("equivalentEnd", GREAT);
const scalar sjStartTime = sjDict.lookupOrDefault<scalar>("startTime", 0.0);   // no jumps before this time
const bool sjSteady = (sjDict.lookupOrDefault<word>("mode", "fixed") == "steady");
const scalar sjDamp = sjDict.lookupOrDefault<scalar>("damping", 0.7);
const scalar sjSteadyMax = sjDict.lookupOrDefault<scalar>("maxJumpCycles", 1e5);
const scalar sjSteadyChange = sjDict.lookupOrDefault<scalar>("maxChangeSteady", 1.0);
const scalar sjTol = sjDict.lookupOrDefault<scalar>("steadyTol", 0.0);
// largest relative loss of any cell (above 1e-3 of the species maximum) in one jump
const scalar sjLocal = sjDict.lookupOrDefault<scalar>("maxLocalDecrease", 0.5);
const wordList sjNames
(
    sjDict.found("species") ? wordList(sjDict.lookup("species")) : wordList()
);
if (sjActive && sjRelax < sjAverage + 1)
{
    FatalErrorIn("createSlowJump") << "slowJump needs relaxCycles >= averageCycles + 1"
        << " so that the averaging window starts after the jump" << exit(FatalError);
}
labelList sjSpecies(0);
forAll(sjNames, k)
{
    label found = -1;
    forAll(composition.species(), i)
    {
        if (composition.species()[i] == sjNames[k]) { found = i; }
    }
    if (found < 0)
    {
        FatalErrorIn("createSlowJump") << "slowJump species " << sjNames[k]
            << " is not a species of the mixture" << exit(FatalError);
    }
    sjSpecies.setSize(sjSpecies.size() + 1, found);
}
label sjCycle = -1;          // last cycle boundary seen
label sjSince = 0;           // cycles since the last jump
label sjSnap = 0;            // sjSince at the reference state
scalar sjSkipped = 0;        // periods skipped so far
PtrList<scalarField> sjN(0);
scalarField sjPrevTot(sjSpecies.size(), 0.0);   // gap totals at the last measurement
scalarField sjPrevD(sjSpecies.size(), 0.0);     // their change per period then
bool sjHavePrev = false;
label sjConverged = 0;
const fileName sjStateFile(runTime.path()/"slowJump"/"state");
if (sjActive && isFile(sjStateFile))
{
    IFstream is(sjStateFile);
    label hp = 0, ns = 0;
    is >> sjSkipped >> hp >> ns;
    if (ns == sjSpecies.size())
    {
        forAll(sjSpecies, s) { is >> sjPrevTot[s]; }
        forAll(sjSpecies, s) { is >> sjPrevD[s]; }
        sjHavePrev = (hp == 1);
    }
    Info<< "slowJump: restart with " << sjSkipped << " skipped periods" << endl;
}
std::ofstream sjFile;
if (sjActive && Pstream::master())
{
    mkDir(runTime.path()/"slowJump");
    const fileName f(runTime.path()/"slowJump"/"slowJump.dat");
    const bool fresh = !isFile(f);
    sjFile.open(f.c_str(), std::ios::app);
    sjFile.precision(10);
    if (fresh)
    {
        sjFile << "# t [s]  skipped periods  equivalent time [s]  jump m  largest relative change per period";
        forAll(sjSpecies, s) { sjFile << "  total " << sjNames[s] << " [1/m2]"; }
        sjFile << "  predicted remaining relative change (steady mode, -1 if unknown)\n";
    }
    sjFile.flush();
}
