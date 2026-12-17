// Acceleration of slow charged species to the periodic state (cycleJump.H).
// controlDict: cycleJump { active yes; period 1e-9; relaxCycles 5; jumpCycles 50;
//              maxChange 0.05; tolerance 1e-5; maxJumps 100000; }
const dictionary cjDict
(
    runTime.controlDict().found("cycleJump")
  ? runTime.controlDict().subDict("cycleJump") : dictionary()
);
const bool cjActive = cjDict.lookupOrDefault<Switch>("active", false);
const scalar cjPeriod = cjDict.lookupOrDefault<scalar>("period", 1e-9);
const label cjRelax = cjDict.lookupOrDefault<label>("relaxCycles", 5);
const scalar cjJump = cjDict.lookupOrDefault<scalar>("jumpCycles", 50);
const scalar cjMaxChange = cjDict.lookupOrDefault<scalar>("maxChange", 0.05);
const scalar cjTolerance = cjDict.lookupOrDefault<scalar>("tolerance", 0);
label cjCycle = -1;          // last cycle boundary seen
const label cjAverage = cjDict.lookupOrDefault<label>("averageCycles", 5);
label cjSnap = 0;             // cjSince of the reference state
label cjSince = 0;           // cycles since the last jump
bool cjDone = false;
scalar cjEquivalent = 0;     // cycles skipped
labelList cjSpecies(0);
PtrList<scalarField> cjN(0);
scalarField cjSigma(0);
