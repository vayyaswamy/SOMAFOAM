// Phase-resolved replay of a periodic discharge (replay.H). A full cycle is solved and
// recorded: whenever the electron density or Te has changed by more than 'threshold' since
// the last snapshot (or 'maxSpacing' has passed), a snapshot stores the averages over the
// interval of the charged densities, Te, Tion, E and the power density J.E. The next
// 'cycles' cycles are then replayed: the charged species, Te, Tion and E are read from the
// snapshots and only the neutral species (transport and chemistry) and the gas temperature
// are solved, one step per snapshot. After the replay the state of the charged species and
// fields at the end of the recorded cycle is restored and the next cycle is again solved
// in full and recorded, so that the discharge follows the slowly changing gas.
// The record starts at the first period boundary at or after 'startCycles' periods.
// stride M (default 1): each replayed cycle stands for M periods. Every snapshot step dt_k
// is multiplied by M, so the neutrals see each recorded phase for M times as long, a
// replayed cycle advances the time by M*period and ends on a period boundary, and the
// end-of-record state is restored after it as for M = 1. 'cycles' and 'maxCycles' count
// replayed cycles, so one replay covers cycles*M periods. Meant for high frequencies, where
// the neutrals change little within M periods (keep M*period well below the neutral time
// scales, e.g. about 1 us in air against the 15 us of O -> O3). M = 1 is the plain replay.
// controlDict:
// replay { active yes; period 3.333333333e-05; startCycles 2; cycles 5;
//          threshold 0.05; maxSpacing 1e-7; maxSnapshots 20000;
//          maxCycles 40; energyTol 0.02; mixNeutrals no; stride 1; }
const dictionary rpDict
(
    runTime.controlDict().found("replay")
  ? runTime.controlDict().subDict("replay") : dictionary()
);
const bool rpActive = rpDict.lookupOrDefault<Switch>("active", false);
const scalar rpT = rpDict.lookupOrDefault<scalar>("period", GREAT);
const scalar rpStart = rpDict.lookupOrDefault<scalar>("startCycles", 0);
const label rpCycles = rpDict.lookupOrDefault<label>("cycles", 5);
// periods represented by one replayed cycle (see above)
const label rpStride = rpDict.lookupOrDefault<label>("stride", 1);
if (rpActive && rpStride < 1)
{
    FatalErrorIn("createReplay.H") << "replay stride must be >= 1, not " << rpStride
        << exit(FatalError);
}
// The neutral loop and the plasma cycles are coupled until they agree: when the gas energy of
// a recorded cycle differs from the previous record by less than energyTol, the next replay is
// twice as long (at most maxCycles); above 2 energyTol it is half as long (at least 1).
const label rpMaxCycles = rpDict.lookupOrDefault<label>("maxCycles", 8*rpCycles);
const scalar rpTolE = rpDict.lookupOrDefault<scalar>("energyTol", 0.02);
label rpCyclesNow = rpCycles;
scalar rpEprev = -1;
scalar rpERec = 0;
// mixNeutrals yes: after every replay step each neutral species is replaced by its gap average,
// the well-mixed (0D) limit of the neutrals driven by the same resolved discharge
const bool rpMix = rpDict.lookupOrDefault<Switch>("mixNeutrals", false);
const scalar rpThr = rpDict.lookupOrDefault<scalar>("threshold", 0.05);
const scalar rpMaxSpacing = rpDict.lookupOrDefault<scalar>("maxSpacing", rpT/300);
const label rpMaxSnap = rpDict.lookupOrDefault<label>("maxSnapshots", 20000);
const scalar rpTol = max(runTime.controlDict().lookupOrDefault<scalar>("deltaTMin", 1e-15), 1e-6*rpT);

// mode 0: full solve before the first record, 1: recording, 2: replaying
label rpMode = 0;
scalar rpT0 = 0;                       // start of the cycle being recorded
labelList rpCh(0);                     // charged species (electron included)
forAll(composition.species(), i)
{
    if (mag(mspm().z(i)) > 0.5) { rpCh.setSize(rpCh.size() + 1, i); }
}
const label rpNc = mesh.nCells();
const label rpNf = rpCh.size() + 6;    // charged N, Te, Tion, P, E (3)
DynamicList<scalar> rpPhase;           // phase of each snapshot, from the start of the record
DynamicList<scalar> rpData;            // snapshot k, field f, cell c at (k*rpNf + f)*rpNc + c
scalarField rpAcc(rpNf*rpNc, 0.0);     // time integrals since the last snapshot
scalar rpAccDt = 0;
scalarField rpLastNe(rpNc, 0.0), rpLastTe(rpNc, 0.0);
const label rpElectron = mspm().species()["electron"];
autoPtr<OFstream> rpFile;
if (rpActive)
{
    Info<< "replay: period " << rpT << " s, record from " << rpStart << " periods, replay "
        << rpCycles << " cycles per recorded cycle, threshold " << rpThr << ", "
        << rpCh.size() << " charged species" << endl;
    if (rpStride > 1)
    {
        Info<< "replay: stride " << rpStride << ", each replayed cycle stands for "
            << rpStride << " periods (" << rpStride*rpT << " s)" << endl;
    }
    if (Pstream::master())
    {
        mkDir(runTime.path()/"replay");
        rpFile.reset(new OFstream(runTime.path()/"replay"/("replay_" + runTime.timeName() + ".dat")));
        rpFile() << "# t [s]  event (1 recorded, 2 replayed)  snapshots  wall [s]  gas energy of the record [J/m3]  mean density [1/m3] of O3 O NO NO2 N2O O2a" << nl;
    }
}
