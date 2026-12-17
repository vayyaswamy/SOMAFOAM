# somaFoam features

Additions to somaFoam made for the atmospheric-pressure dielectric barrier discharge (DBD) and ozone work.
Every addition is off unless its controlDict dictionary (or `0/<dielectric>/sigma`) is present. With all of them
off, somaFoam gives the same fields and electrode currents as before they were added.

| feature | switch | file |
|---|---|---|
| slow-species acceleration: long-lived neutrals extrapolated over many periods, fixed or steady mode | `slowJump { ... }` | `features/createSlowJump.H`, `features/slowJump.H` |
| residence time: loss of every neutral at the rate 1/tau, as in a flowing reactor | `residence { active yes; tau ...; }` | `features/createResidence.H`, `features/residence.H` |
| lumped gas temperature, cell-local, with a cooling time to the wall | `gasHeating { ... }` | `features/createGasHeating.H`, `features/gasHeating.H` |
| step windows: time-step limits over parts of the period | `stepWindows { ... }` | `features/createStepWindows.H`, `features/stepWindows.H` |
| cycle jump of the whole state between periodic cycles | `cycleJump { ... }` | `features/createCycleJump.H`, `features/cycleJump.H` |
| reaction-rate tally per period | `rateTally { ... }` | `features/createRateTally.H`, `features/rateTally.H` |
| phase-resolved replay: record one period of the charged species, then advance only the neutrals and gas temperature over many periods | `replay { ... }` | `features/createReplay.H`, `features/replay.H`, `features/replayDeltaT.H`, `features/replayWrite.H` |
| Henry's-law exchange of a well-stirred liquid with tabulated gas densities | `henryExchange { active yes; ... }` | `features/createHenryExchange.H`, `features/henryExchange.H`, `features/henryDeltaT.H` |
| lossy dielectric (conductivity of the barrier) | `0/<dielectric>/sigma` | `createDielectricFields.H`, `solvePoissonD.H`, `surfaceCharge.H`, `postStepTotalCurrent.H` |

The usage and the entries of each dictionary are described at the top of its `create*.H` file.
The volume-integrated plasma power (`plasmaPowerOutput yes;`) and photoionization
(`constant/photoionizationProperties`) are shared with somaFoam.

The PI power controller is part of `rfPowerElectrode` in libplasmaCookBook and is selected with `tracking pi;`,
which is what `somafoam setup` writes for a `power` drive; the feedback and learning modes are unchanged. The same
controller under the type name `rfPowerElectrodePI` remains in the separate library `src/dbdPIElectrode`
(`libs ("libdbdPIElectrode.so");` in the controlDict) so that older cases written for it still run.
Replay needs `multiSpeciesPlasmaModel::speciesSolutionSwitches()`, which this branch adds to the library.
